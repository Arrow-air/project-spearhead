"""Optional compilation of numerical kernels with Numba, and the execution policy.

Functions decorated with ``kernel`` are ordinary Python. When Numba is available they
are compiled to machine code on first use and cached on disk; otherwise the same source
runs in the interpreter. Kernels must therefore stick to what both modes execute
identically: float and integer arithmetic, comparisons, loops, tuples, and indexing of
one-dimensional tables (Python lists in the interpreter, numpy arrays when compiled,
see ``table``). Compiled code keeps IEEE semantics (no fastmath, no fused multiply-add),
so both modes give the same bits; tests/test_jit.py checks that.

A kernel may call other kernels. Callers that hold Python lists or closures use
``python(kernel)``, the same function interpreted.

Two operations are not identical between the interpreter and LLVM and must not appear
in a kernel: ``x**n`` (Numba multiplies; Python calls libm ``pow``) and
``math.pow(x, 2.0)`` (LLVM turns it into ``x*x``). ``math.pow(x, y)`` with other
constant exponents is passed to libm by both.

Execution policy, chosen once per process when this module is imported and never
changed afterwards (a flight never switches modes):

``SPEARHEAD_JIT=auto`` (default)
    Compile if Numba imports, a probe kernel compiles and gives the interpreter's
    result, and the cache directory is usable; otherwise run interpreted and say why
    (``status()``, and a ``RuntimeWarning`` unless Numba is simply not installed). For
    local use: Numba stays optional.
``SPEARHEAD_JIT=required`` (or ``1``)
    The same checks, but any failure raises ``JitUnavailable`` at import, so a hosted
    service fails at startup instead of serving at a fraction of the expected speed.
``SPEARHEAD_JIT=off`` (or ``0``)
    Always interpreted.

The cache lives in ``<root>/spearhead-kernels/<fingerprint>``. The root is
``NUMBA_CACHE_DIR`` if set, else the user cache directory (``~/.cache``, ``$XDG_CACHE_HOME``,
``~/Library/Caches`` or ``%LOCALAPPDATA%``). The fingerprint hashes the
source of every module of the ``spearhead`` package and the Python, Numba, llvmlite and
numpy versions. Numba's own cache check only compares the timestamp and size of the
file that defines a kernel, which misses changed constants or kernels imported from
other files; a new fingerprint directory makes every such change a cold compile instead
of a stale result. Numba keys entries by CPU as well, so a cache from another CPU is
recompiled, not reused. Unreadable cache files are removed before use.
"""

import hashlib
import logging
import os
from pathlib import Path
import pickle
import pickletools
import platform
import sys
import tempfile
import types
import warnings

import numpy as np

LOG = logging.getLogger("spearhead.jit")
PACKAGE = Path(__file__).resolve().parent


class JitUnavailable(RuntimeError):
    """SPEARHEAD_JIT=required, but compiled kernels cannot be used."""


def requested_mode(value=None):
    """Normalized SPEARHEAD_JIT: 'off', 'auto' or 'required'."""
    value = (os.environ.get("SPEARHEAD_JIT", "auto") if value is None else value).strip().lower()
    if value in ("0", "off", "false", "no"):
        return "off"
    if value in ("", "auto"):
        return "auto"
    if value in ("1", "on", "true", "yes", "required"):
        return "required"
    raise ValueError(f"SPEARHEAD_JIT={value!r}: use off, auto or required")


def source_fingerprint(versions):
    """Hash of every spearhead source file and the versions the compiled code depends on."""
    digest = hashlib.sha256()
    for path in sorted(PACKAGE.rglob("*.py")):
        digest.update(path.relative_to(PACKAGE).as_posix().encode() + b"\0")
        digest.update(path.read_bytes() + b"\0")
    for name, version in sorted(versions.items()):
        digest.update(f"{name}={version}\0".encode())
    digest.update(f"{sys.implementation.cache_tag}\0{platform.machine()}".encode())
    return digest.hexdigest()[:16]


def default_cache_root():
    """NUMBA_CACHE_DIR, else the user cache directory of this platform."""
    explicit = os.environ.get("NUMBA_CACHE_DIR")
    if explicit:
        return Path(explicit)
    home = Path.home()  # RuntimeError if there is no home directory
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or home / "AppData" / "Local")
    elif sys.platform == "darwin":
        base = home / "Library" / "Caches"
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME") or home / ".cache")
    return base


def _check_pickle(data):
    """Parse a pickle's opcodes without loading it (loading would import the kernels'
    modules while they are still being imported). Raises on truncated or garbled data."""
    for opcode, _, _ in pickletools.genops(data):
        last = opcode.name
    if last != "STOP":
        raise ValueError("pickle has no STOP opcode")


def prepare_cache(root, fingerprint):
    """Create the cache directory, check it is writable and drop unreadable entries."""
    path = Path(root) / "spearhead-kernels" / fingerprint
    path.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path, prefix=".write-test-"):
        pass
    removed = []
    for index in path.rglob("*.nbi"):
        stem = index.name[:-len(".nbi")]
        data_files = list(index.parent.glob(stem + ".*.nbc"))
        try:
            with open(index, "rb") as stream:
                pickle.load(stream)  # Numba's version string
                _check_pickle(stream.read())
            for data in data_files:
                _check_pickle(data.read_bytes())
        except Exception as error:  # truncated, corrupted or foreign files: compile again
            LOG.info("unreadable kernel cache entry %s: %s: %s", index.name, type(error).__name__, error)
            for stale in [index, *data_files]:
                stale.unlink(missing_ok=True)
                removed.append(stale.name)
    return path, removed


def _probe_source(values, x):
    total = 0.
    for k in range(len(values)):
        total = total + values[k]*x
    return total


NOT_INSTALLED = "numba is not installed"
ENABLED = False
MODE = "interpreted"
REQUESTED = requested_mode()
REASON = "SPEARHEAD_JIT=off"
CACHE_DIR = None
FINGERPRINT = None
VERSIONS = {}
Dispatcher = None
_KERNELS = []


def _enable():
    """Import Numba, prepare the cache and check a compiled probe; returns a reason on failure."""
    global Dispatcher, VERSIONS, FINGERPRINT, CACHE_DIR, numba
    try:
        import llvmlite
        import numba
        from numba.core import config
        from numba.core.dispatcher import Dispatcher as dispatcher_type
    except ModuleNotFoundError as error:
        if error.name in ("numba", "llvmlite"):
            return NOT_INSTALLED
        return f"numba is not usable: {type(error).__name__}: {error}"
    except Exception as error:  # ImportError for an incompatible numpy, a broken llvmlite, ...
        return f"numba is not usable: {type(error).__name__}: {error}"
    VERSIONS = {"python": platform.python_version(), "numba": numba.__version__,
                "llvmlite": llvmlite.__version__, "numpy": np.__version__}
    try:
        FINGERPRINT = source_fingerprint(VERSIONS)
        CACHE_DIR, removed = prepare_cache(default_cache_root(), FINGERPRINT)
    except Exception as error:
        return f"kernel cache directory is not usable: {type(error).__name__}: {error}"
    if removed:
        LOG.warning("removed %d unreadable kernel cache files from %s", len(removed), CACHE_DIR)
    config.CACHE_DIR = str(CACHE_DIR)
    try:
        probe = numba.njit(cache=True, error_model="python")(_probe_source)
        values = np.array([0.1, 0.2, 0.3])
        if probe(values, 3.0) != _probe_source(values.tolist(), 3.0):
            return "compiled probe kernel disagrees with the interpreter"
    except Exception as error:
        return f"kernel compilation failed: {type(error).__name__}: {error}"
    Dispatcher = dispatcher_type
    return None


if REQUESTED != "off":
    _failure = _enable()
    if _failure is None:
        ENABLED, MODE = True, "compiled"
        REASON = f"numba {VERSIONS['numba']}, cache {CACHE_DIR}"
    else:
        REASON = _failure
        if REQUESTED == "required":
            raise JitUnavailable(f"SPEARHEAD_JIT=required but {_failure}")
        if _failure != NOT_INSTALLED:  # Numba is optional: its absence is the normal local case
            warnings.warn(f"spearhead kernels run interpreted (slower, same results): {_failure}",
                          RuntimeWarning, stacklevel=2)
            LOG.warning("kernels run interpreted: %s", _failure)


def status():
    """The execution mode decided at import, for startup logs and diagnostics."""
    return {"mode": MODE, "requested": REQUESTED, "reason": REASON, "cache_dir": None if CACHE_DIR is None else
            str(CACHE_DIR), "fingerprint": FINGERPRINT, "versions": dict(VERSIONS), "kernels": len(_KERNELS)}


def kernel(function):
    """Compile ``function`` with Numba if compiled mode is on (cached on disk), else return it."""
    if not ENABLED:
        return function
    compiled = numba.njit(cache=True, error_model="python")(function)
    _KERNELS.append(compiled)
    return compiled


def kernels():
    """Every compiled kernel defined so far (empty when interpreted)."""
    return list(_KERNELS)


def compilation_report():
    """Per kernel: compiled signatures, and how many came from the cache or were compiled."""
    report = {}
    for dispatcher in _KERNELS:
        stats = dispatcher.stats
        report[f"{dispatcher.py_func.__module__}.{dispatcher.py_func.__name__}"] = {
            "signatures": len(dispatcher.signatures), "cache_hits": sum(stats.cache_hits.values()),
            "compiled": sum(stats.cache_misses.values())}
    return report


def python(function):
    """The interpreted form of a kernel, for callers that pass Python objects (lists, closures).

    The kernel's own source runs in the interpreter, and so do the kernels it calls (they
    are looked up in a copy of their module's namespace where each compiled kernel is
    replaced by its interpreted form). Call this after the kernel's module is imported.
    """
    if not ENABLED or not isinstance(function, Dispatcher):
        return function
    twin = _twins.get(function)
    if twin is None:
        source = function.py_func
        namespace = _namespaces.get(source.__module__)
        if namespace is None:
            namespace = _namespaces[source.__module__] = dict(source.__globals__)
            for name, value in list(namespace.items()):
                if isinstance(value, Dispatcher):
                    namespace[name] = python(value)
        twin = _twins[function] = types.FunctionType(source.__code__, namespace, source.__name__,
                                                     source.__defaults__, source.__closure__)
    return twin


_twins, _namespaces = {}, {}


def table(values, dtype):
    """A flat lookup table in the representation the kernels index fastest."""
    array = np.ascontiguousarray(np.asarray(values, dtype=dtype).ravel())
    return array if ENABLED else array.tolist()
