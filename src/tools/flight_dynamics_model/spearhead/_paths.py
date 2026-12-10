"""Path helpers for code that runs every physics step."""

from __future__ import annotations

from contextlib import contextmanager
from functools import lru_cache
import os
from pathlib import Path


@lru_cache(maxsize=64)
def _resolved(cwd: str, raw: str) -> Path:
    return Path(cwd, raw).resolve()


def resolved_path(path) -> Path:
    """``Path(path).resolve()``, remembered per working directory.

    Data loaders still stat the file on every call, so an edited file is reloaded
    exactly as before; only the repeated symlink walk is skipped.
    """
    raw = os.fspath(path)
    return _resolved("" if os.path.isabs(raw) else os.getcwd(), raw)


_frozen = {"active": False, "memo": {}}


@contextmanager
def frozen_data_files():
    """Within this block, data files are loaded once and not re-checked.

    The SITL loop evaluates the model thousands of times a second and nothing
    edits the aerodynamic or motor files during a flight, so each loader stats
    its file on first use only. Outside the block every call checks the file
    as before (Model Lab, tests, scripts).
    """
    previous = _frozen["active"]
    _frozen["active"] = True
    try:
        yield
    finally:
        _frozen["active"] = previous
        if not previous:
            _frozen["memo"].clear()


def frozen_lookup(key, load, keep=None):
    """Return ``load()`` once per key while files are frozen; otherwise call it.

    ``keep`` is held with the result so that objects identified in ``key`` by
    ``id()`` stay alive, and their ids cannot be reused, while the memo exists.
    """
    if not _frozen["active"]:
        return load()
    memo = _frozen["memo"]
    if key not in memo:
        memo[key] = (keep, load())
    return memo[key][1]
