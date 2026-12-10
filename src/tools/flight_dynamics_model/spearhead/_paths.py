"""Path helpers for code that runs every physics step."""

from __future__ import annotations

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
