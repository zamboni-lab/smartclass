"""Version information for :mod:`smartclass`.

Run with ``python -m smartclass.version``
"""

from __future__ import annotations

import os
from subprocess import DEVNULL, CalledProcessError, check_output

from smartclass.logging import get_logger

__all__ = [
    "VERSION",
    "get_git_hash",
    "get_version",
]

logger = get_logger(__name__)

VERSION = "0.1.0"


def get_git_hash() -> str:
    """Get the :mod:`smartclass` short git commit hash."""
    try:
        ret = check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=os.path.dirname(__file__),
            stderr=DEVNULL,
        )
    except (CalledProcessError, OSError):
        return "UNHASHED"
    else:
        return ret.strip().decode("utf-8")[:8]


def get_version(with_git_hash: bool = False) -> str:
    """Get the :mod:`smartclass` version string, optionally with git hash."""
    return f"{VERSION}-{get_git_hash()}" if with_git_hash else VERSION


if __name__ == "__main__":
    logger.info(get_version(with_git_hash=True))
