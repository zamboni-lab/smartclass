"""Centralized logging configuration for smartclass.

This module provides a single point for configuring logging across the entire
smartclass package. Import and use `get_logger(__name__)` in all modules.
"""

from __future__ import annotations

import logging
import sys
from typing import TYPE_CHECKING

from smartclass.config import get_config

if TYPE_CHECKING:
    from pathlib import Path

__all__ = [
    "configure_logging",
    "get_logger",
]

_logging_configured = False

DEFAULT_FORMAT = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
DEFAULT_DATE_FORMAT = "%Y-%m-%d %H:%M:%S"


def _resolve_level(level: int | str | None) -> int:
    """Resolve a logging level int/str/None safely using stdlib mappings."""
    if level is None:
        raw = get_config().log_level
    else:
        raw = level
    if isinstance(raw, int):
        return raw
    return logging.getLevelNamesMapping().get(raw.upper(), logging.INFO)


def configure_logging(
    level: int | str | None = None,
    format_string: str = DEFAULT_FORMAT,
    date_format: str = DEFAULT_DATE_FORMAT,
    log_file: Path | str | None = None,
    force: bool = False,
) -> None:
    """Configure logging for the smartclass package.

    Parameters
    ----------
    level : int | str | None
        Logging level (e.g. ``logging.DEBUG``, ``"INFO"``). When ``None``,
        uses ``get_config().log_level``.
    format_string : str
        Format string for log records. Default is ``DEFAULT_FORMAT``.
    date_format : str
        Date format for log records. Default is ``DEFAULT_DATE_FORMAT``.
    log_file : Path | str | None
        Optional path to also write logs to a file. Default is None.
    force : bool
        Reconfigure even if logging was already configured. Default is False.
    """
    global _logging_configured

    if _logging_configured and not force:
        return

    resolved_level = _resolve_level(level)

    handlers: list[logging.Handler] = []
    console_handler = logging.StreamHandler(sys.stderr)
    console_handler.setLevel(resolved_level)
    console_handler.setFormatter(logging.Formatter(format_string, date_format))
    handlers.append(console_handler)

    if log_file is not None:
        file_handler = logging.FileHandler(str(log_file), encoding="utf-8")
        file_handler.setLevel(resolved_level)
        file_handler.setFormatter(logging.Formatter(format_string, date_format))
        handlers.append(file_handler)

    root_logger = logging.getLogger("smartclass")
    root_logger.setLevel(resolved_level)

    for handler in root_logger.handlers[:]:
        root_logger.removeHandler(handler)
        handler.close()

    for handler in handlers:
        root_logger.addHandler(handler)

    root_logger.propagate = False
    _logging_configured = True


def get_logger(name: str) -> logging.Logger:
    """Get a logger that is a child of the ``'smartclass'`` logger.

    Parameters
    ----------
    name : str
        Module name (typically ``__name__``).

    Returns
    -------
    logging.Logger
        Logger instance.
    """
    if not _logging_configured:
        configure_logging()

    if name == "__main__":
        name = "smartclass.__main__"
    return logging.getLogger(name)
