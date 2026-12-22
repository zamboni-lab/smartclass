"""Tests for the logging module."""

from __future__ import annotations

import logging
import sys
import tempfile
import unittest
from pathlib import Path

from smartclass import logging as smartclass_logging
from smartclass.logging import configure_logging, get_logger


class TestGetLogger(unittest.TestCase):
    """Test cases for get_logger."""

    def tearDown(self) -> None:
        """Reset logger configuration between tests."""
        smartclass_logging._logging_configured = False
        root = logging.getLogger("smartclass")
        for handler in root.handlers[:]:
            handler.close()
            root.removeHandler(handler)

    def test_returns_logger_and_auto_configures(self) -> None:
        """get_logger triggers initial configuration when unconfigured."""
        smartclass_logging._logging_configured = False
        logger = get_logger("smartclass.tests")
        self.assertIsInstance(logger, logging.Logger)
        self.assertTrue(smartclass_logging._logging_configured)
        self.assertFalse(logging.getLogger("smartclass").propagate)

    def test_child_of_smartclass_logger(self) -> None:
        """Loggers are children of the 'smartclass' logger."""
        logger = get_logger("smartclass.chem.example")
        self.assertTrue(logger.name.startswith("smartclass"))

    def test_same_name_same_logger(self) -> None:
        """Requesting the same name returns the same logger."""
        self.assertIs(get_logger("smartclass.tests"), get_logger("smartclass.tests"))

    def test_main_name_normalized(self) -> None:
        """__main__ is mapped to smartclass.__main__."""
        self.assertEqual(get_logger("__main__").name, "smartclass.__main__")


class TestConfigureLogging(unittest.TestCase):
    """Test cases for configure_logging."""

    def tearDown(self) -> None:
        """Reset the package logger handlers after each test."""
        smartclass_logging._logging_configured = False
        root = logging.getLogger("smartclass")
        for handler in root.handlers[:]:
            handler.close()
            root.removeHandler(handler)

    def test_configures_stderr_handler_and_formatter(self) -> None:
        """configure_logging attaches a formatted StreamHandler targeting stderr."""
        configure_logging(level=logging.DEBUG, force=True)

        root = logging.getLogger("smartclass")
        self.assertEqual(root.level, logging.DEBUG)
        self.assertFalse(root.propagate)
        self.assertEqual(len(root.handlers), 1)
        handler = root.handlers[0]
        self.assertIsInstance(handler, logging.StreamHandler)
        assert isinstance(handler, logging.StreamHandler)
        self.assertIs(handler.stream, sys.stderr)
        assert handler.formatter is not None
        self.assertTrue(handler.formatter._fmt)
        self.assertTrue(handler.formatter.datefmt)

    def test_accepts_string_level_and_unknown_defaults_to_info(self) -> None:
        """String levels resolve properly and unknown strings fall back to INFO."""
        configure_logging(level="WARNING", force=True)
        self.assertEqual(logging.getLogger("smartclass").level, logging.WARNING)

        configure_logging(level="NOT_A_LEVEL", force=True)
        self.assertEqual(logging.getLogger("smartclass").level, logging.INFO)

    def test_ignored_without_force_and_default_is_false(self) -> None:
        """A second call without force (the default) is ignored."""
        configure_logging(level=logging.INFO, force=True)
        configure_logging(level=logging.ERROR)

        self.assertEqual(logging.getLogger("smartclass").level, logging.INFO)

    def test_force_reconfigures_and_removes_old_handlers(self) -> None:
        """A second call with force replaces existing handlers."""
        configure_logging(level=logging.INFO, force=True)
        first_handlers = list(logging.getLogger("smartclass").handlers)
        configure_logging(level=logging.ERROR, force=True)

        root = logging.getLogger("smartclass")
        self.assertEqual(root.level, logging.ERROR)
        self.assertEqual(len(root.handlers), 1)
        self.assertNotIn(first_handlers[0], root.handlers)

    def test_writes_formatted_message_to_log_file(self) -> None:
        """configure_logging attaches a formatted UTF-8 FileHandler when log_file is set."""
        with tempfile.TemporaryDirectory() as tmpdir:
            log_path = Path(tmpdir) / "smartclass.log"
            configure_logging(level="INFO", log_file=str(log_path), force=True)
            root = logging.getLogger("smartclass")
            file_handlers = [
                h for h in root.handlers if isinstance(h, logging.FileHandler)
            ]
            self.assertEqual(len(file_handlers), 1)
            fh = file_handlers[0]
            self.assertEqual(fh.encoding, "utf-8")
            assert fh.formatter is not None
            self.assertTrue(fh.formatter._fmt)
            self.assertTrue(fh.formatter.datefmt)

            get_logger("smartclass.test_file").info("hello file handler — C₂H₆O")
            fh.flush()
            fh.close()
            root.removeHandler(fh)
            content = log_path.read_text(encoding="utf-8")
            self.assertIn("hello file handler — C₂H₆O", content)
            self.assertIn("smartclass.test_file", content)


if __name__ == "__main__":
    unittest.main()
