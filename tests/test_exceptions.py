"""Tests for custom exceptions."""

from __future__ import annotations

import unittest

from smartclass.exceptions import (
    ChemicalConversionError,
    ClassificationError,
    ConfigurationError,
    DataExportError,
    DataLoadingError,
    InChIError,
    InvalidInputError,
    MoleculeParsingError,
    NetworkError,
    SmartclassError,
    SMARTSError,
    SMILESError,
    _truncate,
)


class TestExceptionHierarchy(unittest.TestCase):
    """Test exception class hierarchy."""

    def test_all_inherit_from_smartclass_error(self) -> None:
        """Test all custom exceptions inherit from SmartclassError."""
        exceptions = [
            ChemicalConversionError("test"),
            ClassificationError("test"),
            ConfigurationError("test"),
            DataLoadingError("source"),
            DataExportError("dest"),
            InvalidInputError("param", "value"),
            NetworkError("url"),
            MoleculeParsingError("input", "type"),
            SMILESError("smiles"),
            SMARTSError("smarts"),
            InChIError("inchi"),
        ]

        for exc in exceptions:
            self.assertIsInstance(exc, SmartclassError)

    def test_molecule_parsing_errors_inherit_from_conversion(self) -> None:
        """Test parsing errors inherit from ChemicalConversionError."""
        exceptions = [
            SMILESError("test"),
            SMARTSError("test"),
            InChIError("test"),
        ]

        for exc in exceptions:
            self.assertIsInstance(exc, ChemicalConversionError)


class TestSmartclassError(unittest.TestCase):
    """Test SmartclassError base class."""

    def test_message_attribute_and_args(self) -> None:
        """Test error message is stored in message, str(), and Exception.args."""
        exc = SmartclassError("Test error message", "extra")

        self.assertEqual(exc.message, "Test error message")
        self.assertEqual(str(exc), "Test error message")
        self.assertEqual(exc.args, ("Test error message", "extra"))

    def test_truncate_boundary_and_non_string(self) -> None:
        """Test _truncate preserves strings at exact max_length and coerces non-strings."""
        self.assertEqual(_truncate(12345), "12345")
        self.assertEqual(_truncate(None), "None")
        self.assertEqual(_truncate("abcde", max_length=5), "abcde")
        self.assertEqual(_truncate("abcdef", max_length=5), "abcde...")
        self.assertEqual(_truncate(10**20, max_length=5), "10000...")


class TestDataLoadingAndExportErrors(unittest.TestCase):
    """Test DataLoadingError and DataExportError."""

    def test_data_loading_error(self) -> None:
        """Test DataLoadingError attributes, message, and extra args."""
        exc = DataLoadingError("/path/to/file", "File not found", "ctx")

        self.assertEqual(exc.source, "/path/to/file")
        self.assertEqual(exc.reason, "File not found")
        self.assertEqual(
            str(exc),
            "Failed to load data from '/path/to/file': File not found",
        )
        self.assertEqual(exc.args[1], "ctx")

    def test_data_export_error(self) -> None:
        """Test DataExportError attributes, message, and extra args."""
        exc = DataExportError("/out/results.tsv", "Permission denied", "ctx")

        self.assertEqual(exc.destination, "/out/results.tsv")
        self.assertEqual(exc.reason, "Permission denied")
        self.assertEqual(
            str(exc),
            "Failed to export data to '/out/results.tsv': Permission denied",
        )
        self.assertEqual(exc.args[1], "ctx")


class TestNetworkError(unittest.TestCase):
    """Test NetworkError."""

    def test_attributes_and_formatting(self) -> None:
        """Test url, status_code (including 0), reason, and extra args."""
        exc = NetworkError("https://example.com", 503, "Connection refused", "ctx")
        self.assertEqual(exc.url, "https://example.com")
        self.assertEqual(exc.status_code, 503)
        self.assertEqual(exc.reason, "Connection refused")
        self.assertEqual(
            str(exc),
            "Network request to 'https://example.com' failed (status 503): Connection refused",
        )
        self.assertEqual(exc.args[1], "ctx")

        exc_zero = NetworkError("https://example.com", status_code=0)
        self.assertEqual(exc_zero.status_code, 0)
        self.assertEqual(
            str(exc_zero),
            "Network request to 'https://example.com' failed (status 0)",
        )


class TestMoleculeParsingErrors(unittest.TestCase):
    """Test MoleculeParsingError, SMILESError, SMARTSError, and InChIError."""

    def test_parsing_subclasses_preserve_attributes_and_types(self) -> None:
        """Each parsing error preserves input_string, input_type, and extra args."""
        default_exc = MoleculeParsingError("raw")
        self.assertEqual(default_exc.input_string, "raw")
        self.assertEqual(default_exc.input_type, "unknown")
        self.assertEqual(str(default_exc), "Failed to parse unknown: 'raw'")

        smiles_exc = SMILESError("CCO", "ctx1")
        self.assertEqual(smiles_exc.input_string, "CCO")
        self.assertEqual(smiles_exc.input_type, "SMILES")
        self.assertEqual(str(smiles_exc), "Failed to parse SMILES: 'CCO'")
        self.assertEqual(smiles_exc.args[1], "ctx1")

        smarts_exc = SMARTSError("[C]", "ctx2")
        self.assertEqual(smarts_exc.input_string, "[C]")
        self.assertEqual(smarts_exc.input_type, "SMARTS")
        self.assertEqual(str(smarts_exc), "Failed to parse SMARTS: '[C]'")
        self.assertEqual(smarts_exc.args[1], "ctx2")

        inchi_exc = InChIError("InChI=1S/H2O", "ctx3")
        self.assertEqual(inchi_exc.input_string, "InChI=1S/H2O")
        self.assertEqual(inchi_exc.input_type, "InChI")
        self.assertEqual(str(inchi_exc), "Failed to parse InChI: 'InChI=1S/H2O'")
        self.assertEqual(inchi_exc.args[1], "ctx3")

        long_exc = SMILESError("C" * 10000)
        self.assertIn("...", str(long_exc))


class TestInvalidInputError(unittest.TestCase):
    """Test InvalidInputError."""

    def test_attributes_and_reason(self) -> None:
        """Test InvalidInputError attributes, full message, and extra args."""
        exc = InvalidInputError("threshold", -1, "must be positive", "ctx")

        self.assertEqual(exc.parameter, "threshold")
        self.assertEqual(exc.value, -1)
        self.assertEqual(exc.reason, "must be positive")
        self.assertEqual(
            str(exc),
            "Invalid value for 'threshold': -1 (must be positive)",
        )
        self.assertEqual(exc.args[1], "ctx")


if __name__ == "__main__":
    unittest.main()
