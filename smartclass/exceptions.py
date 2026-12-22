"""Custom exceptions for smartclass.

This module defines a hierarchy of exceptions specific to the smartclass
package, enabling more precise error handling and clearer error messages.

Exception Hierarchy:
    SmartclassError (base)
    ├── ChemicalConversionError
    │   └── MoleculeParsingError
    │       ├── SMILESError
    │       ├── SMARTSError
    │       └── InChIError
    ├── ClassificationError
    ├── ConfigurationError
    ├── DataLoadingError
    ├── DataExportError
    ├── InvalidInputError
    └── NetworkError
"""

from __future__ import annotations

from typing import Any

__all__ = [
    "ChemicalConversionError",
    "ClassificationError",
    "ConfigurationError",
    "DataExportError",
    "DataLoadingError",
    "InChIError",
    "InvalidInputError",
    "MoleculeParsingError",
    "NetworkError",
    "SMARTSError",
    "SMILESError",
    "SmartclassError",
]

# Maximum length for error message snippets
_MAX_SNIPPET_LENGTH = 1500


def _truncate(text: object, max_length: int = _MAX_SNIPPET_LENGTH) -> str:
    """Truncate text with ellipsis if it exceeds *max_length* characters."""
    as_str = str(text)
    if len(as_str) <= max_length:
        return as_str
    return f"{as_str[:max_length]}..."


class SmartclassError(Exception):
    """Base exception for all smartclass errors."""

    def __init__(self, message: str, *args: Any) -> None:
        """Initialize with a descriptive message.

        Parameters
        ----------
        message : str
            Human-readable error description.
        *args : Any
            Additional positional arguments forwarded to ``Exception``.
        """
        self.message = message
        super().__init__(message, *args)

    def __str__(self) -> str:
        """Return the human-readable error message."""
        return self.message


class ChemicalConversionError(SmartclassError):
    """Error during chemical format conversion."""


class MoleculeParsingError(ChemicalConversionError):
    """Error parsing a molecule representation."""

    def __init__(
        self,
        input_string: str,
        input_type: str = "unknown",
        *args: Any,
    ) -> None:
        self.input_string = input_string
        self.input_type = input_type
        message = f"Failed to parse {input_type}: '{_truncate(input_string)}'"
        super().__init__(message, *args)


class SMILESError(MoleculeParsingError):
    """Error parsing a SMILES string."""

    def __init__(self, smiles: str, *args: Any) -> None:
        super().__init__(smiles, "SMILES", *args)


class SMARTSError(MoleculeParsingError):
    """Error parsing a SMARTS pattern."""

    def __init__(self, smarts: str, *args: Any) -> None:
        super().__init__(smarts, "SMARTS", *args)


class InChIError(MoleculeParsingError):
    """Error parsing an InChI string."""

    def __init__(self, inchi: str, *args: Any) -> None:
        super().__init__(inchi, "InChI", *args)


class ClassificationError(SmartclassError):
    """Error during chemical classification."""


class ConfigurationError(SmartclassError):
    """Error in configuration settings."""


class DataLoadingError(SmartclassError):
    """Error loading data from a file or URL."""

    def __init__(self, source: str, reason: str | None = None, *args: Any) -> None:
        self.source = source
        self.reason = reason
        message = f"Failed to load data from '{source}'"
        if reason:
            message += f": {reason}"
        super().__init__(message, *args)


class DataExportError(SmartclassError):
    """Error exporting data to a file."""

    def __init__(
        self,
        destination: str,
        reason: str | None = None,
        *args: Any,
    ) -> None:
        self.destination = destination
        self.reason = reason
        message = f"Failed to export data to '{destination}'"
        if reason:
            message += f": {reason}"
        super().__init__(message, *args)


class InvalidInputError(SmartclassError):
    """Error for invalid user input."""

    def __init__(
        self,
        parameter: str,
        value: object,
        reason: str | None = None,
        *args: Any,
    ) -> None:
        self.parameter = parameter
        self.value = value
        self.reason = reason
        message = f"Invalid value for '{parameter}': {value!r}"
        if reason:
            message += f" ({reason})"
        super().__init__(message, *args)


class NetworkError(SmartclassError):
    """Error during network operations."""

    def __init__(
        self,
        url: str,
        status_code: int | None = None,
        reason: str | None = None,
        *args: Any,
    ) -> None:
        self.url = url
        self.status_code = status_code
        self.reason = reason
        message = f"Network request to '{url}' failed"
        if status_code is not None:
            message += f" (status {status_code})"
        if reason:
            message += f": {reason}"
        super().__init__(message, *args)
