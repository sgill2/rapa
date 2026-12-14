"""
Exceptions raised by RAPA.

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.
Released under the MIT License (see LICENSE).
"""


class RapaError(Exception):
    """Base class for errors raised by RAPA."""


class RapaInputError(RapaError, ValueError):
    """Invalid input or options (missing file, unknown residue, bad --fix entry, ...)."""


class RapaNeutralizationError(RapaInputError):
    """--neutralize cannot reach the requested net charge with the residues that meet its criteria."""


class RapaInternalError(RapaError, RuntimeError):
    """RAPA reached a state it should never reach: a bug, not a problem with the input. Please report it."""
