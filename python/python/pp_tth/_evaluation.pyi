"""The calculator behind the Python package ``pp_tth``; ``pp_tth.Calculator.evaluate`` is in its ``_calculator.py``."""

from collections.abc import Callable
from decimal import Decimal
from fractions import Fraction
from os import PathLike
from typing import Any, final

_Number = float | int | str | Fraction | Decimal
_Progress = bool | Callable[[dict[str, Any]], Any] | None

__version__: str

class PpTthError(Exception): ...
class KinematicsError(ValueError): ...
class AccuracyError(PpTthError): ...
class UnsupportedError(PpTthError): ...
class LicenceError(UnsupportedError, RuntimeError): ...
class BudgetError(PpTthError): ...
class MissingDataError(PpTthError): ...
class PrecisionWarning(UserWarning): ...

@final
class Parameters:
    """Masses in GeV, couplings and the number of light flavours. alpha_s and gf matter only for normalization="matrix-element"."""
    def __init__(
        self,
        mt: _Number | None = None,
        mh: _Number | None = None,
        *,
        alpha_s: _Number | None = None,
        gf: _Number | None = None,
        n_light: int = 5,
    ) -> None: ...
    @property
    def mt(self) -> float: ...
    @property
    def mh(self) -> float: ...
    @property
    def alpha_s(self) -> float: ...
    @property
    def gf(self) -> float: ...
    @property
    def n_light(self) -> int: ...
    @property
    def vev(self) -> float: ...
    def inputs(self) -> dict[str, str]: ...
    def __eq__(self, other: object) -> bool: ...

class Calculator:
    def __init__(
        self,
        parameters: Parameters | None = None,
        *,
        precision: float = 1e-5,
        threads: int = 1,
        memory: float = 32.0,
        save: str | PathLike[str] | None = None,
        data: str | PathLike[str] | None = None,
        start: str | None = None,
        second_start: bool = False,
        second_set: str = "auto",
        all_sets: bool = False,
        require_guarded: bool = False,
        unguarded: bool = False,
        progress: _Progress = None,
    ) -> None: ...
    @property
    def parameters(self) -> Parameters: ...
    @property
    def precision(self) -> float: ...
    @property
    def threads(self) -> int: ...
    @property
    def memory(self) -> float: ...
    def _evaluate(
        self,
        momenta: Any,
        invariants: Any,
        channel: str,
        terms: list[str],
        scheme: str,
        mu_r: Any,
        normalization: str,
        detailed: bool,
        progress: _Progress,
    ) -> tuple[dict[str, Any], dict[str, Any]]: ...

def _terms() -> list[dict[str, Any]]: ...
def _data(arguments: list[str]) -> int: ...
def term_name(term: str) -> str: ...
def licence_status() -> dict[str, Any]: ...
