"""The calls for one event."""

from collections.abc import Sequence
from decimal import Decimal
from fractions import Fraction
from typing import Any

_Number = float | int | str | Fraction | Decimal

def published_anchor() -> dict[str, Any]: ...
def full_virtual(
    channel: str,
    momenta: Any,
    top_mass: _Number,
    higgs_mass: _Number,
    mu_squared: _Number,
    *,
    n_light: int = 5,
    last_epsilon_power: int = 0,
    digits: int | None = None,
) -> dict[str, Any]: ...
def with_digits(request: dict[str, Any]) -> list[dict[str, Any]]: ...
def two_loop_light_finite(
    channel: str, momenta: Any, top_mass: _Number, higgs_mass: _Number, mu_squared: _Number, *, digits: int | None = None
) -> dict[str, Any]: ...
def full_gluon_poles(
    momenta: Any,
    top_mass: _Number,
    higgs_mass: _Number,
    mu_squared: _Number,
    *,
    one_loop_hard: dict[str, Any] | None = None,
    cdr_hard_epsilon_one: Sequence[float] | None = None,
    tree_poles_only: bool = False,
    digits: int | None = None,
) -> dict[str, Any]: ...
def two_loop_light_poles(
    channel: str,
    momenta: Any,
    top_mass: _Number,
    higgs_mass: _Number,
    mu_squared: _Number,
    n_light: int = 1,
    *,
    digits: int | None = None,
) -> dict[str, Any]: ...
def born_and_poles(
    channel: str,
    momenta: Any,
    top_mass: _Number,
    higgs_mass: _Number,
    mu_squared: _Number,
    n_light: int,
    *,
    digits: int | None = None,
) -> dict[str, Any]: ...

class LightQuarkCalculator:
    def __init__(self, boundary_cache: Any = None) -> None: ...
    @property
    def reused_boundary(self) -> bool: ...
    def evaluate(
        self, momenta: Any, top_mass: float, higgs_mass: float, mu_squared: float, n_light: int, *, channel: str = "qqbar"
    ) -> dict[str, Any]: ...

class FullVirtualCalculator:
    n_light: int
    coupling_scheme: str
    def __init__(
        self,
        channel: str,
        anchor: Any,
        top_mass: float,
        higgs_mass: float,
        *,
        last_epsilon_power: int = 0,
        source_digits: int | None = None,
        warm_digits: int | None = None,
        boundary_cache: Any = None,
        anchor_reduction_table: Any = None,
        published_boundary: Any = None,
    ) -> None: ...
    @property
    def preparation(self) -> dict[str, Any]: ...
    def evaluate(
        self,
        momenta: Any,
        top_mass: float,
        higgs_mass: float,
        mu_squared: float,
        *,
        waypoints: Any = None,
        reduction_table: Any = None,
        warm_digits: int | None = None,
        causal_height: float | None = None,
    ) -> dict[str, Any]: ...
    def two_loop_light_poles(
        self,
        momenta: Any,
        top_mass: float,
        higgs_mass: float,
        mu_squared: float,
        n_light: int = 1,
        *,
        waypoints: Any = None,
        reduction_table: Any = None,
        warm_digits: int | None = None,
        causal_height: float | None = None,
    ) -> dict[str, Any]: ...
    def full_gluon_poles(
        self,
        momenta: Any,
        top_mass: float,
        higgs_mass: float,
        mu_squared: float,
        *,
        waypoints: Any = None,
        reduction_table: Any = None,
        warm_digits: int | None = None,
        causal_height: float | None = None,
        cdr_hard_epsilon_one: Sequence[float] | None = None,
        native_cdr: bool = False,
    ) -> dict[str, Any]: ...
