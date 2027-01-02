"""The calculator and the list of terms. The work is done in Rust (``evaluation/``)."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from decimal import Decimal
from fractions import Fraction
from typing import Any, Literal, Union, overload

from . import _evaluation as _core

from .results import Evaluation, Terms, Values

Number = Union[float, int, str, Fraction, Decimal]
Progress = Union[bool, Callable[[dict], Any], None]


class Calculator(_core.Calculator):
    """Calculates terms of the squared matrix element of g g > t t~ H and q q~ > t t~ H.

    ``parameters``: a ``Parameters``, by default m_t = 173.3, m_H = 125 GeV and five light flavours.
    ``precision``: relative precision asked for, for every coefficient; more than 15 digits are in ``digits`` of a detailed result.
    ``threads``: the calculations of a call, one per point and kind of term, are shared among so many threads.
    ``progress``: the default of ``evaluate(progress=)``.
    """

    @overload
    def evaluate(
        self,
        momenta: Any = ...,
        *,
        invariants: Any = ...,
        channel: str,
        terms: str | Sequence[str],
        scheme: str = ...,
        mu_r: Any = ...,
        normalization: str = ...,
        detailed: Literal[False] = ...,
        progress: Progress = ...,
    ) -> Values: ...
    @overload
    def evaluate(
        self,
        momenta: Any = ...,
        *,
        invariants: Any = ...,
        channel: str,
        terms: str | Sequence[str],
        scheme: str = ...,
        mu_r: Any = ...,
        normalization: str = ...,
        detailed: Literal[True],
        progress: Progress = ...,
    ) -> Evaluation: ...
    def evaluate(
        self,
        momenta=None,
        *,
        invariants=None,
        channel,
        terms,
        scheme="renormalised",
        mu_r=None,
        normalization="coefficient",
        detailed=False,
        progress=None,
    ):
        """Calculate terms at one or many points.

        ``momenta``: shape (n, 5, 4), or (5, 4) for one point: (E, px, py, pz) in GeV of beam, beam, top, antitop, Higgs, all energies
        positive. Or ``invariants``: shape (n, 5) or (5,): s12, t13, t14, t23, t24 in units of m_t^2, s12 = (p1+p2)^2 and
        tij = (pi-pj)^2. Numbers can be float, int, text (``"1733/10"``), Fraction or Decimal; all but float momenta are taken exactly,
        a float invariant, mass or scale as the shortest decimal number that gives it back.

        ``channel``: ``"gg"``, ``"qq~"`` (beam 1 is the quark) or ``"q~q"``; a process such as ``"u u~ > t t~ h"`` works too.
        ``terms``: one name or a list; ``pp_tth.terms()`` shows them.
        ``scheme``: ``"bare"``, ``"renormalised"`` (alpha_s MS-bar with the top decoupled; mass, top field and Yukawa coupling on shell) or
        ``"subtracted"`` (renormalised, and the infrared poles taken out minimally: M_fin = Z^-1 M).
        ``mu_r``: scale in GeV, one number or one per point; None is m_t.
        ``normalization``: ``"coefficient"`` is the coefficient of g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops, summed over all spins and
        colours, in GeV^-2; ``"matrix-element"`` contains these couplings and the average over the spins and colours of the beams.

        Returns ``Values``, a dict of arrays (n, powers of eps). If a point fails, or a coefficient has no correct digit, the matching
        exception is raised; if a coefficient misses the precision, ``PrecisionWarning`` is given. With ``detailed=True`` an
        ``Evaluation`` comes back in any case, which has errors, flags, all digits and the failures per point.
        """
        names = [terms] if isinstance(terms, str) else list(terms)
        data, meta = self._evaluate(momenta, invariants, channel, names, scheme, mu_r, normalization, detailed, progress)
        return Evaluation(data, **meta) if detailed else Values(data["values"], **meta)

    def inputs(self) -> dict[str, str]:
        """Masses, couplings and number of light flavours as exact text."""
        return self.parameters.inputs()


def terms(channel: str | None = None, scheme: str | None = None) -> Terms:
    """All terms, each a dict: ``name``, ``id`` (a short name that works too), ``text``, ``powers`` of eps, ``schemes`` per channel in which
    it is there, and ``reason`` if it is not there yet. With ``channel`` or ``scheme`` only the terms that are there for it."""
    rows = _core._terms()
    if channel is not None:
        # "q~q" and the processes by name have the terms of "qq~" or "gg".
        key = "gg" if channel.split(">")[0].replace(" ", "").lower() == "gg" else "qq~"
        for row in rows:
            row["schemes"] = {key: row["schemes"][key]}
    if scheme is not None:
        wanted = {"renormalized": "renormalised", "hard": "subtracted", "remainder": "subtracted"}.get(scheme.lower(), scheme.lower())
        if wanted not in ("bare", "renormalised", "subtracted"):
            raise ValueError(f"unknown scheme {scheme!r}: bare, renormalised or subtracted expected")
        for row in rows:
            row["schemes"] = {c: [s for s in there if s == wanted] for c, there in row["schemes"].items()}
    if channel is not None or scheme is not None:
        rows = [row for row in rows if any(row["schemes"].values())]
    return Terms(rows)
