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

    The complete two-loop part takes CPU hours per point. It uses all threads on one point after the other; without
    a key of Symbolica (``SYMBOLICA_LICENSE``) one thread, in one process at a time, and a line on standard error says so. Its settings:
    ``memory``: GiB that the parts running side by side may need together, by estimate; one that needs more runs alone.
    ``save``: folder for finished parts, by default ``~/.cache/pp_tth``. The same call again takes them, also after Ctrl-C.
    ``data``: folder of the data, by default ``$PP_TTH_DATA_DIR`` or ``~/.local/share/pp_tth``; ``pp_tth.data("fetch")`` fills it.
    ``start``: name of the stored event from which the integrals are carried to the point; by default the nearest for each part.
    ``second_start``: carry them over a second way too and compare; twice the time. This confirms a way only if the values at the two
    stored events were calculated independently of each other.
    ``all_sets``: all values of eps that the data have, for every family of graphs, in place of one set of eight: about twice the time.
    ``second_set``: by default, ``"auto"``, families whose error is too large for ``precision`` take all values; with ``"never"`` they keep it.
    A number over a path of which nothing is known, or that crosses a singular surface and is not known to have converged, comes with a warning.
    If the path converged there, which is strong evidence and no proof, ``out["two_loop"][i]["way"]`` says so without a warning. In both cases
    ``guarded`` is False there. ``require_guarded`` refuses every path that is not known to be regular, also those that only converged.
    ``unguarded``, for tests, gives a number also over a path that is known to be bad.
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
        ``terms``: one name or a list; ``pp_tth.terms()`` shows them. In the quark terms by powers of N (``N^c`` in the bracket) the colour
        sum of the Born amplitude, (N^2-1)/4, stands as the number 2: for N other than 3 multiply them by (N^2-1)/8.
        ``scheme``: ``"bare"``, ``"renormalised"`` (alpha_s MS-bar with the top decoupled; mass, top field and Yukawa coupling on shell) or
        ``"subtracted"`` (renormalised, and the infrared poles taken out minimally: M_fin = Z^-1 M).
        ``mu_r``: scale in GeV, one number or one per point; None is m_t.
        ``normalization``: ``"coefficient"`` is the coefficient of g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops, summed over all spins and
        colours, in GeV^-2; ``"averaged"`` is the coefficient of g_s^(4 + 2 loops) (m_t/v)^2, averaged over the spins and colours of the
        beams, as the finite remainder of two loops is published; ``"matrix-element"`` contains these couplings and the average over the spins and colours of the beams.

        Returns ``Values``, a dict of arrays (n, powers of eps). If a point fails, or a coefficient has no correct digit, the matching
        exception is raised; if a coefficient misses the precision, ``PrecisionWarning`` is given. With ``detailed=True`` an
        ``Evaluation`` comes back in any case, which has errors, flags, all digits and the failures per point, and under ``two_loop`` what
        the complete two-loop part says about its calculation.
        """
        names = [terms] if isinstance(terms, str) else list(terms)
        data, meta = self._evaluate(momenta, invariants, channel, names, scheme, mu_r, normalization, detailed, progress)
        return Evaluation(data, **meta) if detailed else Values(data["values"], **meta)

    def inputs(self) -> dict[str, str]:
        """Masses, couplings and number of light flavours as exact text."""
        return self.parameters.inputs()


def terms(channel: str | None = None, scheme: str | None = None) -> Terms:
    """All terms, each a dict: ``name``, ``id`` (a short name that works too), ``text``, ``powers`` of eps, ``schemes`` per channel in which
    it is there, ``reason`` if it is not in this build, and ``long``, the channels
    for which it needs the complete two-loop part: CPU hours per point, and data. With ``channel`` or ``scheme`` only the terms that are there for it."""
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


def data(*arguments: str) -> None:
    """The data of the complete two-loop part, as the command ``pp_tth data``: ``data("status")``, ``data("fetch", "--channel", "qqbar")``."""
    if _core._data([str(a) for a in arguments or ("status",)]):
        raise _core.MissingDataError("pp_tth data " + " ".join(map(str, arguments)) + " failed; the reason is on standard error")
