"""What the calls return: dicts of numpy arrays that know their context and show themselves as tables.

``Values`` (``evaluate(...)``) is ``{term: array of the shape (points, powers of eps)}``. ``Evaluation`` (``evaluate(..., detailed=True)``)
has such dicts under ``values``, ``errors``, ``met`` and ``zero``, the numbers with all digits as text under ``digits``, under ``failures`` for
each point None or ``{term: message}``, and under ``two_loop`` for each point None or a dict with what the complete two-loop part says:
``start``, ``guarded`` and ``way``, ``not_met``, ``poles_compared``, ``errors_raised_by`` (the factor by which the poles show the errors to be too
small; it is in all errors), ``repeated``, ``from_neighbours`` (charts interpolated from points close by), ``cpu_seconds``, ``elapsed_seconds``, ``peak_gib``, ``threads``, ``charts``, ``ways`` and ``ways_saved``,
``data`` and ``program`` (which ones gave the number), and ``save``, the folder of the finished parts. ``Terms`` is the list of ``pp_tth.terms()``. All have ``to_text``, ``to_json`` and ``to_csv``; the
last two return the text and write it to a file if a path is given.
"""

from __future__ import annotations

import csv
import io
import json
import math
from pathlib import Path

import numpy as np

from . import _html as H

__all__ = ["Evaluation", "Terms", "Values"]


def _write(text: str, path) -> str:
    if path is not None:
        Path(path).write_text(text, encoding="utf-8")
    return text


def _csv(head, rows) -> str:
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(head)
    writer.writerows(rows)
    return out.getvalue()


def _plain(x):
    """For JSON: arrays as lists, and null for what JSON has no number for."""
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


class _Table:
    def _repr_html_(self) -> str:
        return H.page(self._body())

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())


class _Result(_Table, dict):
    """A dict with the context of its call in ``meta``."""

    def __init__(self, data=(), **meta):
        super().__init__(data)
        self.meta = meta

    def __reduce__(self):
        return (type(self), (dict(self),), {"meta": self.meta})

    def _values(self) -> dict:
        return self

    @property
    def channel(self) -> str:
        return self.meta["channel"]

    @property
    def scheme(self) -> str:
        return self.meta["scheme"]

    @property
    def normalization(self) -> str:
        return self.meta["normalization"]

    @property
    def powers(self) -> dict[str, list[int]]:
        """Per term the power of eps of each column."""
        return self.meta["powers"]

    @property
    def invariants(self):
        """s12, t13, t14, t23, t24 of the points in units of m_t^2; nan for a point that is none."""
        return self.meta["invariants"]

    @property
    def mu_r(self):
        """Scale of the points in GeV."""
        return self.meta["mu_r"]

    @property
    def sqrt_s(self):
        """Energy of the points in GeV."""
        from fractions import Fraction

        return np.sqrt(self.invariants[:, 0]) * float(Fraction(self.meta["parameters"]["mt"]))

    @property
    def seconds(self) -> float:
        """Wall-clock seconds of the call."""
        return self.meta["seconds"]

    @property
    def seconds_per_term(self) -> dict[str, float]:
        """Seconds of the calculation that gave the term, over all points. Terms of one calculation (``meta["calculations"]``) share them."""
        return self.meta["seconds_per_term"]

    def coefficient(self, term: str, power: int = 0):
        """The coefficient of eps^power of a term at all points."""
        powers = self.powers[term]
        if power not in powers:
            raise KeyError(f"{term} has the powers {powers} of eps, not {power}")
        return self._values()[term][:, powers.index(power)]

    def _cells(self):
        """Point, term, power of eps and column, in the order of the tables."""
        for i in range(len(self.invariants)):
            for term, powers in self.powers.items():
                for k, power in enumerate(powers):
                    yield i, term, power, k

    def _subtitle(self) -> str:
        n = len(self.invariants)
        return f"{n} point{'' if n == 1 else 's'} · {self.scheme} · {H.seconds_text(self.seconds)}"

    def _note(self) -> str:
        if self.normalization == "coefficient":
            return "Coefficients of g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops, summed over spins and colours, in GeV^-2."
        if self.normalization == "averaged":
            return "Coefficients of g_s^(4 + 2 loops) (m_t/v)^2, averaged over the spins and colours of the beams, in GeV^-2."
        return "With couplings, averaged over the spins and colours of the beams, in GeV^-2; no flux factor."

    def _context(self) -> dict:
        keys = ("channel", "process", "scheme", "normalization", "precision", "parameters", "invariants", "mu_r", "powers", "names", "seconds", "seconds_per_term")
        return {k: self.meta[k] for k in keys}


class Values(_Result):
    """``{term: array (points, powers of eps)}``."""

    def to_json(self, path=None) -> str:
        return _write(json.dumps(_plain({**self._context(), "values": dict(self)}), indent=1) + "\n", path)

    def to_csv(self, path=None) -> str:
        """One row per point, term and power of eps."""
        return _write(_csv(["point", "term", "eps", "value"], ([i, t, p, repr(float(self[t][i, k]))] for i, t, p, k in self._cells())), path)

    def to_text(self) -> str:
        lines = [f"{self.meta['process']} · {self._subtitle()}", self._note()]
        for i in range(len(self.invariants)):
            lines.append(f"point {i}: sqrt(s) = {self.sqrt_s[i]:.6g} GeV, mu = {self.mu_r[i]:.6g} GeV")
            for term, powers in self.powers.items():
                lines.append(f"  {term}")
                lines += [f"    eps^{p:<+3d} {self[term][i, k]: .15e}" for k, p in enumerate(powers)]
        return "\n".join(lines)

    def _body(self) -> str:
        columns = sorted({p for powers in self.powers.values() for p in powers})
        rows = []
        for i in H.rows_shown(len(self.invariants)):
            if i is None:
                rows.append(f"<tr>{H.td('⋮', 'm', span=3 + len(columns))}</tr>")
                continue
            for j, (term, powers) in enumerate(self.powers.items()):
                cells = "".join(H.td(H.sci(self[term][i, powers.index(p)], 9) if p in powers else "") for p in columns)
                first = H.td(str(i), "m") + H.td(f"{self.sqrt_s[i]:.6g}") if j == 0 else H.td("") + H.td("")
                rows.append(f"<tr>{first}{H.td(H.esc(term), 'l')}{cells}</tr>")
        head = [H.th("#"), H.th("√s [GeV]"), H.th("term", "l"), *(H.th(H.eps(p)) for p in columns)]
        return H.header(H.esc(self.meta["process"]), H.esc(self._subtitle())) + H.table(head, rows) + f'<div class="note">{H.esc(self._note())}</div>'


class Evaluation(_Result):
    """``values``, ``errors``, ``met``, ``zero``, ``digits`` (each ``{term: (points, powers of eps)}``), ``failures`` and ``two_loop`` per point."""

    def _values(self) -> dict:
        return self["values"]

    @property
    def all_met(self) -> bool:
        """Whether every coefficient was calculated and is within the precision asked for."""
        return not any(self["failures"]) and all(bool(np.all(m)) for m in self["met"].values())

    def _report(self, i: int) -> list[str]:
        """Lines about the complete two-loop part at a point."""
        r = self["two_loop"][i]
        if r is None:
            return []
        return [
            f"complete two-loop part: {r['charts']} charts, start {', '.join(r['start']) or 'none'}; {r['way']}",
            f"{r['poles_compared']} poles agree with those predicted from one loop",
            f"{r['cpu_seconds']:.0f} CPU s, {r['elapsed_seconds']:.0f} s on {r['threads']} thread{'s' if r['threads'] != 1 else ''}, {r['peak_gib']:.1f} GiB; "
            f"{r['ways_saved']} of {r['ways']} ways were saved already, all parts are in {r['save']}",
            *([f"{len(r['repeated'])} charts were calculated once more, as their errors were too large"] if r["repeated"] else []),
            *([f"{len(r['from_neighbours'])} charts were interpolated from points close by, as a denominator of the equations vanishes at this point"] if r["from_neighbours"] else []),
            *(f"not met: {m}" for m in r["not_met"]),
        ]

    def _state(self, i: int, term: str, k: int) -> str:
        if term in (self["failures"][i] or {}):
            return "failed"
        return "zero" if self["zero"][term][i, k] else "met" if self["met"][term][i, k] else "missed"

    def to_json(self, path=None) -> str:
        data = {k: dict(v) if isinstance(v, dict) else v for k, v in self.items()}
        return _write(json.dumps(_plain({**self._context(), **data}), indent=1) + "\n", path)

    def to_csv(self, path=None) -> str:
        """One row per point, term and power of eps; ``digits`` has the value with all digits."""
        rows = (
            [i, t, p, repr(float(self["values"][t][i, k])), f"{self['errors'][t][i, k]:.3e}", self._state(i, t, k), self["digits"][t][i][k]]
            for i, t, p, k in self._cells()
        )
        return _write(_csv(["point", "term", "eps", "value", "error", "state", "digits"], rows), path)

    def to_text(self) -> str:
        lines = [f"{self.meta['process']} · {self._subtitle()} · precision {self.meta['precision']:.0e}", self._note()]
        for i in range(len(self.invariants)):
            lines.append(f"point {i}: sqrt(s) = {self.sqrt_s[i]:.6g} GeV, mu = {self.mu_r[i]:.6g} GeV")
            failed = self["failures"][i] or {}
            for term, powers in self.powers.items():
                lines.append(f"  {term}")
                if term in failed:
                    lines.append(f"    failed: {failed[term]}")
                    continue
                for k, p in enumerate(powers):
                    state = self._state(i, term, k)
                    note = {"met": "", "zero": "  zero by theory"}.get(state, f"  {state}")
                    lines.append(f"    eps^{p:<+3d} {self['values'][term][i, k]: .15e} +- {self['errors'][term][i, k]:.1e}{note}")
            lines += [f"  {line}" for line in self._report(i)]
        return "\n".join(lines)

    def _body(self) -> str:
        columns = sorted({p for powers in self.powers.values() for p in powers})
        failed = sum(f is not None for f in self["failures"])
        n = len(self.invariants)
        badge = H.badge("fail", f"{failed} of {n} points failed") if failed else H.badge("ok", "precision reached") if self.all_met else H.badge("miss", "precision missed")
        rows = []
        for i in H.rows_shown(n):
            if i is None:
                rows.append(f"<tr>{H.td('⋮', 'm', span=3 + len(columns))}</tr>")
                continue
            for j, (term, powers) in enumerate(self.powers.items()):
                message = (self["failures"][i] or {}).get(term)
                cells = H.td(H.badge("fail", "failed") + " " + H.esc(message), "fail", span=len(columns)) if message else ""
                for p in columns if not message else ():
                    if p not in powers:
                        cells += H.td("")
                        continue
                    k = powers.index(p)
                    value, error, state = self["values"][term][i, k], self["errors"][term][i, k], self._state(i, term, k)
                    mark = H.badge("miss", "missed") if state == "missed" else ""
                    note = "zero by theory" if state == "zero" else f"± {H.sci(error, 2)}"
                    cells += H.td(f'{H.sci(value, H.digits_for(value, error))}{mark}<span class="e">{note}</span>')
                first = H.td(str(i), "m") + H.td(f"{self.sqrt_s[i]:.6g}") if j == 0 else H.td("") + H.td("")
                rows.append(f"<tr>{first}{H.td(H.esc(term), 'l')}{cells}</tr>")
            if self._report(i):
                text = "<br>".join(H.esc(line) for line in self._report(i))
                rows.append(f"<tr>{H.td('')}{H.td('')}{H.td(text, 'wrap', span=1 + len(columns))}</tr>")
        head = [H.th("#"), H.th("√s [GeV]"), H.th("term", "l"), *(H.th(H.eps(p)) for p in columns)]
        return (
            H.header(H.esc(self.meta["process"]), f"{H.esc(self._subtitle())} · precision {H.sci(self.meta['precision'], 1)}", badge)
            + H.table(head, rows)
            + f'<div class="note">{H.esc(self._note())} Value ± absolute error.</div>'
        )


class Terms(_Table, list):
    """The list of terms, a dict each."""

    def __getitem__(self, key):
        """By position, or by name or identifier."""
        if isinstance(key, str):
            for row in self:
                if key in (row["name"], row["id"]):
                    return row
            raise KeyError(key)
        return super().__getitem__(key)

    @property
    def names(self) -> list[str]:
        return [row["name"] for row in self]

    @staticmethod
    def _state(row: dict) -> str:
        there = "; ".join(f"{c}: {', '.join(s)}" for c, s in row["schemes"].items() if s)
        return there or "not in this build"

    @staticmethod
    def _text(row: dict) -> str:
        return row["text"] + (f"; long for {' and '.join(row['long'])}: CPU hours per point, and data" if row["long"] else "")

    def to_json(self, path=None) -> str:
        return _write(json.dumps(list(self), indent=1) + "\n", path)

    def to_csv(self, path=None) -> str:
        return _write(_csv(["id", "name", "state", "long", "text"], ([r["id"], r["name"], self._state(r), " ".join(r["long"]), r["text"]] for r in self)), path)

    def to_text(self) -> str:
        width = max((len(r["name"]) for r in self), default=0)
        short = max((len(r["id"]) for r in self), default=0)
        return "\n".join(f"{r['name']:<{width}}  {r['id']:<{short}}  {self._state(r)}\n{'':<{width}}  {self._text(r)}" for r in self)

    def _body(self) -> str:
        rows = []
        for r in self:
            state = H.esc(self._state(r)) if any(r["schemes"].values()) else H.badge("n", "not in this build")
            rows.append(f"<tr>{H.td(H.esc(r['name']), 'l')}{H.td(H.esc(r['id']), 'l m')}{H.td(state, 'l')}{H.td(H.esc(self._text(r)), 'wrap')}</tr>")
        return H.header("pp_tth · terms") + H.table([H.th("term", "l"), H.th("identifier", "l"), H.th("schemes per channel", "l"), H.th("what it is", "l")], rows)
