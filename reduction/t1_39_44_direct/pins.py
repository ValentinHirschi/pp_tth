"""Pinned published inputs (arXiv:2312.08131v2 ancillary files), stdlib only.

The ancillary directory is git-ignored, so a clean archive of the repository
does not contain it.  `published_pins.json` keeps exactly the published data
this directory uses:

  * the exact rational coordinates of the four benchmark points s1..s4
    (anc/points.m);
  * the 30-digit benchmark values of T1 rows 39-44 at
    weights 0..4 (anc/T1/benchmarks/s{1..4}.m), as the literal decimal strings
    of the file;
  * the literal Topology/Insertion text of those rows (anc/T1/basis.m) and the
    three root definitions they use (anc/roots.m), against which the
    hard-coded insertions are checked;

with the SHA-256 of every source file.  When the full ancillary directory is
present, `validate(anc)` re-parses it, requires the file digests to match and
requires every pinned entry to equal the full file.

  python -B pins.py build    [--ancillary DIR]   # (re)write published_pins.json
  python -B pins.py validate [--ancillary DIR]   # exit 0 iff pins == full files
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINS = HERE / "published_pins.json"
DEFAULT_ANC = HERE.parents[1] / "checks/oracle/two-loop/2312.08131v2/anc"
SCHEMA = "ttH-T1-published-pins-v1"
SOURCE = dict(
    arxiv="2312.08131v2",
    title="Two-loop master integrals for the leading-colour pp -> ttH amplitude (T1 penta-box family), ancillary files",
    url="https://arxiv.org/abs/2312.08131v2",
)
ROWS = (39, 40, 41, 42, 43, 44)  # release: rows 39-44 only (the draft also pinned 12, 13, 18, 19, 47, 48)
N_ROWS = 111  # rows in T1/basis.m and in every T1 benchmark file
KEYS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
ROOT_NAMES = ("sqrtG1", "sqrtG3", "sqrtG4", "sqrtG5", "sqrtC1")
FILES = ["points.m", "roots.m", "T1/basis.m"] + [f"T1/benchmarks/s{n}.m" for n in range(1, 5)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# --------------------------------------------------------------------------
# Parsers of the full ancillary files (string preserving)
# --------------------------------------------------------------------------


def _clean(text):
    t = text.replace("\\\n", "")
    t = re.sub(r"\(\*.*?\*\)", "", t, flags=re.S)
    t = re.sub(r"\s+", "", t)
    return re.sub(r"``?[0-9.]*", "", t)  # drop precision/accuracy marks


def _number(tok):
    """Mathematica number text -> (re, im) decimal strings."""
    tok = tok.replace("*^", "e")
    m = re.fullmatch(r"([+-]?[0-9.]+(?:e[+-]?\d+)?)?(?:([+-])(?:([0-9.]+(?:e[+-]?\d+)?)\*)?I)?", tok)
    if m and (m.group(1) or m.group(2)):
        re_s = m.group(1) or "0"
        im_s = "0"
        if m.group(2):
            im_s = (m.group(2) if m.group(2) == "-" else "") + (m.group(3) or "1")
        return re_s, im_s
    m = re.fullmatch(r"([+-]?)(?:([0-9.]+(?:e[+-]?\d+)?)\*)?I", tok)  # pure imaginary
    if m:
        return "0", m.group(1).replace("+", "") + (m.group(2) or "1")
    raise ValueError(f"unparsed number {tok!r}")


def parse_benchmark(path):
    t = _clean(Path(path).read_text())
    pos = 0

    def parse():
        nonlocal pos
        if t[pos] == "{":
            pos += 1
            out = []
            while t[pos] != "}":
                out.append(parse())
                if t[pos] == ",":
                    pos += 1
            pos += 1
            return out
        m = re.match(r"[^,{}]+", t[pos:])
        pos += m.end()
        return _number(m.group(0))

    rows = parse()
    if len(rows) != N_ROWS or any(len(r) != 5 for r in rows):
        raise ValueError(f"{path}: expected {N_ROWS} rows x 5 weights")
    return rows


def parse_points(path):
    text = Path(path).read_text()
    out = {}
    for n, block in enumerate(re.findall(r"\{(v12[^}]*)\}", text), 1):
        rules = dict(re.findall(r"(\w+)\s*->\s*([^,]+)", block))
        out[f"s{n}"] = {k: str(Q(rules[k].replace("(", "").replace(")", "").replace(" ", ""))) for k in KEYS}
    if len(out) != 4:
        raise ValueError("expected four points")
    return out


def parse_basis(path):
    text = Path(path).read_text()
    found = re.findall(r"(Topology\[\{[^}]+\},\s*Insertion\[.*?\]\])", text, re.DOTALL)
    if len(found) != N_ROWS:
        raise ValueError("unexpected T1 basis length")
    return [re.sub(r"\s+", " ", x) for x in found]


def parse_roots(path):
    t = re.sub(r"\s+", "", Path(path).read_text())
    return {name: re.search(rf"{name}->root\[([^\]]+)\]", t).group(1) for name in ROOT_NAMES}


def from_ancillary(anc):
    anc = Path(anc)
    basis = parse_basis(anc / "T1/basis.m")
    return dict(
        schema=SCHEMA,
        source=dict(SOURCE, files={f: sha(anc / f) for f in FILES}),
        rows=list(ROWS),
        points=parse_points(anc / "points.m"),
        benchmarks={f"s{n}": {str(r): [list(x) for x in parse_benchmark(anc / f"T1/benchmarks/s{n}.m")[r - 1]] for r in ROWS} for n in range(1, 5)},
        basis={str(r): basis[r - 1] for r in ROWS},
        roots=parse_roots(anc / "roots.m"),
        note="Literal published entries; benchmark values are 30-digit decimal strings (re, im) for weights 0..4.",
    )


# --------------------------------------------------------------------------
# Pinned access (no ancillary files needed)
# --------------------------------------------------------------------------


def load():
    doc = json.loads(PINS.read_text())
    if doc["schema"] != SCHEMA:
        raise ValueError("unknown pin schema")
    return doc


def points():
    return {p: {k: Q(x) for k, x in v.items()} for p, v in load()["points"].items()}


def benchmark(point, row, exact=False):
    vals = load()["benchmarks"][point][str(row)]
    if exact:
        return [(Decimal(a), Decimal(b)) for a, b in vals]
    return [complex(float(a), float(b)) for a, b in vals]


def validate(anc):
    """Compare the pins with the full ancillary files; return a report dict."""
    anc = Path(anc)
    pinned = load()
    fresh = from_ancillary(anc)
    problems = []
    for f, d in pinned["source"]["files"].items():
        if fresh["source"]["files"][f] != d:
            problems.append(f"{f}: sha256 {fresh['source']['files'][f]} != pinned {d}")
    for key in ("points", "benchmarks", "basis", "roots", "rows"):
        if fresh[key] != pinned[key]:
            problems.append(f"{key} differ from the full ancillary files")
    # numeric re-check independent of the string form
    n = 0
    for p, rows in pinned["benchmarks"].items():
        full = parse_benchmark(anc / f"T1/benchmarks/{p}.m")
        for r, vals in rows.items():
            for (a, b), (c, d) in zip(vals, full[int(r) - 1]):
                n += 1
                if Decimal(a) != Decimal(c) or Decimal(b) != Decimal(d):
                    problems.append(f"{p} row {r}: {a},{b} != {c},{d}")
    return dict(ancillary=str(anc), files_checked=len(pinned["source"]["files"]), entries_checked=n, problems=problems, ok=not problems)


def validate_if_available(anc=None):
    anc = Path(anc) if anc else DEFAULT_ANC
    if not (anc / "points.m").exists():
        return dict(ancillary=str(anc), ok=None, note="full ancillary files not available; pinned entries used as published (digests recorded)")
    return validate(anc)


# --------------------------------------------------------------------------
# Literal insertions: numeric value of the published Insertion[...] text
# --------------------------------------------------------------------------


class Ins:
    """Numeric insertion: {extra powers on rho_1..rho_11: complex coefficient}."""

    def __init__(self, t):
        self.t = {k: v for k, v in t.items() if v != 0}

    @staticmethod
    def c(x):
        return x if isinstance(x, Ins) else Ins({(0,) * 11: complex(x)})

    def __add__(a, b):
        b = Ins.c(b)
        out = dict(a.t)
        for k, v in b.t.items():
            out[k] = out.get(k, 0) + v
        return Ins(out)

    __radd__ = __add__

    def __neg__(a):
        return Ins({k: -v for k, v in a.t.items()})

    def __sub__(a, b):
        return a + (-Ins.c(b))

    def __rsub__(a, b):
        return Ins.c(b) - a

    def __mul__(a, b):
        b = Ins.c(b)
        out = {}
        for ka, va in a.t.items():
            for kb, vb in b.t.items():
                k = tuple(x + y for x, y in zip(ka, kb))
                out[k] = out.get(k, 0) + va * vb
        return Ins(out)

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Ins.c(b)
        if len(b.t) != 1:
            raise ValueError("division by a sum")
        (k, v), = b.t.items()
        return a * Ins({tuple(-x for x in k): 1 / v})

    def __rtruediv__(a, b):
        return Ins.c(b) / a

    def __pow__(a, n):
        if n < 0:
            return Ins.c(1) / (a ** (-n))
        r = Ins.c(1)
        for _ in range(n):
            r = r * a
        return r


def literal_insertion(row, v, eps, root_sign=1):
    """Evaluate the pinned literal Insertion of `row` at paper chart `v`
    (Fractions) and complex `eps`.  Returns (topology powers rho_1..rho_11,
    {propagator powers: coefficient}); 1/z_j raises the power of rho_j.
    Roots are principal (times root_sign)."""
    import cmath

    text = load()["basis"][str(row)]
    m = re.fullmatch(r"Topology\[\{([^}]+)\},\s*Insertion\[(.*)\]\]", text.strip())
    top = tuple(int(x) for x in m.group(1).split(","))
    expr = m.group(2).replace("^", "**").replace(" ", "")
    names = {k: Ins.c(float(x)) for k, x in v.items()}
    names["ep"] = Ins.c(eps)
    for j in range(1, 12):
        d = [0] * 11
        d[j - 1] = -1
        names[f"z{j}"] = Ins({tuple(d): 1.0})
    roots = load()["roots"]
    for name, rad in roots.items():
        val = eval(rad.replace("^", "**"), {"__builtins__": {}}, {k: float(x) for k, x in v.items()})  # noqa: S307 - pinned literal
        names[name] = Ins.c(root_sign * cmath.sqrt(complex(val)))
    if re.search(r"[A-Za-z_]\w*", re.sub(r"\b(ep|v\d\d|mTsq|qsq|z\d+|sqrt[A-Z]\d)\b", "", expr)):
        raise ValueError(f"unexpected symbol in {expr}")
    val = eval(expr, {"__builtins__": {}}, names)  # noqa: S307 - pinned literal
    out = {}
    for k, c in Ins.c(val).t.items():
        powers = tuple(t + x for t, x in zip(top, k))
        if any(p < 0 or (p and not t) for p, t in zip(powers, top)):
            raise ValueError(f"row {row} insertion leaves its sector")
        out[powers] = c
    return top, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("build", "validate"))
    ap.add_argument("--ancillary", type=Path, default=DEFAULT_ANC)
    a = ap.parse_args()
    if a.cmd == "build":
        doc = from_ancillary(a.ancillary)
        PINS.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", PINS, "sha256", sha(PINS))
        return
    rep = validate(a.ancillary)
    print(json.dumps(rep, indent=1))
    sys.exit(0 if rep["ok"] else 1)


if __name__ == "__main__":
    main()
