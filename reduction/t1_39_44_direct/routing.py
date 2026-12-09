"""Independent routing, root and sheet derivation for T1 rows 39-44 (stdlib only).

Nothing here reads a T1 value, a repo native<->paper map or box_direct.py.
From literal public texts and exact charts it derives, at every chart used
(archived 500 GeV, fixed-mass paper1, fresh 500.774 GeV):

  1. paper boxes: the T1 propagators rho_1..rho_4 and the l2 bubble
     (rho_5, rho_7) parsed from the arXiv:2312.08131v2 propagator lines
     (../t1_45_46_direct/upstream-paper-lines.json, SHA-256 pinned); the
     line sets of rows 39-44 from the pinned literal Topology[...] vectors;
     a paper Gram matrix solved exactly from p_i^2 and the cyclic v_{i,i+1}
     with momentum conservation (no closed formulas for the non-adjacent
     products);
  2. native boxes: native sector bitmasks 213/87/151 decoded against the
     canonical D0937 line list LINES, parsed with `ast` from
     reduction/cluster/three_line_sunsets.py (SHA-256 pinned), and a native
     Gram matrix built from the native chart (h, s, t13, t14, t23, t24);
  3. matching: every (native sector, paper row-pair) combination is tested
     for an exact equality of masses and all six squared distances under
     some permutation of the three ordinary lines (bubble line fixed).  The
     required result is a unique bijection 213<->39/40, 87<->41/42,
     151<->43/44 at every chart;
  4. roots: the published radicands of sqrtG1/G3/G4 (pinned roots.m text),
     evaluated exactly on the paper chart, must equal the Kallen function of
     the three-point invariants of the matched NATIVE box; the sign of the
     radicand fixes whether the principal root is real (sheet recorded);
  5. the charts of benchmarks/oracle/native_planar/events.json (e951f88)
     must equal the D0937 bank charts at archived and paper1.

Usage:  python -B routing.py [--out receipts/routing.json]   (exit 0 = pass)
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import itertools
import json
import re
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import kinematics as K  # noqa: E402  (stdlib only; bank_chart and native_gram)
import pins  # noqa: E402  (stdlib only)

PAPER_LINES = ROOT / "reduction/t1_45_46_direct/upstream-paper-lines.json"
PAPER_LINES_SHA256 = "a3cc2606a32e71c2aa0ef160b7d09217b026220a2260eb2104e047941358bb2d"
SUNSETS = ROOT / "reduction/cluster/three_line_sunsets.py"
EVENTS = ROOT / "benchmarks/oracle/native_planar/events.json"
EXPECT = {213: (39, 40), 87: (41, 42), 151: (43, 44)}
ROW_PAIRS = ((39, 40), (41, 42), (43, 44))
ROOT_OF = {39: "sqrtG1", 41: "sqrtG3", 43: "sqrtG4"}
BUBBLE_NATIVE = (2, 4)
NATIVE_EXPECTED_LINES = (  # direction, shift over (p1, p2, pt, ptb), massive
    ("l", (-1, -1, 0, 0), 0), ("l", (0, 0, 0, 0), 0),
    ("k-l", (0, 0, 0, 0), 0), ("k-l", (0, 1, 0, 0), 0), ("k", (-1, 0, 0, 0), 0), ("k", (0, 0, 0, 0), 0),
    ("l", (-1, -1, 0, 1), 1), ("l", (0, 0, -1, 0), 1),
)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# --------------------------------------------------------------------------
# Paper side
# --------------------------------------------------------------------------


def paper_propagators():
    """Parse rho_1..rho_8 of T1 from the literal LaTeX lines: {i: (loop, {p_j: coeff}, massive)}."""
    doc = json.loads(PAPER_LINES.read_bytes())
    text = " ".join(doc["T1_propagator_lines_82_84"])
    out = {}
    for m in re.finditer(r"\\rho_(\d)\s*=\s*(\(?)\\ell_(\d)(?:\+\\ell_(\d))?(?:\+p_\{?(\d+)\}?)?\)?\^2\s*(-\s*\\mTsq)?", text):
        i, _, la, lb, ps, mass = m.groups()
        loops = (int(la),) + ((int(lb),) if lb else ())
        out[int(i)] = (loops, {int(c): 1 for c in ps} if ps else {}, bool(mass))
    if sorted(out) != list(range(1, 9)):
        raise ValueError(f"parsed propagators {sorted(out)}")
    return out, doc


def paper_gram(v):
    """Exact p_i.p_j (i,j=1..5) from p_i^2=(mT,q,mT,0,0), v_{i,i+1}=2p_i.p_{i+1} (cyclic) and
    sum_j p_i.p_j = 0, solved by Fraction Gaussian elimination over the 10 unknowns i<j."""
    m, q = v["mTsq"], v["qsq"]
    sq = {1: m, 2: q, 3: m, 4: Q(0), 5: Q(0)}
    pairs = [(i, j) for i in range(1, 6) for j in range(i + 1, 6)]
    idx = {p: n for n, p in enumerate(pairs)}
    rows = []
    for (i, j), key in zip(((1, 2), (2, 3), (3, 4), (4, 5), (1, 5)), ("v12", "v23", "v34", "v45", "v15")):
        r = [Q(0)] * 11
        r[idx[i, j]] = Q(1)
        r[10] = v[key] / 2
        rows.append(r)
    for i in range(1, 6):
        r = [Q(0)] * 11
        for j in range(1, 6):
            if j != i:
                r[idx[min(i, j), max(i, j)]] += 1
        r[10] = -sq[i]
        rows.append(r)
    # Gaussian elimination (10 unknowns, 10 equations; one is redundant iff consistent)
    n = 10
    A = [list(r) for r in rows]
    piv_row = 0
    piv_cols = []
    for c in range(n):
        p = next((r for r in range(piv_row, len(A)) if A[r][c] != 0), None)
        if p is None:
            continue
        A[piv_row], A[p] = A[p], A[piv_row]
        pv = A[piv_row][c]
        A[piv_row] = [x / pv for x in A[piv_row]]
        for r in range(len(A)):
            if r != piv_row and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[piv_row])]
        piv_cols.append(c)
        piv_row += 1
    if len(piv_cols) != n or any(all(x == 0 for x in r[:n]) and r[n] != 0 for r in A):
        raise ValueError("paper Gram system singular or inconsistent")
    sol = {pairs[c]: A[k][n] for k, c in enumerate(piv_cols)}
    g = {}
    for i in range(1, 6):
        for j in range(1, 6):
            g[i, j] = sq[i] if i == j else sol[min(i, j), max(i, j)]
    for i in range(1, 6):  # momentum conservation, exactly
        if sum(g[i, j] for j in range(1, 6)) != 0:
            raise ValueError("momentum conservation violated")
    return g


def paper_box(v, lines, props):
    """Box of rho_1 and two of rho_2..4 plus the bubble point of (rho_5, rho_7) (all l1-shifts)."""
    g = paper_gram(v)
    # bubble: rho_5 = (l1+l2)^2, rho_7 = (l2+p5)^2 -> external momentum l1 - p5 -> point shift -p5
    (l5, s5, _), (l7, s7, _) = props[5], props[7]
    if l5 != (1, 2) or l7 != (2,) or s5:
        raise ValueError("unexpected bubble lines")
    shift = {}
    mass = {}
    for i in lines:
        loops, s, massive = props[i]
        if loops != (1,):
            raise ValueError("box line not an l1 line")
        shift[i] = s
        mass[i] = v["mTsq"] if massive else Q(0)
    shift["F"] = {j: -c for j, c in s7.items()}
    mass["F"] = Q(0)

    def d2(a, b):
        d = {j: shift[a].get(j, 0) - shift[b].get(j, 0) for j in range(1, 6)}
        return sum(d[i] * d[j] * g[i, j] for i in range(1, 6) for j in range(1, 6))

    labels = (*lines, "F")
    return mass, {(a, b): d2(a, b) for a in labels for b in labels}, tuple(lines)


def row_lines(row):
    text = pins.load()["basis"][str(row)]
    top = [int(x) for x in re.match(r"Topology\[\{([^}]+)\}", text).group(1).split(",")]
    on = [i + 1 for i, t in enumerate(top) if t]
    if not {5, 7} <= set(on) or 1 not in on or len(on) != 5:
        raise ValueError(f"row {row}: unexpected topology {top}")
    return tuple(i for i in on if i not in (5, 7))


# --------------------------------------------------------------------------
# Native side
# --------------------------------------------------------------------------


def native_lines():
    tree = ast.parse(SUNSETS.read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "LINES" for t in node.targets):
            env = {"ZERO": (0, 0, 0, 0), "P2": (0, 1, 0, 0)}
            val = eval(compile(ast.Expression(node.value), str(SUNSETS), "eval"), {"__builtins__": {}}, env)  # noqa: S307 - literal tuple
            if tuple(val) != NATIVE_EXPECTED_LINES:
                raise ValueError("native LINES differ from the restated canonical list")
            return tuple(val)
    raise ValueError("LINES not found")


def native_box(chart, sector, lines):
    bits = [b for b in range(8) if sector >> b & 1]
    if not set(BUBBLE_NATIVE) <= set(bits) or len(bits) != 5:
        raise ValueError(f"native sector {sector} is not a box with the k bubble")
    box = tuple(b for b in bits if b not in BUBBLE_NATIVE)
    (da, sa, _), (db, sb, _) = lines[BUBBLE_NATIVE[0]], lines[BUBBLE_NATIVE[1]]
    # bubble (k-l+sa)^2, (k+sb)^2 -> external momentum l - sa + sb ... as a point shift of l: sa - sb
    if (da, db) != ("k-l", "k"):
        raise ValueError("unexpected native bubble")
    shifts = {b: lines[b][1] for b in box}
    shifts["F"] = tuple(x - y for x, y in zip(sb, sa))  # Ft = -(l + sb - sa)^2
    if any(lines[b][0] != "l" for b in box):
        raise ValueError("native box line not an l line")
    g = K.native_gram(chart)

    def d2(a, b):
        d = [x - y for x, y in zip(shifts[a], shifts[b])]
        return sum(d[i] * d[j] * g[i][j] for i in range(4) for j in range(4))

    mass = {b: Q(lines[b][2]) for b in box}
    mass["F"] = Q(0)
    labels = (*box, "F")
    return mass, {(a, b): d2(a, b) for a in labels for b in labels}, box


def signature(mass, dist, box, perm):
    lab = (*perm, "F")
    return tuple(mass[x] for x in lab) + tuple(dist[lab[i], lab[j]] for i in range(4) for j in range(i + 1, 4))


def kallen(a, b, c):
    return a * a + b * b + c * c - 2 * a * b - 2 * b * c - 2 * c * a


# --------------------------------------------------------------------------


def charts():
    out = {}
    ev = json.loads(EVENTS.read_bytes())
    for name, key in (("500_GeV", "archived"), ("fixed_mass_paper1", "paper1")):
        paper, native = K.bank_chart(name)
        if [Q(x) for x in ev[key]["chart"]] != [paper[k] for k in K.KEYS] or [Q(x) for x in ev[key]["native"]] != native:
            raise ValueError(f"events.json {key} differs from the D0937 bank chart")
        out[name] = dict(paper=paper, native=native, source=str(K.BANKS[name].relative_to(ROOT)), events_json_equal=True)
    out["fresh_500.774_GeV"] = dict(paper=dict(zip(K.KEYS, map(Q, ev["fresh"]["chart"]))), native=list(map(Q, ev["fresh"]["native"])), source="benchmarks/oracle/native_planar/events.json[fresh]", sqrt_s_GeV=ev["fresh"]["sqrt_s_GeV"])
    return out


def run():
    props, pl_doc = paper_propagators()
    lines = native_lines()
    rep = dict(
        schema="ttH-t1-39-44-routing-v1",
        inputs={
            str(PAPER_LINES.relative_to(ROOT)): sha(PAPER_LINES),
            str(SUNSETS.relative_to(ROOT)): sha(SUNSETS),
            str(EVENTS.relative_to(ROOT)): sha(EVENTS),
            "reduction/t1_39_44_direct/published_pins.json": sha(pins.PINS),
            **{str(p.relative_to(ROOT)): sha(p) for p in K.BANKS.values()},
        },
        upstream_hashes=dict(integral_families_tex=pl_doc["integral_families_tex_sha256"], T1_basis_m=pl_doc["T1_basis_m_sha256"], roots_m=pl_doc["roots_m_sha256"]),
        paper_propagators={str(i): dict(loops=list(lp), momenta=sorted(s), massive=mv) for i, (lp, s, mv) in props.items()},
        row_lines={str(r): list(row_lines(r)) for r in range(39, 45)},
        charts={},
        failures=[],
    )
    fail = rep["failures"]
    if sha(PAPER_LINES) != PAPER_LINES_SHA256:
        fail.append("upstream-paper-lines.json hash differs")
    if pl_doc["T1_basis_m_sha256"] != pins.load()["source"]["files"]["T1/basis.m"] or pl_doc["roots_m_sha256"] != pins.load()["source"]["files"]["roots.m"]:
        fail.append("upstream basis.m/roots.m hashes differ between the two public pin sets")
    for a, b in ROW_PAIRS:
        if row_lines(a) != row_lines(b):
            fail.append(f"rows {a},{b} have different topologies")
    roots_txt = pins.load()["roots"]
    for cname, ch in charts().items():
        v, nat = ch["paper"], ch["native"]
        entry = dict(source=ch["source"], paper={k: str(x) for k, x in v.items()}, native=[str(x) for x in nat], matches=[], roots={})
        if "sqrt_s_GeV" in ch:
            entry["sqrt_s_GeV"] = ch["sqrt_s_GeV"]
        entry["qsq_over_4mTsq"] = str(v["qsq"] / (4 * v["mTsq"]))
        found = {}
        for sector in EXPECT:
            nm, nd, nbox = native_box(nat, sector, lines)
            nsig = signature(nm, nd, nbox, nbox)
            for pair in ROW_PAIRS:
                pm, pd, pbox = paper_box(v, row_lines(pair[0]), props)
                perms = [perm for perm in itertools.permutations(pbox) if signature(pm, pd, pbox, perm) == nsig]
                if perms:
                    found.setdefault(sector, []).append(pair)
                    entry["matches"].append(dict(native_sector=sector, native_lines=list(nbox), rows=list(pair), paper_lines_in_native_order=[list(p) for p in perms]))
        for sector, pair in EXPECT.items():
            if found.get(sector) != [pair]:
                fail.append(f"{cname}: native {sector} matched {found.get(sector)} instead of uniquely {pair}")
        for sector, (unit, _) in EXPECT.items():
            nm, nd, nbox = native_box(nat, sector, lines)
            # the three external invariants between the ordinary box lines (the legs not touching F)
            a, b, c = nbox
            lam = kallen(nd[a, b], nd[b, c], nd[a, c])
            name = ROOT_OF[unit]
            rad = eval(roots_txt[name].replace("^", "**"), {"__builtins__": {}}, dict(v))  # noqa: S307 - pinned literal
            ok = Q(rad) == lam
            entry["roots"][name] = dict(row=unit, native_sector=sector, radicand=str(Q(rad)), radicand_float=float(rad), kallen_of_native_box=str(lam), equal=ok, sheet="real principal root (radicand > 0)" if rad > 0 else "imaginary principal root (radicand < 0)")
            if not ok:
                fail.append(f"{cname}: {name} radicand != Kallen of native {sector}")
        # negative controls: a perturbed or crossed chart must break the unique bijection
        ctrl = []
        for label, vv, nn in (
            ("native t13 x (1+1e-6)", v, [x * (1 + Q(1, 10**6)) if i == 2 else x for i, x in enumerate(nat)]),
            ("paper v15 x (1+1e-6)", {**v, "v15": v["v15"] * (1 + Q(1, 10**6))}, nat),
            ("paper crossing v12<->v23, v34<->v15", {**v, "v12": v["v23"], "v23": v["v12"], "v34": v["v15"], "v15": v["v34"]}, nat),
            ("native beams swapped t13<->t23, t14<->t24", v, [nat[0], nat[1], nat[4], nat[5], nat[2], nat[3]]),
        ):
            hits = 0
            for sector, pair in EXPECT.items():
                nm, nd, nbox = native_box(nn, sector, lines)
                pm, pd, pbox = paper_box(vv, row_lines(pair[0]), props)
                hits += any(signature(pm, pd, pbox, perm) == signature(nm, nd, nbox, nbox) for perm in itertools.permutations(pbox))
            ctrl.append(dict(control=label, boxes_still_matching=hits, detected=hits < 3))
            if hits == 3:
                fail.append(f"{cname}: routing control '{label}' not detected")
        entry["controls"] = ctrl
        rep["charts"][cname] = entry
    rep["passed"] = not fail
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    rep = run()
    if a.out:
        a.out.write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    for c, e in rep["charts"].items():
        print(c, "matches", [(m["native_sector"], tuple(m["rows"])) for m in e["matches"]], {k: (x["equal"], f"{x['radicand_float']:.6g}") for k, x in e["roots"].items()}, "controls detected", sum(c["detected"] for c in e["controls"]), "/", len(e["controls"]))
    if rep["failures"]:
        print("FAILURES:", *rep["failures"], sep="\n  ")
        sys.exit(1)
    print("routing/root check passed")


if __name__ == "__main__":
    main()
