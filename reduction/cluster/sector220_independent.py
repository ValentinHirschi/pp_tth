"""Independent checks of the mask-220 reduction that do not use RustRed's identities.

1. IBP identities.  The momentum-space identities d/dq.v of the canonical
   D0937 family are generated here from the propagator momenta and the Gram
   matrix alone, for every seed of sector 220 with at most one dot and
   numerator rank at most five.  Every word they contain is reduced in a fresh
   RustRed session at fresh primes; the reconstructed epsilon table replaces
   the fresh rows for the 542 physical words.  Every identity must vanish.

2. Canonical form.  A generic external-momentum derivative p_i.d/dp_j of the
   thirteen literal T1 rows is reduced the same way.  With the published roots
   and normalizations the connection must be eps times an eps-independent
   matrix at several regulator values.  This tests the native<->T1 routing,
   crossing, normalizations and root bookkeeping, independent of the transports.

usage: sector220_independent.py words  MANIFEST CUT-MANIFEST DE-MANIFEST
       sector220_independent.py verify MANIFEST TABLE CUT-DUMP DE-DUMP OUT
"""

import argparse
import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
from time import perf_counter

from sector220_basis import Dual, crossed, tree_rows

VEC = ("k", "l", "p1", "p2", "t", "tb")
EXT = ("p1", "p2", "t", "tb")
SP = (("k", "k"), ("l", "l"), ("k", "l")) + tuple((a, e) for a in ("k", "l") for e in EXT)
# Line momenta over VEC and squared masses (three_line_sunsets.LINES).
LINES = (
    ((0, 1, -1, -1, 0, 0), 0), ((0, 1, 0, 0, 0, 0), 0), ((1, -1, 0, 0, 0, 0), 0),
    ((1, -1, 0, 1, 0, 0), 0), ((1, 0, -1, 0, 0, 0), 0), ((1, 0, 0, 0, 0, 0), 0),
    ((0, 1, -1, -1, 0, 1), 1), ((0, 1, 0, 0, -1, 0), 1),
)
ISPS = (("k", "t"), ("k", "tb"), ("l", "p2"))
SECTOR = (2, 3, 4, 6, 7)
NUMERATORS = (0, 1, 5, 8, 9, 10)
DIRECTION = (Q(1), Q(2), Q(-1), Q(3), Q(1), Q(-2))  # generic d(h,s,t13,t14,t23,t24)/dx
# Fresh primes below 2^60 (disjoint from RustRed's training primes near 2^62);
# the first prime also repeats RustRed's pivot selection.
DUMP_POINTS = [
    {"prime": 1152921504606846883, "reference": True,
     "epsilons": [881006007321136878, 830480499467504203, 524286336773307847]},
    {"prime": 1152921504606846869, "reference": False,
     "epsilons": [830519665460324746, 477732993631923808, 252032947937603187]},
]


def gram(chart):
    h, s, t13, t14, t23, t24 = chart
    g = {
        ("p1", "p1"): 0 * h, ("p2", "p2"): 0 * h, ("t", "t"): 1 + 0 * h, ("tb", "tb"): 1 + 0 * h,
        ("p1", "p2"): s / 2, ("p1", "t"): (1 - t13) / 2, ("p1", "tb"): (1 - t14) / 2,
        ("p2", "t"): (1 - t23) / 2, ("p2", "tb"): (1 - t24) / 2,
        ("t", "tb"): (h + 2 - s - t13 - t14 - t23 - t24) / 2,
    }
    return {**g, **{(b, a): v for (a, b), v in g.items()}}


class Family:
    def __init__(self, chart):
        self.g = gram(chart)
        forms = []
        for mom, m2 in LINES:
            lin, c = self.dot(mom, mom)
            forms.append((lin, c - m2))
        for a, b in ISPS:
            forms.append(self.dot(self.unit(a), self.unit(b)))
        self.forms = forms
        # Invert: sp_j = sum_a inv[j][a] (slot_a - c_a)
        m = [[f[0].get(j, 0) for j in range(11)] for f in forms]
        self.inv = invert(m)

    @staticmethod
    def unit(name):
        return tuple(int(v == name) for v in VEC)

    def dot(self, u, v):
        """u.v as ({sp index: coefficient}, constant)."""
        lin, c = {}, 0
        for i, a in enumerate(VEC):
            for j, b in enumerate(VEC):
                x = u[i] * v[j]
                if not x:
                    continue
                if a in EXT and b in EXT:
                    c = c + x * self.g[a, b]
                    continue
                key = (a, b) if (a, b) in SP else (b, a)
                idx = SP.index(key)
                lin[idx] = lin.get(idx, 0) + x
        return lin, c

    def expand(self, lin, c):
        """Linear form in scalar products -> ({slot: coefficient}, constant)."""
        slots, const = {}, c
        for j, x in lin.items():
            for a, y in enumerate(self.inv[j]):
                if y:
                    slots[a] = slots.get(a, 0) + x * y
                    const = const - x * y * self.forms[a][1]
        return {a: v for a, v in slots.items() if v}, const

    def slot_gradient(self, a, q, v):
        """(v.d/dq) slot_a as ({slot: coeff}, const); q is a VEC name (loop or external)."""
        qi = VEC.index(q)
        if a < 8:
            mom = LINES[a][0]
            if not mom[qi]:
                return {}, 0
            lin, c = self.dot(v, mom)
            s, k = self.expand(lin, c)
            f = 2 * mom[qi]
            return {b: f * x for b, x in s.items()}, f * k
        x, y = ISPS[a - 8]
        other = None
        if x == q:
            other = y
        if y == q:
            if other is not None:
                raise ValueError("square ISP")
            other = x
        if other is None:
            return {}, 0
        return self.expand(*self.dot(v, self.unit(other)))

    def act(self, word, q, v, divergence):
        """(v.d/dq) on the integrand of word, plus divergence*word: {word: (c0, c_d)}."""
        out = {}

        def add(w, c0, cd=0):
            if c0 or cd:
                a, b = out.get(w, (0, 0))
                out[w] = (a + c0, b + cd)

        if divergence:
            add(tuple(word), 0, 1)
        for a, n in enumerate(word):
            if not n:
                continue
            slots, const = self.slot_gradient(a, q, v)
            if not slots and not const:
                continue
            raised = list(word)
            raised[a] += 1
            add(tuple(raised), -n * const)
            for b, x in slots.items():
                w = list(raised)
                w[b] -= 1
                add(tuple(w), -n * x)
        return {w: c for w, c in out.items() if c[0] or c[1]}


def invert(m):
    n = len(m)
    a = [list(map(Q, r)) + [Q(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c])
        a[c], a[p] = a[p], a[c]
        s = a[c][c]
        a[c] = [x / s for x in a[c]]
        for r in range(n):
            if r != c and a[r][c]:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]


def seeds(max_rank=5, max_dots=1):
    out = []
    for dots in range(max_dots + 1):
        for extra in combinations_with_replacement(SECTOR, dots):
            for rank in range(max_rank + 1):
                for num in combinations_with_replacement(NUMERATORS, rank):
                    w = [0] * 11
                    for s in SECTOR:
                        w[s] = 1
                    for s in extra:
                        w[s] += 1
                    for s in num:
                        w[s] -= 1
                    out.append(tuple(w))
    return sorted(set(out))


def identities(fam, seed_words):
    rows = []
    for w in seed_words:
        for q in ("k", "l"):
            for v in VEC:
                rows.append(fam.act(w, q, Family.unit(v), v == q))
    return rows


def derivative_operator(chart):
    """c_ij with sum c_ij p_i.d/dp_j (p_a.p_b) = d(p_a.p_b)/dx along DIRECTION."""
    dual = [Dual(x, d) for x, d in zip(chart, DIRECTION)]
    g = gram(dual)
    pairs = [(a, b) for i, a in enumerate(EXT) for b in EXT[i:]]
    unknowns = [(i, j) for i in EXT for j in EXT]
    rows = []
    for a, b in pairs:
        r = []
        for i, j in unknowns:
            x = (g[i, b].v if j == a else 0) + (g[a, i].v if j == b else 0)
            r.append(Q(x))
        rows.append(r + [g[a, b].d])
    # Gauss elimination for one particular solution.
    n = len(unknowns)
    piv = []
    m = [r[:] for r in rows]
    rk = 0
    for c in range(n):
        p = next((r for r in range(rk, len(m)) if m[r][c]), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        s = m[rk][c]
        m[rk] = [x / s for x in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][c]:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        piv.append(c)
        rk += 1
    if any(r[-1] for r in m[rk:]):
        raise ValueError("inconsistent invariant derivative")
    sol = [Q(0)] * n
    for r, c in zip(m, piv):
        sol[c] = r[-1]
    return {u: c for u, c in zip(unknowns, sol) if c}


def derivative(fam, word, op):
    out = {}
    for (i, j), c in op.items():
        for w, (c0, cd) in fam.act(word, j, Family.unit(i), False).items():
            if cd:
                raise ValueError("external derivative has no divergence term")
            out[w] = out.get(w, 0) + c * c0
    return {w: c for w, c in out.items() if c}


def physical(w):
    """Zero-sector words are scaleless only if RustRed says so; keep every word."""
    return tuple(w)


def top(w):
    return all(w[s] > 0 for s in SECTOR)


def build_words(manifest):
    chart = [Q(x) for x in manifest["chart"]]
    fam = Family(chart)
    t0 = perf_counter()
    cls = manifest.get("class", {"max_dots": 2, "max_numerator_rank": 6})
    # Seeds one dot and one rank below the class box keep every term inside it.
    ids = [{w: c for w, c in r.items() if top(w)}
           for r in identities(fam, seeds(cls["max_numerator_rank"] - 1, cls["max_dots"] - 1))]
    op = derivative_operator(chart)
    dwords = {}
    for b in manifest["basis"]:
        for t in b["terms"]:
            w = tuple(t["word"])
            dwords[w] = derivative(fam, w, op)
    cut = set(map(tuple, manifest["targets"]))
    for r in ids:
        cut.update(r)
    de = set()
    for d in dwords.values():
        de.update(d)
    for b in manifest["basis"]:
        de.update(tuple(t["word"]) for t in b["terms"])
    return fam, ids, op, dwords, sorted(cut), sorted(de), perf_counter() - t0


MUTATE_ROOT = None  # negative control: drop d log of this root


def mod(x, p):
    x = Q(x)
    return x.numerator % p * pow(x.denominator % p, -1, p) % p


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="mode", required=True)
    w = sub.add_parser("words")
    w.add_argument("manifest", type=Path)
    w.add_argument("cut_manifest", type=Path)
    w.add_argument("de_manifest", type=Path)
    v = sub.add_parser("verify")
    v.add_argument("manifest", type=Path)
    v.add_argument("table", type=Path)
    v.add_argument("cut_dump", type=Path)
    v.add_argument("de_dump", type=Path)
    v.add_argument("output", type=Path)
    v.add_argument("--mutate-drop-root-dlog", help="negative control, e.g. sqrtC1")
    a = ap.parse_args()
    global MUTATE_ROOT
    MUTATE_ROOT = getattr(a, "mutate_drop_root_dlog", None)
    manifest = json.loads(a.manifest.read_text())
    fam, ids, op, dwords, cut, de, build = build_words(manifest)
    if a.mode == "words":
        for path, words in ((a.cut_manifest, cut), (a.de_manifest, de)):
            out = dict(manifest)
            out["targets"] = [list(x) for x in words]
            out["dump"] = DUMP_POINTS
            path.write_text(json.dumps(out) + "\n")
        print(json.dumps({"identities": len(ids), "cut_words": len(cut), "derivative_words": len(de), "build_seconds": build}))
        return
    verify(manifest, json.loads(a.table.read_text()), json.loads(a.cut_dump.read_text()),
           json.loads(a.de_dump.read_text()), fam, ids, op, dwords, a.output, build)


def eval_function(f, x, p):
    def ev(cs):
        r = 0
        for c in reversed(cs):
            r = (r * x + mod(c, p)) % p
        return r

    return ev(f["numerator"]) * pow(ev(f["denominator"]), -1, p) % p


def verify(manifest, table, dump, de_dump, fam, ids, op, dwords, output, build):
    t0 = perf_counter()
    rows = [b["row"] for b in manifest["basis"]]
    n = len(rows)
    if dump["T1_rows"] != rows or de_dump["T1_rows"] != rows:
        raise ValueError("dump uses another basis")
    index = {tuple(w): i for i, w in enumerate(dump["targets"])}
    de_index = {tuple(w): i for i, w in enumerate(de_dump["targets"])}
    de_points = {(q["prime"], q["epsilon"]): q["values"] for q in de_dump["points"]}
    tops = [rows.index(47), rows.index(48)]
    tab = {tuple(t["word"]): t["terms"] for t in table["targets"]}
    chart = [Q(x) for x in manifest["chart"]]
    dual = [Dual(x, d) for x, d in zip(chart, DIRECTION)]
    kin = crossed(dual)
    drows = tree_rows(kin)  # same literal rows, now with exact directional derivatives
    report = {"identities": len(ids), "words_reduced": len(index), "table_words_substituted": len(tab), "points": []}
    for pt in dump["points"]:
        p, x = pt["prime"], pt["epsilon"]
        vals = pt["values"]
        d = (4 - 2 * x) % p

        def row(w):
            if w in tab:  # reconstructed table replaces the fresh session
                r = [0] * n
                for term in tab[w]:
                    r[rows.index(term["T1_row"])] = eval_function(term["function"], x, p)
                fresh = vals[index[w]]
                if r != fresh:
                    raise ValueError(f"fresh session and reconstructed table differ at {w}")
                return r
            return vals[index[w]]

        bad = 0
        nonzero_terms = 0
        for ident in ids:
            acc = [0, 0]
            for w, (c0, cd) in ident.items():
                c = (mod(c0, p) + mod(cd, p) * d) % p
                r = row(w)
                if r[tops[0]] or r[tops[1]]:
                    nonzero_terms += 1
                for j, i in enumerate(tops):
                    acc[j] = (acc[j] + c * r[i]) % p
            if any(acc):
                bad += 1
        dvals = de_points[(p, x)]

        def drow(w):
            r = dvals[de_index[w]]
            if w in tab:
                r2 = row(w)
                if r2 != r:
                    raise ValueError(f"derivative session disagrees with the table at {w}")
            return r
        if bad:
            raise ValueError(f"{bad} independent IBP identities fail at prime {p}, eps {x}")
        # Canonical connection: dG_i = N_i dJ_i, J_i = sum c_ik I_k, all mod p.
        e = x
        M = []
        for b, dr in zip(manifest["basis"], drows):
            if dr["row"] != b["row"]:
                raise ValueError("row order changed")
            acc = [0] * n
            if dr["epsilon_power"] != b["normalization"]["epsilon_power"]:
                raise ValueError("dual and rational row normalizations differ")
            for (wk, poly) in dr["terms"]:
                val = [cc.v if isinstance(cc, Dual) else Q(cc) for cc in poly]
                der = [cc.d if isinstance(cc, Dual) else Q(0) for cc in poly]
                if [str(v) for v in val] != next(t["epsilon_polynomial"] for t in b["terms"] if tuple(t["word"]) == wk):
                    raise ValueError("dual row differs from the manifest")
                c = sum(mod(v, p) * pow(e, k, p) for k, v in enumerate(val)) % p
                dc = sum(mod(v, p) * pow(e, k, p) for k, v in enumerate(der)) % p
                r = drow(wk)
                for i in range(n):
                    acc[i] = (acc[i] + dc * r[i]) % p
                for w2, cw in dwords[wk].items():
                    r2 = drow(w2)
                    f = c * mod(cw, p) % p
                    for i in range(n):
                        acc[i] = (acc[i] + f * r2[i]) % p
            M.append(acc)
        # N_i = eps^a_i / den_i(eps)
        Nv = []
        for b in manifest["basis"]:
            nn = b["normalization"]
            den = sum(mod(c, p) * pow(e, k, p) for k, c in enumerate(nn["denominator"])) % p
            Nv.append(pow(e, nn["epsilon_power"], p) * pow(den, -1, p) % p)
        # d log r_i along the direction (rational, from the dual radicand)
        dlog = []
        from sector220_basis import ROOTS

        env = {k: v for k, v in kin.items()}
        for b in manifest["basis"]:
            if b["root"]:
                rad = eval(ROOTS[b["root"]].replace("^", "**"), {"__builtins__": {}}, env)  # noqa: S307
                dlog.append(0 if MUTATE_ROOT and b["root"] == MUTATE_ROOT else mod(rad.d / (2 * rad.v), p))
            else:
                dlog.append(0)
        omega = [[(Nv[i] * M[i][j] * pow(Nv[j], -1, p) + (dlog[i] if i == j else 0)) % p for j in range(n)] for i in range(n)]
        report["points"].append({"prime": p, "epsilon": x, "identities_checked": len(ids),
                                 "identity_terms_with_top_components": nonzero_terms,
                                 "A": [[o * pow(e, -1, p) % p for o in r] for r in omega]})
    # eps-independence of A = Omega/eps at every regulator value of each prime
    by_prime = {}
    for pt in report["points"]:
        by_prime.setdefault(pt["prime"], []).append(pt["A"])
    for p, mats in by_prime.items():
        if len(mats) < 3 or any(m != mats[0] for m in mats[1:]):
            raise ValueError(f"connection is not eps-factorized at prime {p}")
        if not any(any(r) for r in mats[0]):
            raise ValueError("vanishing connection")
    for pt in report["points"]:
        pt["A_nonzero_entries"] = sum(1 for r in pt.pop("A") for v in r if v)
    report["canonical_form"] = {"primes": len(by_prime), "regulator_values_per_prime": [len(m) for m in by_prime.values()],
                                "direction_d(h,s,t13,t14,t23,t24)": [str(x) for x in DIRECTION],
                                "derivative_operator_terms": len(op)}
    report["seconds"] = {"python_identity_and_derivative_build": build, "verification": perf_counter() - t0}
    output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1)[:3000])


if __name__ == "__main__":
    main()
