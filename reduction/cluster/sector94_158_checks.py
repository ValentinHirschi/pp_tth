"""Independent checks of the mask-94/158 reduction that use neither its outer IBP nor its plans.

ibp    Standard two-loop momentum-space IBP identities d/dq.v (q=k,l; v=k,l,p1,p2,t,tb) of the
       native D0937 family, generated from the propagator momenta and the Gram matrix alone
       (TwoLoop below: LINES/ISPS are the canonical D0937 routing, which is also the routing of
       masks 94/158; the generator is self-contained and shares no code with the reduction).
       Seeds lie in the mask with the three triangle lines dotted (A,B,C >= 2) so that every term keeps the triangle, with extra numerators/dots on the outer
       slots.  Every word is pushed through inner triangle -> X/Y outer family -> literal T1 rows
       with a FRESH Laporta discovery for exactly these words (other targets, other seeds), at a
       random chart and at 500 GeV, mod fresh primes.  Each identity must vanish on every T1 row
       and on the pairing residuals; a mutated identity (one coefficient changed) must not.
inner  The tracked independent longitudinal/transverse tensor reduction plus momentum-space
       IBP (verify_s126_tensor_triangle.check_projection, equal_limit, check_five_invariants)
       applied to this campaign's own inner tables.

usage: python -B sector94_158_checks.py ibp MASK OUT.json
       python -B sector94_158_checks.py inner INNER.json.gz [INNER.json.gz ...] OUT.json

Standard library only.
"""

import argparse
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from sector94_158_map import CHARTS, Mod, build_inner, discover, integrands, mask, reduce_items, solve_span, to_index  # noqa: E402

# ---------------------------------------------------------------- two-loop identity generator
VEC = ("k", "l", "p1", "p2", "t", "tb")
EXT = ("p1", "p2", "t", "tb")
SP = (("k", "k"), ("l", "l"), ("k", "l")) + tuple((a, e) for a in ("k", "l") for e in EXT)
# Line momenta over VEC and squared masses of the native D0937 slots 0..7, then the three ISPs.
LINES = (
    ((0, 1, -1, -1, 0, 0), 0), ((0, 1, 0, 0, 0, 0), 0), ((1, -1, 0, 0, 0, 0), 0),
    ((1, -1, 0, 1, 0, 0), 0), ((1, 0, -1, 0, 0, 0), 0), ((1, 0, 0, 0, 0, 0), 0),
    ((0, 1, -1, -1, 0, 1), 1), ((0, 1, 0, 0, -1, 0), 1),
)
ISPS = (("k", "t"), ("k", "tb"), ("l", "p2"))


def gram(chart):
    h, s, t13, t14, t23, t24 = chart
    g = {
        ("p1", "p1"): 0 * h, ("p2", "p2"): 0 * h, ("t", "t"): 1 + 0 * h, ("tb", "tb"): 1 + 0 * h,
        ("p1", "p2"): s / 2, ("p1", "t"): (1 - t13) / 2, ("p1", "tb"): (1 - t14) / 2,
        ("p2", "t"): (1 - t23) / 2, ("p2", "tb"): (1 - t24) / 2,
        ("t", "tb"): (h + 2 - s - t13 - t14 - t23 - t24) / 2,
    }
    return {**g, **{(b, a): v for (a, b), v in g.items()}}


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


class TwoLoop:
    """Momentum-space IBP operators (v.d/dq) on the 11 native slots, from momenta and Gram matrix only."""

    def __init__(self, chart):
        self.g = gram(chart)
        forms = []
        for mom, m2 in LINES:
            lin, c = self.dot(mom, mom)
            forms.append((lin, c - m2))
        forms += [self.dot(self.unit(a), self.unit(b)) for a, b in ISPS]
        self.forms = forms
        self.inv = invert([[f[0].get(j, 0) for j in range(11)] for f in forms])

    @staticmethod
    def unit(name):
        return tuple(int(v == name) for v in VEC)

    def dot(self, u, v):
        lin, c = {}, 0
        for i, a in enumerate(VEC):
            for j, b in enumerate(VEC):
                x = u[i] * v[j]
                if not x:
                    continue
                if a in EXT and b in EXT:
                    c = c + x * self.g[a, b]
                    continue
                idx = SP.index((a, b) if (a, b) in SP else (b, a))
                lin[idx] = lin.get(idx, 0) + x
        return lin, c

    def expand(self, lin, c):
        slots, const = {}, c
        for j, x in lin.items():
            for a, y in enumerate(self.inv[j]):
                if y:
                    slots[a] = slots.get(a, 0) + x * y
                    const = const - x * y * self.forms[a][1]
        return {a: v for a, v in slots.items() if v}, const

    def slot_gradient(self, a, q, v):
        qi = VEC.index(q)
        if a < 8:
            mom = LINES[a][0]
            if not mom[qi]:
                return {}, 0
            s, k = self.expand(*self.dot(v, mom))
            f = 2 * mom[qi]
            return {b: f * x for b, x in s.items()}, f * k
        x, y = ISPS[a - 8]
        if q not in (x, y):
            return {}, 0
        if x == y:
            raise ValueError("square ISP")
        return self.expand(*self.dot(v, self.unit(y if x == q else x)))

    def act(self, word, q, v, divergence):
        """(v.d/dq) of the integrand plus divergence*word: {word: (c0, c_D)}, value c0 + c_D*D."""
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
            raised = list(word)
            raised[a] += 1
            add(tuple(raised), -n * const)
            for b, x in slots.items():
                w = list(raised)
                w[b] -= 1
                add(tuple(w), -n * x)
        return {w: c for w, c in out.items() if c[0] or c[1]}


def identities(fam, seed_words):
    return [fam.act(w, q, TwoLoop.unit(v), v == q) for w in seed_words for q in ("k", "l") for v in VEC]


SEEDS = {
    94: [
        (0, 1, 2, 2, 2, 0, 1, 0, 0, 0, 0),
        (0, 1, 2, 2, 2, 0, 1, 0, 0, 0, -1),
        (0, 1, 2, 2, 2, 0, 1, -1, 0, 0, 0),
        (-1, 1, 2, 2, 2, 0, 1, 0, 0, 0, 0),
        (0, 1, 2, 2, 2, 0, 1, 0, -1, 0, 0),
        (0, 1, 2, 2, 2, -1, 1, 0, 0, 0, 0),
        (0, 2, 2, 2, 2, 0, 1, 0, 0, 0, 0),
        (0, 1, 2, 2, 2, 0, 2, 0, 0, -1, 0),
    ],
}
SEEDS[158] = [tuple(w[:6]) + (w[7], w[6]) + tuple(w[8:]) for w in SEEDS[94]]
POINTS = [
    ("random", ["3/7", "41", "-23", "-6", "-5", "-14"], "11/29", 1000000007),
    ("500_GeV", CHARTS["500_GeV"], "-19/67", 1152921504606846883),
]


def check_routing():
    """The generator's lines must be the native slots used by the X/Y map (k,l,p1,p2,t,tb basis)."""
    want = (((0, 1, -1, -1, 0, 0), 0), ((0, 1, 0, 0, 0, 0), 0), ((1, -1, 0, 0, 0, 0), 0),
            ((1, -1, 0, 1, 0, 0), 0), ((1, 0, -1, 0, 0, 0), 0), ((1, 0, 0, 0, 0, 0), 0),
            ((0, 1, -1, -1, 0, 1), 1), ((0, 1, 0, 0, -1, 0), 1))
    if tuple(LINES) != want or VEC != ("k", "l", "p1", "p2", "t", "tb"):
        raise SystemExit("identity generator uses another routing")


def cmd_ibp(a):
    check_routing()
    out = {"mask": a.mask, "seeds": [list(s) for s in SEEDS[a.mask]], "points": []}
    for name, chart, eps, prime in POINTS:
        t0 = time.perf_counter()
        chart = [Q(x) for x in chart]
        fam = TwoLoop(chart)
        rows = identities(fam, SEEDS[a.mask])
        words = sorted({w for r in rows for w in r})
        if any(min(w[2:5]) < 1 for w in words):
            raise SystemExit("an identity word pinches the triangle")
        if any(mask(w) & ~{94: 94, 158: 158}[a.mask] for w in words):
            raise SystemExit("an identity word leaves the sector tree")
        table = build_inner(words)
        tab = json.loads(json.dumps(table))
        wmap = {tuple(w): r for w, r in tab["words_with_row"]}
        Mod.p = prime
        e = Mod(Q(eps))
        items, fams = integrands(a.mask, tab, wmap, chart, e, Mod)
        reduced, stats = {}, {}
        for f in "XY":
            targets = {i for poly in items[f].values() for i in to_index(poly)}
            info, lap = discover(fams[f], targets)
            reduced[f] = reduce_items(lap, items[f], set(info["masters"]))
            stats[f] = {"targets": len(targets), "seeds": info["seeds"], "masters": len(info["masters"])}
        sol, res, roots, cols = solve_span(a.mask, reduced, Mod)
        D = 4 - 2 * e
        failures = nonzero_words = 0
        mutated_caught = 0
        for row in rows:
            acc = {r: Mod(0) for r in sol[next(iter(sol))]}
            accres = None
            for w, (c0, cd) in row.items():
                c = Mod(c0) + Mod(cd) * D
                for r, v in sol[w].items():
                    acc[r] = acc[r] + c * v
                rv = [c * x for x in res[w]]
                accres = rv if accres is None else [x + y for x, y in zip(accres, rv)]
            if any(acc.values()) or any(accres or []):
                failures += 1
            # mutation: perturb the first coefficient by one
            w0, (c0, cd) = next(iter(row.items()))
            bad = {r: acc[r] + sol[w0][r] for r in acc}
            if any(bad.values()) or any(res[w0]):
                mutated_caught += 1
            nonzero_words += len(row)
        out["points"].append({
            "point": name, "chart": [str(c) for c in chart], "eps": eps, "prime": prime,
            "identities": len(rows), "words": len(words), "identity_terms": nonzero_words,
            "inner_rules": len(table["row_order_a_b_c_power_k2_power_kpt_power_kptbar"]),
            "laporta": stats, "master_columns": len(cols), "failures": failures,
            "mutations_caught": mutated_caught, "seconds": time.perf_counter() - t0})
        if failures or mutated_caught != len(rows):
            Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
            raise SystemExit(f"two-loop IBP check failed at {name}")
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))


def cmd_inner(a):
    import gzip
    from verify_s126_tensor_triangle import check_five_invariants, check_projection, equal_limit
    points = [
        (["778/21", "-376063/14448", "-159/25", "-103/16", "-134237/8925"], ["-3", "2", "-5", "3/2", "-7/3"], "1/5"),
        (["31", "-15", "-6", "-5", "-11"], ["-7/3", "1/2", "6/5", "2", "-4"], "-3/11"),
        (["43", "-19", "-7", "-8", "-13"], ["-4", "-2/3", "13/7", "-2", "9/7"], "2/7"),
    ]
    out = {}
    for path in a.tables:
        t0 = time.perf_counter()
        table = json.loads(gzip.decompress(Path(path).read_bytes()))
        res = {"projection": [], "equal_limit": None, "five_invariants": None}
        for inv, loop, e in points:
            inv, loop, e = [Q(x) for x in inv], [Q(x) for x in loop], Q(e)
            res["projection"].append(check_projection(table, inv, loop, e))
        inv, loop, e = [Q(x) for x in points[0][0]], [Q(x) for x in points[0][1]], Q(points[0][2])
        res["equal_limit"] = equal_limit(table, inv, loop, e)
        res["five_invariants"] = check_five_invariants(table, inv, loop, e)
        res["seconds"] = time.perf_counter() - t0
        out[Path(path).name] = res
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("ibp")
    i.add_argument("mask", type=int, choices=(94, 158))
    i.add_argument("out")
    n = sub.add_parser("inner")
    n.add_argument("tables", nargs="+")
    n.add_argument("out")
    a = ap.parse_args()
    {"ibp": cmd_ibp, "inner": cmd_inner}[a.cmd](a)


if __name__ == "__main__":
    main()
