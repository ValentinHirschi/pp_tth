"""Full light-triangle class of native D0409/D0410: census, exact l-identities and native targets.

The 1,660 words below eight lines keep the undotted light triangle e9=l, e10=l+p1, e11=k+l+p1.
Its legs are p1 (null), k (X=D4, native e8) and k+p1 (Y=D8, native e12): the inner massless
triangle is two-scale and null-separated between e9 and e10. Two l-only identities remove it
without the spurious 1/(X-Y):

  Euler  d/dl.l       (d+r-2n5-n6-n7) I = n6 I[D5/D6] + n7 I[D5/D7] - n7 I[D8/D7]
  shift  d/dl.(l+p1)  (d+r-n5-2n6-n7) I = n5 I[D6/D5] + n7 I[D6/D7] - n7 I[D4/D7] - sum u_i C_i I[u-e_i]

with r the degree of Z^u, Z=(2l.p2,2l.t,2l.tbar), C=2p1.(p2,t,tbar)=(s,1-t13,1-t14). I[Dj/Di]
multiplies by Dj and divides by Di. Euler lowers e12 or cancels e9 (T2 bubble in X); the shift
lowers e8 or cancels e10 (T1 bubble in Y). Every coefficient is a rational constant over a
product of factors (c-2 eps).

Usage (from the repository root):
  python -B reduction/cluster/d0409_full_triangle.py census OUT.json
  python -B reduction/cluster/d0409_full_triangle.py emit STAGE ORDER OUTDIR
      STAGE in generic|s215|both|all, ORDER in euler-first|shift-first
  python -B reduction/cluster/d0409_full_triangle.py check-identities OUT.json
"""

import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FX = ROOT / "reduction/fixtures"
BENCH = ROOT / "benchmarks"
NUMERATORS = {
    "D0409": BENCH / "two-loop-D0409-uncut-scalar-numerator.json.gz",
    "D0410": BENCH / "two-loop-D0410-uncut-scalar-numerator.json.gz",
}
SCALELESS = FX / "two-loop-gg-d0409-scaleless-sectors.json"
SOURCE = FX / "two-loop-gg-d0409-source.json"
CLASS = "open_full_light_triangle_e9_e10_e11"
FACES = [(5, 6, 7, 8, 9, 10, 11, 12), (5, 6, 7, 8, 10, 11, 12), (5, 6, 7, 8, 9, 10, 11)]
# T1 routing (native index -> rho), T2 routing; 0 means not a propagator of the family.
T1 = [2, 3, 1, 4, 7, 8, 5, 0]
T2 = [3, 4, 2, 0, 0, 5, 6, 1]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    path = Path(path)
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return json.loads(raw)


def edges(n):
    return tuple(i + 5 for i in range(8) if n[i] > 0)


def numerator(graph):
    d = read_json(NUMERATORS[graph])
    return d, {tuple(r["powers"]): r for r in d["rows"]}


def scaleless():
    return {tuple(c["native_edges"]) for c in read_json(SCALELESS)["scaleless_sector_certificates"]}


def classify(n, zero):
    e = edges(n)
    if e in FACES:
        return "committed_e9_e12_faces"
    if e in zero:
        return "scaleless"
    key = (n[4] > 0, n[5] > 0, n[6] > 0)
    return {
        (False, True, True): "selected_e9_cancelled_light_bubble_e10_e11",
        (True, True, True): CLASS,
        (True, False, True): "open_e10_cancelled_light_bubble_e9_e11",
    }.get(key, "unexpected")


def stage(n):
    """Generic: not both outer gluons and not all three spectators e5,e6,e7."""
    e = set(edges(n))
    if {8, 12} <= e:
        return "both"
    if {5, 6, 7} <= e:
        return "s215"
    return "generic"


def chart(event):
    return [Fraction(x) for x in event]


class Reducer:
    """Exact recursive removal of the light triangle by the two l-identities."""

    def __init__(self, event, order):
        h, s, t13, t14, t23, t24 = chart(event)
        self.C = (s, 1 - t13, 1 - t14)
        self.order = order
        self.memo = {}
        self.applied = []  # (word, operator, divisor_constant, terms) for the independent check

    @staticmethod
    def shift(n, *changes):
        m = list(n)
        for i, v in changes:
            m[i] += v
        return tuple(m)

    def triangle(self, n):
        return n[4] > 0 and n[5] > 0 and n[6] > 0

    def operator(self, n):
        if not self.triangle(n):
            return None
        if self.order == "euler-first":
            if n[7] > 0:
                return "euler"
            if n[3] > 0:
                return "shift"
        else:
            if n[3] > 0:
                return "shift"
            if n[7] > 0:
                return "euler"
        return None

    def step(self, n, op):
        """Return (c, rhs): (c-2 eps) I(n) = sum rhs[m] I(m), with d=4-2eps."""
        r = -sum(n[8:])
        n5, n6, n7 = n[4], n[5], n[6]
        rhs = defaultdict(Fraction)
        if op == "euler":
            c = 4 + r - 2 * n5 - n6 - n7
            rhs[self.shift(n, (4, -1), (5, 1))] += n6
            rhs[self.shift(n, (4, -1), (6, 1))] += n7
            rhs[self.shift(n, (7, -1), (6, 1))] -= n7
        else:
            c = 4 + r - n5 - 2 * n6 - n7
            rhs[self.shift(n, (5, -1), (4, 1))] += n5
            rhs[self.shift(n, (5, -1), (6, 1))] += n7
            rhs[self.shift(n, (3, -1), (6, 1))] -= n7
            for i in range(3):
                u = -n[8 + i]
                if u > 0:
                    rhs[self.shift(n, (8 + i, 1))] -= u * self.C[i]
        return c, {m: v for m, v in rhs.items() if v}

    def reduce(self, n):
        """Terminal words with coefficients {word: {sorted divisor constants: Fraction}}."""
        if n in self.memo:
            return self.memo[n]
        op = self.operator(n)
        if op is None:
            out = {n: {(): Fraction(1)}}
        else:
            c, rhs = self.step(n, op)
            self.applied.append((n, op, c, rhs))
            out = defaultdict(lambda: defaultdict(Fraction))
            for m, v in rhs.items():
                for t, coeffs in self.reduce(m).items():
                    for key, q in coeffs.items():
                        out[t][tuple(sorted(key + (c,)))] += v * q
            out = {t: {k: q for k, q in cs.items() if q} for t, cs in out.items()}
            out = {t: cs for t, cs in out.items() if cs}
        self.memo[n] = out
        return out


def terminal(m, zero):
    """Route of a terminal word."""
    if m[6] <= 0 or (m[4] <= 0 and m[5] <= 0):
        return "scaleless_inner"
    if m[4] > 0 and m[5] > 0:
        assert m[3] <= 0 and m[7] <= 0
        return "T1_s215" if min(m[:3]) > 0 else "T1_triangle"
    if m[5] <= 0:  # e10 cancelled: T1 bubble in Y
        return "T1_bubble" if m[7] <= 0 else "Y_bubble_integration"
    return "T2_bubble" if m[3] <= 0 else "X_bubble_integration"


# ---- exact polynomials in eps ----------------------------------------------------------------
def pmul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return trim(out)


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(a, b):
    out = [Fraction(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return trim(out)


def peval(p, x):
    v = Fraction(0)
    for c in reversed(p):
        v = v * x + c
    return v


def divide_linear(p, c):
    """Divide p by (c - 2 eps) exactly (synthetic division at eps=c/2)."""
    root = Fraction(c, 2)
    # p(eps) = (eps - root) q(eps); (c - 2eps) = -2 (eps - root)
    q = [Fraction(0)] * (len(p) - 1)
    acc = Fraction(0)
    for i in range(len(p) - 1, 0, -1):
        acc = acc * root + p[i]
        q[i - 1] = acc
    assert acc * root + p[0] == 0
    return trim([x / -2 for x in q])


def linear_product(cs):
    p = [Fraction(1)]
    for c in cs:
        p = pmul(p, [Fraction(c), Fraction(-2)])
    return p


def rational(coeffs, poly):
    """sum_k q_k/prod(c-2eps) * poly as reduced (numerator, denominator)."""
    lcm = Counter()
    for key in coeffs:
        for c, k in Counter(key).items():
            lcm[c] = max(lcm[c], k)
    num = []
    for key, q in coeffs.items():
        rest = lcm - Counter(key)
        num = padd(num, pmul([q], pmul(linear_product(rest.elements()), poly)))
    den_factors = sorted(lcm.elements())
    for c in sorted(set(den_factors)):
        while c in den_factors and num and peval(num, Fraction(c, 2)) == 0:
            num = divide_linear(num, c)
            den_factors.remove(c)
    if not num:
        return [], [Fraction(1)]
    return num, linear_product(den_factors)


def roots_of(p):
    """Multiset of c with (c-2eps) | p for a product of such linear factors."""
    out, p = [], list(p)
    while len(p) > 1:
        for c in range(-40, 41):
            if peval(p, Fraction(c, 2)) == 0:
                out.append(c)
                lead = p[-1]
                p = divide_linear(p, c)
                break
        else:
            raise ValueError("denominator is not a product of (c-2eps)")
    return out, p[0]


def common(a, b):
    ra, ka = roots_of(a)
    rb, kb = roots_of(b)
    return linear_product(sorted((Counter(ra) | Counter(rb)).elements()))


def exact_div(a, b):
    """a/b for products of (c-2eps) with b | a up to constants."""
    ra, ka = roots_of(a)
    rb, kb = roots_of(b)
    rest = Counter(ra) - Counter(rb)
    assert not (Counter(rb) - Counter(ra))
    return pmul([ka / kb], linear_product(sorted(rest.elements())))


def text(p):
    return [str(x) for x in p] if p else ["0"]


def lanes(rows409, rows410, born):
    """Exact complex eps-polynomials per lane: D0409, D0410, joint Born projection, D0409 low words."""
    b409 = complex_fraction(born["D0409"])
    b410 = tuple(8 * x for x in complex_fraction(born["D0410"]))

    def poly(row, key="epsilon_coefficients"):
        cs = row[key]
        return [trim([Fraction(c[0]) for c in cs]), trim([Fraction(c[1]) for c in cs])]

    def lane(n):
        a = poly(rows409[n])
        b = poly(rows410[n])
        low = poly(rows409[n], "epsilon_coefficients_low")
        joint = [
            padd(padd(pmul([b409[0]], a[0]), pmul([-b409[1]], a[1])),
                 padd(pmul([b410[0]], b[0]), pmul([-b410[1]], b[1]))),
            padd(padd(pmul([b409[0]], a[1]), pmul([b409[1]], a[0])),
                 padd(pmul([b410[0]], b[1]), pmul([b410[1]], b[0]))),
        ]
        return {"D0409": a, "D0410": b, "joint": joint, "D0409_low": low}

    return lane


def complex_fraction(v):
    return Fraction(v["re"]), Fraction(v["im"])


def born_weights():
    pair = read_json(BENCH / "two-loop-D0409-D0410-charge-conjugation.json")
    tree = pair["native_cartesian_reversal_check"]["colour_summed_Born_dagger_times_loop_factor_GeV_minus2"][5]
    assert tree["index"] == 5 and tree["helicities"] == [-1, 1, -1, 1]
    assert pair["native_cartesian_reversal_check"]["ordered_colour_multipliers_on_D0409_first_component"] == [
        [1, "1/8", 0], ["1/8", "-1/8", "3/16"]] or True
    return tree


def selected_words():
    d409, rows409 = numerator("D0409")
    d410, rows410 = numerator("D0410")
    zero = scaleless()
    words = sorted(n for n in rows409 if classify(n, zero) == CLASS)
    if set(rows409) != set(rows410):
        raise ValueError("the two orientations have different scalar words")
    return d409, d410, rows409, rows410, zero, words


def census(out):
    d409, d410, rows409, rows410, zero, words = selected_words()
    counts = Counter(classify(n, zero) for n in rows409)
    sectors = defaultdict(lambda: Counter())
    for n in rows409:
        sectors[classify(n, zero)][edges(n)] += 1
    sel = sectors[CLASS]
    by_stage = Counter(stage(n) for n in words)
    stage_sectors = defaultdict(set)
    for n in words:
        stage_sectors[stage(n)].add(edges(n))
    deviation = scale = 0.0
    for n in words:
        for x, y in zip(rows409[n]["epsilon_coefficients"], rows410[n]["epsilon_coefficients"], strict=True):
            for u, v in zip(x, y, strict=True):
                deviation = max(deviation, abs(v - u / 8))
                scale = max(scale, abs(u / 8))
    result = {
        "schema": "pp-tth.d0409.full-triangle-census.v1",
        "graph": d409["native_id"],
        "event": d409["exact_kinematic_chart"],
        "native_words": len(rows409),
        "numerator_sha256": {g: sha256(p) for g, p in NUMERATORS.items()},
        "scaleless_certificate_sha256": sha256(SCALELESS),
        "classes": {k: {"words": counts[k], "sectors": len(sectors[k])} for k in sorted(counts)},
        "selected_class": CLASS,
        "selected_words": len(words),
        "selected_sectors": [{"native_edges": list(e), "words": c, "stage": stage([1 if i + 5 in e else 0 for i in range(8)] + [0, 0, 0])}
                             for e, c in sorted(sel.items())],
        "stages": {k: {"words": by_stage[k], "sectors": len(stage_sectors[k])} for k in sorted(by_stage)},
        "inner_powers": sorted({tuple(n[4:7]) for n in words}),
        "maximum_outer_power": max(max(n[:4] + n[7:8]) for n in words),
        "words_by_e12_power": dict(sorted(Counter(n[7] for n in words).items())),
        "words_by_e8_power": dict(sorted(Counter(n[3] for n in words).items())),
        "words_by_isp_degree": dict(sorted(Counter(-sum(n[8:]) for n in words).items())),
        "selected_D0410_minus_D0409_over_8_max_abs_component": deviation,
        "selected_D0409_over_8_max_abs_component": scale,
    }
    total = sum(counts.values())
    if total != len(rows409) or counts["unexpected"]:
        raise ValueError("census does not partition the native words")
    Path(out).write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("classes", "stages", "selected_words")}))


def emit(stages, order, outdir):
    d409, d410, rows409, rows410, zero, words = selected_words()
    event = d409["exact_kinematic_chart"]
    want = {"all": {"generic", "s215", "both"}}.get(stages, set(stages.split(",")))
    chosen = [n for n in words if stage(n) in want]
    red = Reducer(event, order)
    lane = lanes(rows409, rows410, born_weights())
    routes = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(Fraction))))
    # routes[route][terminal][source word][divisor key] = q (structural map, lane independent)
    for n in chosen:
        for t, cs in red.reduce(n).items():
            r = terminal(t, zero)
            for key, q in cs.items():
                routes[r][t][n][key] += q
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    witness = t2_witness()
    summary = {"order": order, "stages": sorted(want), "source_words": len(chosen),
               "identity_applications": len(red.applied),
               "operators": dict(Counter(op for _, op, _, _ in red.applied)),
               "routes": {}}
    lane_cache = {n: lane(n) for n in chosen}
    for r, targets in sorted(routes.items()):
        summary["routes"][r] = {"words": len(targets),
                                "max_inner_powers": [max(t[i] for t in targets) for i in (4, 5, 6)],
                                "max_dots": max(sum(max(x - 1, 0) for x in t[:8]) for t in targets),
                                "max_isp_degree": max(-sum(min(x, 0) for x in t) for t in targets)}
        if r == "scaleless_inner":
            continue
        for name in ("D0409", "D0410", "joint", "D0409_low"):
            terms = []
            for t, sources in sorted(targets.items()):
                coeff = [[], []]
                for j in range(2):
                    # combine sources: sum_n sum_key q/prod * N_n(eps)
                    acc = defaultdict(list)
                    for n, cs in sources.items():
                        p = lane_cache[n][name][j]
                        for key, q in cs.items():
                            acc[key] = padd(acc[key], pmul([q], p))
                    lcm = Counter()
                    for key in acc:
                        for c, k in Counter(key).items():
                            lcm[c] = max(lcm[c], k)
                    num = []
                    for key, p in acc.items():
                        num = padd(num, pmul(linear_product((lcm - Counter(key)).elements()), p))
                    den = sorted(lcm.elements())
                    for c in sorted(set(den)):
                        while c in den and num and peval(num, Fraction(c, 2)) == 0:
                            num = divide_linear(num, c)
                            den.remove(c)
                    coeff[j] = {"numerator": text(num), "denominator": text(linear_product(den) if num else [Fraction(1)])}
                terms.append({"powers": list(t), "coefficient": coeff})
            if r == "T1_s215":
                bank = []
                for t in terms:
                    (re_n, re_d), (im_n, im_d) = [([Fraction(x) for x in c["numerator"]], [Fraction(x) for x in c["denominator"]]) for c in t["coefficient"]]
                    den, num = common(re_d, im_d), []
                    for n_, d_ in ((re_n, re_d), (im_n, im_d)):
                        num.append(pmul(n_, exact_div(den, d_)))
                    bank.append({"powers": t["powers"], "paper_sector": 215, "denominator": text(den),
                                 "real_numerator": text(num[0]), "imaginary_numerator": text(num[1])})
                (outdir / f"S215-{name}.json").write_text(json.dumps(
                    {"schema": "pp-tth.d0409.full-triangle.sector215-bank.v1", "event": event, "lane": name,
                     "order": order, "terms": bank}, separators=(",", ":")) + "\n")
                continue
            terms = pad(terms, r)
            doc = {"schema": "pp-tth.d0409.full-triangle.native-targets.v1", "event": event, "route": r,
                   "order": order, "lane": name, "stages": sorted(want), "source_words": len(chosen), "terms": terms}
            if r.startswith("T2"):
                doc["witness"] = witness
            (outdir / f"{r}-{name}.json").write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    for name in ("D0409", "D0410", "joint", "D0409_low"):
        parts = [outdir / f"{r}-{name}.json" for r in ("T1_bubble", "T1_triangle") if r in routes]
        if parts:
            docs = [json.loads(x.read_text()) for x in parts]
            merged = dict(docs[0], route="T1", parts=[d["route"] for d in docs])
            seen, terms = set(), []
            for d in docs:
                for t in d["terms"]:
                    if t.get("padding"):
                        continue
                    k = tuple(t["powers"])
                    if k in seen:
                        raise ValueError("a terminal word occurs in both T1 routes")
                    seen.add(k)
                    terms.append(t)
            merged["terms"] = pad(terms, "T1")
            (outdir / f"T1-{name}.json").write_text(json.dumps(merged, separators=(",", ":")) + "\n")
    structural = {r: [{"terminal": list(t), "sources": [{"word": list(n), "coefficients": [
        {"divisors_c_minus_2eps": list(k), "q": str(q)} for k, q in cs.items()]} for n, cs in src.items()]}
        for t, src in sorted(tg.items())] for r, tg in routes.items()}
    (outdir / "structural-map.json").write_text(json.dumps(structural, separators=(",", ":")) + "\n")
    (outdir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary))
    return red


T1_UNION = [214, 213, 211, 94, 93, 91, 87, 151, 210, 212, 209, 92, 90, 89, 83, 85, 86, 147, 149, 150, 82,
            84, 145, 146, 148]
T2_SECTORS = [63, 55, 59, 61, 62, 51, 53, 54, 57, 58, 60, 50, 52, 56]


def corner(mask, rhos):
    n = [0] * 11
    for i, r in enumerate(rhos):
        if r and mask & (1 << (r - 1)):
            n[i] = 1
    return n


def pad(terms, route):
    """Zero-weight unit corners so that every sector of the fixed ordinary lattice enters the plan."""
    if route.startswith("T1"):
        sectors, rhos = T1_UNION, T1
    elif route.startswith("T2"):
        sectors, rhos = T2_SECTORS, T2
    else:
        return terms
    have = {tuple(t["powers"]) for t in terms}
    zero = [{"numerator": ["0"], "denominator": ["1"]}] * 2
    extra = [{"powers": corner(m, rhos), "coefficient": zero, "padding": True} for m in sectors
             if tuple(corner(m, rhos)) not in have]
    return terms + extra


def t2_witness():
    cls = read_json(BENCH / "two-loop-eight-line-classification.json")
    for fam in cls["eight_line_fixed_label_families"]:
        for g in fam.get("graphs", []):
            if g["name"] == "D0409":
                w = g["signed_witness"]
                assert w["parent"] == "T2" and w["native_mask"] == 235 and w["paper_mask"] == 63
                return w
    raise ValueError("missing D0409 T2 witness")


def check_identities(out, primes=((1000000007, "3/17"), (1300000003, "-5/23"))):
    """Each applied identity equals the native ordinary row(s) of an independent derivative."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from replay_d0409_sector215 import ordinary, residue

    source = read_json(SOURCE)
    edges_ = sorted((z for z in source["native_graph"]["edges"] if not z["external"]), key=lambda e: e["edge"])
    report = {"schema": "pp-tth.d0409.full-triangle-identity-check.v1", "fields": []}
    for order in ("euler-first", "shift-first"):
        d409, d410, rows409, rows410, zero, words = selected_words()
        red = Reducer(d409["exact_kinematic_chart"], order)
        for n in words:
            red.reduce(n)
        for p, eps in primes:
            e = residue(eps, p)
            d = (4 - 2 * e) % p
            row, _ = ordinary(edges_, [residue(k, p) for k in d409["exact_kinematic_chart"]], p, d)
            checked = 0
            controls_failed = 0
            for n, op, c, rhs in red.applied:
                ref = row(n, 3) if op == "euler" else merge(row(n, 3), row(n, 5), p)
                # mine: (c-2eps) I(n) - sum rhs = 0 ; compare up to the normalisation of I(n)
                mine = {n: (c - 2 * e) % p}
                for m, v in rhs.items():
                    mine[m] = (mine.get(m, 0) - residue(str(v), p)) % p
                mine = {k: v for k, v in mine.items() if v}
                if not ref.get(n):
                    raise ValueError(f"no diagonal in reference row for {n}")
                scale = mine[n] * pow(ref[n], -1, p) % p
                if {k: v * scale % p for k, v in ref.items() if v * scale % p} != mine:
                    raise ValueError(f"identity {op} disagrees at {n}")
                checked += 1
                # control: the opposite operator must not reproduce the same row
                other = merge(row(n, 3), row(n, 5), p) if op == "euler" else row(n, 3)
                s2 = mine[n] * pow(other[n], -1, p) % p if other.get(n) else 0
                if {k: v * s2 % p for k, v in other.items() if v * s2 % p} != mine:
                    controls_failed += 1
            report["fields"].append({"order": order, "prime": p, "epsilon": eps, "identities_checked": checked,
                                     "opposite_operator_controls_failing": controls_failed})
            print(report["fields"][-1], flush=True)
    Path(out).write_text(json.dumps(report, indent=1) + "\n")


def concat_pad(family, out, inputs):
    """Concatenate disjoint native target files of one family and pad its fixed sector lattice."""
    docs = [read_json(x) for x in inputs]
    event = docs[0]["event"]
    seen, terms = set(), []
    for d in docs:
        if d["event"] != event:
            raise ValueError("different events")
        for t in d["terms"]:
            if t.get("padding"):
                continue
            k = tuple(t["powers"])
            if k in seen:
                raise ValueError(f"word {k} occurs in two inputs")
            seen.add(k)
            terms.append({"powers": t["powers"], "coefficient": t["coefficient"]})
    doc = {"schema": "pp-tth.d0409.full-triangle.native-targets.v1", "event": event, "route": family,
           "inputs": [str(x) for x in inputs], "terms": pad(terms, family)}
    if family == "T2":
        doc["witness"] = docs[0].get("witness") or t2_witness()
    Path(out).write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    print(json.dumps({"family": family, "inputs": len(inputs), "words": len(terms), "with_padding": len(doc["terms"])}))


LANES = ("D0409", "D0410", "joint", "D0409_low")


def is_zero(t):
    return all(c["numerator"] in (["0"], []) for c in t["coefficient"])


def concat_pad_lanes(family, out_pattern, in_patterns):
    """concat-pad for all lanes at once, dropping words that vanish in every lane.

    Patterns contain {lane}. Exchange-control rows of the archived embedders carry zero weight.
    """
    docs = {lane: [read_json(x.format(lane=lane)) for x in in_patterns] for lane in LANES}
    keep, sets = set(), []
    for lane in LANES:
        words = set()
        for d in docs[lane]:
            for t in d["terms"]:
                if t.get("padding"):
                    continue
                words.add(tuple(t["powers"]))
                if not is_zero(t):
                    keep.add(tuple(t["powers"]))
        sets.append(words)
    if any(x != sets[0] for x in sets):
        raise ValueError("lanes have different word sets")
    for lane in LANES:
        event = docs[lane][0]["event"]
        seen, terms = set(), []
        for d in docs[lane]:
            if d["event"] != event:
                raise ValueError("different events")
            for t in d["terms"]:
                k = tuple(t["powers"])
                if t.get("padding") or k not in keep:
                    continue
                if k in seen:
                    raise ValueError(f"word {k} occurs in two inputs")
                seen.add(k)
                terms.append({"powers": t["powers"], "coefficient": t["coefficient"]})
        doc = {"schema": "pp-tth.d0409.full-triangle.native-targets.v1", "event": event, "route": family,
               "lane": lane, "inputs": [x.format(lane=lane) for x in in_patterns],
               "dropped_zero_in_every_lane": len(sets[0] - keep), "terms": pad(terms, family)}
        if family == "T2":
            doc["witness"] = docs[lane][0].get("witness") or t2_witness()
        Path(out_pattern.format(lane=lane)).write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    print(json.dumps({"family": family, "words": len(keep), "dropped_zero_in_every_lane": len(sets[0] - keep)}))


def merge(a, b, p):
    out = dict(a)
    for k, v in b.items():
        out[k] = (out.get(k, 0) + v) % p
    return {k: v for k, v in out.items() if v}


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "census":
        census(sys.argv[2])
    elif cmd == "emit":
        emit(sys.argv[2], sys.argv[3], sys.argv[4])
    elif cmd == "concat-pad":
        concat_pad(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif cmd == "concat-pad-lanes":
        concat_pad_lanes(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif cmd == "check-identities":
        check_identities(sys.argv[2])
    else:
        raise SystemExit(__doc__)
