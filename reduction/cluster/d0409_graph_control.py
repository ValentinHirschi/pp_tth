"""Graph-level control of the complete D0409 light-triangle graph at 500 GeV, helicity 5, colour 0.

The four non-scaleless word classes of D0409 (two faces, e9- and e10-cancelled light bubbles and the
full light triangle) cancel to -3.29+0.16i at finite order against class values of order 1e5. This
script tests where that cancellation comes from, without new reductions or fits.

cut        Convention control (standard library). On the eight-line cut the stored Cartesian numerator
           (k0..k3, l0..l3, mu11, mu12, mu22) must equal the archived three-ISP top-sector polynomial.
           This fixes contravariant components, the native routing and mu_ij = |k~_i.k~_j|.
pointwise  Light-loop integration at fixed Euclidean 4-dim k (mpmath). The l-integral of
           N(k,l)/(l^2 (l+p1)^2 (l+k+p1)^2) is done exactly in D=4-2eps with Feynman parameters and
           D-dimensional tensor averages (mu22 -> -(D-4)/D l^2), once from the Cartesian numerator and
           once per class from the 5,309-word numerator. Both orientations (D0410 in D0409 loops).
masters    Exact canonical weights (Fractions) of every class, rebuilt from the archived Q(eps) fits and
           canonical maps (canonical-only replays in WORK), summed per published master after the
           eleven proven T2->T1 identifications; then contracted with the archived master values.
report     All three; JSON on stdout.

Run: uv run --offline --no-project --with mpmath python -B reduction/cluster/d0409_graph_control.py report WORK
WORK holds ft/, e9b/ and e10/ from reduction/examples/replay_d0409_graph_control.sh.
"""

import argparse
import gzip
import json
import sys
import time
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FX = ROOT / "reduction/fixtures"
BENCH = ROOT / "benchmarks"
CARTESIAN = {
    "D0409": ROOT / "checks/numerator/two-loop-coefficients/03d24d5e579365973675dfdb14728450.jsonl",
}
WORDS = {g: BENCH / f"two-loop-{g}-uncut-scalar-numerator.json.gz" for g in ("D0409", "D0410")}
# Archived event (benchmarks/one-loop-probes.json, ttH_MadLoop.runs[0]); units of mt=173.3 GeV.
MT = "173.3"
MOMENTA_GEV = [
    ["250", "0", "0", "250"],
    ["250", "0", "0", "-250"],
    ["175.234269769833389", "-4.43322667665581527", "-23.7759465758058113", "9.44511341512341573"],
    ["181.811355022263882", "-35.1209105970476330", "-0.0825822378343623598", "42.2964967111916081"],
    ["142.954375207902785", "39.5541372737034393", "23.8585288136401701", "-51.7416101263150097"],
]
METRIC = (1, -1, -1, -1)
HELICITY, COLOUR = 5, 0
# Fixed Euclidean outer momenta with k^2<0 and (k+p1)^2<0 (all l-integrals real-analytic there).
K_POINTS = [
    ["-0.2816", "-0.5425", "0.8905", "0.8029"],
    ["-0.17", "0.0828", "0.8783", "-0.2376"],
    ["-0.0025", "-0.9419", "-0.5566", "-0.1242"],
]
EPSILONS = ["-0.3", "-0.15"]
CLASSES = ("faces", "bubble_e9", "bubble_e10", "triangle", "scaleless")


def read(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        return json.load(f)


def word_class(powers, scaleless):
    """Partition of the D0409 census (faces, scaleless certificate, two bubbles, full triangle)."""
    alive = {5 + i for i in range(8) if powers[i] >= 1}
    if len(alive) == 8 or alive in ({5, 6, 7, 8, 10, 11, 12}, {5, 6, 7, 8, 9, 10, 11}):
        return "faces"
    if tuple(sorted(alive)) in scaleless:
        return "scaleless"
    if 9 not in alive and {10, 11} <= alive:
        return "bubble_e9"
    if 10 not in alive and {9, 11} <= alive:
        return "bubble_e10"
    if {9, 10, 11} <= alive:
        return "triangle"
    raise ValueError(f"unclassified word {powers}")


def scaleless_sectors():
    cert = read(FX / "two-loop-gg-d0409-scaleless-sectors.json")
    return {tuple(c["native_edges"]) for c in cert["scaleless_sector_certificates"]}


def cartesian_records():
    return [json.loads(line) for line in open(CARTESIAN["D0409"])]


# ----------------------------------------------------------------------------------------------
# cut: convention control on the eight-line cut (floats are sufficient for a convention test)


def cut_check():
    mom = [[float(x) / float(MT) for x in m] for m in MOMENTA_GEV]
    p1, p2, t, tb = mom[:4]
    def dot(a, b):
        return sum(METRIC[i] * a[i] * b[i] for i in range(4))

    def solve(rhs):  # 2 x.p_i = rhs_i for p_i in (p1,p2,t,tb)
        a = [[2 * METRIC[i] * p[i] for i in range(4)] + [r] for p, r in zip((p1, p2, t, tb), rhs)]
        for c in range(4):
            piv = max(range(c, 4), key=lambda r: abs(a[r][c]))
            a[c], a[piv] = a[piv], a[c]
            for r in range(4):
                if r != c:
                    f = a[r][c] / a[c][c]
                    a[r] = [x - f * y for x, y in zip(a[r], a[c])]
        return [a[i][4] / a[i][i] for i in range(4)]

    s = dot([a + b for a, b in zip(p1, p2)], [a + b for a, b in zip(p1, p2)])
    q = [a + b - c for a, b, c in zip(p1, p2, tb)]
    rows = read(BENCH / "two-loop-D0409-scalar-requests.json")["rows"]
    recs = cartesian_records()
    out = []
    for z in ([Q(3, 7), Q(-5, 4), Q(9, 8)], [Q(-11, 10), Q(2, 3), Q(-1, 5)], [Q(13, 9), Q(1, 6), Q(-7, 3)]):
        z = [float(x) for x in z]
        # k^2=l^2=k.l=0, 2k.p1=0, (k+p1+p2)^2=0, (k+t)^2=1, (k+q)^2=1, 2l.p1=0, Z fixed.
        k4 = solve([0.0, -s, 0.0, dot(q, q) - 1 - s])
        l4 = solve([0.0] + z)
        x = k4 + l4 + [dot(k4, k4), dot(k4, l4), dot(l4, l4)]
        for eps in (0.0, 0.3):
            ncart = 0j
            for r in recs:
                c = r["epsilon_coefficients"]
                co = sum(complex(c[e][HELICITY][COLOUR]["re"], c[e][HELICITY][COLOUR]["im"]) * eps**e for e in range(3))
                m = 1.0
                for v, pw in zip(x, r["powers"]):
                    m *= v**pw
                ncart += co * m
            nisp = 0j
            for r in rows:
                co = sum(complex(*r["epsilon_coefficients"][e]) * eps**e for e in range(3))
                m = 1.0
                for v, pw in zip(z, r["powers"][8:]):
                    m *= v ** (-pw)
                nisp += co * m
            out.append({"isp": [str(v) for v in z], "epsilon": eps, "relative_difference": abs(ncart - nisp) / abs(nisp)})
    worst = max(o["relative_difference"] for o in out)
    assert worst < 1e-11, worst
    return {"points": out, "max_relative_difference": worst}


# ----------------------------------------------------------------------------------------------
# pointwise: exact light-loop integration at fixed 4-dim k


def pointwise(eps_list=EPSILONS, k_points=K_POINTS):
    import mpmath as mp

    mp.mp.dps = 30
    mom = [[mp.mpf(x) / mp.mpf(MT) for x in m] for m in MOMENTA_GEV]
    p1, p2, t, tb = mom[:4]

    def dot(a, b):
        return sum(METRIC[i] * a[i] * b[i] for i in range(4))

    def pmul(a, b):
        out = defaultdict(lambda: mp.mpc(0))
        for ka, va in a.items():
            for kb, vb in b.items():
                out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
        return out

    one = (0, 0, 0, 0, 0)

    def lin(const, vec, mu=0):  # const + 2 l.vec + mu*mu22 in (l0..l3, mu22)
        d = defaultdict(lambda: mp.mpc(0))
        d[one] += const
        for i in range(4):
            e = [0] * 5
            e[i] = 1
            d[tuple(e)] += 2 * METRIC[i] * vec[i]
        if mu:
            d[(0, 0, 0, 0, 1)] += mu
        return d

    def lsq(vec):  # (l+vec)^2 = l4^2 - mu22 + 2 l.vec + vec^2
        d = lin(dot(vec, vec), vec, -1)
        for i in range(4):
            e = [0] * 5
            e[i] = 2
            d[tuple(e)] += METRIC[i]
        return d

    def triangle(poly, k, eps):
        """int d^Dl/(i pi^{D/2}) poly(l,mu22)/(l^2 (l+p1)^2 (l+k+p1)^2), 4-dim Euclidean k."""
        D = 4 - 2 * eps
        kp1 = [k[i] + p1[i] for i in range(4)]
        X, Y = dot(k, k), dot(kp1, kp1)
        assert X < 0 and Y < 0
        # l = ell - x2 p1 - x3 (k+p1); polynomial in (ell0..3, mu22, x2, x3).
        comps = []
        for i in range(4):
            d = {}
            for idx, val in ((i, mp.mpc(1)), (4, -p1[i]), (5, -kp1[i])):
                e = [0] * 6
                e[idx] = 1
                d[tuple(e)] = val
            comps.append(d)
        cache = {}

        def power(i, n):
            if (i, n) not in cache:
                cache[i, n] = {(0,) * 6: mp.mpc(1)} if n == 0 else pmul(power(i, n - 1), comps[i])
            return cache[i, n]

        avg = defaultdict(lambda: mp.mpc(0))
        for (e0, e1, e2, e3, m), c in poly.items():
            prod = {(0,) * 6: c}
            for i, e in enumerate((e0, e1, e2, e3)):
                if e:
                    prod = pmul(prod, power(i, e))
            for key, v in prod.items():
                l4 = key[:4]
                if any(x % 2 for x in l4):
                    continue
                n = sum(l4) // 2 + m
                w = mp.mpf(1)
                for i, x in enumerate(l4):
                    w *= mp.fac2(x - 1) * METRIC[i] ** (x // 2)
                for j in range(m):
                    w *= -(D - 4 + 2 * j)
                for j in range(n):
                    w /= D + 2 * j
                avg[n, key[4], key[5]] += v * w
        res = mp.mpc(0)
        ucache = {}
        for (n, a2, a3), c in avg.items():
            q = D / 2 + n - 3
            pref = (-1) ** (3 + n) * mp.gamma(n + D / 2) / mp.gamma(D / 2) * mp.gamma(3 - n - D / 2)
            if (a2, q) not in ucache:
                ucache[a2, q] = mp.quad(lambda u, a=a2, e=q: u**a * ((1 - u) * (-Y) + u * (-X)) ** e, [0, 1])
            # x3 = t, (x1,x2) = (1-t)(1-u,u); Delta = t(1-t)[(1-u)(-Y)+u(-X)]
            res += c * pref * mp.beta(a3 + q + 1, a2 + q + 2) * ucache[a2, q]
        return res, X, Y

    recs = cartesian_records()
    words = {g: read(WORDS[g])["rows"] for g in WORDS}
    scaleless = scaleless_sectors()
    klass = {g: [word_class(w["powers"], scaleless) for w in words[g]] for g in words}

    def cartesian_poly(k, eps):
        out = defaultdict(lambda: mp.mpc(0))
        for r in recs:
            pw = r["powers"]
            if pw[8] or pw[9]:  # mu11, mu12 vanish for 4-dim k
                continue
            c = r["epsilon_coefficients"]
            co = [mp.mpc(c[e][HELICITY][COLOUR]["re"], c[e][HELICITY][COLOUR]["im"]) for e in range(3)]
            v = co[0] + eps * (co[1] + eps * co[2])
            for i in range(4):
                v *= k[i] ** pw[i]
            out[tuple(pw[4:8]) + (pw[10],)] += v
        return out

    def class_polys(g, k, eps):
        kp1 = [k[i] + p1[i] for i in range(4)]
        q1 = [p1[i] + p2[i] - tb[i] for i in range(4)]
        outer = {
            0: dot([-k[i] - q1[i] for i in range(4)], [-k[i] - q1[i] for i in range(4)]) - 1,
            1: dot([k[i] + t[i] for i in range(4)], [k[i] + t[i] for i in range(4)]) - 1,
            2: dot([k[i] + p1[i] + p2[i] for i in range(4)], [k[i] + p1[i] + p2[i] for i in range(4)]),
            3: dot(k, k),
            7: dot(kp1, kp1),
        }
        # D0410 words are stored in D0409 loops; X,Y,Z = -2 l_native.p = 2 l.p in both.
        inner = {4: lsq([0, 0, 0, 0]), 5: lsq(p1), 6: lsq(kp1)}
        isp = [lin(0, p2), lin(0, t), lin(0, tb)]
        cache = {}

        def power(key, base, n):
            if (key, n) not in cache:
                cache[key, n] = {one: mp.mpc(1)} if n == 0 else pmul(power(key, base, n - 1), base)
            return cache[key, n]

        polys = {c: defaultdict(lambda: mp.mpc(0)) for c in CLASSES}
        for w, cl in zip(words[g], klass[g]):
            p, c = w["powers"], w["epsilon_coefficients"]
            co = mp.mpc(*c[0]) + eps * mp.mpc(*c[1]) + eps**2 * mp.mpc(*c[2])
            for i, v in outer.items():
                co *= v ** (1 - p[i])
            poly = {one: co}
            for i, base in inner.items():
                if 1 - p[i]:
                    poly = pmul(poly, power(("D", i), base, 1 - p[i]))
            for j in range(3):
                if p[8 + j]:
                    poly = pmul(poly, power(("Z", j), isp[j], -p[8 + j]))
            for key, v in poly.items():
                polys[cl][key] += v
        return polys

    def s(z):
        return [mp.nstr(z.real, 16), mp.nstr(z.imag, 16)]

    out = []
    t0 = time.perf_counter()
    for eps_s in eps_list:
        eps = mp.mpf(eps_s)
        for k_s in k_points:
            k = [mp.mpf(x) for x in k_s]
            full, X, Y = triangle(cartesian_poly(k, eps), k, eps)
            row = {"epsilon": eps_s, "k": k_s, "X": mp.nstr(X, 16), "Y": mp.nstr(Y, 16), "G_cartesian_D0409": s(full)}
            per = {}
            for g in ("D0409", "D0410"):
                vals = {c: triangle(p, k, eps)[0] for c, p in class_polys(g, k, eps).items()}
                per[g] = vals
                row[f"G_classes_{g}"] = {c: s(v) for c, v in vals.items()}
                row[f"G_sum_{g}"] = s(sum(vals.values()))
            tot = sum(per["D0409"].values())
            row["words_minus_cartesian_relative"] = float(abs(tot - full) / abs(full))
            row["class_over_graph"] = {c: float(abs(per["D0409"][c]) / abs(full)) for c in CLASSES}
            row["eight_D0410_minus_D0409_relative"] = {
                c: float(abs(8 * per["D0410"][c] - per["D0409"][c]) / abs(per["D0409"][c])) for c in CLASSES
            }
            row["eight_D0410_minus_D0409_relative"]["graph"] = float(abs(8 * sum(per["D0410"].values()) - tot) / abs(tot))
            assert row["words_minus_cartesian_relative"] < 1e-9, row
            out.append(row)
    seconds = time.perf_counter() - t0
    return {
        "measure": "d^Dl/(i pi^{D/2}), D=4-2eps; D_s = D in the stored numerator; mt=1; k purely four-dimensional",
        "points": out,
        "min_class_over_graph_excluding_scaleless": min(
            v for r in out for c, v in r["class_over_graph"].items() if c != "scaleless"
        ),
        "max_class_over_graph": max(v for r in out for v in r["class_over_graph"].values()),
        "max_words_minus_cartesian_relative": max(r["words_minus_cartesian_relative"] for r in out),
        "max_orientation_relative": max(v for r in out for v in r["eight_D0410_minus_D0409_relative"].values()),
        "seconds": seconds,
    }


def numerator_scales():
    """Size of the word basis against the Cartesian basis (no integration)."""
    words = read(WORDS["D0409"])["rows"]
    cart_max = max(
        abs(complex(r["epsilon_coefficients"][0][HELICITY][COLOUR]["re"], r["epsilon_coefficients"][0][HELICITY][COLOUR]["im"]))
        for r in cartesian_records()
    )
    by_degree = defaultdict(float)
    for w in words:
        deg = sum(max(0, 1 - p) for p in w["powers"][:8]) + sum(-p for p in w["powers"][8:])
        by_degree[deg] = max(by_degree[deg], abs(complex(*w["epsilon_coefficients"][0])))
    mom = [[float(x) / float(MT) for x in m] for m in MOMENTA_GEV]
    a = [[2 * METRIC[i] * p[i] for i in range(4)] for p in mom[:4]]
    m = [r[:] for r in a]
    det = 1.0
    for c in range(4):
        piv = max(range(c, 4), key=lambda r: abs(m[r][c]))
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            det = -det
        det *= m[c][c]
        for r in range(c + 1, 4):
            f = m[r][c] / m[c][c]
            m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    p12 = [x + y for x, y in zip(mom[0], mom[1])]
    s = sum(METRIC[i] * p12[i] ** 2 for i in range(4))
    gram = [[2 * sum(METRIC[i] * p[i] * q[i] for i in range(4)) for q in mom[:4]] for p in mom[:4]]
    g = [r[:] for r in gram]
    gdet = 1.0
    for c in range(4):
        piv = max(range(c, 4), key=lambda r: abs(g[r][c]))
        if piv != c:
            g[c], g[piv] = g[piv], g[c]
            gdet = -gdet
        gdet *= g[c][c]
        for r in range(c + 1, 4):
            f = g[r][c] / g[c][c]
            g[r] = [x - f * y for x, y in zip(g[r], g[c])]
    return {
        "cartesian_max_abs_coefficient_eps0": cart_max,
        "word_max_abs_coefficient_eps0_by_numerator_degree": {str(k): v for k, v in sorted(by_degree.items())},
        "chart_matrix_2p_i_mu_determinant": det,
        "s_over_mt2": s,
        "gram_det_2pi_pj_over_s4": gdet / s**4,
    }


# ----------------------------------------------------------------------------------------------
# masters: exact canonical weights summed over the four classes


def t2_taylor(c):
    n, d = ([Q(x) for x in c[k]] for k in ("numerator", "denominator"))
    if not any(n):
        return {}
    ni = next(i for i, x in enumerate(n) if x)
    di = next(i for i, x in enumerate(d) if x)
    first = ni - di
    out = {}
    for k in range(first, 1):
        i = di + k
        rhs = n[i] if i < len(n) else Q(0)
        for j in range(1, min(k - first + 1, len(d) - di)):
            rhs -= d[di + j] * out.get(k - j, 0)
        out[k] = rhs / d[di]
    return out


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1])


def t2_weights(canon):
    w = defaultdict(lambda: [Q(0), Q(0)])
    for r in canon["canonical"]:
        label = r["divide_by"]
        a, b = map(Q, canon["root_values"][label]) if label != "one" else (Q(1), Q(0))
        inv = (a / (a * a + b * b), -b / (a * a + b * b))
        re, im = map(t2_taylor, r["coefficient"])
        for p in re.keys() | im.keys():
            z = cmul(inv, (re.get(p, Q(0)), im.get(p, Q(0))))
            w[r["T2_row"], p][0] += z[0]
            w[r["T2_row"], p][1] += z[1]
    return w


def dec(x, digits=25):
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def masters(work):
    sys.path.insert(0, str(HERE))
    from d0409_shared_master_errors import MAP, CanonicalWeights, daughter_weights

    work = Path(work)
    matched = read(BENCH / "two-loop-D0409-matched-masters.json")
    target_roots = {t["master"]: (Q(t["root_re"]), Q(t["root_im"])) for t in matched["six_line_targets"]}
    roots = {r["root"]: (Q(r["re"]), Q(r["im"])) for r in read(BENCH / "two-loop-D0409-subsector-roots.json")["roots"]}
    roots.update(one=(Q(1), Q(0)), sqrtC2=target_roots[78])

    def t1(fit, phys, up95=(), up215=()):
        cw = CanonicalWeights()
        cw.add_fit(fit["terms"], phys[MAP], roots)
        cw.add_upper(list(up95), list(up215), target_roots)
        return cw.cells

    lane = "D0409"
    classes = {}
    classes["face_e12", "T1"] = daughter_weights(matched, None)["affine"]
    e9o = read(FX / "two-loop-gg-d0409-complete-e9-ordinary.json.gz")
    w = t2_weights(e9o["pinned_canonical"])
    for k, v in t2_weights(e9o["difference_canonical"]).items():
        w[k][0] += v[0]
        w[k][1] += v[1]
    classes["face_e9", "T2"] = w
    classes["bubble_e9", "T2"] = t2_weights(read(work / f"e9b/canonical-{lane}.json"))
    classes["bubble_e10", "T1"] = t1(
        read(work / f"e10/archive/fit-{lane}.json"),
        read(work / f"e10/physical-{lane}-all.json"),
        read(work / f"e10/{lane}/source/all-paper95.json")["canonical_terms"],
    )
    for st in ("generic", "s215", "both-euler"):
        up215 = read(work / f"ft/s215/w215-{lane}.json")["terms"] if st == "s215" else ()
        classes[f"triangle_{st}", "T1"] = t1(
            read(work / f"ft/{st}/fit-T1-{lane}.json"), read(work / f"ft/{st}/physical-T1-{lane}.json"), (), up215
        )
        classes[f"triangle_{st}", "T2"] = t2_weights(read(work / f"ft/{st}/canonical-T2-{lane}.json"))

    t1m = {(r["published_row"], c["weight"]): (Q(c["re"]), Q(c["im"])) for r in matched["canonical"] for c in r["coefficients"]}
    t2t = read(BENCH / "two-loop-D0409-T2-matched-masters.json")
    t2m = {(r["published_row"], c["weight"]): (Q(c["re"]), Q(c["im"])) for r in t2t["canonical"] for c in r["coefficients"]}
    pairs = read(FX / "two-loop-gg-d0409-e9-physical-checks.json")["separate_T1_vs_T2_physical_transport"]["canonical_pairs"]
    match = {p["T2"]: p["T1"] for p in pairs}

    def master(key, weight):
        fam, row = key
        return (t1m if fam == "T1" else t2m).get((row, weight))

    def unify(fam, row):
        return ("T1", row) if fam == "T1" else (("T1", match[row]) if row in match else ("T2", row))

    def value(cells, fam, k):
        tot = (Q(0), Q(0))
        for (row, p), c in cells.items():
            if p > k or not any(c):
                continue
            m = master((fam, row), k - p)
            if m is None:
                raise KeyError((fam, row, k - p))
            z = cmul(tuple(c), m)
            tot = (tot[0] + z[0], tot[1] + z[1])
        return tot

    orders = (-4, -3, -2, -1, 0)
    per_class = {}
    family_total = {"T1": {k: (Q(0), Q(0)) for k in orders}, "T2": {k: (Q(0), Q(0)) for k in orders}}
    for (cl, fam), cells in classes.items():
        per_class[f"{cl}:{fam}"] = {}
        for k in orders:
            v = value(cells, fam, k)
            per_class[f"{cl}:{fam}"][str(k)] = [dec(v[0], 20), dec(v[1], 20)]
            f = family_total[fam][k]
            family_total[fam][k] = (f[0] + v[0], f[1] + v[1])

    total = defaultdict(lambda: [Q(0), Q(0)])
    largest = defaultdict(lambda: Q(0))
    for (cl, fam), cells in classes.items():
        for (row, p), c in cells.items():
            key = unify(fam, row)
            total[key, p][0] += c[0]
            total[key, p][1] += c[1]
            largest[key, p] = max(largest[key, p], abs(c[0]) + abs(c[1]))

    def graph(k, which=None):
        tot = (Q(0), Q(0))
        per = defaultdict(lambda: (Q(0), Q(0)))
        for (key, p), c in total.items():
            if p > k or (which is not None and p != which):
                continue
            m = master(key, k - p)
            if m is None:
                continue
            z = cmul(tuple(c), m)
            tot = (tot[0] + z[0], tot[1] + z[1])
            per[key] = (per[key][0] + z[0], per[key][1] + z[1])
        return tot, per

    laurent, per_master = [], {}
    for k in orders:
        tot, per = graph(k)
        laurent.append({"epsilon": k, "total": [dec(tot[0]), dec(tot[1])]})
        mags = sorted(((abs(complex(float(z[0]), float(z[1]))), key) for key, z in per.items()), reverse=True)
        laurent[-1]["largest_master_contribution"] = mags[0][0]
        laurent[-1]["sum_abs_master_contributions"] = sum(m for m, _ in mags)
        laurent[-1]["masters_contributing"] = len(mags)
        if k in (-3, 0):
            per_master[str(k)] = [
                {"master": f"{key[0]}[{key[1]}]", "value": [dec(per[key][0], 12), dec(per[key][1], 12)]} for _, key in mags
            ]
    # eps^-3 uses only weight-0 (rational) and, through the noise-level eps^-4 weights, weight-1 masters.
    lead, _ = graph(-3, which=-3)
    sub, _ = graph(-3, which=-4)
    ratios = []
    for (key, p), c in sorted(total.items()):
        if largest[key, p] > Q(1, 10**6):
            ratios.append(float((abs(c[0]) + abs(c[1])) / largest[key, p]))
    return {
        "lane": lane,
        "classes_reproduced": per_class,
        "family_totals": {
            f: {str(k): [dec(v[0], 20), dec(v[1], 20)] for k, v in tot.items()} for f, tot in family_total.items()
        },
        "graph_laurent_from_summed_weights": laurent,
        "eps_minus3_split": {
            "weights_eps^-3_times_weight0_masters": [dec(lead[0]), dec(lead[1])],
            "weights_eps^-4_times_weight1_masters": [dec(sub[0]), dec(sub[1])],
            "weight0_master_values": "rational constants of the published canonical bases (no transport enters)",
        },
        "summed_weight_over_largest_class_weight": {
            "cells": len(ratios),
            "min": min(ratios),
            "median": sorted(ratios)[len(ratios) // 2],
            "max": max(ratios),
        },
        "masters": len({k for k, _ in total}),
        "per_master_contributions": per_master,
        "T2_to_T1_identifications": match,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("cut", "pointwise", "masters", "report"))
    ap.add_argument("work", nargs="?")
    a = ap.parse_args()
    out = {"schema": "pp-tth.d0409.graph-control.v1", "graph": "D0409+D0410", "helicity": HELICITY, "ordered_colour": COLOUR}
    if a.mode in ("cut", "report"):
        out["cut_convention_check"] = cut_check()
    if a.mode in ("pointwise", "report"):
        out["numerator_scales"] = numerator_scales()
        out["light_loop_pointwise"] = pointwise()
    if a.mode in ("masters", "report"):
        if not a.work:
            ap.error("masters needs WORK")
        out["master_level"] = masters(a.work)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
