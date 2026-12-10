"""Signed physical contraction of all native mask-220 words onto transported T1 masters.

Inputs are the three-graph weights (sector220_weights.py), the manifest
(sector220_basis.py) and the RustRed table in the literal basis
(examples/sector220_table.rs).  For each graph column

    S(eps) = sum_w c_w(eps) I_w,   I_w = sum_i R_wi(eps) den_i(eps) eps^(-a_i) g_i(eps) / r_i,

with g_i the transported canonical T1 row (weights 0..4) and r_i its published
root on the principal sheet.  The kernels A_i = sum_w c_w K_wi are exact Laurent
series over Q; they are contracted with both boundary transports and compared
with an independent complex-regulator contour of the unexpanded functions.
The two corners already integrated in NONPLANAR_FIVE_LINE_T1.md are reported
separately and excluded from the new subtotal.
"""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from sector220_basis import ROOT, ROOTS, crossed
from sector220_weights import parts

ORDERS = tuple(range(-4, 1))
TRANSPORTS = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}
GRAPHS = ("D0496", "D0937", "D0939")  # H11 layout of sector220_weights.py; replaced for the 36-column layout
CONTOUR = GRAPHS
H11 = {"n_l^0": "D0496", "n_l^1": "D0937"}
CORNERS = ((0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0), (0, 0, 1, 1, 2, 0, 1, 1, 0, 0, 0))


def laurent(num, den, upto):
    """(low, [coefficients low..upto]) of num/den, ascending Fraction lists."""
    if not any(num):
        return 0, []
    a = next(i for i, x in enumerate(num) if x)
    b = next(i for i, x in enumerate(den) if x)
    n, d = num[a:], den[b:]
    low = a - b
    out = []
    for i in range(max(0, upto - low + 1)):
        v = (n[i] if i < len(n) else 0) - sum(d[j] * out[i - j] for j in range(1, min(len(d), i + 1)))
        out.append(Q(v) / d[0])
    return low, out


def series_mul(x, y, upto):
    (lx, cx), (ly, cy) = x, y
    if not cx or not cy:
        return 0, []
    low = lx + ly
    out = [Q(0)] * max(0, upto - low + 1)
    for i, a in enumerate(cx):
        if not a:
            continue
        for j, b in enumerate(cy):
            k = i + j
            if k >= len(out):
                break
            out[k] += a * b
    return low, out


def series_add(acc, x):
    lx, cx = x
    for i, v in enumerate(cx):
        if v:
            acc[lx + i] = acc.get(lx + i, 0) + v


def load_table(table, manifest):
    rows = [b["row"] for b in manifest["basis"]]
    if table["T1_rows"] != rows:
        raise ValueError("table and manifest bases differ")
    norm = {}
    for b in manifest["basis"]:
        n = b["normalization"]
        norm[b["row"]] = (n["epsilon_power"], [Q(x) for x in n["denominator"]], b["root"])
    kernels = {}
    for t in table["targets"]:
        w = tuple(t["word"])
        entry = {}
        for term in t["terms"]:
            f = term["function"]
            power, den, _ = norm[term["T1_row"]]
            num = [Q(x) for x in f["numerator"]]
            # K = R * den_i * eps^(-a_i)
            num = [Q(0)] * 0 + num
            prod = [Q(0)] * (len(num) + len(den) - 1)
            for i, x in enumerate(num):
                for j, y in enumerate(den):
                    prod[i + j] += x * y
            dd = [Q(0)] * power + [Q(x) for x in f["denominator"]]
            entry[term["T1_row"]] = (prod, dd)
        kernels[w] = entry
    return kernels, norm


def check_corners(kernels, chart):
    """The two literal corners must reduce to their own rows with the published normalizations."""
    kin = crossed([Q(x) for x in chart])
    expected = {
        CORNERS[0]: (47, kin["qsq"] + kin["v12"] + kin["v15"] - kin["v34"], 4),
        CORNERS[1]: (48, (kin["qsq"] + kin["v12"]) * kin["v15"], 3),
    }
    for w, (row, c, power) in expected.items():
        k = kernels[w]
        if list(k) != [row]:
            raise ValueError(f"corner {w} is not a single literal row")
        num, den = k[row]
        low, s = laurent(num, den, 4)
        if (low, s[: 4 - low + 1]) != (-power, [1 / c] + [Q(0)] * (4 + power)):
            raise ValueError(f"corner {w} has the wrong normalization")
    return 2


def kernels_for_graphs(weights, kernels, upto=0):
    """Exact complex Laurent kernels A[graph][row] = {order: (Re, Im)} for a word subset."""
    factors = weights["epsilon_factors_constant_then_linear"]
    out = {}
    for sel_name, select in (("new", lambda w: w not in CORNERS), ("corners", lambda w: w in CORNERS)):
        acc = {g: {} for g in GRAPHS}
        for row in weights["rows"]:
            w = tuple(row[0])
            if not select(w):
                continue
            comps = parts(row, factors)
            ks = kernels[w]
            kser = {}
            for r, (num, den) in ks.items():
                kser[r] = laurent(num, den, upto + 2)  # weights have at most a simple pole
            for gi, g in enumerate(GRAPHS):
                for part in (0, 1):
                    num, den = comps[2 * gi + part]
                    if not any(num):
                        continue
                    cs = None
                    for r, (kl, kc) in kser.items():
                        if not kc:
                            continue
                        need = upto - kl
                        if cs is None or cs[0] + len(cs[1]) - 1 < need:
                            cs = laurent(num, den, need)
                        prod = series_mul(cs, (kl, kc), upto)
                        dest = acc[g].setdefault(r, ({}, {}))[part]
                        series_add(dest, prod)
        out[sel_name] = acc
    return out


def roots_at(chart):
    kin = crossed([Q(x) for x in chart])
    vals = {}
    env = {k: v for k, v in kin.items()}
    for name, rad in ROOTS.items():
        x = eval(rad.replace("^", "**"), {"__builtins__": {}}, env)  # noqa: S307 - literal published radicand
        vals[name] = (x, mp.sqrt(mp.mpf(x.numerator) / x.denominator) if x >= 0 else mp.mpc(0, mp.sqrt(mp.mpf(-x.numerator) / x.denominator)))
    return vals


def masters(transport, rows):
    canon = {c["published_row"]: c["coefficients"] for c in transport["canonical"]}
    out = {}
    for r in rows:
        data = canon[r]
        if [x["weight"] for x in data] != list(range(5)):
            raise ValueError("missing canonical weight")
        out[r] = {
            "s4": ([mp.mpc(x["re"], x["im"]) for x in data], [mp.mpf(x["primary_error"]) for x in data]),
            "s0": ([mp.mpc(x["alternate_re"], x["alternate_im"]) for x in data], [mp.mpf(x["alternate_error"]) for x in data]),
        }
    return out


def number(x):
    return mp.mpf(x.numerator) / x.denominator


def contract(A, norm, roots, master):
    """Contract exact kernels with weights 0..4; list every term that needs a higher weight."""
    result = {}
    for g, rows in A.items():
        rec = {}
        missing = {}
        for r, (re, im) in rows.items():
            for k_order in {n for n in set(re) | set(im) if re.get(n, 0) or im.get(n, 0)}:
                for N in ORDERS:
                    k = N - k_order
                    if k > 4:
                        missing.setdefault(N, []).append(
                            {"T1_row": r, "canonical_weight": k,
                             "coefficient_of_g_over_root": [str(Q(re.get(k_order, 0))), str(Q(im.get(k_order, 0)))]})
        for src in ("s4", "s0"):
            tot = [mp.mpc(0) for _ in ORDERS]
            err = [mp.mpf(0) for _ in ORDERS]
            for r, (re, im) in rows.items():
                root = norm[r][2]
                rv = roots[root][1] if root else mp.mpf(1)
                z, s = master[r][src]
                for j, n in enumerate(ORDERS):
                    for k in range(5):
                        a = mp.mpc(number(Q(re.get(n - k, 0))), number(Q(im.get(n - k, 0))))
                        if a:
                            tot[j] += a * z[k] / rv
                            err[j] += abs(a) * s[k] / abs(rv)
            rec[src] = (tot, err)
        rec["missing"] = missing
        rec["cancelled_orders_below_minus4"] = sorted(
            {(r, n) for r, (re, im) in rows.items() for n in set(re) | set(im)
             if n < -4 and not re.get(n, 0) and not im.get(n, 0)})
        result[g] = rec
    return result


def exact_kernels(A):
    return {sel: {g: {str(r): {str(n): [str(Q(re.get(n, 0))), str(Q(im.get(n, 0)))] for n in sorted(set(re) | set(im))
                                if re.get(n, 0) or im.get(n, 0)}
                      for r, (re, im) in rows.items()} for g, rows in per.items()} for sel, per in A.items()}


def earlier_corner_route(transport):
    """The two sector-220 rows of NONPLANAR_FIVE_LINE_T1.md through the earlier direct mapping code."""
    import evaluate_shared_five_masters as old
    from shared_triangle_chain import read_gzip

    archive, _ = read_gzip(ROOT / "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz")
    _, rows = old.kernels(transport)
    rows = [r for r in rows if r[0] in CORNERS]
    if len(rows) != 2:
        raise ValueError("expected the two sector-220 corners")
    direct = old.base_weights(archive, set(CORNERS))
    return old.signed(archive, rows, direct)


def pair(z):
    return [mp.nstr(z.real, 30), mp.nstr(z.imag, 30)]


def contour(weights, kernels, norm, roots, master, src, select, radius=mp.mpf("0.0003"), nodes=32):
    """Independent route: evaluate the unexpanded rational functions on a regulator circle."""
    factors = weights["epsilon_factors_constant_then_linear"]
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.29")) / nodes) for j in range(nodes)]
    vals = {g: [mp.mpc(0)] * nodes for g in CONTOUR}
    chosen = [(GRAPHS.index(g), g) for g in CONTOUR]

    def ev(p, e):
        r = mp.mpc(0)
        for c in reversed(p):
            r = r * e + c
        return r

    for row in weights["rows"]:
        w = tuple(row[0])
        if not select(w):
            continue
        comps = [([number(Q(c)) for c in n], [number(Q(c)) for c in d]) for n, d in parts(row, factors)]
        ks = []
        for r, (num, den) in kernels[w].items():
            root = norm[r][2]
            ks.append(([number(Q(c)) for c in num], [number(Q(c)) for c in den],
                       roots[root][1] if root else 1, master[r][src][0]))
        for j, ph in enumerate(phases):
            e = radius * ph
            iw = mp.mpc(0)
            for num, den, rv, z in ks:
                iw += ev(num, e) / ev(den, e) * sum(z[k] * e**k for k in range(5)) / rv
            for gi, g in chosen:
                c = mp.mpc(*(ev(n, e) / ev(d, e) if any(n) else 0 for n, d in comps[2 * gi : 2 * gi + 2]))
                vals[g][j] += c * iw
    out = {}
    for g in CONTOUR:
        out[g] = [sum(v * p ** (-n) for v, p in zip(vals[g], phases)) / nodes / radius**n for n in ORDERS]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("weights", type=Path)
    ap.add_argument("manifest", type=Path)
    ap.add_argument("table", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--contour-nodes", type=int, default=32)
    a = ap.parse_args()
    mp.mp.dps = 110
    t0 = perf_counter()
    wraw = gzip.decompress(a.weights.read_bytes())
    weights = json.loads(wraw)
    global GRAPHS, CONTOUR, H11
    if "factors" in weights:  # common 36-column layout (sector220_weights36.py)
        from sector213_release_weights import COLUMNS

        if len(weights["rows"][0]) != 2 + len(COLUMNS):
            raise ValueError("unexpected column count")
        GRAPHS = tuple(COLUMNS)
        CONTOUR = ("D0937_helicity_11", "D0937_Born", "D0496_helicity_11", "D0496_Born", "n_l^0_D0496_H11", "n_l^1_D0937_H11")
        H11 = {"n_l^0": "n_l^0_D0496_H11", "n_l^1": "n_l^1_D0937_H11"}
        weights["epsilon_factors_constant_then_linear"] = weights["factors"]
    manifest = json.loads(a.manifest.read_text())
    traw = a.table.read_bytes()
    table = json.loads(traw)
    kernels, norm = load_table(table, manifest)
    sector_words = {tuple(r[0]) for r in weights["rows"]}
    outside = sorted(set(kernels) - sector_words)  # e.g. direct-only words absent from the H11-chain layout
    kernels = {w: k for w, k in kernels.items() if w in sector_words}
    if not set(kernels) <= sector_words or not set(CORNERS) <= set(kernels):
        raise ValueError("table words are not mask-220 words with both corners")
    open_words = sorted(sector_words - set(kernels))
    weights = dict(weights, rows=[r for r in weights["rows"] if tuple(r[0]) in kernels])
    corners = check_corners(kernels, weights["chart"])
    t1 = perf_counter()
    A = kernels_for_graphs(weights, kernels)
    t2 = perf_counter()
    transport = json.loads(TRANSPORTS["500_GeV"].read_text())
    if transport["native_event"]["coordinates"] != weights["chart"]:
        raise ValueError("transport and weights at different events")
    roots = roots_at(weights["chart"])
    master = masters(transport, list(norm))
    t3 = perf_counter()
    results = {k: contract(v, norm, roots, master) for k, v in A.items()}
    t4 = perf_counter()
    gaps = {}
    for sel_name, select in (("new", lambda w: w not in CORNERS), ("corners", lambda w: w in CORNERS)):
        cont = contour(weights, kernels, norm, roots, master, "s4", select, nodes=a.contour_nodes)
        for g in CONTOUR:
            exact = results[sel_name][g]["s4"][0]
            gaps[f"{sel_name}:{g}"] = max(abs(x - y) / max(1, abs(x)) for x, y in zip(exact, cont[g]))
    earlier = earlier_corner_route(transport)
    corner_gap = 0
    for flavour, g in H11.items():
        for src in ("s4", "s0"):
            ref = [mp.mpc(*map(mp.mpf, z)) for z in earlier[flavour][src]["recombined"]]
            mine = results["corners"][g][src][0]
            corner_gap = max(corner_gap, *(abs(x - y) / max(1, abs(y)) for x, y in zip(mine, ref)))
    if corner_gap > mp.mpf("1e-30"):
        raise ValueError(f"corner control disagrees with the earlier direct mapping: {corner_gap}")
    t5 = perf_counter()
    if max(gaps.values()) > mp.mpf("1e-40"):
        raise ValueError(f"regulator contour disagrees: {gaps}")
    out = {"schema": "ttH-sector220-signed-v1",
           # The word count is taken from the input; it was a stale literal "542" before 2026-12-10.
           "scope": f"Native mask 220 (T1 sector 118): the {len(kernels)} five-line words of the input table that carry weights in this column layout (including the two corners), after the shared 8/7/6-line ordinary chain, reduced onto 13 literal T1 masters; 500 GeV event, bare, unit couplings, one massive top, mt^2=mu^2=1, d^Dk/(i pi^(D/2)) per loop without exp(gamma_E eps). 'new' excludes the two corners integrated in NONPLANAR_FIVE_LINE_T1.md; 'corners' reproduces them.",
           "orders": ORDERS, "columns": list(GRAPHS), "contour_columns": list(CONTOUR),
           "weights_logical_sha256": hashlib.sha256(wraw).hexdigest(),
           "table_sha256": hashlib.sha256(traw).hexdigest(),
           "transport_sha256": hashlib.sha256(TRANSPORTS["500_GeV"].read_bytes()).hexdigest(),
           "roots": {k: {"radicand": str(v[0]), "value": pair(mp.mpc(v[1]))} for k, v in roots.items()},
           "corner_normalizations_checked": corners,
           "class": manifest.get("class"),
           "words_integrated_including_corners": len(kernels),
           "open_words_with_weights_retained_in_input": len(open_words),
           "table_words_without_weights_in_this_layout": len(outside),
           "corner_control_vs_earlier_direct_mapping_max_scaled_difference": None,
           "contour_max_scaled_difference": {k: mp.nstr(v, 5) for k, v in gaps.items()}}
    res = {}
    for sel_name, per in results.items():
        res[sel_name] = {}
        for g, rec in per.items():
            (t4s, e4), (t0s, e0) = rec["s4"], rec["s0"]
            diff = [abs(x - y) for x, y in zip(t4s, t0s)]
            if any(d > x + y + mp.mpf("1e-60") * max(1, abs(v)) for d, x, y, v in zip(diff, e4, e0, t4s)):
                raise ValueError(f"boundary transports disagree beyond their errors for {g}")
            res[sel_name][g] = {"s4": list(map(pair, t4s)), "s0": list(map(pair, t0s)),
                                "complete_orders": [n for n in ORDERS if n not in rec["missing"]],
                                "exactly_cancelled_kernel_orders_below_minus4": [[r, n] for r, n in rec["cancelled_orders_below_minus4"]],
                                "terms_needing_canonical_weight_above_four": {str(n): v for n, v in sorted(rec["missing"].items())},
                                "propagated_error_L1_s4": [mp.nstr(x, 6) for x in e4],
                                "absolute_boundary_difference": [mp.nstr(x, 6) for x in diff]}
        if "D0939" in res[sel_name]:
            s = [mp.mpc(*map(mp.mpf, a)) + mp.mpc(*map(mp.mpf, b)) for a, b in zip(res[sel_name]["D0937"]["s4"], res[sel_name]["D0939"]["s4"])]
            res[sel_name]["D0937+D0939"] = {"s4": list(map(pair, s))}
        for born, mt_key in (("D0937_Born", "mt_GeV"), ("D0496_Born", "mt_GeV_D0496")):
            if born in res[sel_name] and len(res[sel_name][born]["complete_orders"]) == len(ORDERS):
                from project_undotted_daughters import interference

                series = [[mp.mpf(x), mp.mpf(y)] for x, y in res[sel_name][born]["s4"]]
                res[sel_name][born]["born_interference"] = interference(series, weights[mt_key])
    out["signed"] = res
    out["corner_control_vs_earlier_direct_mapping_max_scaled_difference"] = mp.nstr(corner_gap, 5)
    out["timings"] = {"load_table_and_check_corners_seconds": t1 - t0,
                      "exact_kernel_series_and_signed_weights_seconds": t2 - t1,
                      "master_point_values_and_roots_seconds": t3 - t2,
                      "contract_both_transports_seconds": t4 - t3,
                      "independent_contour_and_corner_control_seconds": t5 - t4}
    a.output.write_text(json.dumps(out, indent=1) + "\n")
    kraw = (json.dumps({"schema": "ttH-sector220-exact-master-kernels-v1",
                        "definition": "S_graph(eps) = sum_row sum_n K[row][n] eps^n g_row(eps)/root_row, g_row the canonical T1 row (published normalization), K=[Re,Im] of the complex graph column; 'new' excludes the two earlier corners",
                        "weights_logical_sha256": out["weights_logical_sha256"], "table_sha256": out["table_sha256"],
                        "kernels": exact_kernels(A)}, separators=(",", ":")) + "\n").encode()
    a.output.with_suffix(".kernels.json.gz").write_bytes(gzip.compress(kraw, mtime=0))
    print(json.dumps({"signed_finite_s4": {k: {g: v[g]["s4"][-1] for g in v} for k, v in res.items()}, **out["timings"], "contour": out["contour_max_scaled_difference"]}, indent=1))


if __name__ == "__main__":
    main()
