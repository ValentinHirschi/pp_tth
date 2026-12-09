"""Post-freeze comparison, sensitivity/negative-control suite, and fixed-basis Born propagation.

STRICT FREEZE DISCIPLINE:
  First verifies frozen_reference.json SHA-256 against FROZEN.sha256.
  Only then opens T1 transport banks, compiled PentagonFunctions++ v5.0.1 values,
  and fixed-basis Born coefficient archives.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
import numpy as np

PKG = Path(__file__).resolve().parent
ROOT = PKG.parents[1]
# Release port: inputs (freeze, map) live in receipts/; output goes to T1_DIRECT_OUT
# (default receipts/, which is how receipts/post_freeze_comparison.json was written).
RECEIPTS = PKG / "receipts"
OUT_DIR = Path(os.environ["T1_DIRECT_OUT"]) if os.environ.get("T1_DIRECT_OUT") else RECEIPTS

sys.path.insert(0, str(PKG))
import derive_map as DM
import direct_eval as DE

FROZEN_PATH = RECEIPTS / "frozen_reference.json"
FROZEN_SHA_PATH = RECEIPTS / "FROZEN.sha256"
MAP_PATH = RECEIPTS / "derived_map.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_freeze():
    raw = FROZEN_PATH.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    expected = FROZEN_SHA_PATH.read_text().splitlines()[0].split()[0].strip()
    if actual != expected:
        raise RuntimeError(f"FROZEN SHA-256 MISMATCH: actual={actual} expected={expected}")
    return json.loads(raw), actual


def mpc_pair(pair):
    return mp.mpc(mp.mpf(pair[0]), mp.mpf(pair[1]))


def mp_q(q: Q) -> mp.mpf:
    return mp.mpf(q.numerator) / q.denominator


def load_native_planar_bank(ev_name: str):
    path = ROOT / f"benchmarks/oracle/native_planar/bank-{ev_name}.json.gz"
    data = json.loads(gzip.decompress(path.read_bytes()))
    by_label = {r["label"]: r for r in data["labels"]}
    out = {}
    for row in (39, 40, 45, 46):
        rec = by_label[f"T1[{row}]"]
        out[row] = [
            {
                "weight": w["weight"],
                "val": mp.mpc(mp.mpf(w["re"]), mp.mpf(w["im"])),
                "abs_error": mp.mpf(w["abs_error"]),
                "s4_diff": mp.mpf(w["s4_route_abs_difference"]),
                "class": w["class"],
            }
            for w in rec["weights"]
        ]
    return out, sha256_file(path), str(path.relative_to(ROOT))


def load_earlier_transport_banks():
    """Load the earlier s4/s0 T1 banks used by sector215_born and the common-247 producer."""
    p_s4 = ROOT / "benchmarks/two-loop-D0409-matched-masters.json"
    p_s0 = ROOT / "benchmarks/two-loop-D0409-independent-sources.json"
    p_d937 = ROOT / "benchmarks/two-loop-D0937-planar-daughters.json"
    p_p1 = ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"

    def parse_canonical(path: Path, alt: bool = False):
        d = json.loads(path.read_bytes())
        out = {}
        for r in d["canonical"]:
            row = r["published_row"]
            if row in (39, 40, 45, 46):
                if alt:
                    out[row] = [
                        (
                            mp.mpc(mp.mpf(c["alternate_re"]), mp.mpf(c["alternate_im"])),
                            mp.mpf(c["primary_error"]),
                        )
                        for c in r["coefficients"]
                    ]
                else:
                    out[row] = [
                        (
                            mp.mpc(mp.mpf(c["re"]), mp.mpf(c["im"])),
                            mp.mpf(c["absolute_error"]),
                        )
                        for c in r["coefficients"]
                    ]
        return out, sha256_file(path)

    s4_409, sha_s4 = parse_canonical(p_s4, alt=False)
    s0_409, sha_s0 = parse_canonical(p_s0, alt=True)
    s4_937, sha_937 = parse_canonical(p_d937, alt=False)
    s4_p1, sha_p1 = parse_canonical(p_p1, alt=False)
    return {
        "archived_s4_D0409": (s4_409, sha_s4, str(p_s4.relative_to(ROOT))),
        "archived_s0_D0409": (s0_409, sha_s0, str(p_s0.relative_to(ROOT))),
        "archived_s4_D0937": (s4_937, sha_937, str(p_d937.relative_to(ROOT))),
        "paper1_s4_D0937": (s4_p1, sha_p1, str(p_p1.relative_to(ROOT))),
    }


def load_compiled_tth_rows(run_label: str):
    """Run read-only benchmarks/oracle/compiled_tth/comparison.py --run <label> to extract T1[39,40,45,46]."""
    cmd = [
        sys.executable,
        "-B",
        "-I",
        str(ROOT / "benchmarks/oracle/compiled_tth/comparison.py"),
        "--run",
        run_label,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    data = json.loads(res.stdout)
    out = {}
    for row in (39, 40, 45, 46):
        out[row] = [mpc_pair(pair) for pair in data["raw_masters"]["T1"][str(row)]]
    return out


def compare_series(direct_list, ref_list, direct_unc, ref_unc=None):
    """Compare 5 complex weights (0..4) between direct and reference."""
    per_weight = []
    max_abs = 0.0
    max_scaled = 0.0
    max_rel_nz = 0.0
    max_ratio = 0.0
    for w in range(5):
        zd = direct_list[w]
        zr = ref_list[w]
        ad = float(abs(zd - zr))
        mag = float(abs(zr))
        sc = ad / max(1.0, mag)
        rel = ad / mag if mag > 1e-12 else None
        comb_u = float(direct_unc[w]) + (float(ref_unc[w]) if ref_unc is not None else 0.0)
        ratio = ad / comb_u if comb_u > 0 else 0.0
        max_abs = max(max_abs, ad)
        max_scaled = max(max_scaled, sc)
        if rel is not None:
            max_rel_nz = max(max_rel_nz, rel)
        max_ratio = max(max_ratio, ratio)
        per_weight.append(
            {
                "weight": w,
                "abs_diff": ad,
                "scaled_diff": sc,
                "rel_diff_if_nonzero": rel,
                "combined_uncertainty": comb_u,
                "diff_over_combined_uncertainty": ratio,
                "within_uncertainty": ad <= comb_u,
            }
        )
    return {
        "max_abs_diff": max_abs,
        "max_scaled_diff": max_scaled,
        "max_rel_diff_nonzero": max_rel_nz,
        "max_diff_over_combined_uncertainty": max_ratio,
        "all_within_uncertainty": all(x["within_uncertainty"] for x in per_weight),
        "per_weight": per_weight,
    }


# ==========================================================================
# Exact rational Laurent expansion (independent implementation)
# ==========================================================================

def rational_laurent_dict(num_str_list, den_str_list, max_order: int):
    """Expand P(eps)/Q(eps) as exact rational Laurent series up to eps^max_order.
    Polynomials are ascending lists of rational strings.
    Returns dict {order: Fraction}.
    """
    P = [Q(x) for x in num_str_list]
    D = [Q(x) for x in den_str_list]
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    while len(D) > 1 and D[-1] == 0:
        D.pop()
    if all(x == 0 for x in P):
        return {}
    vp = 0
    while vp < len(P) and P[vp] == 0:
        vp += 1
    vd = 0
    while vd < len(D) and D[vd] == 0:
        vd += 1
    P = P[vp:]
    D = D[vd:]
    v0 = vp - vd  # leading power of eps
    n_need = max_order - v0 + 1
    if n_need <= 0:
        return {}
    d0 = D[0]
    assert d0 != 0
    c = [Q(0)] * n_need
    for k in range(n_need):
        s = P[k] if k < len(P) else Q(0)
        for j in range(1, min(k + 1, len(D))):
            s -= D[j] * c[k - j]
        c[k] = s / d0
    return {v0 + k: c[k] for k in range(n_need) if c[k] != 0}


def poly_mul_q(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


# ==========================================================================
# Fixed-basis 500 GeV Born contraction helpers (ONLY T1[45] and T1[46])
# ==========================================================================

ORDERS = (-4, -3, -2, -1, 0)
MT_DEC = Q(1733, 10)
MT_BIN64 = Q.from_float(173.3)


def born_scale(mt: Q) -> mp.mpf:
    return mp.mpf(2) / ((16 * mp.pi ** 2) ** 2 * mp_q(mt))


def exp_finite_from_orders(raw_orders):
    """Finite part of exp(2*gamma_E*eps) * sum_{k=-4}^0 raw_k eps^k."""
    return mp.fsum(
        raw_orders[k] * (2 * mp.euler) ** (-k) / mp.factorial(-k)
        for k in ORDERS
    )


def contract_two_rows(weights_45, weights_46, vals_45, vals_46, unc_45=None, unc_46=None, mt: Q = MT_DEC):
    """Convolve exact complex Laurent weights (dict k -> mpc) of T1[45] and T1[46]
    with canonical master values vals_45[0..4], vals_46[0..4].
    Returns raw Born interference by order (-4..0), finite with exp(2*gamma_E*eps),
    per-row finite raw, and propagated L1 uncertainty if unc_45/46 supplied.
    """
    sc = born_scale(mt)
    tot = {k: mp.mpc(0) for k in ORDERS}
    per_row = {45: {k: mp.mpc(0) for k in ORDERS}, 46: {k: mp.mpc(0) for k in ORDERS}}
    bound_raw = {k: mp.mpf(0) for k in ORDERS}

    for row, wdict, mvals, munc in (
        (45, weights_45, vals_45, unc_45),
        (46, weights_46, vals_46, unc_46),
    ):
        for k in ORDERS:
            for w in range(5):
                n = k - w
                c = wdict.get(n, mp.mpc(0))
                if c == 0:
                    continue
                term = c * mvals[w]
                tot[k] += term
                per_row[row][k] += term
                if munc is not None:
                    bound_raw[k] += abs(c) * mp.mpf(munc[w])

    raw_born = {k: tot[k].imag * sc for k in ORDERS}
    raw_born_45 = {k: per_row[45][k].imag * sc for k in ORDERS}
    raw_born_46 = {k: per_row[46][k].imag * sc for k in ORDERS}
    exp_fin = exp_finite_from_orders(raw_born)
    exp_fin_45 = exp_finite_from_orders(raw_born_45)
    exp_fin_46 = exp_finite_from_orders(raw_born_46)

    out = {
        "raw_by_order": {str(k): raw_born[k] for k in ORDERS},
        "raw_finite": raw_born[0],
        "exp_finite": exp_fin,
        "row45_raw_finite": raw_born_45[0],
        "row46_raw_finite": raw_born_46[0],
        "row45_exp_finite": exp_fin_45,
        "row46_exp_finite": exp_fin_46,
    }
    if unc_45 is not None and unc_46 is not None:
        b_born = {k: bound_raw[k] * sc for k in ORDERS}
        b_exp = mp.fsum(
            b_born[k] * (2 * mp.euler) ** (-k) / mp.factorial(-k)
            for k in ORDERS
        )
        out["propagated_unc_raw_by_order"] = {str(k): float(b_born[k]) for k in ORDERS}
        out["propagated_unc_raw_finite"] = float(b_born[0])
        out["propagated_unc_exp_finite"] = float(b_exp)
    return out


def extract_sector215_two_row_weights(sqrtG2: mp.mpf, r46_kin_q: Q):
    """Extract exact complex Laurent weights multiplying T1[45] and T1[46] in #197 sector215_born."""
    c215_path = ROOT / "reduction/sector215_born/coefficients.json.gz"
    c215 = json.loads(gzip.decompress(c215_path.read_bytes()))
    dirs = c215["ordinary_directions"]
    idx45 = dirs.index("S94_unit")
    idx46 = dirs.index("S94_5")

    # Links: T1[45] = (1 - 2*eps) * eps^3 * sqrtG2 * S94_unit  => S94_unit = T1[45] / ((1-2eps)*eps^3*sqrtG2)
    #        T1[46] = eps^3 * r46_kin * S94_5                  => S94_5    = T1[46] / (eps^3 * r46_kin)
    link45_den = [Q(0), Q(0), Q(0), Q(1), Q(-2)]
    link46_den = [Q(0), Q(0), Q(0), r46_kin_q]

    def col_weights(col_name):
        col = c215["columns"][col_name]
        w45 = {}
        for comp, (rn, rd) in enumerate(col["ordinary"][idx45]):
            den = poly_mul_q([Q(x) for x in rd], link45_den)
            ld = rational_laurent_dict(rn, [str(x) for x in den], 0)
            for k, val in ld.items():
                assert k >= -4, f"sector215 {col_name} T1[45] needs weight 5 (k={k})"
                w45[k] = w45.get(k, mp.mpc(0)) + (mp_q(val) if comp == 0 else mp.mpc(0, mp_q(val)))
        w45 = {k: v / sqrtG2 for k, v in w45.items()}

        w46 = {}
        for comp, (rn, rd) in enumerate(col["ordinary"][idx46]):
            den = poly_mul_q([Q(x) for x in rd], link46_den)
            ld = rational_laurent_dict(rn, [str(x) for x in den], 0)
            for k, val in ld.items():
                assert k >= -4, f"sector215 {col_name} T1[46] needs weight 5 (k={k})"
                w46[k] = w46.get(k, mp.mpc(0)) + (mp_q(val) if comp == 0 else mp.mpc(0, mp_q(val)))
        return w45, w46

    out = {}
    for flav, tot_col, ind_col in (
        ("n_l^1", "n_l1-total-16", "n_l1-induced-16"),
        ("n_l^0", "n_l0-total-16", "n_l0-induced-16"),
    ):
        wt45, wt46 = col_weights(tot_col)
        wi45, wi46 = col_weights(ind_col)
        wd45 = {k: wt45.get(k, mp.mpc(0)) - wi45.get(k, mp.mpc(0)) for k in set(wt45) | set(wi45)}
        wd46 = {k: wt46.get(k, mp.mpc(0)) - wi46.get(k, mp.mpc(0)) for k in set(wt46) | set(wi46)}
        out[flav] = {
            "total": (wt45, wt46),
            "induced": (wi45, wi46),
            "direct": (wd45, wd46),
        }
    return out, sha256_file(c215_path)


def extract_top214_two_row_weights(sqrtG2: mp.mpf, r46_kin_q: Q):
    """Extract exact complex Laurent weights multiplying T1[45] and T1[46] in 247->214 common feed.

    Release port: reads the public 9740de1 coefficients (target 214, 'combined' class), whose
    records are byte-identical to the producer rows '<flav>|16|<class>|all' used by the review."""
    c214_path = ROOT / "reduction/sector247_common_five_line/coefficients.json.gz"
    c214 = json.loads(gzip.decompress(c214_path.read_bytes()))["targets"]["214"]
    c214 = {"rows": {k.replace("|combined", "|all"): v for k, v in c214["records"].items() if k.endswith("|combined")}}
    link45_den = [Q(0), Q(0), Q(0), Q(1), Q(-2)]
    link46_den = [Q(0), Q(0), Q(0), r46_kin_q]

    def row_weights(row_key):
        r = c214["rows"][row_key]
        w45 = {}
        for comp, key in ((0, "UNIT_re"), (1, "UNIT_im")):
            rn, rd = r[key]
            den = poly_mul_q([Q(x) for x in rd], link45_den)
            ld = rational_laurent_dict(rn, [str(x) for x in den], 0)
            for k, val in ld.items():
                assert k >= -4, f"top214 {row_key} T1[45] needs weight 5 (k={k})"
                w45[k] = w45.get(k, mp.mpc(0)) + (mp_q(val) if comp == 0 else mp.mpc(0, mp_q(val)))
        w45 = {k: v / sqrtG2 for k, v in w45.items()}

        w46 = {}
        for comp, key in ((0, "DOT3_re"), (1, "DOT3_im")):
            rn, rd = r[key]
            den = poly_mul_q([Q(x) for x in rd], link46_den)
            ld = rational_laurent_dict(rn, [str(x) for x in den], 0)
            for k, val in ld.items():
                assert k >= -4, f"top214 {row_key} T1[46] needs weight 5 (k={k})"
                w46[k] = w46.get(k, mp.mpc(0)) + (mp_q(val) if comp == 0 else mp.mpc(0, mp_q(val)))
        return w45, w46

    out = {}
    for flav in ("n_l^1", "n_l^0"):
        wt45, wt46 = row_weights(f"{flav}|16|total|all")
        wi45, wi46 = row_weights(f"{flav}|16|induced|all")
        wd45 = {k: wt45.get(k, mp.mpc(0)) - wi45.get(k, mp.mpc(0)) for k in set(wt45) | set(wi45)}
        wd46 = {k: wt46.get(k, mp.mpc(0)) - wi46.get(k, mp.mpc(0)) for k in set(wt46) | set(wi46)}
        out[flav] = {
            "total": (wt45, wt46),
            "induced": (wi45, wi46),
            "direct": (wd45, wd46),
        }
    return out, sha256_file(c214_path)


# ==========================================================================
# Sensitivity / Negative-Control Generators (archived 500 GeV)
# ==========================================================================

def build_chart_info_from_paper(v_dict: dict) -> dict:
    """Build synthetic chart_info dict for a given paper chart {v12,v23,v34,v45,v15,mTsq,qsq}."""
    sym = DM.paper_sector94_symanzik(v_dict)
    return {
        "derived_top_crossed_paper_chart": {k: str(val) for k, val in v_dict.items()},
        "symanzik_c": {k: str(val) for k, val in sym["c"].items()},
    }


def mul_exp_2gamma_eps(weights_0_to_4):
    """Multiply truncated series sum_{w=0}^4 c_w eps^w by exp(2*gamma_E*eps)."""
    g = 2 * mp.euler
    efac = [g ** k / mp.factorial(k) for k in range(5)]
    out = []
    for w in range(5):
        out.append(mp.fsum(weights_0_to_4[j] * efac[w - j] for j in range(w + 1)))
    return out


def div_1_minus_2eps(weights_0_to_4):
    """Divide truncated series by (1 - 2*eps) -> simulates omitting (1-2*eps) factor on T1[45]."""
    out = []
    for w in range(5):
        out.append(weights_0_to_4[w] + (2 * out[w - 1] if w > 0 else mp.mpc(0)))
    return out


def main():
    t0 = time.perf_counter()
    mp.mp.dps = 80

    frozen, frozen_sha = verify_freeze()
    dmap = json.loads(MAP_PATH.read_bytes())
    print(f"Verified frozen_reference.json sha256 = {frozen_sha} (frozen_utc = {frozen['frozen_utc']})", flush=True)

    # 1. Load all post-freeze comparators
    native_banks = {}
    bank_shas = {}
    for ev in ("archived", "paper1", "fresh"):
        b, sha, rel = load_native_planar_bank(ev)
        native_banks[ev] = b
        bank_shas[f"native_planar_{ev}"] = {"path": rel, "sha256": sha}

    earlier = load_earlier_transport_banks()
    for k, (_, sha, rel) in earlier.items():
        bank_shas[k] = {"path": rel, "sha256": sha}

    compiled = {}
    for ev, run_label in (
        ("archived", "archived.qd.32"),
        ("paper1", "paper1.qd.32"),
        ("fresh", "fresh.qd.32"),
        ("archived_Z", "archived_Z.dd.32"),
    ):
        compiled[ev] = load_compiled_tth_rows(run_label)
    bank_shas["compiled_tth_values"] = {
        "path": "benchmarks/oracle/compiled_tth/compiled-values.json.gz",
        "sha256": sha256_file(ROOT / "benchmarks/oracle/compiled_tth/compiled-values.json.gz"),
    }

    # 2. Post-freeze comparisons across all 3 charts
    comparisons = {}
    for ev in ("archived", "paper1", "fresh"):
        fc = frozen["charts"][ev]
        dir45_A = [mpc_pair(p) for p in fc["primary_frozen"]["T1_45_weights_0_to_4"]]
        dir46_A = [mpc_pair(p) for p in fc["primary_frozen"]["T1_46_weights_0_to_4"]]
        unc45_A = fc["uncertainties"]["T1_45_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"]
        unc46_A = fc["uncertainties"]["T1_46_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"]

        dir45_B = [mpc_pair(p) for p in fc["method_B_cauchy_crosscheck"]["T1_45_weights_0_to_4"]]
        dir46_B = [mpc_pair(p) for p in fc["method_B_cauchy_crosscheck"]["T1_46_weights_0_to_4"]]
        unc45_B = fc["uncertainties"]["T1_45_weights_0_to_5"]["method_B_cauchy"]["frozen_abs_uncertainty"]
        unc46_B = fc["uncertainties"]["T1_46_weights_0_to_5"]["method_B_cauchy"]["frozen_abs_uncertainty"]

        nb45 = [x["val"] for x in native_banks[ev][45]]
        nb46 = [x["val"] for x in native_banks[ev][46]]
        nb45_u = [x["abs_error"] for x in native_banks[ev][45]]
        nb46_u = [x["abs_error"] for x in native_banks[ev][46]]

        comp_ev = {
            "Method_A_vs_native_planar_bank": {
                "T1[45]": compare_series(dir45_A, nb45, unc45_A, nb45_u),
                "T1[46]": compare_series(dir46_A, nb46, unc46_A, nb46_u),
            },
            "Method_B_cauchy_vs_native_planar_bank": {
                "T1[45]": compare_series(dir45_B, nb45, unc45_B, nb45_u),
                "T1[46]": compare_series(dir46_B, nb46, unc46_B, nb46_u),
            },
            "Method_A_vs_compiled_qd": {
                "T1[45]": compare_series(dir45_A, compiled[ev][45], unc45_A),
                "T1[46]": compare_series(dir46_A, compiled[ev][46], unc46_A),
            },
        }
        if ev == "archived":
            for label in ("archived_s4_D0409", "archived_s0_D0409", "archived_s4_D0937"):
                eb = earlier[label][0]
                comp_ev[f"Method_A_vs_{label}"] = {
                    "T1[45]": compare_series(dir45_A, [x[0] for x in eb[45]], unc45_A, [x[1] for x in eb[45]]),
                    "T1[46]": compare_series(dir46_A, [x[0] for x in eb[46]], unc46_A, [x[1] for x in eb[46]]),
                }
        elif ev == "paper1":
            eb = earlier["paper1_s4_D0937"][0]
            comp_ev["Method_A_vs_paper1_s4_D0937"] = {
                "T1[45]": compare_series(dir45_A, [x[0] for x in eb[45]], unc45_A, [x[1] for x in eb[45]]),
                "T1[46]": compare_series(dir46_A, [x[0] for x in eb[46]], unc46_A, [x[1] for x in eb[46]]),
            }
        comparisons[ev] = comp_ev
        print(
            f"\n[{ev}] Method A vs native_planar_bank: "
            f"T1[45] max_abs={comp_ev['Method_A_vs_native_planar_bank']['T1[45]']['max_abs_diff']:.3e} "
            f"(ratio={comp_ev['Method_A_vs_native_planar_bank']['T1[45]']['max_diff_over_combined_uncertainty']:.3e}), "
            f"T1[46] max_abs={comp_ev['Method_A_vs_native_planar_bank']['T1[46]']['max_abs_diff']:.3e} "
            f"(ratio={comp_ev['Method_A_vs_native_planar_bank']['T1[46]']['max_diff_over_combined_uncertainty']:.3e})"
        )
        print(
            f"[{ev}] Method A vs compiled_qd:        "
            f"T1[45] max_abs={comp_ev['Method_A_vs_compiled_qd']['T1[45]']['max_abs_diff']:.3e}, "
            f"T1[46] max_abs={comp_ev['Method_A_vs_compiled_qd']['T1[46]']['max_abs_diff']:.3e}"
        )

    # Exact Z-crossing check: T1[45,46](E) == T1[39,40](E_Z)
    arch_A45 = [mpc_pair(p) for p in frozen["charts"]["archived"]["primary_frozen"]["T1_45_weights_0_to_4"]]
    arch_A46 = [mpc_pair(p) for p in frozen["charts"]["archived"]["primary_frozen"]["T1_46_weights_0_to_4"]]
    arch_u45 = frozen["charts"]["archived"]["uncertainties"]["T1_45_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"]
    arch_u46 = frozen["charts"]["archived"]["uncertainties"]["T1_46_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"]
    z_cross_check = {
        "statement": "Under Z-crossing (v12<->v23, v34<->v15), T1[45,46](E) == T1[39,40](E_Z) identically.",
        "frozen_T1_45_vs_compiled_archived_Z_T1_39": compare_series(arch_A45, compiled["archived_Z"][39], arch_u45),
        "frozen_T1_46_vs_compiled_archived_Z_T1_40": compare_series(arch_A46, compiled["archived_Z"][40], arch_u46),
    }
    print(
        f"\n[Z-crossing] frozen T1[45](E) vs compiled T1[39](E_Z): max_abs={z_cross_check['frozen_T1_45_vs_compiled_archived_Z_T1_39']['max_abs_diff']:.3e}; "
        f"T1[46](E) vs T1[40](E_Z): max_abs={z_cross_check['frozen_T1_46_vs_compiled_archived_Z_T1_40']['max_abs_diff']:.3e}"
    )

    # 3. Sensitivity / Negative Controls at archived 500 GeV
    print("\nRunning sensitivity / negative controls at archived 500 GeV...", flush=True)
    t_sens0 = time.perf_counter()
    arch_cinfo = dmap["charts"]["archived"]
    nb45_arch = [x["val"] for x in native_banks["archived"][45]]
    nb46_arch = [x["val"] for x in native_banks["archived"][46]]
    nb39_arch = [x["val"] for x in native_banks["archived"][39]]
    nb40_arch = [x["val"] for x in native_banks["archived"][40]]

    # Direct anti-causal (-i0) evaluation via Method B at theta = -0.80
    b_anticausal = DE.eval_method_b_cauchy(arch_cinfo, -0.80, level=5, radius=0.07, n_circle=48)
    anti45 = [mpc_pair(p) for p in b_anticausal["T1_45_weights_0_to_5"][:5]]
    anti46 = [mpc_pair(p) for p in b_anticausal["T1_46_weights_0_to_5"][:5]]
    # Verify anti-causal equals complex conjugate of physical sheet!
    anti_vs_conj_45 = max(float(abs(a - mp.conj(b))) for a, b in zip(anti45, arch_A45))
    anti_vs_conj_46 = max(float(abs(a - mp.conj(b))) for a, b in zip(anti46, arch_A46))

    # Direct evaluations on the 3 wrong crossings: uncrossed, beam_only, Z_paired
    crossing_evals = {}
    for cname in ("uncrossed", "beam_only", "Z_paired"):
        vc = {k: Q(v) for k, v in arch_cinfo["crossings"][cname]["paper_chart"].items()}
        ci = build_chart_info_from_paper(vc)
        bc = DE.eval_method_b_cauchy(ci, 0.80, level=5, radius=0.07, n_circle=48)
        crossing_evals[cname] = (
            [mpc_pair(p) for p in bc["T1_45_weights_0_to_5"][:5]],
            [mpc_pair(p) for p in bc["T1_46_weights_0_to_5"][:5]],
        )

    # Check Z_paired direct evaluation against bank T1[39,40](archived)!
    z_dir_vs_bank39 = max(float(abs(a - b)) for a, b in zip(crossing_evals["Z_paired"][0], nb39_arch))
    z_dir_vs_bank40 = max(float(abs(a - b)) for a, b in zip(crossing_evals["Z_paired"][1], nb40_arch))
    print(f"  Direct Z_paired(45,46) vs bank T1[39,40](archived): {z_dir_vs_bank39:.3e}, {z_dir_vs_bank40:.3e}")

    # Direct kinematic perturbation: v23 -> v23 * (1 + 1e-6)
    v_pert = {k: Q(v) for k, v in arch_cinfo["derived_top_crossed_paper_chart"].items()}
    v_pert["v23"] = v_pert["v23"] * Q(1000001, 1000000)
    b_pert = DE.eval_method_b_cauchy(build_chart_info_from_paper(v_pert), 0.80, level=5, radius=0.07, n_circle=48)
    pert45 = [mpc_pair(p) for p in b_pert["T1_45_weights_0_to_5"][:5]]
    pert46 = [mpc_pair(p) for p in b_pert["T1_46_weights_0_to_5"][:5]]

    # Direct high-precision test: exact decimal h = (125/173.3)^2 vs archived binary64 h (diff 8.35e-17!)
    # Shift h and s=16*h to exact decimal while keeping t_ij fixed, to see if Method A resolves 1e-16!
    nat_dec = [Q(x) for x in arch_cinfo["native_chart"]]
    h_dec = Q(1562500, 3003289)
    nat_dec[0] = h_dec
    nat_dec[1] = 16 * h_dec
    crossings_def, _ = DM.derive_affine_maps(*DM.load_native_propagators()[:1], DM.verify_tex_t1_propagators())
    v_dec = DM.paper_chart_from_crossing(nat_dec, crossings_def["top_crossed"])
    a_dec = DE.eval_method_a_chart(build_chart_info_from_paper(v_dec), 0.80, 32, 38)
    dec45 = [mpc_pair(p) for p in a_dec["T1_45_weights_0_to_5"][:5]]
    dec46 = [mpc_pair(p) for p in a_dec["T1_46_weights_0_to_5"][:5]]

    # Wrong kinematic factor on T1[46]: v15 instead of v34
    v_arch = {k: Q(v) for k, v in arch_cinfo["derived_top_crossed_paper_chart"].items()}
    v15_over_v34 = mp_q(v_arch["v15"] / v_arch["v34"])

    mutations_master = {
        "root_flip_sqrtG2": ([-z for z in arch_A45], arch_A46, "Flip sign of sqrtG2 in T1[45]"),
        "dot_sign_error_euclidean": (arch_A45, [-z for z in arch_A46], "Extra (-1) on dotted bubble line W_dot3 -> flips T1[46]"),
        "row_interchange_45_46": (arch_A46, arch_A45, "Swap canonical rows T1[45] <-> T1[46]"),
        "sheet_anti_causal_minus_i0": (anti45, anti46, "Opposite causal lip (-i0, direct theta=-0.80; conjugates physical sheet)"),
        "crossing_uncrossed_no_t_tb_swap": (*crossing_evals["uncrossed"], "Uncrossed native chart (no outgoing t <-> tbar swap)"),
        "crossing_beam_only_p1_p2_swap": (*crossing_evals["beam_only"], "Beam-only exchange (p1 <-> p2) with top-crossed"),
        "crossing_Z_paired_t_tb_and_p1_p2": (*crossing_evals["Z_paired"], "Paired Z exchange (t<->tbar and p1<->p2; maps to T1[39,40])"),
        "measure_extra_exp_2gammaE_eps": (mul_exp_2gamma_eps(arch_A45), mul_exp_2gamma_eps(arch_A46), "Extra MS-bar exp(2*gamma_E*eps) on raw measure"),
        "normalization_drop_1_minus_2eps_on_45": (div_1_minus_2eps(arch_A45), arch_A46, "Omit (1-2*eps) prefactor in T1[45]"),
        "normalization_wrong_r46_v15_instead_of_v34": (arch_A45, [z * v15_over_v34 for z in arch_A46], "Use (qsq+v23)*v15 instead of (qsq+v23)*v34 on T1[46]"),
        "kinematic_v23_plus_1e_6": (pert45, pert46, "Perturb v23 -> v23*(1 + 1e-6) in direct integral"),
        "kinematic_decimal_h_vs_binary64_h": (dec45, dec46, "Exact decimal h=(125/173.3)^2 (s=16h) vs archived binary64 h (delta h = 8.35e-17)"),
    }

    sensitivities = {}
    for mname, (m45, m46, desc) in mutations_master.items():
        c45 = compare_series(m45, nb45_arch, arch_u45)
        c46 = compare_series(m46, nb46_arch, arch_u46)
        max_ratio = max(c45["max_diff_over_combined_uncertainty"], c46["max_diff_over_combined_uncertainty"])
        sensitivities[mname] = {
            "description": desc,
            "T1_45_max_abs_diff": c45["max_abs_diff"],
            "T1_45_max_rel_diff_nonzero": c45["max_rel_diff_nonzero"],
            "T1_45_max_sigma": c45["max_diff_over_combined_uncertainty"],
            "T1_46_max_abs_diff": c46["max_abs_diff"],
            "T1_46_max_rel_diff_nonzero": c46["max_rel_diff_nonzero"],
            "T1_46_max_sigma": c46["max_diff_over_combined_uncertainty"],
            "detected": max_ratio > 10.0,
            "detection_factor_over_frozen_unc": max_ratio,
        }
        print(
            f"  [control] {mname:44s} max_abs(45,46)=({c45['max_abs_diff']:.2e}, {c46['max_abs_diff']:.2e}) "
            f"sigma={max_ratio:.2e} detected={max_ratio > 10.0}"
        )
    sens_wall = time.perf_counter() - t_sens0

    # 4. Fixed-basis 500 GeV Born propagation (ONLY T1[45] and T1[46])
    print("\nPropagating ONLY two-row (T1[45], T1[46]) differences into fixed-basis 500 GeV Born projections...", flush=True)
    t_born0 = time.perf_counter()
    sqrtG2_mp = mp.sqrt(mp_q(v_arch["v23"] ** 2 - 4 * v_arch["mTsq"] * v_arch["qsq"]))
    r46_kin_q = (v_arch["qsq"] + v_arch["v23"]) * v_arch["v34"]

    w215, sha_c215 = extract_sector215_two_row_weights(sqrtG2_mp, r46_kin_q)
    w214, sha_c214 = extract_top214_two_row_weights(sqrtG2_mp, r46_kin_q)
    bank_shas["sector215_coefficients"] = {"path": "reduction/sector215_born/coefficients.json.gz", "sha256": sha_c215}
    bank_shas["common247_coefficients"] = {"path": "reduction/sector247_common_five_line/coefficients.json.gz", "sha256": sha_c214}
    bank_shas["common247_projections"] = {"path": "reduction/sector247_common_five_line/projections.json", "sha256": sha256_file(ROOT / "reduction/sector247_common_five_line/projections.json")}
    bank_shas["sector215_born_json"] = {"path": "reduction/sector215_born/born.json", "sha256": sha256_file(ROOT / "reduction/sector215_born/born.json")}

    s4_45 = [x[0] for x in earlier["archived_s4_D0409"][0][45]]
    s4_46 = [x[0] for x in earlier["archived_s4_D0409"][0][46]]
    s0_45 = [x[0] for x in earlier["archived_s0_D0409"][0][45]]
    s0_46 = [x[0] for x in earlier["archived_s0_D0409"][0][46]]
    comp45 = compiled["archived"][45]
    comp46 = compiled["archived"][46]
    arch_B45 = [mpc_pair(p) for p in frozen["charts"]["archived"]["method_B_cauchy_crosscheck"]["T1_45_weights_0_to_4"]]
    arch_B46 = [mpc_pair(p) for p in frozen["charts"]["archived"]["method_B_cauchy_crosscheck"]["T1_46_weights_0_to_4"]]
    arch_u45_B = frozen["charts"]["archived"]["uncertainties"]["T1_45_weights_0_to_5"]["method_B_cauchy"]["frozen_abs_uncertainty"]
    arch_u46_B = frozen["charts"]["archived"]["uncertainties"]["T1_46_weights_0_to_5"]["method_B_cauchy"]["frozen_abs_uncertainty"]

    # Cross-check our independent contraction against published sector215_born/born.json and milestones/common-247-independent.json!
    b215_pub = json.loads((ROOT / "reduction/sector215_born/born.json").read_bytes())
    c247_pub = json.loads((ROOT / "reduction/sector247_common_five_line/projections.json").read_bytes())

    born_prop = {"sector215_born_197": {}, "mask247_to_214_common_feed": {}}

    # (a) #197 / sector215_born two-row contribution (decimal mt=1733/10 and binary64 mt check vs born.json)
    for flav, pub_key in (("n_l^1", "D0937+D0939"), ("n_l^0", "D0496")):
        wt45, wt46 = w215[flav]["total"]
        # Verify binary64 s4_finite_by_master_binary64 against born.json!
        chk_bin = contract_two_rows(wt45, wt46, s4_45, s4_46, mt=MT_BIN64)
        pub_by_m = b215_pub["flavours"][flav]["classes"]["native_plus_223"]["s4_finite_by_master_binary64"]
        pub_45 = mp.mpf(pub_by_m["45"])
        pub_46 = mp.mpf(pub_by_m["46"])
        err_pub_45 = float(abs(chk_bin["row45_raw_finite"] - pub_45))
        err_pub_46 = float(abs(chk_bin["row46_raw_finite"] - pub_46))
        assert err_pub_45 < 1e-32 and err_pub_46 < 1e-32, (flav, err_pub_45, err_pub_46)

        # Decimal mt=1733/10 (standard convention in README)
        res_s4 = contract_two_rows(wt45, wt46, s4_45, s4_46, mt=MT_DEC)
        res_s0 = contract_two_rows(wt45, wt46, s0_45, s0_46, mt=MT_DEC)
        res_nb = contract_two_rows(wt45, wt46, nb45_arch, nb46_arch, mt=MT_DEC)
        res_comp = contract_two_rows(wt45, wt46, comp45, comp46, mt=MT_DEC)
        res_dirA = contract_two_rows(wt45, wt46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)
        res_dirB = contract_two_rows(wt45, wt46, arch_B45, arch_B46, arch_u45_B, arch_u46_B, mt=MT_DEC)

        # Also induced and direct
        wi45, wi46 = w215[flav]["induced"]
        wd45, wd46 = w215[flav]["direct"]
        ind_s4 = contract_two_rows(wi45, wi46, s4_45, s4_46, mt=MT_DEC)
        ind_dirA = contract_two_rows(wi45, wi46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)
        dir_s4 = contract_two_rows(wd45, wd46, s4_45, s4_46, mt=MT_DEC)
        dir_dirA = contract_two_rows(wd45, wd46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)

        # Propagate mutations into fixed-basis two-row Born projection
        mut_shifts = {}
        for mname, (m45, m46, _) in mutations_master.items():
            rm = contract_two_rows(wt45, wt46, m45, m46, mt=MT_DEC)
            mut_shifts[mname] = {
                "raw_finite_shift_GeV_m2": float(rm["raw_finite"] - res_s4["raw_finite"]),
                "exp_finite_shift_GeV_m2": float(rm["exp_finite"] - res_s4["exp_finite"]),
            }

        born_prop["sector215_born_197"][flav] = {
            "channel": pub_key,
            "verified_against_born_json_per_row_max_abs": max(err_pub_45, err_pub_46),
            "two_row_total_s4_GeV_m2": {
                "raw_finite": mp.nstr(res_s4["raw_finite"], 25),
                "exp_finite": mp.nstr(res_s4["exp_finite"], 25),
                "row45_raw_finite": mp.nstr(res_s4["row45_raw_finite"], 25),
                "row46_raw_finite": mp.nstr(res_s4["row46_raw_finite"], 25),
                "raw_by_order": {k: mp.nstr(v, 22) for k, v in res_s4["raw_by_order"].items()},
            },
            "two_row_total_direct_Method_A_GeV_m2": {
                "raw_finite": mp.nstr(res_dirA["raw_finite"], 25),
                "exp_finite": mp.nstr(res_dirA["exp_finite"], 25),
                "diff_vs_s4_raw_finite": float(res_dirA["raw_finite"] - res_s4["raw_finite"]),
                "diff_vs_s4_exp_finite": float(res_dirA["exp_finite"] - res_s4["exp_finite"]),
                "diff_vs_s0_raw_finite": float(res_dirA["raw_finite"] - res_s0["raw_finite"]),
                "diff_vs_native_planar_raw_finite": float(res_dirA["raw_finite"] - res_nb["raw_finite"]),
                "diff_vs_compiled_qd_raw_finite": float(res_dirA["raw_finite"] - res_comp["raw_finite"]),
                "max_abs_diff_vs_s4_orders_m4_to_0": max(
                    float(abs(res_dirA["raw_by_order"][str(k)] - res_s4["raw_by_order"][str(k)])) for k in ORDERS
                ),
                "propagated_frozen_unc_raw_finite": res_dirA["propagated_unc_raw_finite"],
                "propagated_frozen_unc_exp_finite": res_dirA["propagated_unc_exp_finite"],
                "propagated_frozen_unc_raw_by_order": res_dirA["propagated_unc_raw_by_order"],
            },
            "two_row_total_direct_Method_B_cauchy_GeV_m2": {
                "diff_vs_s4_raw_finite": float(res_dirB["raw_finite"] - res_s4["raw_finite"]),
                "diff_vs_s4_exp_finite": float(res_dirB["exp_finite"] - res_s4["exp_finite"]),
                "propagated_cauchy_unc_raw_finite": res_dirB["propagated_unc_raw_finite"],
            },
            "two_row_induced_diff_vs_s4_raw_finite": float(ind_dirA["raw_finite"] - ind_s4["raw_finite"]),
            "two_row_direct_diff_vs_s4_raw_finite": float(dir_dirA["raw_finite"] - dir_s4["raw_finite"]),
            "mutation_shifts_GeV_m2": mut_shifts,
        }
        print(
            f"  [sector215 {flav}] 2-row raw={float(res_s4['raw_finite']):+.12e}, "
            f"directA-s4={float(res_dirA['raw_finite'] - res_s4['raw_finite']):+.3e} "
            f"(unc={res_dirA['propagated_unc_raw_finite']:.3e}), "
            f"root_flip={mut_shifts['root_flip_sqrtG2']['raw_finite_shift_GeV_m2']:+.3e}, "
            f"dot_sign={mut_shifts['dot_sign_error_euclidean']['raw_finite_shift_GeV_m2']:+.3e}"
        )

    # (b) 247 -> 214 merged five-line lower feed
    pub_214 = {
        fl: {
            "raw_finite_s4": c247_pub["targets"]["214"]["born"][fl]["total"]["s4"]["raw"]["0"],
            "exp_finite_s4": c247_pub["targets"]["214"]["born"][fl]["total"]["s4"]["finite_with_exp"],
            "induced_raw_finite_s4": c247_pub["targets"]["214"]["born"][fl]["induced"]["s4"]["raw"]["0"],
        }
        for fl in ("n_l^1", "n_l^0")
    }
    for flav in ("n_l^1", "n_l^0"):
        wt45, wt46 = w214[flav]["total"]
        wi45, wi46 = w214[flav]["induced"]
        wd45, wd46 = w214[flav]["direct"]

        res_s4 = contract_two_rows(wt45, wt46, s4_45, s4_46, mt=MT_DEC)
        res_s0 = contract_two_rows(wt45, wt46, s0_45, s0_46, mt=MT_DEC)
        res_nb = contract_two_rows(wt45, wt46, nb45_arch, nb46_arch, mt=MT_DEC)
        res_comp = contract_two_rows(wt45, wt46, comp45, comp46, mt=MT_DEC)
        res_dirA = contract_two_rows(wt45, wt46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)
        res_dirB = contract_two_rows(wt45, wt46, arch_B45, arch_B46, arch_u45_B, arch_u46_B, mt=MT_DEC)

        ind_s4 = contract_two_rows(wi45, wi46, s4_45, s4_46, mt=MT_DEC)
        ind_dirA = contract_two_rows(wi45, wi46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)
        dir_s4 = contract_two_rows(wd45, wd46, s4_45, s4_46, mt=MT_DEC)
        dir_dirA = contract_two_rows(wd45, wd46, arch_A45, arch_A46, arch_u45, arch_u46, mt=MT_DEC)

        # Verify against the public reduction/sector247_common_five_line/projections.json
        pub_raw = mp.mpf(pub_214[flav]["raw_finite_s4"])
        pub_exp = mp.mpf(pub_214[flav]["exp_finite_s4"])
        pub_ind = mp.mpf(pub_214[flav]["induced_raw_finite_s4"])
        rel_pub_raw = float(abs(res_s4["raw_finite"] - pub_raw) / abs(pub_raw))
        rel_pub_exp = float(abs(res_s4["exp_finite"] - pub_exp) / abs(pub_exp))
        rel_pub_ind = float(abs(ind_s4["raw_finite"] - pub_ind) / abs(pub_ind))
        assert rel_pub_raw < 1e-14 and rel_pub_exp < 1e-14 and rel_pub_ind < 1e-14, (flav, rel_pub_raw, rel_pub_exp, rel_pub_ind)

        mut_shifts = {}
        for mname, (m45, m46, _) in mutations_master.items():
            rm = contract_two_rows(wt45, wt46, m45, m46, mt=MT_DEC)
            mut_shifts[mname] = {
                "raw_finite_shift_GeV_m2": float(rm["raw_finite"] - res_s4["raw_finite"]),
                "exp_finite_shift_GeV_m2": float(rm["exp_finite"] - res_s4["exp_finite"]),
            }

        born_prop["mask247_to_214_common_feed"][flav] = {
            "verified_against_public_common247_projections_rel": {
                "raw_finite": rel_pub_raw,
                "exp_finite": rel_pub_exp,
                "induced_raw_finite": rel_pub_ind,
            },
            "two_row_total_s4_GeV_m2": {
                "raw_finite": mp.nstr(res_s4["raw_finite"], 25),
                "exp_finite": mp.nstr(res_s4["exp_finite"], 25),
                "row45_raw_finite": mp.nstr(res_s4["row45_raw_finite"], 25),
                "row46_raw_finite": mp.nstr(res_s4["row46_raw_finite"], 25),
                "raw_by_order": {k: mp.nstr(v, 22) for k, v in res_s4["raw_by_order"].items()},
            },
            "two_row_total_direct_Method_A_GeV_m2": {
                "raw_finite": mp.nstr(res_dirA["raw_finite"], 25),
                "exp_finite": mp.nstr(res_dirA["exp_finite"], 25),
                "diff_vs_s4_raw_finite": float(res_dirA["raw_finite"] - res_s4["raw_finite"]),
                "diff_vs_s4_exp_finite": float(res_dirA["exp_finite"] - res_s4["exp_finite"]),
                "diff_vs_s0_raw_finite": float(res_dirA["raw_finite"] - res_s0["raw_finite"]),
                "diff_vs_native_planar_raw_finite": float(res_dirA["raw_finite"] - res_nb["raw_finite"]),
                "diff_vs_compiled_qd_raw_finite": float(res_dirA["raw_finite"] - res_comp["raw_finite"]),
                "max_abs_diff_vs_s4_orders_m4_to_0": max(
                    float(abs(res_dirA["raw_by_order"][str(k)] - res_s4["raw_by_order"][str(k)])) for k in ORDERS
                ),
                "propagated_frozen_unc_raw_finite": res_dirA["propagated_unc_raw_finite"],
                "propagated_frozen_unc_exp_finite": res_dirA["propagated_unc_exp_finite"],
                "propagated_frozen_unc_raw_by_order": res_dirA["propagated_unc_raw_by_order"],
            },
            "two_row_total_direct_Method_B_cauchy_GeV_m2": {
                "diff_vs_s4_raw_finite": float(res_dirB["raw_finite"] - res_s4["raw_finite"]),
                "diff_vs_s4_exp_finite": float(res_dirB["exp_finite"] - res_s4["exp_finite"]),
                "propagated_cauchy_unc_raw_finite": res_dirB["propagated_unc_raw_finite"],
            },
            "two_row_induced_diff_vs_s4_raw_finite": float(ind_dirA["raw_finite"] - ind_s4["raw_finite"]),
            "two_row_direct_diff_vs_s4_raw_finite": float(dir_dirA["raw_finite"] - dir_s4["raw_finite"]),
            "mutation_shifts_GeV_m2": mut_shifts,
        }
        print(
            f"  [247->214 {flav}] 2-row raw={float(res_s4['raw_finite']):+.12e}, "
            f"directA-s4={float(res_dirA['raw_finite'] - res_s4['raw_finite']):+.3e} "
            f"(unc={res_dirA['propagated_unc_raw_finite']:.3e}), "
            f"root_flip={mut_shifts['root_flip_sqrtG2']['raw_finite_shift_GeV_m2']:+.3e}, "
            f"dot_sign={mut_shifts['dot_sign_error_euclidean']['raw_finite_shift_GeV_m2']:+.3e}"
        )

    born_wall = time.perf_counter() - t_born0
    total_wall = time.perf_counter() - t0

    out = {
        "schema": "t1-45-46-post-freeze-comparison-v1",
        "compared_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "frozen_reference_sha256": frozen_sha,
        "frozen_utc": frozen["frozen_utc"],
        "freeze_precedes_comparison": frozen["frozen_utc"] <= datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "comparator_inputs_sha256": bank_shas,
        "comparisons": comparisons,
        "Z_crossing_verification": {
            **z_cross_check,
            "direct_Z_paired_T1_45_vs_bank_archived_T1_39_max_abs": z_dir_vs_bank39,
            "direct_Z_paired_T1_46_vs_bank_archived_T1_40_max_abs": z_dir_vs_bank40,
        },
        "anti_causal_vs_conjugation_max_abs": {
            "T1[45]": anti_vs_conj_45,
            "T1[46]": anti_vs_conj_46,
        },
        "sensitivities_archived_500_GeV": sensitivities,
        "fixed_basis_born_propagation_500_GeV": born_prop,
        "timings_s": {
            "sensitivities_wall_s": round(sens_wall, 3),
            "born_propagation_wall_s": round(born_wall, 3),
            "total_post_freeze_wall_s": round(total_wall, 3),
        },
    }
    out_path = OUT_DIR / "post_freeze_comparison.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {out_path} in {total_wall:.2f} s", flush=True)


if __name__ == "__main__":
    main()
