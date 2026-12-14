#!/usr/bin/env python3
"""n_l^1 double virtual of q qbar -> t tbar H and g g -> t tbar H at the archived 500 GeV event: portable verifier.

    python3 -B verify.py            # rebuild everything, all checks, all negative tests, compare with results.json; exit 0 = PASS
    python3 -B verify.py --quick    # same without the negative tests
    python3 -B verify.py --json     # machine-readable report on stdout
    python3 -B verify.py --write    # maintainer only: rewrite results.json from the rebuild

Needs Python 3 and NumPy, run from a checkout or a `git archive` of the repository (it reads 21 public files that are
pinned by SHA-256 in source/pins.json). Writes nothing unless --write is given. Run single-threaded (OMP_NUM_THREADS=1).

Layers:
  source/nl1dv.py      the frozen producer assembly (table arithmetic on public outputs), unchanged except for the
                       documented wording substitutions listed in results.json `source_provenance`;
  this file            the release layer: rebuild, independent holdout comparison (52 entries), FINDING 1 (unit
                       Higgs-top vertex, explicit Dirac-matrix Born), FINDING 2 (gg budgets A and B recomputed with
                       the released gg engine, both scales, H^(2) and double-virtual budgets kept apart), FINDING 3
                       (complex q qbar cross term, gg Born-blind colour direction), exactly-once ledger, required
                       labels by pinned reference, timing, negative tests.
"""
import copy
import hashlib
import importlib.util
import itertools
import json
import math
import re
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[0]
REPO = HERE.parents[1]
SRC = HERE / "source"
RESULTS = HERE / "results.json"
README = HERE / "README.md"
HOLDOUT = HERE / "holdout" / "independent_values.json"
SCALES = ("mu2=1GeV2", "mu=mt")
GG_SC = {"mu2=1GeV2": "exp|mu2=1", "mu=mt": "exp|mu=mt"}
CHANNELS = ("qqbar", "gg")
BLOCKS = [f"{c}/{s}" for c in CHANNELS for s in SCALES]
MT = 173.3

GATES = {
    "holdout_abs": 3e-17,              # |release - independent holdout|, GeV^-2, every one of the 52 entries
    "holdout_hard_over_u": 1e-4,       # |hard difference| / u_linear
    "born_rel": 1e-14,                 # explicit Dirac-matrix Born vs the published Born sums
    "ward_rel": 1e-13,                 # gauge-invariance of the explicit gg Born amplitude
    "exact_once_abs": 1e-18,           # hard = 2Re<H0|H2> + 2Re<H1c|H1l>
    "cross_split_rel": 1e-12,          # q qbar Re x Re + Im x Im = cross; gg parallel + orthogonal = cross
    "aux_abs": 1e-17,                  # FINDING 2/3 auxiliary values vs holdout: abs + rel x |value|
    "aux_rel": 1e-12,
    "budget_rel": 1e-6,                # recomputed budgets vs the published 7-digit strings
    "frozen_rel": 1e-12,
}

# required labels of the two input releases: pinned by SHA-256 of the exact text (and quoted where they carry no review tags)
GG_LABELS_SHA256 = "12dd9a364bd1fee5b982117adff6dfaf8a8d1dfe2a1fff1740025b2b00dfe02b"
QQ_LABEL_SECTION_SHA256 = None   # filled from results.json pins; recomputed from the README section each run
QUOTED_LABELS = {
    # gg: the budget-split label and the package budget labels (A) and (B), selected by their exact opening words
    "gg_budget_split": "archived500 kinematic point only; gg n_l^1 channel only (not an all-flavour or complete double-virtual result); MUST display",
    "gg_budget_A": "H^(2,gg,n_l^1) uncertainty, (A) ",
    "gg_budget_B": "H^(2,gg,n_l^1) uncertainty, (B) ",
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def load_source():
    spec = importlib.util.spec_from_file_location("nl1dv", SRC / "nl1dv.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["nl1dv"] = mod
    spec.loader.exec_module(mod)
    mod.PIN = REPO          # the pinned public files are read in place from the repository (SHA-256 verified)
    return mod


# ============================================================================ FINDING 1: explicit Dirac-matrix Born
def dirac_born(mom, mt, g_htt=1.0, g_s=1.0):
    """Spin- and colour-summed (unaveraged) tree |M|^2 of q qbar and g g -> t tbar H, GeV^-2.
    Feynman rules (Peskin-Schroeder signs): quark-gluon i g_s gamma^mu T^a, gluon propagator -i g_{mu nu}/k^2,
    fermion propagator i(pslash + m)/(p^2 - m^2), triple-gluon g_s f^{abc}[...] (all momenta incoming), Higgs-top
    vertex -i g_Htt. Standard Model: L > -(y_t/sqrt2) H tbar t, m_t = y_t v/sqrt2, so g_Htt = y_t/sqrt2 = m_t/v.
    Momenta: q or g (p1), qbar or g (p2), t (p3), tbar (p4), H (p5). gg uses the two linear transverse
    polarisations of each beam (beams along z), so no ghost term is needed; the Ward identity is returned."""
    I2, Z2 = np.eye(2), np.zeros((2, 2))
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.array([[1, 0], [0, -1]], complex)
    Gm = [np.block([[Z2, I2], [I2, Z2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]) for s in (sx, sy, sz)]
    g = np.diag([1.0, -1.0, -1.0, -1.0])
    E4 = np.eye(4)
    p1, p2, p3, p4, p5 = [np.array(x, float) for x in mom]
    dot = lambda a, b: a @ g @ b
    sl = lambda p: sum(g[m, m] * p[m] * Gm[m] for m in range(4))
    bar = lambda M: Gm[0] @ M.conj().T @ Gm[0]
    prop = lambda q: 1j * (sl(q) + mt * E4) / (dot(q, q) - mt * mt)
    VH = -1j * g_htt * E4
    P3, P4 = sl(p3) + mt * E4, sl(p4) - mt * E4
    # q qbar: colour sum Tr(T^a T^b) Tr(T^a T^b) = 2
    s = dot(p1 + p2, p1 + p2)
    Gam = [(1j * g_s * Gm[m]) @ prop(-p4 - p5) @ VH + VH @ prop(p3 + p5) @ (1j * g_s * Gm[m]) for m in range(4)]
    L = [[np.trace(sl(p2) @ (1j * g_s * Gm[m]) @ sl(p1) @ bar(1j * g_s * Gm[n])) for n in range(4)] for m in range(4)]
    H = [[np.trace(P3 @ Gam[m] @ P4 @ bar(Gam[n])) for n in range(4)] for m in range(4)]
    b_qq = 2.0 * sum(L[m][n] * H[m][n] * g[m, m] * g[n, n] for m in range(4) for n in range(4)).real / s ** 2
    # g g: A = T^a T^b A1 + T^b T^a A2, colour matrix [[16/3, -2/3], [-2/3, 16/3]]
    C = np.array([[16 / 3, -2 / 3], [-2 / 3, 16 / 3]])
    Vg = lambda e: 1j * g_s * sl(e)

    def amps(e1, e2):
        legs = {"1": (p1, Vg(e1)), "2": (p2, Vg(e2)), "H": (-p5, VH)}
        A = [np.zeros((4, 4), complex), np.zeros((4, 4), complex)]
        for perm in itertools.permutations(("1", "2", "H")):
            q, M = p3.copy(), np.eye(4, dtype=complex)
            for i, x in enumerate(perm):
                k, V = legs[x]
                M = M @ V
                q = q - k
                if i < 2:
                    M = M @ prop(q)
            A[0 if [x for x in perm if x != "H"] == ["1", "2"] else 1] += M
        k = p1 + p2
        V3 = g_s * (dot(e1, e2) * (p1 - p2) + e2 * dot(p2 + k, e1) + e1 * dot(-k - p1, e2))
        Ms = np.zeros((4, 4), complex)
        for m in range(4):
            gl = 1j * g_s * Gm[m] * g[m, m]
            Ms += V3[m] * (gl @ prop(-p4 - p5) @ VH + VH @ prop(p3 + p5) @ gl)
        Ms *= -1j / dot(k, k)
        A[0] += -1j * Ms          # f^{abc} T^c = -i [T^a, T^b]
        A[1] += 1j * Ms
        return A
    eps = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0])]
    b_gg = 0.0
    for e1 in eps:
        for e2 in eps:
            A = amps(e1, e2)
            b_gg += sum(C[i, j] * np.trace(P3 @ A[i] @ P4 @ bar(A[j])) for i in range(2) for j in range(2)).real
    Aw, A0 = amps(p1 / p1[0], eps[0]), amps(eps[0], eps[0])
    ward = max(np.abs(P3 @ Aw[i] @ P4).max() for i in range(2)) / max(np.abs(P3 @ A0[i] @ P4).max() for i in range(2))
    return float(b_qq), float(b_gg), float(ward)


def finding1(N, rs, doc, r):
    mom = doc["kinematics"]["momenta"]
    mt = doc["kinematics"]["top_mass"]
    bq, bg, w = dirac_born(mom, mt, g_htt=1.0)
    bq_lit, bg_lit, _ = dirac_born(mom, mt, g_htt=1.0 / math.sqrt(2.0))
    pub = {"qqbar": r["channels"]["qqbar"]["born_spin_colour_sum"], "gg": r["channels"]["gg"]["born_spin_colour_sum"]}
    return {
        "convention": "g_s = 1 and a unit Higgs-top vertex |g_Htt| = 1, i.e. y_t/sqrt(2) = 1 in Standard Model Yukawa notation "
                      "(L contains -(y_t/sqrt2) H tbar t with m_t = y_t v/sqrt2, so the Feynman-rule vertex is -i y_t/sqrt2 = -i m_t/v). "
                      "The shorthand 'g_s = y_t = 1' in the input packages' labels denotes this same unit vertex; it does NOT mean y_t = 1 "
                      "with a vertex 1/sqrt2. Physical values: multiply by g_s^8 (g_Htt)^2 = (4 pi alpha_s)^4 (m_t/v)^2 (the (16 pi^2)^-2 "
                      "loop factor is already included).",
        "public_statements": {"ONE_LOOP_SQUARED.md": "a unit Higgs-top vertex coupling (y_t/sqrt2 = 1)",
                              "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json normalization": doc["normalization"]},
        "event_momenta_GeV": mom, "m_t_GeV": mt,
        "born_dirac_unit_vertex_GeV-2": {"qqbar": bq, "gg": bg},
        "born_used_by_assembly_GeV-2": pub,
        "rel_dev_unit_vertex": {"qqbar": bq / pub["qqbar"] - 1, "gg": bg / pub["gg"] - 1},
        "born_dirac_literal_y_t_equal_1_GeV-2": {"qqbar": bq_lit, "gg": bg_lit},
        "ratio_literal_y_t_over_published": {"qqbar": bq_lit / pub["qqbar"], "gg": bg_lit / pub["gg"]},
        "gg_ward_identity_rel": w,
        "no_factor_changed": "every number of this package keeps the input normalization; no factor 2 or other conversion is applied",
    }


# ============================================================================ FINDING 2: gg budgets A and B (released gg engine)
def finding2(N, gv, r):
    files = gv.load(gv.HERE)
    res = json.loads(files["results.json"])
    env = gv.Env()
    mom = [[gv.dec(x) for x in row] for row in res["one_loop_inputs"]["momenta_GeV"]]
    tree = gv.tree_gg_tth(env, mom)
    clos = gv.compute_closure(res, env, tree, rge=False)
    gB = Decimal(clos["gate_B_GeV-2"])
    hl = res["headline"]["scales"]
    out = {"gate_B_GeV-2": clos["gate_B_GeV-2"], "scales": {}}
    for sc in SCALES:
        gsc = GG_SC[sc]
        f = clos["scales"][gsc]["H2_finite_remainder"]
        a, b = f["budget_A_upgraded_M1_eps1"], f["budget_B_legacy_inputs_json"]
        v = r["channels"]["gg"]["scales"][sc]
        hb = v["hard_BN_minimal"]
        cross, u_cross = hb["two_Re_H1const_H1light"], hb["u_two_Re_H1const_H1light_modelled"]
        H2A, H2B = Decimal(f["upgraded_M1_eps1"]["H2_BN"]), Decimal(f["legacy_inputs_json"]["H2_BN"])
        uA_floor = float(Decimal(a["total_with_binary64_floor_over_gate_B"]) * gB)
        uA_base = float(Decimal(a["total_baseline_over_gate_B"]) * gB)
        uB = float(Decimal(b["total_over_gate_B"]) * gB)
        lr, lb = v["laurent"]["renormalized"]["0"], v["laurent"]["bare"]["0"]
        m2b = Decimal(clos["scales"][gsc]["M2_bare_443_eps0"]["value"])
        ren2_A = m2b + Decimal(f["upgraded_M1_eps1"]["Delta_UV_eps0"])
        ren2_B = m2b + Decimal(f["legacy_inputs_json"]["Delta_UV_eps0"])
        out["scales"][sc] = {
            "H2_two_loop_finite_remainder": {
                "what": "2Re<H0|H2>_nl1 alone (the released H^(2,gg,n_l^1)), minimal Becher-Neubert",
                "central_budget_A_upgraded_M1_eps1_GeV-2": str(H2A), "central_budget_B_legacy_inputs_json_GeV-2": str(H2B),
                "published_central_A": hl[gsc]["H2_BN_upgraded_M1_eps1"], "published_central_B": hl[gsc]["H2_BN_legacy_inputs_json"],
                "u_A_baseline_over_gate_B": a["total_baseline_over_gate_B"],
                "u_A_with_binary64_floor_over_gate_B": a["total_with_binary64_floor_over_gate_B"],
                "u_B_legacy_over_gate_B": b["total_over_gate_B"],
                "u_B_one_loop_share": b["one_loop_share_of_total"],
                "u_A_baseline_GeV-2": uA_base, "u_A_with_binary64_floor_GeV-2": uA_floor, "u_B_legacy_GeV-2": uB,
                "published_u_A_floor_over_gate_B": hl[gsc]["u_A_with_binary64_floor_over_gate_B"],
                "published_u_B_over_gate_B": hl[gsc]["u_B_legacy_over_gate_B"],
            },
            "double_virtual_hard": {
                "what": "h_nl1 = 2Re<H0|H2>_nl1 + 2Re<H1_const|H1_light> (cross term counted once, same in both budgets)",
                "cross_GeV-2": cross, "u_cross_modelled_GeV-2": u_cross,
                "budget_A_with_binary64_floor": {"central_GeV-2": float(H2A) + cross, "u_linear_GeV-2": uA_floor + u_cross},
                "budget_B_legacy_inputs_json": {"central_GeV-2": float(H2B) + cross, "u_linear_GeV-2": uB + u_cross},
                "central_A_minus_B_GeV-2": float(H2A - H2B),
            },
            "double_virtual_laurent_renormalized_eps0": {
                "what": "UV-renormalized D_0 = Re 2<M0|M2>_nl1,0 (renormalized) + [|M1|^2]_nl1,0 (one-loop square, not IR subtracted)",
                "one_loop_square_GeV-2": lr["one_loop_squared_nl1"], "u_one_loop_square_GeV-2": lr["u_one_loop_squared"],
                "budget_A_with_binary64_floor": {"two_loop_GeV-2": float(ren2_A), "central_GeV-2": float(ren2_A) + lr["one_loop_squared_nl1"],
                                                 "u_linear_GeV-2": uA_floor + lr["u_one_loop_squared"]},
                "budget_B_legacy_inputs_json": {"two_loop_GeV-2": float(ren2_B), "central_GeV-2": float(ren2_B) + lr["one_loop_squared_nl1"],
                                                "u_linear_GeV-2": uB + lr["u_one_loop_squared"]},
            },
            "double_virtual_laurent_bare_eps0": {
                "what": "bare D_0: no M1(eps^1) packet enters, so budgets A and B coincide (443-graph u_lin + one-loop square)",
                "central_GeV-2": lb["sum"], "u_linear_GeV-2": lb["u_sum_linear"],
            },
        }
    return out


# ============================================================================ FINDING 3: cross-term anatomy
def finding3(N, rs, doc):
    out = {}
    for ch in CHANNELS:
        G = rs.gram(ch)
        for sc in SCALES:
            rows = N.one_loop_vectors(rs, doc, ch, N.SCALES[sc])
            cross = N.cross_term00(rows, G)
            if ch == "qqbar":
                ps, X, dev = [], 0j, 0.0
                for row in rows:
                    M0, A0, L0 = row["M0"], row["renormalized"]["A"][0], row["renormalized"]["L"][0]
                    n = N.herm(M0, G, M0).real
                    if n == 0:
                        continue
                    p = N.herm(M0, G, L0) / n
                    ps.append(p)
                    dev = max(dev, np.linalg.norm(L0 - p * M0) / max(np.linalg.norm(L0), 1e-300))
                    X += 2 * N.herm(M0, G, A0)
                p = ps[0]
                rr, ii = p.real * X.real, p.imag * X.imag
                out[f"{ch}/{sc}"] = {
                    "what": "L_ren = P_ren M0 (pure octet), so 2Re<H1c|H1l> = Re(P_ren conj(2<M0|A_ren>)) = Re P Re X + Im P Im X",
                    "P_ren_eps0": [p.real, p.imag], "P_spread_over_helicities": max(abs(q - p) for q in ps) / abs(p),
                    "L_minus_P_M0_rel_max": dev, "two_M0_A_ren_eps0": [X.real, X.imag],
                    "cross_GeV-2": cross, "Re_times_Re_GeV-2": rr, "Im_times_Im_GeV-2": ii,
                    "Im_times_Im_share_of_cross": ii / cross,
                    "note": "a real-only (Born-projected Re) oracle sees only Re P Re X; the Im x Im part is checked against the "
                            "complex independent holdout"}
            else:
                par = perp = 0.0
                nperp = ntot = 0.0
                for row in rows:
                    M0, A0, L0 = row["M0"], row["renormalized"]["A"][0], row["renormalized"]["L"][0]
                    n = N.herm(M0, G, M0).real
                    al = N.herm(M0, G, A0) / n if n else 0.0
                    Ap = A0 - al * M0
                    par += 2 * N.herm(al * M0, G, L0).real
                    perp += 2 * N.herm(Ap, G, L0).real
                    nperp += N.herm(Ap, G, Ap).real
                    ntot += N.herm(A0, G, A0).real
                out[f"{ch}/{sc}"] = {
                    "what": "per helicity A_ren,0 = alpha M0 + A_perp (Gram metric); a colour-summed Born-projected oracle "
                            "(2Re<M0|M1>) constrains only alpha",
                    "cross_GeV-2": cross, "Born_parallel_part_GeV-2": par, "Born_orthogonal_part_GeV-2": perp,
                    "orthogonal_share_of_cross": perp / cross, "orthogonal_norm_share_of_A": nperp / ntot,
                    "status": "the orthogonal (Born-blind) part is tested only by in-repository routes (OneLOop hybrid, transport "
                              "variant, direct mu = m_t variant); no independent external colour-resolved gg one-loop generator was run"}
    return out


# ============================================================================ required labels (pinned)
def labels():
    gres = json.loads((REPO / "benchmarks/gg-nl1-443-finite-remainder/results.json").read_text())
    labs = gres["required_labels_verbatim"]
    gg_sha = sha(json.dumps(labs, sort_keys=True).encode())
    qtext = (REPO / "benchmarks/qqbar-nl1-87-finite-remainder/README.md").read_text()
    m = re.search(r"## Required public labels \(verbatim\)\n(.*?)\n## ", qtext, re.S)
    qsec = m.group(1).strip() if m else ""
    qc = [ln for ln in qsec.splitlines() if ln.startswith("**(c)")]
    every = [x for g in labs.values() for x in g]
    quoted = {}
    for k, start in QUOTED_LABELS.items():
        hit = [x for x in every if x.startswith(start)]
        quoted[k] = hit[0] if len(hit) == 1 else ""
    quoted["qqbar_c_closure_and_H2"] = qc[0] if qc else ""
    return {"gg_required_labels_sha256": gg_sha, "gg_required_labels_sha256_published": gres["required_labels_sha256"],
            "gg_label_counts_per_group": sorted(len(v) for v in labs.values()),
            "qqbar_required_labels_section_sha256": sha(qsec.encode()), "qqbar_required_labels_count": len([l for l in qsec.splitlines() if l.startswith("**(")]),
            "quoted_exact_text_sha256": {k: sha(v.encode()) for k, v in quoted.items()}, "_quoted": quoted}


# ============================================================================ build
def build():
    t = {}
    w0, c0 = time.perf_counter(), time.process_time()
    N = load_source()
    r, extra, pins, chk = N.full_run()
    frozen_bad = N.compare_frozen(r)
    t["producer_engine_rebuild_and_41_checks"] = {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}
    rs, qv, gv = N.modules()
    doc = N.load_inputs(rs)[0]
    w0, c0 = time.perf_counter(), time.process_time()
    f1 = finding1(N, rs, doc, r)
    t["finding1_dirac_born"] = {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}
    w0, c0 = time.perf_counter(), time.process_time()
    f2 = finding2(N, gv, r)
    t["finding2_gg_budgets_released_engine"] = {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}
    w0, c0 = time.perf_counter(), time.process_time()
    f3 = finding3(N, rs, doc)
    t["finding3_cross_anatomy"] = {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}
    head = N.to_json(N.headline(r))
    rec = {"headline": head, "detail": N.to_json(r), "controls": N.to_json(extra), "finding1": f1, "finding2": f2, "finding3": f3,
           "labels": labels(), "producer_checks": {"count": chk["checks"], "failed": N.to_json(chk["failed"])},
           "producer_pins": pins, "producer_frozen_mismatches": N.to_json(frozen_bad),
           "source_sha256": {p.name: sha(p.read_bytes()) for p in sorted(SRC.iterdir()) if p.is_file()},
           "holdout_sha256": sha(HOLDOUT.read_bytes())}
    rec["holdout"] = holdout_compare(rec)
    rec["timing_s"] = t
    return N, rec


def holdout_compare(rec):
    ho = json.loads(HOLDOUT.read_text())
    n, worst, worst_rel, worst_u, rows = 0, 0.0, 0.0, 0.0, {}
    for b in BLOCKS:
        h, e = rec["headline"].get(b, {}), ho["entries"][b]
        m = 0.0
        pairs = [(q, h.get(q), e[q]) for q in ("hard_BN_nl1", "two_Re_H0_H2_nl1", "two_Re_H1const_H1light")]
        pairs += [(f"{s}/{o}", h.get(s, {}).get(o), e[s][o]) for s in ("laurent_renormalized", "laurent_bare") for o in e[s]]
        for name, a, x in pairs:
            if a is None:
                return {"entries_compared": n, "missing": f"{b}/{name}", "max_abs_diff_GeV-2": float("inf")}
            d = abs(a - x)
            n += 1
            m = max(m, d)
            worst_rel = max(worst_rel, d / max(abs(x), 1e-300) if abs(x) > 1e-20 else 0.0)
        worst = max(worst, m)
        worst_u = max(worst_u, abs(h["hard_BN_nl1"] - e["hard_BN_nl1"]) / h["u_linear"])
        rows[b] = {"max_abs_diff_GeV-2": m, "hard_diff_GeV-2": h["hard_BN_nl1"] - e["hard_BN_nl1"]}
    return {"entries_compared": n, "max_abs_diff_GeV-2": worst, "max_rel_diff_nonzero": worst_rel, "max_hard_diff_over_u": worst_u,
            "per_block": rows, "independent": "Gemini 4 Neon (own reconstruction from the public inputs, frozen before comparison)"}


# ============================================================================ checks
def release_checks(rec):
    """Returns a list of (name, ok, detail). Every negative test must make at least one of these fail."""
    out = []
    add = lambda n, ok, d: out.append((n, bool(ok), d))
    ho = json.loads(HOLDOUT.read_text())
    hc = holdout_compare(rec)
    add("holdout_52_entries", hc["entries_compared"] == 52, hc["entries_compared"])
    add("holdout_abs", hc["max_abs_diff_GeV-2"] <= GATES["holdout_abs"], hc["max_abs_diff_GeV-2"])
    add("holdout_hard_over_u", hc.get("max_hard_diff_over_u", 1e9) <= GATES["holdout_hard_over_u"], hc.get("max_hard_diff_over_u"))
    for b in BLOCKS:
        h = rec["headline"][b]
        d = rec["detail"]["channels"][b.split("/")[0]]["scales"][b.split("/")[1]]
        add(f"exactly_once/{b}", abs(h["hard_BN_nl1"] - h["two_Re_H0_H2_nl1"] - h["two_Re_H1const_H1light"]) <= GATES["exact_once_abs"]
            and h["two_Re_H1const_H1light"] == d["hard_BN_minimal"]["cross_term00_from_laurent_decomposition"], b)
        add(f"unsubtracted_square_not_added/{b}", abs(d["not_to_add"]["minus_hard_cross_term"]) > 1e3 * h["u_linear"], d["not_to_add"]["minus_hard_cross_term"])
        for s, key in (("laurent_renormalized", "renormalized"), ("laurent_bare", "bare")):
            for o, x in d["laurent"][key].items():
                ok = abs(x["two_loop_2Re_M0_M2_nl1"] + x["one_loop_squared_nl1"] - x["sum"]) <= 1e-15 * max(abs(x["sum"]), 1e-30) + 1e-30
                ok = ok and x["sum"] == h.get(s, {}).get(o)
                if not ok:
                    add(f"laurent_parts/{b}/{s}/{o}", False, x)
    add("laurent_parts_all", True, "two-loop + one-loop square = sum, every order, both schemes")
    add("channels_not_added", not any("+" in k for k in rec["headline"]), list(rec["headline"]))
    # FINDING 1
    f1 = rec["finding1"]
    for ch in CHANNELS:
        add(f"F1_born_unit_vertex/{ch}", abs(f1["rel_dev_unit_vertex"][ch]) <= GATES["born_rel"], f1["rel_dev_unit_vertex"][ch])
        add(f"F1_literal_y_t_is_half/{ch}", abs(f1["ratio_literal_y_t_over_published"][ch] - 0.5) <= GATES["born_rel"], f1["ratio_literal_y_t_over_published"][ch])
        add(f"F1_born_matches_assembly/{ch}", abs(f1["born_used_by_assembly_GeV-2"][ch] / f1["born_dirac_unit_vertex_GeV-2"][ch] - 1) <= GATES["born_rel"], ch)
    add("F1_gg_ward", f1["gg_ward_identity_rel"] <= GATES["ward_rel"], f1["gg_ward_identity_rel"])
    # FINDING 2
    f2 = rec["finding2"]
    gB = float(Decimal(f2["gate_B_GeV-2"]))
    for sc in SCALES:
        s = f2["scales"].get(sc, {})
        h2, dv = s.get("H2_two_loop_finite_remainder", {}), s.get("double_virtual_hard", {})
        ok = (h2.get("u_A_with_binary64_floor_over_gate_B") == h2.get("published_u_A_floor_over_gate_B")
              and h2.get("u_B_legacy_over_gate_B") == h2.get("published_u_B_over_gate_B")
              and Decimal(h2.get("central_budget_A_upgraded_M1_eps1_GeV-2", "nan")) == Decimal(h2.get("published_central_A", "0"))
              and Decimal(h2.get("central_budget_B_legacy_inputs_json_GeV-2", "nan")) == Decimal(h2.get("published_central_B", "0")))
        add(f"F2_H2_budgets_recomputed/{sc}", ok, "budget A with floor, budget B, both centrals equal to the gg release")
        A, B = dv.get("budget_A_with_binary64_floor"), dv.get("budget_B_legacy_inputs_json")
        ok = A is not None and B is not None
        if ok:
            hA = rec["headline"][f"gg/{sc}"]
            ok = (abs(A["central_GeV-2"] - hA["hard_BN_nl1"]) <= 1e-18 and abs(A["u_linear_GeV-2"] - hA["u_linear"]) <= GATES["budget_rel"] * hA["u_linear"]
                  and B["u_linear_GeV-2"] > 100 * gB and A["u_linear_GeV-2"] < 0.5 * gB + dv["u_cross_modelled_GeV-2"]
                  and abs(B["central_GeV-2"] - ho["auxiliary"][f"gg/{sc}"]["DV_hard_BN_legacy_M1_eps1_GeV-2"]) <= GATES["aux_abs"]
                  and abs(h2["u_B_legacy_GeV-2"] - ho["auxiliary"][f"gg/{sc}"]["H2_budget_B_legacy_GeV-2"]) <= GATES["budget_rel"] * h2["u_B_legacy_GeV-2"])
        add(f"F2_DV_hard_both_budgets/{sc}", ok, "A (floor) and B side by side; B agrees with the holdout")
        lr = s.get("double_virtual_laurent_renormalized_eps0", {})
        ok = "budget_A_with_binary64_floor" in lr and "budget_B_legacy_inputs_json" in lr
        if ok:
            ok = abs(lr["budget_A_with_binary64_floor"]["central_GeV-2"] - rec["headline"][f"gg/{sc}"]["laurent_renormalized"]["0"]) <= 1e-17
        add(f"F2_DV_ren_eps0_both_budgets/{sc}", ok, "renormalized eps^0 under A and B")
    # FINDING 3
    f3 = rec["finding3"]
    for sc in SCALES:
        q = f3[f"qqbar/{sc}"]
        add(f"F3_qqbar_complex_split/{sc}", abs(q["Re_times_Re_GeV-2"] + q["Im_times_Im_GeV-2"] - q["cross_GeV-2"]) <= GATES["cross_split_rel"] * abs(q["cross_GeV-2"])
            and abs(q["cross_GeV-2"] - rec["headline"][f"qqbar/{sc}"]["two_Re_H1const_H1light"]) <= 1e-18, q["Im_times_Im_share_of_cross"])
        aux = ho["auxiliary"][f"qqbar/{sc}"]
        tol = lambda v: GATES["aux_abs"] + GATES["aux_rel"] * abs(v)
        add(f"F3_qqbar_parts_vs_holdout/{sc}", abs(q["Re_times_Re_GeV-2"] - aux["cross_Re_times_Re"]) <= tol(aux["cross_Re_times_Re"])
            and abs(q["Im_times_Im_GeV-2"] - aux["cross_Im_times_Im"]) <= tol(aux["cross_Im_times_Im"]), [q["Re_times_Re_GeV-2"] - aux["cross_Re_times_Re"], q["Im_times_Im_GeV-2"] - aux["cross_Im_times_Im"]])
        g = f3[f"gg/{sc}"]
        add(f"F3_gg_parallel_plus_orthogonal/{sc}", abs(g["Born_parallel_part_GeV-2"] + g["Born_orthogonal_part_GeV-2"] - g["cross_GeV-2"]) <= GATES["cross_split_rel"] * abs(g["cross_GeV-2"])
            and abs(g["cross_GeV-2"] - rec["headline"][f"gg/{sc}"]["two_Re_H1const_H1light"]) <= 1e-18, g["orthogonal_share_of_cross"])
    add("F3_qqbar_mt_Im_share_0.731", round(f3["qqbar/mu=mt"]["Im_times_Im_share_of_cross"], 3) == 0.731, f3["qqbar/mu=mt"]["Im_times_Im_share_of_cross"])
    # labels
    lab = rec["labels"]
    add("labels_gg_sha256", lab["gg_required_labels_sha256"] == GG_LABELS_SHA256 == lab["gg_required_labels_sha256_published"], lab["gg_required_labels_sha256"])
    add("labels_qqbar_section", lab["qqbar_required_labels_count"] == 3, lab["qqbar_required_labels_section_sha256"])
    if README.exists():
        text = README.read_text()
        miss = [k for k, v in lab["_quoted"].items() if v not in text]
        add("labels_quoted_verbatim_in_README", not miss and all(v for v in lab["_quoted"].values()), miss)
        need = ["0.4816", "0.4299", "109.20", "109.1975", "109.1960", "Budget A", "Budget B", "73.1%", "'t Hooft-Veltman",
                "|g_Htt| = 1", "y_t/sqrt(2) = 1", "Claude Opus 5.5", "Gemini 4 Neon", "52", "not a 1-sigma",
                lab["gg_required_labels_sha256"], lab["qqbar_required_labels_section_sha256"]]
        add("README_required_strings", all(s in text for s in need), [s for s in need if s not in text])
    man = HERE / "MANIFEST.sha256"
    if man.exists():
        rows = [ln.split("  ", 1) for ln in man.read_text().splitlines() if ln.strip()]
        bad = [f for h_, f in rows if not (HERE / f).is_file() or sha((HERE / f).read_bytes()) != h_]
        add("manifest", len(rows) >= 8 and not bad, bad)
    # producer engine
    add("producer_41_checks", rec["producer_checks"]["count"] >= 41 and not rec["producer_checks"]["failed"], rec["producer_checks"])
    add("producer_pins_21", rec["producer_pins"]["files"] == 21 and not rec["producer_pins"]["mismatches"], rec["producer_pins"])
    add("producer_frozen_headline", not rec["producer_frozen_mismatches"], len(rec["producer_frozen_mismatches"]))
    return out


# ============================================================================ negative tests
def _neg(rec, fn):
    x = copy.deepcopy(rec)
    fn(x)
    return x


def _each_block(f):
    def g(x):
        for b in BLOCKS:
            f(x["headline"][b], b, x)
    return g


NEGATIVE = {
    # scale and scheme
    "scale_swap": lambda x: x["headline"].update({"qqbar/mu2=1GeV2": x["headline"]["qqbar/mu=mt"], "qqbar/mu=mt": x["headline"]["qqbar/mu2=1GeV2"]}),
    "scheme_swap_bare_for_renormalized": _each_block(lambda h, b, x: h.update({"laurent_renormalized": h["laurent_bare"]})),
    "catani_H2_mixed_with_BN_cross": lambda x: [x["headline"][f"gg/{sc}"].update({
        "two_Re_H0_H2_nl1": float(json.loads((REPO / "benchmarks/gg-nl1-443-finite-remainder/results.json").read_text())["headline"]["scales"][GG_SC[sc]]["H2_Catani_upgraded_M1_eps1"]),
        "hard_BN_nl1": float(json.loads((REPO / "benchmarks/gg-nl1-443-finite-remainder/results.json").read_text())["headline"]["scales"][GG_SC[sc]]["H2_Catani_upgraded_M1_eps1"]) + x["headline"][f"gg/{sc}"]["two_Re_H1const_H1light"]}) for sc in SCALES],
    # normalization
    "normalization_literal_y_t": lambda x: x["finding1"]["born_dirac_unit_vertex_GeV-2"].update(x["finding1"]["born_dirac_literal_y_t_equal_1_GeV-2"]) or x["finding1"]["rel_dev_unit_vertex"].update({c: x["finding1"]["ratio_literal_y_t_over_published"][c] - 1 for c in CHANNELS}),
    "normalization_factor_2_on_values": _each_block(lambda h, b, x: h.update({"hard_BN_nl1": 2 * h["hard_BN_nl1"]})),
    # sign and conjugation
    "sign_flip_cross": _each_block(lambda h, b, x: h.update({"two_Re_H1const_H1light": -h["two_Re_H1const_H1light"], "hard_BN_nl1": h["two_Re_H0_H2_nl1"] - h["two_Re_H1const_H1light"]})),
    "missing_conjugation_real_only_qqbar": lambda x: [x["finding3"][f"qqbar/{sc}"].update({"Im_times_Im_GeV-2": 0.0}) for sc in SCALES],
    "missing_conjugation_cross": lambda x: [x["headline"][f"qqbar/{sc}"].update({"two_Re_H1const_H1light": x["finding3"][f"qqbar/{sc}"]["Re_times_Re_GeV-2"] - x["finding3"][f"qqbar/{sc}"]["Im_times_Im_GeV-2"]}) for sc in SCALES],
    # flavour and exactly-once
    "flavour_times_five": _each_block(lambda h, b, x: h.update({k: 5 * h[k] for k in ("hard_BN_nl1", "two_Re_H0_H2_nl1", "two_Re_H1const_H1light")})),
    "flavour_times_five_on_cross_only": _each_block(lambda h, b, x: h.update({"two_Re_H1const_H1light": 5 * h["two_Re_H1const_H1light"], "hard_BN_nl1": h["two_Re_H0_H2_nl1"] + 5 * h["two_Re_H1const_H1light"]})),
    "mixed_nl_nh_added_again": lambda x: x["headline"]["qqbar/mu2=1GeV2"].update({"hard_BN_nl1": x["headline"]["qqbar/mu2=1GeV2"]["hard_BN_nl1"] + x["detail"]["channels"]["qqbar"]["scales"]["mu2=1GeV2"]["route_checks"]["nl_nh_subset_published_mixed_light_heavy"]}),
    "unsubtracted_square_added": lambda x: [x["headline"][b].update({"hard_BN_nl1": x["headline"][b]["two_Re_H0_H2_nl1"] + x["detail"]["channels"][b.split("/")[0]]["scales"][b.split("/")[1]]["not_to_add"]["uv_renormalized_one_loop_squared_nl1_eps0"]}) for b in BLOCKS],
    "cross_counted_twice": _each_block(lambda h, b, x: h.update({"hard_BN_nl1": h["hard_BN_nl1"] + h["two_Re_H1const_H1light"]})),
    "channels_added": lambda x: x["headline"].update({"qqbar+gg/mu=mt": x["headline"]["gg/mu=mt"]}),
    # budget omissions
    "budget_B_omitted": lambda x: [x["finding2"]["scales"][sc]["double_virtual_hard"].pop("budget_B_legacy_inputs_json") for sc in SCALES],
    "budget_floor_omitted": lambda x: [x["finding2"]["scales"][sc]["H2_two_loop_finite_remainder"].update({"u_A_with_binary64_floor_over_gate_B": x["finding2"]["scales"][sc]["H2_two_loop_finite_remainder"]["u_A_baseline_over_gate_B"]}) for sc in SCALES],
    "budget_B_renormalized_eps0_omitted": lambda x: x["finding2"]["scales"]["mu=mt"]["double_virtual_laurent_renormalized_eps0"].pop("budget_B_legacy_inputs_json"),
    # holdout and labels
    "holdout_entry_dropped": lambda x: x["headline"]["gg/mu=mt"]["laurent_bare"].pop("-4"),
    "label_tampered": lambda x: x["labels"].update({"gg_required_labels_sha256": "0" * 64}),
}


def run_negatives(N, rec):
    res = {}
    for name, fn in NEGATIVE.items():
        try:
            bad = [c for c in release_checks(_neg(rec, fn)) if not c[1]]
            res[name] = {"failed_checks": len(bad), "first": bad[0][0] if bad else None}
        except Exception as e:        # a crash on corrupted input also counts as failing loudly
            res[name] = {"failed_checks": 1, "first": "exception " + type(e).__name__}
    for m in ["no_conjugation", "identity_gram", "flip_light_sign", "use_total_M_for_A", "scale_mixup", "drop_helicity",
              "add_uv_squared_finite", "nl_factor_in_cross"]:
        _, _, _, chk = N.full_run(mutate=m)
        res["producer:" + m] = {"failed_checks": len(chk["failed"]), "first": str(chk["failed"][0][0]) if chk["failed"] else None}
    return res


# ============================================================================ frozen comparison and main
def _floats(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _floats(v, path + "/" + str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _floats(v, path + f"[{i}]")
    elif isinstance(x, float):
        yield path, x


def compare_results(rec, frozen):
    bad = []
    for key, fkey in (("headline", "headline"), ("finding1", "finding1_normalization"), ("finding2", "finding2_budgets"),
                      ("finding3", "finding3_cross_term"), ("holdout", "holdout_comparison")):
        now = dict(_floats(rec[key]))
        if fkey not in frozen:
            bad.append((fkey, "missing", None))
        for p, v in _floats(frozen.get(fkey, {})):
            if "wall_s" in p or "cpu_s" in p:
                continue
            a = now.get(p)
            if a is None or abs(a - v) > GATES["frozen_rel"] * max(abs(v), 1e-30):
                bad.append((key + p, v, a))
    return bad


def main(argv):
    w0, c0 = time.perf_counter(), time.process_time()
    N, rec = build()
    checks = release_checks(rec)
    negs = run_negatives(N, rec) if "--quick" not in argv else {}
    neg_ok = all(v["failed_checks"] > 0 for v in negs.values())
    if "--write" in argv:
        RESULTS.write_text(json.dumps(results_doc(rec, checks, negs), indent=1, ensure_ascii=True) + "\n")
    frozen = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    fbad = compare_results(rec, frozen) if frozen else [("results.json", "missing", None)]
    failed = [c for c in checks if not c[1]]
    ok = not failed and not fbad and neg_ok
    rep = {"verdict": "PASS" if ok else "FAIL", "checks": len(checks), "failed": failed, "frozen_mismatches": fbad[:20],
           "negative_tests": negs, "negative_tests_all_fail_loudly": neg_ok, "holdout": rec["holdout"],
           "timing_s": rec["timing_s"] | {"verify_total": {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}}}
    if "--json" in argv:
        print(json.dumps(rep, indent=1, default=str))
    else:
        for b in BLOCKS:
            h = rec["headline"][b]
            print(f"{b:16s} h_nl1 = {h['hard_BN_nl1']:+.12e} +- {h['u_linear']:.2e}  [2Re<H0|H2> {h['two_Re_H0_H2_nl1']:+.12e}, "
                  f"2Re<H1c|H1l> {h['two_Re_H1const_H1light']:+.12e}]")
        for sc in SCALES:
            d = rec["finding2"]["scales"][sc]["double_virtual_hard"]
            print(f"gg/{sc:12s} budget A (floor) {d['budget_A_with_binary64_floor']['central_GeV-2']:+.12e} +- {d['budget_A_with_binary64_floor']['u_linear_GeV-2']:.3e}"
                  f" | budget B (legacy) {d['budget_B_legacy_inputs_json']['central_GeV-2']:+.12e} +- {d['budget_B_legacy_inputs_json']['u_linear_GeV-2']:.3e}")
        hc = rec["holdout"]
        print(f"holdout: {hc['entries_compared']} entries, max |diff| {hc['max_abs_diff_GeV-2']:.3e} GeV^-2, max hard diff/u {hc['max_hard_diff_over_u']:.2e}")
        print(f"checks {len(checks)} (failed {len(failed)}), producer checks {rec['producer_checks']['count']}, negative tests "
              f"{sum(v['failed_checks'] > 0 for v in negs.values())}/{len(negs)} fail loudly, frozen mismatches {len(fbad)}")
        for c in failed:
            print("FAILED", c[0], c[2])
        print("VERDICT:", rep["verdict"])
    return 0 if ok else 1


def results_doc(rec, checks, negs):
    meta = json.loads((HERE / "release_meta.json").read_text())
    lab = dict(rec["labels"])
    lab["quoted_exact_text"] = lab.pop("_quoted")
    return {**meta, "headline": rec["headline"], "finding1_normalization": rec["finding1"], "finding2_budgets": rec["finding2"],
            "finding3_cross_term": rec["finding3"], "holdout_comparison": rec["holdout"], "required_labels": lab,
            "laurent_detail_and_poles": {c: {s: {k: rec["detail"]["channels"][c]["scales"][s][k] for k in ("laurent", "not_to_add", "poles", "hard_BN_minimal")}
                                             for s in SCALES} for c in CHANNELS},
            "producer_engine": {"checks": rec["producer_checks"], "pins": rec["producer_pins"], "frozen_headline_mismatches": rec["producer_frozen_mismatches"],
                                "controls": rec["controls"], "source_sha256": rec["source_sha256"]},
            "holdout_file_sha256": rec["holdout_sha256"],
            "release_checks": {"count": len(checks), "failed": [c[0] for c in checks if not c[1]]},
            "negative_tests": negs, "gates": GATES,
            "timing_s_table_arithmetic_this_build": rec["timing_s"]}


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
