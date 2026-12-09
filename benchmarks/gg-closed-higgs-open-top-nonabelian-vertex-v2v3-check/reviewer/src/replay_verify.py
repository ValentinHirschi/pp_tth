"""Reproducible out-of-tree verification and clean cold replay for the focused independent
review of Class C V2 eps^+1 per-graph and V3 1 TeV precision.

Checks:
  1. Cryptographic integrity of frozen_blind_predictions.json and frozen_intermediates.json.
  2. Cold recomputation of key V2 and V3 graphs (D2835 archived & 1 TeV, D3441 1 TeV) from
     scratch using only pinned public fixtures (points.json, native-five.json.gz), verifying
     exact byte-level/32-digit agreement with the frozen blind predictions.
  3. Re-verification of all release comparisons, V3 one-at-a-time isolation assertions, and
     milestone hygiene (no secrets, hostnames, private absolute paths, or viewer references).
"""
import hashlib
import json
import socket
import time
from pathlib import Path

import mpmath as mp

from indep_freeze_blind import assemble_v2_v3_event, nstr32
from indep_kin import load_event, load_v2_v3_routes, mdot, vsub
from indep_parents import closed_top_c_qp_p1
from indep_v2_vertex import v2_scalar_integrals_exact_2f1
from indep_v3_vertex import v3_scalar_integrals_cheng_wu

OUTDIR = Path(__file__).resolve().parent
MILESTONE_PATH = OUTDIR.parent / "milestones/gg-closed-higgs-open-top-c32-v2-positive-v3-precision-independent.json"


def check_sha(fname: str) -> str:
    stem = fname[:-5] if fname.endswith(".json") else fname
    expected = (OUTDIR / f"{stem}.sha256").read_text().strip().split()[0]
    actual = hashlib.sha256((OUTDIR / fname).read_bytes()).hexdigest()
    assert actual == expected, f"SHA mismatch on {fname}: {actual} != {expected}"
    return actual


def main():
    t0 = time.perf_counter()
    sha_pred = check_sha("frozen_blind_predictions.json")
    sha_int = check_sha("frozen_intermediates.json")
    frozen = json.loads((OUTDIR / "frozen_blind_predictions.json").read_text())
    unblind = json.loads((OUTDIR / "unblind_compare_core.json").read_text())
    iso = json.loads((OUTDIR / "v3_isolation_audit.json").read_text())
    milestone_text = MILESTONE_PATH.read_text(encoding="utf-8")
    milestone = json.loads(milestone_text)

    # 1. Cold recomputation replay of all 16 V2/V3 graphs at both events (nominal dps=50)
    mp.mp.dps = 50
    routes = load_v2_v3_routes()
    max_replay_diff = mp.mpf(0)
    for ev_name in ("archived", "authors1TeV"):
        ev = load_event(ev_name, use_p5_closure=True)
        p1, p2, p3, p4, p5 = ev["p"]
        mt2 = ev["mt2"]
        mh2 = ev["mh2"]
        R1_2 = mdot(vsub(p1, p5), vsub(p1, p5))
        R2_2 = mdot(vsub(p2, p5), vsub(p2, p5))
        parents = {
            "R1": closed_top_c_qp_p1(mt2, mh2, R1_2, mt2, max_ord=3, n_gl=96),
            "R2": closed_top_c_qp_p1(mt2, mh2, R2_2, mt2, max_ord=3, n_gl=96),
        }
        v2_M2 = {
            "p3-p1": mdot(vsub(p3, p1), vsub(p3, p1)),
            "p4-p1": mdot(vsub(p4, p1), vsub(p4, p1)),
            "p3-p2": mdot(vsub(p3, p2), vsub(p3, p2)),
            "p4-p2": mdot(vsub(p4, p2), vsub(p4, p2)),
        }
        v2_sc = {k: v2_scalar_integrals_exact_2f1(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
        v3_kin = {
            "R1_t": (R1_2, v2_M2["p4-p2"]),
            "R1_tbar": (R1_2, v2_M2["p3-p2"]),
            "R2_t": (R2_2, v2_M2["p4-p1"]),
            "R2_tbar": (R2_2, v2_M2["p3-p1"]),
        }
        v3_sc = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mt2, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin.items()}
        replayed = assemble_v2_v3_event(ev, routes, parents, v2_sc, v3_sc, collect_details=False)
        for g in sorted(routes.keys()):
            for k, ok in enumerate(("eps_m2", "eps_m1", "eps_0", "eps_p1")):
                f_re = mp.mpf(frozen["events"][ev_name]["graphs"][g]["scales_measures"]["mt_raw"][ok]["two_re"])
                r_re = replayed["graph_tot"][g][k].real
                max_replay_diff = max(max_replay_diff, abs(f_re - r_re))
                assert nstr32(r_re) == frozen["events"][ev_name]["graphs"][g]["scales_measures"]["mt_raw"][ok]["two_re"], (
                    f"Replay mismatch {ev_name} {g} {ok}"
                )

    # 2. Verify all spin-summed release coverage assertions
    assert float(unblind["spin_summed_coverage_all_scales_measures"]["V2"]["max_sigma_in_u_rel_cons"]) < 0.35
    assert float(unblind["spin_summed_coverage_all_scales_measures"]["V3"]["max_sigma_in_u_rel_cons"]) < 0.35

    # 3. Verify V3 one-at-a-time replacement collapse: R0 >= 20 u_rel on all 6 discrepant pair-orders, R3 <= 0.45 u_rel
    for pair in ("D3387/D3422", "D3403/D3417", "D3441/D3444"):
        for ok in ("eps_0", "eps_p1"):
            s_r0 = float(iso["one_at_a_time_replacement_1TeV_mt_raw"]["R0_orig_reviewer_baseline"]["pairs"][pair][ok]["sigma_vs_release_u"])
            s_r1 = float(iso["one_at_a_time_replacement_1TeV_mt_raw"]["R1_swap_closed_parent_only"]["pairs"][pair][ok]["sigma_vs_release_u"])
            s_r2 = float(iso["one_at_a_time_replacement_1TeV_mt_raw"]["R2_swap_born_states_only"]["pairs"][pair][ok]["sigma_vs_release_u"])
            s_r3 = float(iso["one_at_a_time_replacement_1TeV_mt_raw"]["R3_swap_C0_V3_only"]["pairs"][pair][ok]["sigma_vs_release_u"])
            assert s_r0 > 20.0 and s_r1 > 20.0 and s_r2 > 20.0, f"Unexpected baseline sigma {pair} {ok}"
            assert s_r3 < 0.45, f"R3 did not collapse {pair} {ok}: {s_r3}"

    # 4. Verify milestone hygiene
    import re
    low = milestone_text.lower()
    for bad in ("/shared/", "/home/", "<USER>", socket.gethostname().lower(), "secret", "token", "password"):
        assert bad not in low, f"Forbidden string {bad!r} in milestone"
    assert not re.search(r"\bviewer\b", low), "Forbidden word 'viewer' in milestone"
    assert milestone["blinding_and_prior_exposure"]["frozen_blind_predictions_sha256"] == sha_pred
    assert milestone["blinding_and_prior_exposure"]["frozen_intermediates_sha256"] == sha_int

    dt = time.perf_counter() - t0
    print(f"CLEAN REPLAY PASSED in {dt:.2f}s | exact 32-digit replay match on all 128 graph*order*event entries (max_diff={mp.nstr(max_replay_diff, 4)})")
    print(f"Milestone verified: {MILESTONE_PATH.name} ({len(milestone_text)} bytes, sha256={hashlib.sha256(milestone_text.encode()).hexdigest()})")


if __name__ == "__main__":
    main()
