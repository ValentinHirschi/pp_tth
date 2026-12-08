"""Standalone sector-87 Born increments and prior + sector-87 cumulatives.

Previous cumulatives (read only; both contain the direct three- and four-line
terms, the twelve five-line T1 corner words -- two of which are the sector-87
corners of rows 41/42 -- sector 31 and all 2,364 five-to-four daughters):

  n_l^1 D0937+D0939: reduction/fixtures/two-loop-gg-sector149-dotted-born.json
  n_l^0 D0496:       reduction/fixtures/two-loop-gg-d0496-all-helicity-born.json
                     (route A; published D0496 release, SHA-256 af26351f...)

The confirmation checks of the previous records are those of
sector213_release_cumulative (same helpers, same thresholds).  Only the 569
new sector-87 words are added; the two corners are already counted.

Sector 213 is NOT added here.  Its released increments for both flavours are
in reduction/fixtures/two-loop-gg-sector213-cumulative.json; this script only
checks that that release starts from the same two previous records (same
SHA-256 and identical stored previous values) and that the two word sets are
disjoint (masks 87 and 213), so that prior + 213 + 87 can be formed
elsewhere without double counting.
"""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

from sector87_family import ROOT, mask  # noqa: F401  (puts reduction/cluster on sys.path)
from evaluate_three_line_sunsets import text_pair
from project_undotted_daughters import interference

from sector213_release_cumulative import GROUPS, PREV_D0496, PREV_D0496_SHA256, PREV_D0937, c, gap_phys, gap_series, pad

CUMULATIVE_213 = ROOT / "reduction/fixtures/two-loop-gg-sector213-cumulative.json"
LEDGER_213 = ROOT / "reduction/fixtures/two-loop-gg-sector213-ledger.json"
LABELS = ("new_daughters", "direct_only", "new", "new_direct_native_part", "new_induced_part", "known_two_T1_rows")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release", type=Path, help="sector87-release.json.gz")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 50
    rel = json.loads(gzip.decompress(args.release.read_bytes()))
    shas = rel["inputs_sha256"]["packets_logical"]
    mt = 173.3
    checks = {}
    out = {"schema": "ttH-sector87-release-cumulative-v1", "conventions": (
        "2 Re sum_h conj(B_h) G M_h in GeV^-2, unaveraged; n_l^1 per light flavour. Raw: Laurent eps^-4..0 with "
        "d^Dk/(i pi^(D/2)) per loop and phase -i/[(16 pi^2)^2 mt], mt=173.3 GeV. 'exp': finite part after "
        "multiplying by exp(2 gamma_E eps). One massive top. Boundaries s4/s0 = the two T1 transports. "
        "'cumulative' = previous + sector 87 only (sector 213 not included)."),
        "flavours": {}}

    # ---- n_l^1 previous ---------------------------------------------------
    raw = PREV_D0937.read_bytes()
    prev = json.loads(raw)
    if (prev["chart"] != rel["chart"] or prev["packed_pair_logical_sha256"] != shas["n_l^1_D0937+D0939"]
            or prev["Laurent_orders"] != rel["regulator_orders"]):
        raise ValueError("n_l^1 previous: different event, packet or orders")
    g = max(gap_phys(interference(prev["complex_Born_cumulative"][b], mt), prev["n_l^1_Born_cumulative"][b]) for b in ("s4", "s0"))
    checks["n_l^1_previous_physical_from_complex_max_abs_GeV-2"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-33"):
        raise ValueError("n_l^1 previous: physical values not reproduced")
    prev_complex = {"n_l^1_D0937+D0939": prev["complex_Born_cumulative"]}
    prev_sha = {"n_l^1_D0937+D0939": hashlib.sha256(raw).hexdigest()}

    # ---- n_l^0 previous ---------------------------------------------------
    raw = PREV_D0496.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PREV_D0496_SHA256:
        raise ValueError("n_l^0 previous: the D0496 release fixture changed; re-verify its previous physics first")
    p496 = json.loads(raw)
    born = p496["singlet_by_column_full"][16]
    A = p496["born_interference"]["route_A_project_before_IBP"]
    if (p496["chart"] != rel["chart"] or p496["packet_logical_sha256"] != shas["n_l^0_D0496"]
            or p496["orders"] != rel["regulator_orders"]):
        raise ValueError("n_l^0 previous: different event, packet or orders")
    g = mp.mpf(0)
    for b in ("s4", "s0"):
        g = max(g, gap_phys(interference(born["cumulative_" + b], mt), A["cumulative_" + b]))
        g = max(g, gap_phys(interference(born["previous_" + b], mt), A["previous_" + b]))
    checks["n_l^0_previous_physical_from_complex_max_abs_GeV-2"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-33"):
        raise ValueError("n_l^0 previous: physical values not reproduced")
    g = mp.mpf(0)
    for b in ("s4", "s0"):
        total = [c(x) for x in pad(born["previous_" + b])]
        for k in GROUPS:
            total = [t + c(y) for t, y in zip(total, pad(born[k]))]
        g = max(g, gap_series([text_pair(z) for z in total], born["cumulative_" + b]))
    checks["n_l^0_cumulative_equals_previous_plus_groups_max_scaled"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-35"):
        raise ValueError("n_l^0 previous: cumulative != previous + groups")
    proj = rel["Born_projectors_conj_B_G_m"]["n_l^0_D0496"]
    stored = [[str(u), str(v)] for u, v in (h["projector_conj_B_G_m"] for h in p496["all_helicities"])]
    if stored != proj:
        raise ValueError("n_l^0 previous: different Born projector")
    pm = [mp.mpc(mp.mpf(Q(u).numerator) / Q(u).denominator, mp.mpf(Q(v).numerator) / Q(v).denominator) for u, v in proj]
    g = mp.mpf(0)
    for n in range(5):
        terms = [p * c(h["singlet_cumulative_s4"][n]) for p, h in zip(pm, p496["all_helicities"])]
        g = max(g, abs(c(born["cumulative_s4"][n]) - mp.fsum(terms)) / max(1, sum(map(abs, terms))))
    checks["n_l^0_previous_cumulative_explicit_helicity_sum_max_scaled"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-34"):
        raise ValueError("n_l^0 previous: explicit helicity sum differs")
    cov = p496["coverage"]["integrated_labels_from_substitutions"]
    if cov["five_line_T1"] != 12 or cov["five_to_four_daughters"] != 2364:
        raise ValueError("n_l^0 previous: unexpected coverage")
    prev_complex["n_l^0_D0496"] = {b: born["cumulative_" + b] for b in ("s4", "s0")}
    prev_sha["n_l^0_D0496"] = hashlib.sha256(raw).hexdigest()

    # ---- sector-213 release: same base, disjoint words (not added) --------
    raw213 = CUMULATIVE_213.read_bytes()
    c213 = json.loads(raw213)
    led213 = json.loads(LEDGER_213.read_bytes())
    same = {}
    for fname in ("n_l^1_D0937+D0939", "n_l^0_D0496"):
        blk = c213["flavours"][fname]
        same[fname] = blk["previous_sha256"] == prev_sha[fname] and all(
            gap_phys(blk["boundaries"][b]["previous"], interference(prev_complex[fname][b], mt)) == 0 for b in ("s4", "s0"))
    if not all(same.values()):
        raise ValueError(f"the sector-213 release starts from other previous records: {same}")
    words87 = {tuple(w) for w in rel["direct_only_words"]} | {tuple(w) for w in rel["known_T1_corner_words"]}
    if any(mask(w) != 87 for w in words87) or led213["sector213"]["distinct_words_integrated"] != 571:
        raise ValueError("word-set bookkeeping")
    out["sector213_release_reference"] = {
        "fixture": str(CUMULATIVE_213.relative_to(ROOT)),
        "sha256": hashlib.sha256(raw213).hexdigest(),
        "same_previous_records_and_values": same,
        "word_sets_disjoint_by_mask": "sector 87: all 571 words have mask 87; sector 213: all 571 words have mask 213",
        "tracked_in_commit": "bad5b74 (Integrate the sector-213 daughters in both all-spin gluon amplitudes)",
        "sector213_new_increment_s4_for_reference_only": {
            fname: {k: c213["flavours"][fname]["boundaries"]["s4"]["sector213_new"][k]
                    for k in ("twice_real_raw_measure_GeV_minus2", "finite_with_exp_2gammaE_epsilon_GeV_minus2")}
            for fname in ("n_l^1_D0937+D0939", "n_l^0_D0496")
        },
        "note": (
            "Both sector-213 increments (n_l^1 and n_l^0 D0496) are released there; they are not added here. "
            "This supersedes the sector-87 campaign note that no sector-213 n_l^0 Born increment exists."
        ),
    }

    # ---- increments and cumulatives ---------------------------------------
    for fname, f in rel["flavours"].items():
        bornres = rel["results"][rel["columns"][f["Born"]]]
        phys = rel["Born_interference_GeV_minus2"][fname]
        block = {"previous_record": str((PREV_D0937 if fname.startswith("n_l^1") else PREV_D0496).relative_to(ROOT)),
                 "previous_sha256": prev_sha[fname], "boundaries": {}}
        for b in ("s4", "s0"):
            inc = bornres["new"][b]["laurent"]
            total = [text_pair(c(x) + c(y)) for x, y in zip(prev_complex[fname][b], inc)]
            block["boundaries"][b] = {
                "previous": interference(prev_complex[fname][b], mt),
                **{f"sector87_{k}": phys[k][b] for k in LABELS},
                "sector87_new_increment_complex": inc,
                "cumulative": interference(total, mt),
                "complex_Born_cumulative": total,
            }
        out["flavours"][fname] = block

    # Measured boundary dependence (the two T1 transports differ; s4 - s0 is not zero).
    bdep = {}
    for fname in rel["flavours"]:
        phys = rel["Born_interference_GeV_minus2"][fname]
        bdep[fname] = {}
        for k in ("new_daughters", "direct_only", "new", "known_two_T1_rows", "all"):
            a, b = phys[k]["s4"], phys[k]["s0"]
            bdep[fname][k] = {
                "raw_by_order_eps^-4..0": [mp.nstr(mp.mpf(x) - mp.mpf(y), 3) for x, y in zip(
                    a["twice_real_raw_measure_GeV_minus2"], b["twice_real_raw_measure_GeV_minus2"], strict=True)],
                "finite_with_exp_2gammaE_epsilon": mp.nstr(mp.mpf(a["finite_with_exp_2gammaE_epsilon_GeV_minus2"])
                                                           - mp.mpf(b["finite_with_exp_2gammaE_epsilon_GeV_minus2"]), 3),
            }
    out["Born_s4_minus_s0_GeV_minus2"] = bdep

    # Continuity with the campaign cumulative (pinned first-run values).
    pin = json.loads((ROOT / "reduction/fixtures/two-loop-gg-sector87-first-run.json").read_bytes())
    g = mp.mpf(0)
    for fname in rel["flavours"]:
        for b in ("s4", "s0"):
            g = max(g, gap_phys(out["flavours"][fname]["boundaries"][b]["sector87_new"], pin["Born_interference_GeV_minus2"][fname]["new"][b]))
    checks["increments_equal_first_run_max_abs_GeV-2"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-36"):
        raise ValueError("increment differs from the campaign run")
    out["checks"] = checks
    args.output.write_text(json.dumps(out, indent=1) + "\n")
    summary = {}
    for fname, blk in out["flavours"].items():
        s4 = blk["boundaries"]["s4"]
        summary[fname] = {k: [s4[k]["twice_real_raw_measure_GeV_minus2"][-1], s4[k]["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
                          for k in ("previous", "sector87_new_daughters", "sector87_direct_only", "sector87_new", "cumulative")}
    print(json.dumps({"finite_raw_exp_s4": summary, "checks": checks}, indent=1))


if __name__ == "__main__":
    main()
