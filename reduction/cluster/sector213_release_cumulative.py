"""Add the 569 new sector-213 words to both previous Born cumulatives.

Previous cumulatives (read only; both contain the direct three- and four-line
terms, the twelve five-line T1 corner words -- two of which are the sector-213
corners -- sector 31 and all 2,364 five-to-four daughters):

  n_l^1 D0937+D0939: reduction/fixtures/two-loop-gg-sector149-dotted-born.json
  n_l^0 D0496:       reduction/fixtures/two-loop-gg-d0496-all-helicity-born.json
                     (route A, projection before IBP; central columns only),
                     the published D0496 release, SHA-256 af26351f... required

Confirmation checks on each previous record before use: event, orders and the
helicity-packet hash equal those of the release; the stored physical numbers
are reproduced from the stored complex series; for D0496 also the internal sum
cumulative = previous + five-to-four groups, the explicit 16-helicity sum of
the stored per-helicity cumulatives, and its s4/s0 consistency.  The n_l^1
increment and cumulative must equal the first sector-213 run (pinned).
Only the 569 new words are added; the two corners are already counted.
"""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

from sector213_family import ROOT  # noqa: F401  (puts reduction/cluster on sys.path)
from evaluate_three_line_sunsets import text_pair
from project_undotted_daughters import interference

from sector213_pinned import first_run_n_l1

PREV_D0937 = ROOT / "reduction/fixtures/two-loop-gg-sector149-dotted-born.json"
PREV_D0496 = ROOT / "reduction/fixtures/two-loop-gg-d0496-all-helicity-born.json"
# Published D0496 release fixture.  Its route-A previous and cumulative series
# were verified equal (every order, s4 and s0) to those this release first used
# (fixture digest c2fc0302...) before this digest was adopted.
PREV_D0496_SHA256 = "af26351fcef2e0d724f3192b51050c2a4f3503d51e9689dc77560e7f8c8ddc25"
GROUPS = ("undotted_110", "sector_85", "sector_92", "sector_156", "sector_149")
LABELS = ("new_daughters", "direct_only", "new", "new_direct_native_part", "new_induced_part", "known_two_T1_rows")


def c(z):
    return mp.mpc(*z)


def gap_series(a, b):
    return max(abs(c(x) - c(y)) / max(1, abs(c(y))) for x, y in zip(a, b, strict=True))


def gap_phys(a, b):
    xs = [*a["twice_real_raw_measure_GeV_minus2"], a["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
    ys = [*b["twice_real_raw_measure_GeV_minus2"], b["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
    return max(abs(mp.mpf(x) - mp.mpf(y)) for x, y in zip(xs, ys, strict=True))


def pad(v, n=5):
    v = v["laurent"] if isinstance(v, dict) else v
    return [["0", "0"]] * (n - len(v)) + list(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release", type=Path, help="sector213-release-500.json.gz")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 50
    rel = json.loads(gzip.decompress(args.release.read_bytes()))
    shas = rel["inputs_sha256"]["packets_logical"]
    checks = {}
    out = {"schema": "ttH-sector213-release-cumulative-v2", "conventions": (
        "2 Re sum_h conj(B_h) G M_h in GeV^-2, unaveraged; n_l^1 per light flavour. Raw: Laurent eps^-4..0 with "
        "d^Dk/(i pi^(D/2)) per loop and phase -i/[(16 pi^2)^2 mt], mt=173.3 GeV. 'exp': finite part after "
        "multiplying by exp(2 gamma_E eps). One massive top. Boundaries s4/s0 = the two T1 transports."),
        "flavours": {}}

    # ---- n_l^1 D0937+D0939 ------------------------------------------------
    raw = PREV_D0937.read_bytes()
    prev = json.loads(raw)
    if (prev["chart"] != rel["chart"] or prev["packed_pair_logical_sha256"] != shas["n_l^1_D0937+D0939"]
            or prev["Laurent_orders"] != rel["regulator_orders"]):
        raise ValueError("n_l^1 previous: different event, packet or orders")
    mt = 173.3
    g = max(gap_phys(interference(prev["complex_Born_cumulative"][b], mt), prev["n_l^1_Born_cumulative"][b]) for b in ("s4", "s0"))
    checks["n_l^1_previous_physical_from_complex_max_abs_GeV-2"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-33"):
        raise ValueError("n_l^1 previous: physical values not reproduced")
    prev_complex = {"n_l^1_D0937+D0939": prev["complex_Born_cumulative"]}
    prev_sha = {"n_l^1_D0937+D0939": hashlib.sha256(raw).hexdigest()}

    # ---- n_l^0 D0496 ------------------------------------------------------
    raw = PREV_D0496.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PREV_D0496_SHA256:
        raise ValueError("n_l^0 previous: the D0496 release fixture changed; re-verify its previous physics first")
    p496 = json.loads(raw)
    born = p496["singlet_by_column_full"][16]
    A = p496["born_interference"]["route_A_project_before_IBP"]
    coverage = p496["coverage"]["integrated_labels_from_substitutions"]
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
    checks["n_l^0_previous_s4_minus_s0_finite_raw_GeV-2"] = mp.nstr(
        mp.mpf(A["cumulative_s4"]["twice_real_raw_measure_GeV_minus2"][-1]) - mp.mpf(A["cumulative_s0"]["twice_real_raw_measure_GeV_minus2"][-1]), 6)
    t1 = coverage
    if t1["five_line_T1"] != 12 or t1["five_to_four_daughters"] != 2364:
        raise ValueError("n_l^0 previous: unexpected coverage")
    prev_complex["n_l^0_D0496"] = {b: born["cumulative_" + b] for b in ("s4", "s0")}
    prev_sha["n_l^0_D0496"] = hashlib.sha256(raw).hexdigest()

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
                **{f"sector213_{k}": phys[k][b] for k in LABELS},
                "sector213_new_increment_complex": inc,
                "cumulative": interference(total, mt),
                "complex_Born_cumulative": total,
            }
        out["flavours"][fname] = block

    # Continuity with the first sector-213 run (n_l^1 only).
    old = first_run_n_l1()
    g = mp.mpf(0)
    for b in ("s4", "s0"):
        new_b = out["flavours"]["n_l^1_D0937+D0939"]["boundaries"][b]
        g = max(g, gap_phys(new_b["sector213_new"], old["boundaries"][b]["sector213_new_increment"]))
        g = max(g, gap_phys(new_b["cumulative"], old["boundaries"][b]["cumulative"]))
    checks["n_l^1_equals_first_run_cumulative_born_max_abs_GeV-2"] = mp.nstr(g, 6)
    if g > mp.mpf("1e-36"):
        raise ValueError("n_l^1 increment or cumulative differs from the previous run")
    out["checks"] = checks
    args.output.write_text(json.dumps(out, indent=1) + "\n")
    summary = {}
    for fname, blk in out["flavours"].items():
        s4 = blk["boundaries"]["s4"]
        summary[fname] = {k: [s4[k]["twice_real_raw_measure_GeV_minus2"][-1], s4[k]["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
                          for k in ("previous", "sector213_new_daughters", "sector213_direct_only", "sector213_new", "cumulative")}
    print(json.dumps({"finite_raw_exp_s4": summary, "checks": checks}, indent=1))


if __name__ == "__main__":
    main()
