"""Prior + sector 87 + sector 213 + sector 151 Born cumulatives, both flavours, and
the cumulative D0496 fit sensitivity.

Every summand is a tracked fixture or this release; no campaign file is read.

  prior     n_l^1: two-loop-gg-sector149-dotted-born.json; n_l^0: the D0496
            all-helicity release two-loop-gg-d0496-all-helicity-born.json
            (route A, SHA-256 af26351f...), as quoted in both tracked cumulatives
  87        two-loop-gg-sector87-cumulative.json   (sector87_new, both flavours)
  213       two-loop-gg-sector213-cumulative.json  (sector213_new, both flavours,
            including the D0496 increment)
  151       this release (new = 551 daughters + 18 direct-only words)

Checks (hard failures): both tracked cumulatives quote the same previous
records (SHA-256) and identical previous values at s4 and s0; the D0496 prior
equals the route-A cumulative of the prior record and its fit-sensitivity
blocks are read from the same record; every tracked fixture is pinned by
SHA-256; the word supports are disjoint (ledger); the sector-151 increments
equal new_daughters + direct_only, and direct + induced.

Fit sensitivity.  The tracked sector-87 and sector-213 releases carry no fit
columns.  Their D0496 fit increments are computed here from the same exact
chain pass (columns 16, 33, 37, 38 on the mask-87/213 supports) contracted per
word with their *tracked* per-word scalar series
(two-loop-gg-sector{87,213}-scalars-500.json.gz, both boundaries).  The same
contraction of the two central Born columns must reproduce the tracked
sector-87/213 Born increments (both flavours, both boundaries, every order),
which validates the route.  The cumulative fit sensitivity is then
prior + 87 + 213 + 151 for each of the five series.

An informational row adds the tracked masks 94+158 increment (s4, finite, 12
digits, two-loop-gg-sector94-158-summary.json) to prior+87+213+151; that
release forms no cumulative itself and its corners are in the prior.

    python -B sector151_release_cumulative.py RELEASE.json.gz OUT.json [--workers N]
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import mpmath as mp

import sector151_family  # noqa: F401
import sector151_weights as W
from project_light_box_pair import weighted_jets
from project_undotted_daughters import interference
from sector213_release import column_rows, mpc_text, scaled

from sector151_family import ROOT, mask

FX = ROOT / "reduction/fixtures"
PREV = {"n_l^1_D0937+D0939": FX / "two-loop-gg-sector149-dotted-born.json", "n_l^0_D0496": FX / "two-loop-gg-d0496-all-helicity-born.json"}
PREV_D0496_SHA256 = "af26351fcef2e0d724f3192b51050c2a4f3503d51e9689dc77560e7f8c8ddc25"
CUMULATIVE = {87: FX / "two-loop-gg-sector87-cumulative.json", 213: FX / "two-loop-gg-sector213-cumulative.json"}
SCALARS = {87: FX / "two-loop-gg-sector87-scalars-500.json.gz", 213: FX / "two-loop-gg-sector213-scalars-500.json.gz"}
S94_158 = FX / "two-loop-gg-sector94-158-summary.json"
T1_PHYSICAL = FX / "two-loop-gg-shared-five-line-T1-physical.json"
FLAVOURS = ("n_l^1_D0937+D0939", "n_l^0_D0496")
BOUNDARIES = ("s4", "s0")
RAW, EXP = "twice_real_raw_measure_GeV_minus2", "finite_with_exp_2gammaE_epsilon_GeV_minus2"
SETS151 = ("new_daughters", "direct_only", "new", "new_direct_native_part", "new_induced_part", "known_two_T1_rows")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def phys_add(*blocks):
    return {RAW: [mp.nstr(mp.fsum(mp.mpf(b[RAW][i]) for b in blocks), 35) for i in range(5)],
            EXP: mp.nstr(mp.fsum(mp.mpf(b[EXP]) for b in blocks), 35)}


def phys_gap(a, b):
    xs, ys = [*a[RAW], a[EXP]], [*b[RAW], b[EXP]]
    return max(abs(mp.mpf(x) - mp.mpf(y)) for x, y in zip(xs, ys, strict=True))


def other_sector_increments():
    """Born (16, 33) and fit (37, 38) increments of sectors 87 and 213 from the same chain + tracked scalars."""
    S = W._sources()
    every = [*S["spins"], *S["spins496"], S["route_c"], *S["individual"]]
    equations, daughters, _ = W.chain(every, S["chart"], S["upper"], (223, *W.SIX))
    five = set.union(*(daughters[m] for m in W.SIX))
    natives = {w for src in every for w in src}
    seeds = {w for w, _ in equations}
    t1 = {tuple(r["word"]) for r in json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]["two_boundary_scalar_integrals"]}
    sel = {m: {w for w in five | natives if mask(w) == m} for m in CUMULATIVE}
    allsel = set().union(*sel.values())
    if allsel & seeds:
        raise ValueError("a mask-87/213 word is an elimination pivot")
    roots = W.path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    retained = seeds | allsel
    early = W.project_native(S["spins"], S["born"], retained & S["spins"][0].keys())
    early496 = W.project_native(S["spins496"], S["born496"], retained & S["spins496"][0].keys())
    shift, half = S["individual"][2], S["individual"][3]
    cols = {"n_l^1_D0937+D0939": 0, "n_l^0_D0496": 1, "shift": 2, "c_prime": 3}
    columns = W.start_weights([early, early496, shift, half], retained, roots)
    W.eliminate(columns, equations, retained)
    rows = W.pack(columns, allsel, roots)
    mt = S["mt"]
    out = {}
    for m in CUMULATIVE:
        induced = {w for w in five if mask(w) == m}
        new = (induced - t1) | ({w for w in natives if mask(w) == m} - induced)
        if len(sel[m]) != 571 or len(new) != 569 or len(induced & t1) != 2:
            raise ValueError(f"unexpected sector-{m} support")
        sdoc = json.loads(gzip.decompress(SCALARS[m].read_bytes()))
        tables = {tuple(x["word"]): {b: (-4, [mp.mpc(*z) for z in x[b]["laurent"]]) for b in BOUNDARIES} for x in sdoc["words"]}
        if set(tables) != sel[m] or sdoc["scalar_orders"] != list(range(-4, 2)):
            raise ValueError(f"tracked sector-{m} scalars do not cover its 571 words")
        sub = [r for r in rows if tuple(r[0]) in new]
        res = {}
        for b in BOUNDARIES:
            jets = {k: [mp.mpc(*z) for z in weighted_jets(column_rows(sub, c), factors, {w: tables[w][b] for w in new})] for k, c in cols.items()}
            res[b] = {
                "Born": {f: interference([mpc_text(z) for z in jets[f]], mt) for f in FLAVOURS},
                "fit": {k: interference([mpc_text(z) for z in v], mt) for k, v in W.fit_series(jets["shift"], jets["c_prime"]).items()
                        if not k.startswith("_")},
                "linear_from_c_gap": max(abs(x - y) for x, y in zip(jets["shift"], W.fit_series(jets["shift"], jets["c_prime"])["_linear_from_(2+3eps)c'"]))
                / max(1, max(abs(z) for z in jets["shift"])),
            }
        out[m] = {"new_words": len(new), "tracked_scalars_sha256": sha(SCALARS[m]), "boundaries": res}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release", type=Path, help="sector151_release.py output")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 50
    rel = json.loads(gzip.decompress(args.release.read_bytes()))
    cum = {m: json.loads(p.read_bytes()) for m, p in CUMULATIVE.items()}
    checks = {}

    # ---- priors: identical in both tracked cumulatives, pinned records ----
    for f in FLAVOURS:
        p87, p213 = cum[87]["flavours"][f], cum[213]["flavours"][f]
        if (p87["previous_record"], p87["previous_sha256"]) != (p213["previous_record"], p213["previous_sha256"]):
            raise ValueError(f"{f}: the tracked 87 and 213 cumulatives start from different previous records")
        if sha(ROOT / p87["previous_record"]) != p87["previous_sha256"]:
            raise ValueError(f"{f}: previous record changed")
        for b in BOUNDARIES:
            if p87["boundaries"][b]["previous"] != p213["boundaries"][b]["previous"]:
                raise ValueError(f"{f} {b}: different previous values in the tracked 87 and 213 cumulatives")
    if cum[87]["flavours"]["n_l^0_D0496"]["previous_sha256"] != PREV_D0496_SHA256:
        raise ValueError("D0496 prior is not the published release")
    prior496 = json.loads(PREV["n_l^0_D0496"].read_bytes())
    for b in BOUNDARIES:
        if phys_gap(prior496["born_interference"]["route_A_project_before_IBP"][f"cumulative_{b}"],
                    cum[87]["flavours"]["n_l^0_D0496"]["boundaries"][b]["previous"]) != 0:
            raise ValueError(f"D0496 prior {b} differs from the route-A cumulative of its record")
    checks["priors_identical_in_tracked_87_and_213_cumulatives_and_records_pinned"] = True
    checks["D0496_prior_equals_route_A_cumulative_of_its_record"] = True

    # ---- sector-151 set algebra on the physical increments ----
    gap = mp.mpf(0)
    for f in FLAVOURS:
        ph = rel["Born_interference_GeV_minus2"][f]
        for b in BOUNDARIES:
            gap = max(gap, phys_gap(ph["new"][b], phys_add(ph["new_daughters"][b], ph["direct_only"][b])),
                      phys_gap(ph["new"][b], phys_add(ph["new_direct_native_part"][b], ph["new_induced_part"][b])))
    if gap > mp.mpf("1e-33"):
        raise ValueError(f"sector-151 increments violate the set algebra: {gap}")
    checks["sector151_new_equals_daughters_plus_direct_only_and_direct_plus_induced_max_abs_GeV-2"] = mp.nstr(gap, 3)

    # ---- sector 87 / 213 from the same chain + tracked scalars ----
    other = other_sector_increments()
    rgap = mp.mpf(0)
    for m, o in other.items():
        for f in FLAVOURS:
            for b in BOUNDARIES:
                rgap = max(rgap, phys_gap(o["boundaries"][b]["Born"][f], cum[m]["flavours"][f]["boundaries"][b][f"sector{m}_new"]))
    if rgap > mp.mpf("1e-30"):
        raise ValueError(f"recomputed sector-87/213 Born increments differ from the tracked fixtures: {rgap}")
    lgap = max(o["boundaries"][b]["linear_from_c_gap"] for o in other.values() for b in BOUNDARIES)
    if lgap > mp.mpf("1e-9"):
        raise ValueError(f"sector-87/213 fit columns: (2+3eps)c' does not reproduce the packed column ({lgap})")
    checks["sector87_213_Born_increments_recomputed_from_tracked_scalars_max_abs_GeV-2"] = mp.nstr(rgap, 3)
    checks["sector87_213_fit_linear_from_(2+3eps)c'_max_scaled"] = mp.nstr(lgap, 3)

    out = {
        "schema": "ttH-sector151-release-cumulative-v1",
        "conventions": (
            "2 Re sum_h conj(B_h) G M_h in GeV^-2, unaveraged; n_l^1 per light flavour. Raw: Laurent eps^-4..0 with "
            "d^Dk/(i pi^(D/2)) per loop and phase -i/[(16 pi^2)^2 mt], mt=173.3 GeV. 'exp': finite part after "
            "multiplying by exp(2 gamma_E eps). One massive top. Boundaries s4/s0 = the two T1 transports."),
        "inputs_sha256": {
            "sector151_release": sha(args.release),
            **{str(p.relative_to(ROOT)): sha(p) for p in (*CUMULATIVE.values(), *SCALARS.values(), *PREV.values(), S94_158)},
        },
        "word_sets": "disjoint by native mask: 87, 213, 151 (571 words each; 569 new each); see two-loop-gg-sector151-ledger.json",
        "flavours": {},
    }
    for f in FLAVOURS:
        fl = {"previous_record": cum[87]["flavours"][f]["previous_record"], "previous_sha256": cum[87]["flavours"][f]["previous_sha256"],
              "boundaries": {}}
        for b in BOUNDARIES:
            prev = cum[87]["flavours"][f]["boundaries"][b]["previous"]
            i87 = cum[87]["flavours"][f]["boundaries"][b]["sector87_new"]
            i213 = cum[213]["flavours"][f]["boundaries"][b]["sector213_new"]
            i151 = rel["Born_interference_GeV_minus2"][f]["new"][b]
            fl["boundaries"][b] = {
                "previous": prev,
                "sector87_new_tracked": i87,
                "sector213_new_tracked": i213,
                **{f"sector151_{k}": rel["Born_interference_GeV_minus2"][f][k][b] for k in SETS151},
                "increment_87_plus_213_plus_151": phys_add(i87, i213, i151),
                "previous_plus_151": phys_add(prev, i151),
                "previous_plus_87_plus_213": phys_add(prev, i87, i213),
                "cumulative_previous_plus_87_plus_213_plus_151": phys_add(prev, i87, i213, i151),
            }
        out["flavours"][f] = fl
    s94 = json.loads(S94_158.read_bytes())["increment_94_plus_158_Born_interference_GeV_minus2_s4"]
    out["informational_plus_94_158_s4_finite"] = {
        f: {"increment_94_plus_158_tracked": s94[f],
            "previous_plus_87_213_151_94_158": {
                "raw_finite": mp.nstr(mp.mpf(out["flavours"][f]["boundaries"]["s4"]["cumulative_previous_plus_87_plus_213_plus_151"][RAW][-1]) + mp.mpf(s94[f]["raw_finite"]), 12),
                "exp_2gammaE_finite": mp.nstr(mp.mpf(out["flavours"][f]["boundaries"]["s4"]["cumulative_previous_plus_87_plus_213_plus_151"][EXP]) + mp.mpf(s94[f]["exp_2gammaE_finite"]), 12)}}
        for f in FLAVOURS}
    out["informational_plus_94_158_s4_finite"]["note"] = ("The tracked 94/158 summary pins the increment to 12 significant digits at s4 only; its "
                                                          "four corners (rows 49-52) are in the prior and are not added.")

    # ---- D0496 fit sensitivity: prior + 87 + 213 + 151 ----
    prior_fit = prior496["fit_sensitivity_unconstrained_minus_constrained"]
    fit = {"definition": rel["fit_sensitivity_D0496"]["definition"], "series": {}}
    for prior_name, name in W.FIT_SERIES.items():
        fit["series"][name] = {}
        for b in BOUNDARIES:
            p = prior_fit[prior_name][f"cumulative_{b}"]
            s87 = other[87]["boundaries"][b]["fit"][name]
            s213 = other[213]["boundaries"][b]["fit"][name]
            s151 = rel["fit_sensitivity_D0496"]["by_set"]["new"][b][name]["Born_interference_GeV_minus2"]
            fit["series"][name][b] = {"previous": p, "sector87_new": s87, "sector213_new": s213, "sector151_new": s151,
                                      "sector151_by_set": {k: rel["fit_sensitivity_D0496"]["by_set"][k][b][name]["Born_interference_GeV_minus2"]
                                                           for k in ("new_daughters", "direct_only", "new_direct_native_part", "new_induced_part", "known_two_T1_rows")},
                                      "cumulative_previous_plus_87_plus_213_plus_151": phys_add(p, s87, s213, s151)}
    fit["relative_to_central_D0496_cumulative_finite_raw_s4"] = {
        name: mp.nstr(mp.mpf(v["s4"]["cumulative_previous_plus_87_plus_213_plus_151"][RAW][-1])
                      / mp.mpf(out["flavours"]["n_l^0_D0496"]["boundaries"]["s4"]["cumulative_previous_plus_87_plus_213_plus_151"][RAW][-1]), 3)
        for name, v in fit["series"].items()}
    out["fit_sensitivity_D0496"] = fit
    out["checks"] = checks
    args.output.write_text(json.dumps(out, indent=1) + "\n")
    summary = {f: {k: out["flavours"][f]["boundaries"]["s4"][k][RAW][-1] for k in
                   ("previous", "increment_87_plus_213_plus_151", "cumulative_previous_plus_87_plus_213_plus_151")} for f in FLAVOURS}
    print(json.dumps({"s4_raw_finite": summary, "fit_relative": fit["relative_to_central_D0496_cumulative_finite_raw_s4"], "checks": checks}, indent=1))


if __name__ == "__main__":
    main()
