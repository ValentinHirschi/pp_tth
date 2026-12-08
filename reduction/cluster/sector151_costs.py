"""Measured costs of the sector-151 scalar pipeline: normal entry, cold setup, one
probe, and per-point stages at four rational charts.  Timings are not
deterministic (wall clock on a shared node); the load average is recorded.

Charts (h and the five invariants s, t13, t14, t23, t24 exact rationals):
  evaluation_500_GeV        the archived event (binary64 mass ratio h)
  rational_mass_500_GeV     same five invariants, physical h = 1562500/3003289
  fixed_mass_paper1         rational mass, generic rational paper1 invariants
  generic_five_invariant    paper1 with every invariant shifted by a small
                            rational (no T1 bank exists there)
Per chart: exact crossing derivation; cold setup of one elimination worker
(Kinematics, targets, seed envelope) and one probe (one exact Laporta
elimination at one rational eps, single process); the full reconstruction with
N workers (wall and summed elimination CPU); master-matrix inversion over
truncated Laurent series; exact word series of the 571 words; numeric scalar
series with L1 errors from both boundaries where a transported T1 bank exists.

Five-invariant limitation: the tables and word series are exact at *any*
rational chart (a new point costs one reconstruction), but there is no
symbolic dependence on the five invariants; numeric values need the six T1 rows
(7, 8, 17, 20, 43, 44) transported to the chart, and the signed result needs
native numerator packets at the chart, which exist only at the 500 GeV event.

    python -B sector151_costs.py OUT.json [--workers N]
"""

import time

T_START = time.perf_counter()

import argparse  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
from fractions import Fraction as Q  # noqa: E402
from pathlib import Path  # noqa: E402

import mpmath as mp  # noqa: E402

import sector151_family  # noqa: E402,F401
import sector151_tables as tab  # noqa: E402
import sector151_weights  # noqa: E402
from sector151_evaluate import Reduction, load_bank, row_roots, scalar_series  # noqa: E402
from sector151_masters import derive_crossing, verify_basis  # noqa: E402
from sector151_scalars import BANKS, tables_doc  # noqa: E402
from sector213_rational import Laurent  # noqa: E402

T_IMPORTS = time.perf_counter() - T_START


def chart_cost(chart, words, workers, bank_path):
    clock = {}
    t = time.perf_counter()
    derive_crossing(chart)
    clock["crossing_derivation_seconds"] = time.perf_counter() - t
    t = time.perf_counter()
    kin = tab.Kinematics(chart)
    t1 = [w for _, terms in tab.row_terms(chart).values() for _, w in terms]  # as in tables_doc
    targets = sorted(tab.targets_for(kin, list(words) + t1), key=tab.weight)
    seed_set = sorted(tab.generate(tab.seeds(targets)), key=tab.weight)
    tab._init(chart, seed_set, targets)
    clock["cold_setup_one_worker_seconds"] = time.perf_counter() - t
    _, _, secs, divs, piv = tab.table_at(tab.sample_points(1)[0])
    clock["probe_one_exact_elimination_seconds"] = secs
    clock["probe_divisions_pivots"] = [divs, piv]
    t = time.perf_counter()
    doc = tables_doc(chart, words, workers)
    clock["reconstruction_wall_seconds"] = time.perf_counter() - t
    clock["reconstruction_summed_elimination_cpu_seconds"] = sum(doc["stats"]["elimination_seconds"])
    clock["regulator_points"] = doc["stats"]["points"]
    t = time.perf_counter()
    red = Reduction(chart, doc)
    clock["master_matrix_inversion_seconds"] = time.perf_counter() - t
    t = time.perf_counter()
    S = {w: red.word_series(w) for w in words}
    clock["word_series_571_seconds"] = time.perf_counter() - t
    if bank_path is not None:
        t = time.perf_counter()
        bank, _ = load_bank(bank_path, chart)
        rv, _ = row_roots(chart)
        for w in words:
            scalar_series(S[w], bank, rv, 1)
        clock["numeric_scalar_series_both_boundaries_seconds"] = time.perf_counter() - t
    else:
        clock["numeric_scalar_series_both_boundaries_seconds"] = None
        clock["missing_prerequisite"] = "T1 rows 7,8,17,20,43,44 transported to this chart"
    clock["exact_per_point_total_seconds"] = sum(
        clock[k] for k in ("crossing_derivation_seconds", "reconstruction_wall_seconds", "master_matrix_inversion_seconds", "word_series_571_seconds")
    )
    return {"chart": [str(Q(x)) for x in chart], "seconds": clock}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("output", type=Path)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    load0 = list(os.getloadavg())
    t = time.perf_counter()
    verify_basis()
    basis_seconds = time.perf_counter() - t
    t = time.perf_counter()
    sup = sector151_weights.support()
    support_seconds = time.perf_counter() - t
    words = sup["daughters"] + sup["direct_only"]
    ev = sup["chart"]
    paper1 = json.loads(BANKS["fixed_mass_paper1"].read_bytes())["native_event"]["coordinates"]
    generic = [paper1[0], *(str(Q(x) + Q(1, 97 + 4 * i)) for i, x in enumerate(paper1[1:]))]
    charts = {
        "evaluation_500_GeV": (ev, BANKS["500_GeV"]),
        "rational_mass_500_GeV": (["1562500/3003289", *ev[1:]], None),
        "fixed_mass_paper1": (paper1, BANKS["fixed_mass_paper1"]),
        "generic_five_invariant": (generic, None),
    }
    out = {
        "words": len(words),
        "workers": args.workers,
        "loadavg_start": load0,
        "cpu_count": os.cpu_count(),
        "normal_entry": {
            "python_imports_of_the_sector151_stack_seconds": T_IMPORTS,
            "verify_basis_seconds": basis_seconds,
            "support_decode_packets_and_chain_seconds": support_seconds,
            "note": "uv environment resolution and interpreter start are in the replay's per-command walls",
        },
        "charts": {name: chart_cost(c, words, args.workers, b) for name, (c, b) in charts.items()},
        "archived_T1_transport_costs_for_reference": {
            "500_GeV_s4_prepare_plus_transport_seconds": [1.809, 24.062],
            "500_GeV_s0_prepare_plus_transport_seconds": [3.222, 28.422],
            "fixed_mass_paper1_s4_prepare_plus_transport_seconds": [1.411, 10.385],
            "fixed_mass_paper1_s0_prepare_plus_transport_seconds": [2.806, 6.205],
            "source": "reduction/NONPLANAR_FIVE_LINE_T1.md (38 T1 entries, prerequisite, not re-run here)",
        },
        "loadavg_end": list(os.getloadavg()),
    }
    args.output.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v["seconds"] for k, v in out["charts"].items()} | {"normal_entry": out["normal_entry"]}, indent=1))


if __name__ == "__main__":
    main()
