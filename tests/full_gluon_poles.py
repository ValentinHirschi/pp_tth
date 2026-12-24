"""Exercise the JSON and Python all-flavour gg pole entry points with native one-loop data.

python -B tests/full_gluon_poles.py target/debug/pp_tth target/debug/libpp_tth.so
"""
import csv
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]


def main():
    binary, extension = (Path(s).resolve() for s in sys.argv[1:])
    spec = importlib.util.spec_from_file_location("pp_tth", extension)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    p = module.published_anchor()
    source = json.loads((root / "benchmarks/full-virtual-buccioni.json").read_text())["result"]
    mu = source["mu_squared"]
    args = (p["momenta"], p["top_mass"], p["higgs_mass"], mu)
    base = dict(channel="gg", contribution="full_gluon_poles", top_mass=args[1],
                higgs_mass=args[2], mu_squared=mu, n_light=5)

    def reduced(c):
        return {k: v * (16 * math.pi**2) for k, v in c.items()}

    def colour(power):
        j = source["epsilon_powers"].index(power)
        return [[reduced(z) for z in h["hard_amplitudes"][j]] for h in source["helicities"]]

    finite = dict(kind="finite_interference", finite=[
        reduced(h["hard_interference"][source["epsilon_powers"].index(0)])
        for h in source["helicities"]])
    arrays = dict(kind="colour_amplitudes", finite=colour(0), epsilon_one=colour(1))
    external = {}
    colours = ("TaTb", "TbTa", "delta")
    with (root / "benchmarks/oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv").open() as rows:
        for row in csv.DictReader(rows):
            if row["point"] == "authors" and row["helicity"] != "sum":
                key = row["helicity"], row["born_colour"], row["loop_colour"]
                external[key] = {k: float(row["stripped_ms_H1_0_"+k]) for k in ("re", "im")}
    labels = ["".join("+" if s > 0 else "-" for s in h["helicities"]) for h in source["helicities"]]
    bilinears = dict(kind="colour_bilinears", finite=[
        [[external[h, i, j] for j in colours] for i in colours[:2]] for h in labels
    ])
    cases = [(None, None, -3, -3), (finite, None, -2, -2), (arrays, None, -1, -2),
             (arrays, (0.25, -0.125), -1, -1), (bilinears, None, -2, -2)]
    # The supplied CDR scalar in case 4 checks algebraic linearity.
    report = []
    native_helicities = None
    for hard, cdr, hv_order, cdr_order in cases:
        event = dict(momenta=args[0])
        if hard is not None:
            event["one_loop_hard"] = hard
        if cdr is not None:
            event["cdr_hard_epsilon_one"] = dict(zip(("re", "im"), cdr))
        q = subprocess.run([binary], input=json.dumps(dict(base, points=[event], tree_poles_only=hard is None)),
                           text=True, capture_output=True, check=True)
        cli, = json.loads(q.stdout)
        py = module.full_gluon_poles(*args, one_loop_hard=hard, cdr_hard_epsilon_one=cdr, tree_poles_only=hard is None)
        assert cli == py
        assert py["hv_spin_sum"]["highest_complete_epsilon_power"] == hv_order
        assert py["cdr_spin_sum"]["highest_complete_epsilon_power"] == cdr_order
        assert (py["cdr_spin_sum"]["single"] is not None) == (cdr_order == -1)
        assert len(py["helicities"]) == 16 and py["n_light"] == 5 and py["n_heavy"] == 1
        if hard is arrays:
            native_helicities = py["helicities"]
        if hard is bilinears:
            for supplied, native in zip(py["helicities"], native_helicities, strict=True):
                a = supplied["interference"]["double"]
                b = native["interference"]["double"]
                delta = complex(a["re"]-b["re"], a["im"]-b["im"])
                assert abs(delta) < 5e-8 * max(native["born"], math.hypot(b["re"], b["im"]))
        report.append((py["hv_spin_sum"]["single"], py["cdr_spin_sum"]["single"]))
    # Part of the simple pole fixed by the Born, per helicity, against the separate colour calculation in
    # scale_and_triparton.py. A wrong sign of the three-parton term cancels in the spin sum and shows only here.
    with (root / "benchmarks/oracle/two_loop_gg/scale_triparton_poles.csv").open() as rows:
        universal = {r["helicity"]: complex(float(r["universal_re"]), float(r["universal_im"]))
                     for r in csv.DictReader(rows) if r["point"] == "authors" and float(r["mu_over_mt"]) == 1}
    assert len(universal) == 17
    for label, h in zip(labels, native_helicities, strict=True):
        z = h["interference"]["single_without_one_loop"]
        assert abs(complex(z["re"], z["im"]) - universal[label]) < 1e-9 * abs(universal[label]), label
    assert abs(report[2][0]["re"] - 0.1961818816192741) < 2e-11
    assert abs(report[2][0]["im"] - 0.1546216941879279) < 2e-11
    for change in (dict(channel="qqbar"), dict(n_light=4)):
        q = subprocess.run([binary], input=json.dumps(dict(base, points=[args[0]]) | change),
                           text=True,capture_output=True)
        assert q.returncode and "requires channel gg and n_light = 5" in q.stderr
    native = dict(base, native_cdr=True, points=[args[0]])
    for request, expected in (
        (native, "requires full_gluon_poles with a gg anchor"),
        (dict(native, anchor=args[0], last_epsilon_power=0), "one-loop order at least +1"),
        (dict(native, anchor=args[0], points=[dict(momenta=args[0], cdr_hard_epsilon_one={"re": 0, "im": 0})]),
         "select one CDR input"),
    ):
        run = subprocess.run([binary], input=json.dumps(request), text=True, capture_output=True)
        assert run.returncode and expected in run.stderr, run.stderr
    print(json.dumps(dict(matched_python_json_cases=len(cases), helicities=16,
                          real_native_hv=report[2][0]["re"], imag_native_hv=report[2][0]["im"],
                          rejected_channel_and_flavour=True, native_cdr_input_checks=3)))


if __name__ == "__main__":
    main()
