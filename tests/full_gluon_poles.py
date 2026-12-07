"""Exercise the JSON and Python all-flavour gg pole entry points with native one-loop data.

python -B tests/full_gluon_poles.py target/debug/pp_tth target/debug/libpp_tth.so
"""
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
    cases = [(None, None, -3, -3), (finite, None, -2, -2), (arrays, None, -1, -2),
             (arrays, (0.25, -0.125), -1, -1)]  # Last input checks algebraic linearity only.
    report = []
    for hard, cdr, hv_order, cdr_order in cases:
        event = dict(momenta=args[0])
        if hard is not None:
            event["one_loop_hard"] = hard
        if cdr is not None:
            event["cdr_hard_epsilon_one"] = dict(zip(("re", "im"), cdr))
        q = subprocess.run([binary], input=json.dumps(dict(base, points=[event])),
                           text=True, capture_output=True, check=True)
        cli, = json.loads(q.stdout)
        py = module.full_gluon_poles(*args, one_loop_hard=hard, cdr_hard_epsilon_one=cdr)
        assert cli == py
        assert py["hv_spin_sum"]["highest_complete_epsilon_power"] == hv_order
        assert py["cdr_spin_sum"]["highest_complete_epsilon_power"] == cdr_order
        assert (py["cdr_spin_sum"]["single"] is not None) == (cdr_order == -1)
        assert len(py["helicities"]) == 16 and py["n_light"] == 5 and py["n_heavy"] == 1
        report.append((py["hv_spin_sum"]["single"], py["cdr_spin_sum"]["single"]))
    assert abs(report[2][0]["re"] - 0.1961818816192741) < 2e-11
    assert abs(report[2][0]["im"] - 0.1546216941879279) < 2e-11
    for change in (dict(channel="qqbar"), dict(n_light=4)):
        q = subprocess.run([binary], input=json.dumps(dict(base, points=[args[0]]) | change),
                           text=True,capture_output=True)
        assert q.returncode and "requires channel gg and n_light = 5" in q.stderr
    print(json.dumps(dict(matched_python_json_cases=len(cases), helicities=16,
                          real_native_hv=report[2][0]["re"], imag_native_hv=report[2][0]["im"],
                          rejected_channel_and_flavour=True)))


if __name__ == "__main__":
    main()
