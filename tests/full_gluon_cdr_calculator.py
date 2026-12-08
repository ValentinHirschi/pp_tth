"""Run one ordinary full-gg JSON or Python CDR call with the published-source defaults."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import time


ROOT = Path(__file__).resolve().parents[1]


def check(result):
    reference = json.loads((ROOT / "benchmarks/renormalization/full-gluon-cdr.json")
                           .read_text())["events"]["authors"]
    spin_sums = {}
    for field, ref in [("hv_spin_sum", "hv"), ("cdr_spin_sum", "cdr")]:
        spin = result[field]
        assert spin["highest_complete_epsilon_power"] == -1
        for power in ("fourth", "third", "double", "single"):
            got, expected = spin[power], reference[ref][power]
            assert abs(complex(got["re"] - expected["re"], got["im"] - expected["im"])) < 5e-7
        spin_sums[field] = spin
    assert result["n_light"] == 5 and result["n_heavy"] == 1
    assert len(result["helicities"]) == 16 and result["native_cdr_hard"] is not None
    # Exclude timing and platform diagnostics from the signed cross-language digest.
    rows = [(h["helicities"], h["interference"], h["double_colour"], h["single_colour"])
            for h in result["helicities"]]
    packed = json.dumps([spin_sums, rows], separators=(",", ":"), sort_keys=True).encode()
    return {"signed_helicity_and_spin_sum_sha256": hashlib.sha256(packed).hexdigest(),
            "hv_single": spin_sums["hv_spin_sum"]["single"],
            "cdr_single": spin_sums["cdr_spin_sum"]["single"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("interface", choices=["json", "python"])
    parser.add_argument("published_boundary", type=Path, help="directory containing the ancillary data")
    parser.add_argument("boundary_cache", type=Path)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/pp_tth")
    parser.add_argument("--extension", type=Path, default=ROOT / "target/release/libpp_tth.so")
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location("pp_tth", args.extension.resolve())
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    anchor = module.published_anchor()
    p, mt, mh = anchor["momenta"], anchor["top_mass"], anchor["higgs_mass"]
    options = dict(last_epsilon_power=1, boundary_cache=str(args.boundary_cache.resolve()),
                   published_boundary=str(args.published_boundary.resolve()))
    start = time.monotonic()
    prep = None
    if args.interface == "json":
        request = dict(channel="gg", contribution="full_gluon_poles", anchor=p, points=[p],
                       top_mass=mt, higgs_mass=mh, mu_squared=mt**2,
                       n_light=5, native_cdr=True, **options)
        response = subprocess.run([args.binary.resolve()], input=json.dumps(request), text=True,
                                  check=True, stdout=subprocess.PIPE)
        result, = json.loads(response.stdout)
    else:
        calculator = module.FullVirtualCalculator("gg", p, mt, mh, **options)
        prep = calculator.preparation
        assert (prep["source_digits"], prep["warm_digits"]) == (5, 2)
        assert prep["compiled_kernels"] == 6 and prep["closed_subsystems"] == 12
        result = calculator.full_gluon_poles(p, mt, mh, mt**2, native_cdr=True)
    print(json.dumps({"interface": args.interface, "elapsed_seconds": time.monotonic() - start,
                      "preparation": prep, **check(result)}, indent=2))


if __name__ == "__main__":
    main()
