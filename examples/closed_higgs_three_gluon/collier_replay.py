"""Recompute the independent rank-three tensor fixture at the reference event."""
import argparse
import json
import os
import subprocess
from fractions import Fraction
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("installation", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--compiler", default=os.environ.get("FC", "gfortran"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    config = json.loads((root / "benchmarks/oracle/authors_mixed_path.json").read_text())
    s, t13, t14, t23, t24 = map(Fraction, config["source_coordinates"])
    h = Fraction(config["higgs_mass_squared_over_mt_squared"])
    k = h + 4 - s - t13 - t14 - t23 - t24
    events = [("authors", ((s, 0), (k - 2 + t23 + t24, k), (k - 2 + t13 + t14, k)))]
    physical = json.loads((root / "benchmarks/one-loop-probes.json").read_text())
    for event in physical["ttH_MadLoop"]["runs"]:
        p = [[Fraction(x) for x in row] for row in event["momenta_E_px_py_pz_GeV"]]
        def interval(a, b, sign):
            q = [x + sign * y for x, y in zip(a, b)]
            return (q[0]**2 - sum(x**2 for x in q[1:])) / Fraction("173.3")**2
        k = interval(p[2], p[3], 1)
        events.append((event["id"], ((interval(p[0], p[1], 1), 0),
                      (interval(p[4], p[0], -1), k), (interval(p[4], p[1], -1), k))))
    inputs = [(name, i, t, u) for name, bridges in events
              for i, (t, u) in enumerate(bridges, start=1)]
    input_text = "".join(f"{i} {float(t):.17g} {float(u):.17g}\n"
                         for i, (_, _, t, u) in enumerate(inputs, start=1))
    args.work.mkdir(parents=True, exist_ok=True)
    binary = (args.work / "closed-higgs-three-gluon-collier").resolve()
    lib = args.installation.resolve()
    subprocess.run([args.compiler, "-I", str(lib / "include"),
                    str(Path(__file__).with_name("collier_tensor.f90").resolve()),
                    str(lib / "libcollier.a"), "-o", str(binary)], check=True)
    run = subprocess.run([str(binary)], cwd=args.work, input=input_text,
                         text=True, capture_output=True, check=True)
    rows = [line.split()[1:] for line in run.stdout.splitlines() if line.startswith("TENSOR")]
    if len(rows) != 13 * len(inputs) or len({tuple(row[:4]) for row in rows}) != len(rows):
        raise ValueError("incomplete set of COLLIER tensor coefficients")
    print("point,bridge,n00,n_p,n_q,q_squared,q_minus_p_squared,eps_m2_re,eps_m2_im,"
          "eps_m1_re,eps_m1_im,eps_0_re,eps_0_im")
    for row in rows:
        name, bridge, _, _ = inputs[int(row[0]) - 1]
        print(",".join([name, str(bridge), *row[1:]]))


if __name__ == "__main__":
    main()
