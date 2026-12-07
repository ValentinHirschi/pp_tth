#!/usr/bin/env python3
"""Independent signed symmetric-colour heavy-loop MadLoop control for the mixed gg single pole."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from reproduce import HERE, edit_once, evaluate, generate, paper_point
from reproduce_full import install_projections


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    fixed = list((work / "only_top" / "SubProcesses").glob("P*_ttxh"))
    if fixed and (fixed[0] / "symmetric-projector-ready").is_file():
        sub = fixed[0]
    else:
        os.environ["OMP_NUM_THREADS"] = "1"
        sub = generate(args.mg5.resolve(), work, "only_top", "g g", "set(loop_pdgs)==set([6])", args.jobs)
        install_projections(sub, True, args.jobs, work / "bare-projectors.log")
        # In the generated Born, A3 and A5 enter the two ordered colour
        # structures with equal sign. Their common value below realizes
        # J1=J2=(J1+J2)/2, cancelling every antisymmetric loop tensor.
        born = (sub / "born_matrix.f").read_text()
        if "JAMP(1,1) = (-1.000000000000000D+00)*AMP(3)" not in born or "JAMP(2,1) = (-1.000000000000000D+00)*AMP(5)" not in born:
            raise ValueError("unexpected native Born colour order")
        replacement = r"""\g<0>
      AMP(3)=(AMP(3)+AMP(4)+AMP(5)+AMP(6)+AMP(7)+AMP(8))/2
      AMP(5)=AMP(3)
      AMP(1)=0
      AMP(2)=0
      AMP(4)=0
      AMP(6)=0
      AMP(7)=0
      AMP(8)=0"""
        for prefix in ("", "mp_"):
            path = sub / (prefix + "helas_calls_ampb_1.f")
            path.write_text(edit_once(path.read_text(),
                r"^      IF \(MOD\(SELECTOR,2\).EQ.1\) AMP\(8\)=AMP\(8\)\*\(0D0,1D0\)$",
                replacement))
        with (work / "symmetric-projector-build.log").open("w") as log:
            subprocess.run(["make", f"-j{args.jobs}", "SHELL=/bin/sh", "check"], cwd=sub,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        (sub / "symmetric-projector-ready").touch()
    physical = json.loads((HERE.parent / "one-loop-probes.json").read_text())["ttH_MadLoop"]["runs"]
    points = [(p["id"], 1., p["momenta_E_px_py_pz_GeV"]) for p in physical]
    with (HERE / "published.csv").open() as f:
        published = [paper_point(row) for row in csv.DictReader(f)]
    factor = -2. / (3. * 16. * math.pi**2)
    faces = []
    for label, group, mt, mh in [("physical", points, 173.3, 125.),
                                  ("paper", published, 1., math.sqrt(12./23.))]:
        values = {mode:evaluate(sub, group, mt, mh, work/f"{label}-{mode}.log",64,
                                projector=mode, zero_tolerance=1e-12) for mode in (2,3)}
        for key,real in values[2].items():
            imag = values[3][key]
            if max(abs(x) for x in (*real[1:3],*imag[1:3])) > 2e-9 * max(1e-15,abs(real[0])):
                raise ValueError(f"massive closed-H parent has a pole at {key}")
            faces.append((*key,real[0],real[3],imag[3],real[3]*factor,imag[3]*factor))
    with (work/"gg_closed_higgs_compton.csv").open("w", newline="") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["point","helicity","born","one_loop_symmetric_re","one_loop_symmetric_im",
                     "mixed_single_re","mixed_single_im"])
        for row in faces:
            out.writerow([*row[:2],*(format(v,".16e") for v in row[2:])])


if __name__ == "__main__":
    main()
