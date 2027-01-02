#!/usr/bin/env python3
"""All terms but the long ones at the five published points and at a random one, with the time per term.

    python example/steer.py                       # every term for both channels
    python example/steer.py --fast                # without the two-loop part with one light-quark loop, the slowest here
    python example/steer.py --seed 7 --threads 4 --csv results

A line on standard error shows how far it is; Ctrl-C stops it.
"""

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

import pp_tth

MT, MH = 173.3, 125.0


def random_momenta(rng):
    """A random event in GeV: beam, beam, top, antitop, Higgs. Energy between 480 and 1000 GeV; two decays, each flat in the angles."""

    def decay(total, mass, m1, m2):
        # the two daughters of a particle with the momentum `total`
        p = math.sqrt((mass**2 - (m1 + m2) ** 2) * (mass**2 - (m1 - m2) ** 2)) / (2 * mass)
        z, phi = rng.uniform(-1, 1), rng.uniform(0, 2 * math.pi)
        r = math.sqrt(1 - z * z)
        direction = np.array([r * math.cos(phi), r * math.sin(phi), z])
        boost = total[1:] / total[0]
        gamma = total[0] / mass
        out = []
        for m, sign in ((m1, 1), (m2, -1)):
            k, e = sign * p * direction, math.sqrt(m * m + p * p)
            along = boost @ k
            out.append(np.concatenate([[gamma * (e + along)], k + boost * (gamma * e + gamma**2 / (gamma + 1) * along)]))
        return out

    root = rng.uniform(480, 1000)
    pair = rng.uniform(2 * MT, root - MH)
    both, higgs = decay(np.array([root, 0.0, 0.0, 0.0]), root, pair, MH)
    top, antitop = decay(both, pair, MT, MT)
    half = root / 2
    return np.array([[half, 0, 0, half], [half, 0, 0, -half], top, antitop, higgs])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fast", action="store_true", help="leave out the slow terms")
    parser.add_argument("--seed", type=int, default=1, help="of the random point")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--precision", type=float, default=1e-5)
    parser.add_argument("--csv", type=Path, help="folder for one CSV file per channel and scheme")
    options = parser.parse_args()

    published = json.loads(Path(__file__).with_name("points.json").read_text())["points"]
    momenta = random_momenta(random.Random(options.seed))
    calc = pp_tth.Calculator(pp_tth.Parameters(mt=MT, mh=MH), precision=options.precision, threads=options.threads, progress=True)
    times = []
    for channel in ("gg", "qq~"):
        # Every term in the most subtracted scheme in which it is there.
        for row in pp_tth.terms(channel=channel):
            if channel in row["long"]:
                continue  # the complete two-loop part: CPU hours per point, see README.md
            term, scheme = row["name"], row["schemes"][channel][-1]
            if options.fast and row["id"].startswith("loop2_tree_nl1") and "poles" not in row["id"]:
                continue
            # CPU time of all threads: the same on a busy machine. `seconds_per_term` of a result is the time on the clock.
            start = time.process_time()
            five = calc.evaluate(invariants=published, channel=channel, terms=term, scheme=scheme, detailed=True)
            between = time.process_time()
            one = calc.evaluate(momenta, channel=channel, terms=term, scheme=scheme, detailed=True)
            end = time.process_time()
            print(f"\n{channel}  {term}  ({scheme})")
            print("  " + "".join(f"{f'eps^{p}':>17}" for p in five.powers[term]))
            for name, out in (("published", five), ("random", one)):
                for i, failure in enumerate(out["failures"]):
                    numbers = failure[term] if failure else "".join(f"{x:>17.8e}" for x in out["values"][term][i])
                    print(f"  {numbers}  {name} {i + 1 if out is five else ''}")
            times.append((channel, term, scheme, (between - start) / len(published), end - between, five.all_met and one.all_met))
            if options.csv:
                options.csv.mkdir(parents=True, exist_ok=True)
                for name, out in (("published", five), ("random", one)):
                    out.to_csv(options.csv / f"{'gg' if channel == 'gg' else 'qqbar'}-{row['id']}-{name}.csv")

    print(f"\nCPU seconds per point, precision {options.precision:.0e}")
    width = max(len(t[1]) for t in times)
    print(f"{'':4}  {'term':<{width}}  {'scheme':<12}  {'published':>9}  {'random':>9}  precision")
    for channel, term, scheme, a, b, met in times:
        print(f"{channel:4}  {term:<{width}}  {scheme:<12}  {a:>9.3f}  {b:>9.3f}  {'reached' if met else 'missed'}")
    print("\nLeft out, because they need CPU hours per point and data:")
    for row in pp_tth.terms():
        if row["long"]:
            print(f"  {row['name']} for {' and '.join(row['long'])}")


if __name__ == "__main__":
    start = time.monotonic()
    try:
        main()
    except KeyboardInterrupt:
        print(f"\nstopped after {time.monotonic() - start:.1f} s", file=sys.stderr)
        sys.exit(130)
