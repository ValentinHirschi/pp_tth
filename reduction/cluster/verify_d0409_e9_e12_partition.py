"""Check the signed top identity and exclusive native numerator supports before combining the e9 and e12 charts."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from replay_d0409_sector215 import add, ordinary, read, residue


def run(root):
    fx = root / "reduction/fixtures"
    b = root / "benchmarks"
    graph = read(fx / "two-loop-gg-d0409-source.json")
    plans = read(fx / "two-loop-gg-d0409-top-pinches.json")["targets"]
    data = [
        read(b / ("two-loop-D0409-" + name + ".json"))["rows"]
        for name in ("scalar-requests", "D5-contacts", "D8-contacts")
    ]
    affine = read(b / "two-loop-D0409-spin-dimension-bound.json")
    refits = [
        affine["top"]["rows"],
        affine["contacts"]["D5"]["rows"],
        affine["contacts"]["D8"]["rows"],
    ]
    uncut = read(b / "two-loop-D0409-uncut-scalar-numerator.json.gz")
    active = []
    for rows in data:
        active.append(
            {
                tuple(row["powers"])
                for row in rows
                if any(x != 0 for o in row["epsilon_coefficients"] for x in o)
            }
        )
    if any(active[i] & active[j] for i in range(3) for j in range(i)) or [
        len(v) for v in active
    ] != [20, 15, 70]:
        raise ValueError(
            "the pinned numerator should have disjoint top, D5-only and D8-only nonzero supports"
        )

    def face(n):
        return tuple(i + 1 for i, val in enumerate(n[:8]) if val < 1)

    masks = [(), (5,), (8,)]
    count = Counter(face(row["powers"]) for row in uncut["rows"])
    full = {tuple(r["powers"]): r for r in uncut["rows"]}
    if (
        len(full) != len(uncut["rows"])
        or uncut["native_id"] != graph["native_graph"]["id"]
        or uncut["exact_kinematic_chart"] != graph["physical_point"]["coordinates"]
    ):
        raise ValueError(
            "the uncut support must contain unique terms from the same graph and event"
        )
    for mask, rows, refit in zip(masks, active, refits, strict=True):
        if {n for n in full if face(n) == mask} != rows:
            raise ValueError(
                f"native uncut monomials differ from the selected face {mask}"
            )
        # The full affine substitution stores a high and low binary64 component.
        # Round their exact sum once to the precision used by the two reductions.
        affine_rows = {
            tuple(r["powers"]): r["epsilon_coefficients"]
            for r in refit
            if any(z for order in r["epsilon_coefficients"] for z in order)
        }
        if affine_rows.keys() != rows:
            raise ValueError(f"affine support differs on face {mask}")
        for key, coefficients in affine_rows.items():
            term = full[key]
            for high, low, fitted in zip(
                term["epsilon_coefficients"],
                term["epsilon_coefficients_low"],
                coefficients,
                strict=True,
            ):
                for h, l, value in zip(high, low, fitted, strict=True):
                    if float(Fraction(h) + Fraction(l)) != value:
                        raise ValueError(
                            f"uncut and affine source coefficients differ at {key}"
                        )
    edges = sorted(
        (t for t in graph["native_graph"]["edges"] if not t["external"]),
        key=lambda t: t["edge"],
    )
    results = []
    for p, eps in [(1210039931, "13/41"), (1201000061, "17/53")]:
        e = residue(eps, p)
        d = (4 - 2 * e) % p
        deriv, _ = ordinary(
            edges, [residue(s, p) for s in graph["physical_point"]["coordinates"]], p, d
        )
        pinches = {}
        for rec in plans:
            n = tuple(rec["powers"])
            r = sum(-k for k in n[8:])
            if (
                r != rec["numerator_rank"]
                or rec["divisor_d_plus_integer"] != r - 4
                or face(n) != ()
            ):
                raise ValueError("malformed signed top source")
            terms = [(tuple(t), w) for t, w in rec["signed_pinches"]]
            if [(face(t), w) for t, w in terms] != [((5,), 1), ((5,), 1), ((8,), -1)]:
                raise ValueError(
                    "orientation or daughter order disagrees with native Euler signs"
                )
            coeff = {n: (d - 4 + r) % p}
            for t, w in terms:
                add(coeff, t, -w, p)
            if coeff != deriv(n, 3):
                raise ValueError(f"native l.d/dl momentum derivative fails at {n}")
            pinches[n] = (pow((d - 4 + r) % p, -1, p), terms)
        for fit, nums in [("pinned", data), ("affine", refits)]:
            for seed in (11, 23):

                def integral(n):
                    raw = json.dumps([seed, list(n)], separators=(",", ":")).encode()
                    return int.from_bytes(sha256(raw).digest()[:8], "little") % p

                pre = [0, 0]
                e9 = [0, 0]
                e12 = [0, 0]
                for branch, rows in enumerate(nums):
                    for row in rows:
                        n = tuple(row["powers"])
                        if face(n) != masks[branch]:
                            raise ValueError("nonexclusive input chart")
                        if branch == 0:
                            den, terms = pinches[n]
                            left = den * sum(w * integral(t) for t, w in terms) % p
                            a = (
                                den
                                * sum(
                                    w * integral(t) for t, w in terms if face(t) == (5,)
                                )
                                % p
                            )
                            z = (
                                den
                                * sum(
                                    w * integral(t) for t, w in terms if face(t) == (8,)
                                )
                                % p
                            )
                        else:
                            left = integral(n)
                            a = left if branch == 1 else 0
                            z = left if branch == 2 else 0
                        for j in range(2):
                            c = (
                                sum(
                                    residue(str(Fraction.from_float(v[j])), p)
                                    * pow(e, i, p)
                                    for i, v in enumerate(row["epsilon_coefficients"])
                                )
                                % p
                            )
                            pre[j] = (pre[j] + left * c) % p
                            e9[j] = (e9[j] + a * c) % p
                            e12[j] = (e12[j] + z * c) % p
                if pre != [(a + b) % p for a, b in zip(e9, e12)]:
                    raise ValueError("joint Euler/source superposition failed")
                results.append(
                    {
                        "prime": p,
                        "epsilon": eps,
                        "spin_input": fit,
                        "boundary_assignment": seed,
                        "e9": e9,
                        "e12": e12,
                        "single_native_source": pre,
                    }
                )
    return {
        "schema": "pp-tth.d0409.two-selected-faces.partition.v1",
        "native_regulator": "D=4-2 epsilon",
        "signed_top_identity": "(D-4+r)I(n)=+I(n+e6-e5)+I(n+e7-e5)-I(n+e7-e8), r=total rank in the three native Z variables.",
        "ordinary_Euler_rows": len(plans),
        "fresh_native_ordinary_operator_checks": 2 * len(plans),
        "kinematics": graph["physical_point"],
        "native_nonzero_words": {
            "top": len(active[0]),
            "D5_only": len(active[1]),
            "D8_only": len(active[2]),
            "in_selected_union": sum(map(len, active)),
            "full_uncut": len(full),
            "outside_selected_union": len(full) - sum(map(len, active)),
            "D5_and_D8_only_excluded": count[(5, 8)],
        },
        "weighted_checks": results,
        "scope": "Every top term is included once before the Euler identity. Its two positive summands reach e9; its negative summand reaches e12. The native D5-only and D8-only contact monomials are disjoint. Lower integrals can occur in both reductions and their signed coefficients add linearly. The other native words, including the mixed contacts, stay outside this pair.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("repository_root", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.repository_root), indent=2))
