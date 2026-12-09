"""Reassemble the mask-247 contribution to fixed-basis T1[78,79] and its ordering checks."""

import argparse
import gzip
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(HERE.parent / "sector215_born")]
import replay as s95
from field_checks import COUNTS, check_projectors, projectors
from pack import dump
from routing import route
from sector213_rational import padd, pmul, rational_laurent
from subsets import common_denominator, divmod_poly, project

BOUNDARIES = s95.BOUNDARIES
ROWS = (78, 79)
ROOT_NAMES = {78: "sqrtC2", 79: "sqrtD5"}
MT = Q(1733, 10)
FLAVOURS = ("n_l1", "n_l0")
CLASSES = ("total", "induced", "direct")
INDEX = json.loads((HERE / "inputs.json").read_bytes())


def load(key):
    r = INDEX[key]
    path = ROOT / r["file"]
    body = path.read_bytes()
    s95.require(
        hashlib.sha256(body).hexdigest() == r["sha256"],
        f"Input digest differs at {key}",
    )
    return json.loads(gzip.decompress(body) if path.suffix == ".gz" else body)


def decoded(pair):
    return tuple(list(map(Q, p)) for p in pair)


def equal(a, b):
    n, d = decoded(a)
    m, e = decoded(b)
    return bool(d and e) and pmul(n, e) == pmul(m, d)


def normalized(top):
    if {int(r): v[0] for r, v in top.items()} != ROOT_NAMES or any(
        len(v[1]) != 2 for v in top.values()
    ):
        raise ValueError("Incorrect fixed-basis row or square root")
    return top


def check_orderings(packet):
    tops = packet["ordering_top"]
    keys = {f"{f}-total-{i}" for f in FLAVOURS for i in range(20)} | {
        f"{f}-induced-16" for f in FLAVOURS
    }
    s95.require(
        tops.keys() == keys == packet["ordering_lower_witness"].keys(),
        "Ordering coverage differs",
    )
    for col, (a, b) in tops.items():
        for r, (_, pair) in normalized(a).items():
            if not all(
                equal(x, y) for x, y in zip(pair, normalized(b)[r][1], strict=True)
            ):
                raise ValueError(f"Ordering changed T1[{r}] in {col}")
        word, left, right = packet["ordering_lower_witness"][col]
        if (
            len(word) != 5
            or all(k == 1 for k in word[1:])
            or all(equal(x, y) for x, y in zip(left, right, strict=True))
        ):
            raise ValueError(f"Missing proper-sector counterexample for {col}")
    return {key: ab[0] for key, ab in tops.items()}


def add_functions(terms):
    terms = [(a, *decoded(q)) for a, q in terms if a]
    d = common_denominator(tuple(den) for _, _, den in terms)
    n = []
    for a, num, den in terms:
        fac, rem = divmod_poly(d, den)
        if rem:
            raise ValueError("Rational coefficient denominator does not divide")
        n = padd(n, [a * y for y in pmul(num, fac)])
    return [n, d]


def combine_top(columns):
    """Exact complex source factors on both row coefficients over Q(epsilon)."""
    out = {}
    for row, root in ROOT_NAMES.items():
        real = []
        imag = []
        for (a, b), source in columns:
            x, y = normalized(source)[str(row)][1]
            real.extend([(a, x), (-b, y)])
            imag.extend([(a, y), (b, x)])
        out[str(row)] = [root, [add_functions(real), add_functions(imag)]]
    return out


def assert_same(left, right, label):
    for row, (_, pair) in normalized(left).items():
        if not all(
            equal(a, b) for a, b in zip(pair, normalized(right)[row][1], strict=True)
        ):
            raise ValueError(f"Signed coefficient differs at {label}/T1[{row}]")


def top_jets(top, minimum=-4):
    out = {}
    for row, (_, parts) in normalized(top).items():
        jets = [rational_laurent(*decoded(v), 1) for v in parts]
        if any(j.v < minimum for j in jets):
            raise ValueError(f"T1[{row}] requires higher transport weight")
        out[int(row)] = [tuple(j.coeff(k) for j in jets) for k in range(minimum, 1)]
    return out


def evaluate(weights, rows, names, roots, masters):
    amplitudes, bound, _ = s95.contract(weights, names, roots, masters, rows)
    physical = s95.physical(amplitudes, MT)
    scale = s95.scale(MT)
    gaps = [
        scale * abs((s4 - s0).imag)
        for s4, s0 in zip(amplitudes["s4"], amplitudes["s0"], strict=True)
    ]
    errors = [scale * b for b in bound]
    if any(x > y + mp.mpf("1e-65") for x, y in zip(gaps, errors, strict=True)):
        raise ValueError("Boundary disagreement exceeds primary transport bound")
    physical["finite_s4_s0_abs_difference"] = s95.digits(gaps[-1])
    physical["finite_primary_transport_bound"] = s95.digits(errors[-1])
    return physical


def per_spin(top, factors, spins, f, roots, masters):
    cols = [top[f"{f}-total-{i}"] for i in range(16)]
    projected = combine_top(list(zip(factors, cols, strict=True)))
    assert_same(projected, top[f"{f}-total-16"], f"16 helicities to Born route A/{f}")
    out = []
    for index, (factor, col) in enumerate(zip(factors, cols, strict=True)):
        raw, _, _ = s95.contract(top_jets(col), ROOT_NAMES, roots, masters, ROWS)
        physical = evaluate(
            top_jets(combine_top([(factor, col)])), ROWS, ROOT_NAMES, roots, masters
        )
        out.append(
            {
                "helicity": index,
                "spin_signs": spins[index],
                "Born_projector_Re_Im": [str(q) for q in factor],
                "unprojected_complex": {
                    b: [[s95.digits(z.real), s95.digits(z.imag)] for z in raw[b]]
                    for b in BOUNDARIES
                },
                "projected_Born": physical,
            }
        )
    return out


def ordinary(packet, links, roots, masters):
    w = {}
    raw_names = packet["ordinary_directions"]
    field_cells = 0
    for key, col in packet["columns"].items():
        holdouts = col["ordinary_holdouts"]
        if len(holdouts) != 2 or len({r["prime"] for r in holdouts}) != 2:
            raise ValueError(f"Missing independent fit field for {key}")
        pairs = [decoded(raw) for q in col["ordinary"] for raw in q]
        for h, npoints in zip(holdouts, (6, 1), strict=True):
            p = h["prime"]
            if len(h["epsilon_residues"]) != npoints:
                raise ValueError(f"Missing fit regulators in {key}")
            for e, ref in zip(h["epsilon_residues"], h["weights"], strict=True):
                got = [
                    s95.residue(n, e, p) * pow(s95.residue(d, e, p), -1, p) % p
                    for n, d in pairs
                ]
                if got != ref or len(got) != 34:
                    raise ValueError(f"Ordinary fit holdout failed at {key}/{p}/{e}")
                field_cells += len(got)
        h = holdouts[0]
        w[key], names = s95.canonical_weights(
            dict(col, fresh_field=h["weights"][0]),
            raw_names,
            links,
            h["prime"],
            h["epsilon_residues"][0],
        )
        s95.check_amplitudes(w[key], names, roots, masters, col["amplitude_check"], key)
    return w, names, field_cells


def classes(total, induced):
    return {
        "total": total,
        "induced": induced,
        "direct": s95.linear([(1, 0, total), (-1, 0, induced)]),
    }


def diagnostic(w, names, roots, masters, top):
    out = {}
    for plan in ("k", "kalt"):
        out[plan] = {}
        for f in FLAVOURS:
            weight = classes(w[f"{plan}/{f}-total-16"], w[f"{plan}/{f}-induced-16"])
            data = {}
            for key, v in weight.items():
                if any(
                    [tuple(t) for t in v[r]] != [tuple(t) for t in top[f][key][r]]
                    for r in ROWS
                ):
                    raise ValueError(
                        f"Ordinary and cut top rows differ for {plan}/{f}/{key}"
                    )
                data[key] = {
                    "proper_17_rows": evaluate(
                        v, s95.ROWS - s95.SIX_LINE, names, roots, masters
                    ),
                    "whole_word_19_rows": evaluate(v, s95.ROWS, names, roots, masters),
                }
            out[plan][f] = data
    for f in FLAVOURS:
        a = out["k"][f]
        b = out["kalt"][f]
        for key in BOUNDARIES:
            x = mp.mpf(a["total"]["whole_word_19_rows"][key]["raw"][-1])
            y = mp.mpf(b["total"]["whole_word_19_rows"][key]["raw"][-1])
            if abs(x - y) < mp.mpf("1e-3"):
                raise ValueError("Missing ordering change in lower physical rows")
    return out


def measurements(w, names, roots, masters):
    simple = {
        "D0939_minus_D0937_orientation": w["k/n_l1-total-19"],
        "D0496_route_C_minus_A": s95.linear(
            [(1, 0, w["k/n_l0-total-17"]), (-1, 0, w["k/n_l0-total-16"])]
        ),
        "D0496_vanishing_colour_fit": w["k/n_l0-total-18"],
    }

    def measured(v):
        return {
            k: evaluate(v, rows, names, roots, masters)
            for k, rows in (
                ("fixed_top_rows", ROWS),
                ("default_whole_word_diagnostic", s95.ROWS),
            )
        }

    out = {k: measured(v) for k, v in simple.items()}
    packed = classes(w["k/n_l0-total-19"], w["cprime/n_l0-induced-0"])
    curve = classes(w["cprime/n_l0-total-1"], w["cprime/n_l0-induced-1"])
    variations = {}
    for c in CLASSES:
        r = {k: measured(v) for k, v in s95.fit_forms(packed[c], curve[c]).items()}
        for mode in ("fixed_top_rows", "default_whole_word_diagnostic"):
            # The recurrence is mass-independent. Both inputs use the same decimal mass.
            s95.check_full_shift(
                {s95.DECIMAL: r["packed_linear"][mode]},
                {s95.DECIMAL: r["full_quadratic_minus_L68"][mode]},
                mass_label=s95.DECIMAL,
            )
        variations[c] = r
    out["D0496_spin_fit"] = variations
    return out


def subset_known(col, roots, masters):
    weights = top_jets(col, minimum=-5)
    leading = {str(r): [str(x) for x in weights[r][0]] for r in ROWS}
    if not any(any(weights[r][0]) for r in ROWS):
        return {
            "complete_through_finite": evaluate(
                {r: weights[r][1:] for r in ROWS}, ROWS, ROOT_NAMES, roots, masters
            )
        }
    known = {}
    for i, b in enumerate(BOUNDARIES):
        # Coefficient ε^-5 through ε^-1 uses only the supplied master weights 0..4.
        series = []
        for k in range(5):
            z = mp.mpc(0)
            for r in ROWS:
                for j in range(k + 1):
                    x, y = weights[r][k - j]
                    z += (
                        mp.mpc(s95.real(x), s95.real(y))
                        * masters[r][j][i]
                        / roots[ROOT_NAMES[r]]
                    )
            series.append(s95.digits(z.imag * s95.scale(MT)))
        known[b] = series
    return {
        "raw_orders_minus5_to_minus1": known,
        "epsilon_minus5_coefficients_before_roots": leading,
        "finite_requires_canonical_weights": [[78, 5], [79, 5]],
    }


def analyze_subsets(daughter, kernels, earlier, top, roots, masters):
    raw = project(daughter, kernels, earlier)
    exact = {}
    physical = {}
    for f in FLAVOURS:
        exact[f] = {}
        physical[f] = {}
        for c in CLASSES:
            parts = {}
            for key in ("shared", "new"):
                if c == "direct":
                    parts[key] = combine_top(
                        [
                            ((1, 0), raw[f + "-total"][key]),
                            ((-1, 0), raw[f + "-induced"][key]),
                        ]
                    )
                else:
                    parts[key] = raw[f + "-" + c][key]
            combined = combine_top([((1, 0), part) for part in parts.values()])
            reference = top[f + "-total-16"] if c == "total" else top[f + "-induced-16"]
            if c == "direct":
                reference = combine_top(
                    [((1, 0), top[f + "-total-16"]), ((-1, 0), top[f + "-induced-16"])]
                )
            assert_same(combined, reference, f"115 + 435 native-215 labels/{f}/{c}")
            exact[f][c] = parts
            physical[f][c] = {
                k: subset_known(p, roots, masters) for k, p in parts.items()
            }
    return physical, exact


def run(include_sources=True):
    mp.mp.dps = 80
    packet = load("coefficients")
    plans = load("triangle-plans")
    kernels = load("cut-kernels")
    campaign = load("campaign")
    s95.require(
        packet["event"] == plans["event"] == kernels["event"],
        "Inconsistent physical chart",
    )
    if load("recurrence")["event"]["coordinates"] != packet["event"]:
        raise ValueError("Cut recurrence has a different event")
    roots, masters, links = s95.physics_inputs(packet)
    top = check_orderings(packet)
    w, names, cells = ordinary(packet, links, roots, masters)
    route_data = route(s95, campaign, load("scaleless"), COUNTS)
    pts = s95.data("zero_packet")
    spins = check_projectors(load("born_tree"), pts)
    factors = {f: projectors(pts, f == "n_l1") for f in FLAVOURS}
    spin = {f: per_spin(top, factors[f], spins, f, roots, masters) for f in FLAVOURS}
    assert_same(
        combine_top([((1, 0), top["n_l1-total-17"]), ((1, 0), top["n_l1-total-18"])]),
        top["n_l1-total-11"],
        "D0937 + D0939 separate H11",
    )
    full_top = {
        f: classes(top_jets(top[f + "-total-16"]), top_jets(top[f + "-induced-16"]))
        for f in FLAVOURS
    }
    reported_top = {
        f: {
            c: {
                "T1_78_plus_79": evaluate(v, ROWS, ROOT_NAMES, roots, masters),
                "by_row": {
                    str(r): evaluate(v, [r], ROOT_NAMES, roots, masters) for r in ROWS
                },
            }
            for c, v in cs.items()
        }
        for f, cs in full_top.items()
    }
    earlier = set(map(tuple, s95.data("targets")["ordered_targets"]))
    subset, exact = analyze_subsets(
        load("daughter215-weights"), kernels, earlier, top, roots, masters
    )
    old = s95.data("coefficients")
    if old["event"] != packet["event"]:
        raise ValueError("The earlier native-215 source has a different event")
    restricted = {}
    for f in FLAVOURS:
        prior = top_jets(old["columns"][f + "-total-16"]["six_line"])
        combined = s95.linear([(1, 0, prior), (1, 0, full_top[f]["total"])])
        restricted[f] = {
            "previous_438_on_T1_78_79": evaluate(
                prior, ROWS, ROOT_NAMES, roots, masters
            ),
            "previous_438_plus_247_feed_on_T1_78_79": evaluate(
                combined, ROWS, ROOT_NAMES, roots, masters
            ),
        }
    out = {
        "schema": "pp-tth/native247-to-T1-95/v1",
        "event_h_s_t13_t14_t23_t24": packet["event"],
        "mass_GeV": str(MT),
        "raw_orders": list(s95.ORDERS),
        "graph_and_daughters": route_data,
        "fixed_master_feed": reported_top,
        "helicities": spin,
        "overlap_115_shared_435_new": subset,
        "restricted_fixed_master_sum": restricted,
        "ordering_dependent_diagnostics": diagnostic(
            w, names, roots, masters, full_top
        ),
        "controls": measurements(w, names, roots, masters),
        "ordinary_fit_field_cells_checked": cells,
    }
    if include_sources:
        from field_checks import run as check_sources

        out["source_proof"] = check_sources(
            s95, plans, kernels, packet["ordering_top"], load("daughter-checks")
        )
    return out, exact


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        help="write physical JSON; default checks the released result",
    )
    parser.add_argument(
        "--source-only",
        action="store_true",
        help="check only the signed native reduction and all-helicity cut probes",
    )
    parser.add_argument(
        "--subset-output",
        type=Path,
        help="write the exact 115/435 cut coefficients as gzip JSON",
    )
    parser.add_argument(
        "--exact-at",
        type=Q,
        help="evaluate all daughter Born weights at a rational regulator",
    )
    args = parser.parse_args()
    if args.source_only and (args.exact_at is not None or args.subset_output):
        parser.error("--source-only is a separate check")
    if args.exact_at is not None or args.source_only:
        from field_checks import run as check_sources

        if args.exact_at is not None:
            if args.output is None or args.subset_output:
                parser.error(
                    "--exact-at requires --output for the exact daughter weights"
                )
            out = check_sources(
                s95, load("triangle-plans"), None, None, None, exact=args.exact_at
            )
        else:
            out = check_sources(
                s95,
                load("triangle-plans"),
                load("cut-kernels"),
                load("coefficients")["ordering_top"],
                load("daughter-checks"),
            )
    else:
        out, exact = run()
        expected = json.loads(json.dumps(exact, default=str))
        if args.subset_output:
            dump(args.subset_output, expected)
        elif expected != load("subset-cut"):
            raise ValueError("Shared/new coefficients differ from the release")
    if args.output:
        args.output.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n")
        print(args.output)
    else:
        reference = json.loads((HERE / "feed.json").read_bytes())
        if args.source_only:
            reference = reference["source_proof"]
        if json.loads(json.dumps(out)) != reference:
            raise ValueError("Fixed-chart replay differs from the release")
        print(
            "Signed native source replay passed."
            if args.source_only
            else "Fixed-chart physical and signed source replay passed."
        )


if __name__ == "__main__":
    main()
