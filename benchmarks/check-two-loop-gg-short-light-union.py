"""Combine two bare HV projections by native graph ID at the archived 500 GeV event."""
import argparse
import gzip
import json
from decimal import Decimal, getcontext
from math import factorial
from pathlib import Path


ORDERS = range(-4, 1)
MEASURES = ("raw", "exp")
GAMMA = Decimal("0.577215664901532860606512090082402431")
getcontext().prec = 90


def read_projections(factored_path, short_path, events_path):
    factored = json.loads(factored_path.read_text())
    short = json.loads(short_path.read_text())
    events = json.loads(events_path.read_text())["points"]
    event = next(e for e in events if e["point"] == "archived")
    if (short["point"] != "archived" or short["momenta_GeV"] != event["momenta_GeV"] or
            short["mt_GeV"] != event["mt_GeV"] or short["mh_GeV"] != event["mh_GeV"] or
            str(factored["points"]["archived"]["s_GeV2"]) != "250000" or
            abs(Decimal(str(short["mu2_GeV2"])) - Decimal(factored["mu2_GeV2"])) > Decimal("1e-10")):
        raise ValueError("The two releases must use the same 500 GeV event and scale")

    def extract(rows, exp_field):
        result = {}
        for row in rows:
            graph = row["id"]
            if graph in result:
                raise ValueError("Duplicate native ID in a single source")
            reduced = {"name":row.get("name",row.get("name_in_this_generation")), "class":row["class"]}
            for m, tag in (("raw","raw"),("exp",exp_field)):
                if row["class"].startswith("scaleless"):
                    if row["value"] != 0:
                        raise ValueError("Invalid scaleless certificate")
                    reduced[m] = ["0"] * len(ORDERS)
                    continue
                reduced[m] = [row["two_re_" + tag][str(k)] for k in ORDERS]
                for k, signed in zip(ORDERS,reduced[m]):
                    z = Decimal(row["born_interference_" + tag][str(k)]["re"])
                    if abs(2*z - Decimal(signed)) > Decimal("2e-22"):
                        raise ValueError("Physical coefficient differs from twice the real interference")
            result[graph] = reduced
        return result

    return {
        "scope":"500 GeV, one massive top, per light flavour, bare HV in Feynman gauge. "
                "Unit couplings, mu=mt, 16 external helicities and all SU(3) colours summed without averaging. "
                "The two sources use mt=173.3 GeV and mH=125 GeV. Units are GeV^-2.",
        "factorized":extract(factored["points"]["archived"]["graphs"], "exp_gammaE"),
        "short":extract(short["graphs"], "msbar_exp2gammaE"),
    }


def totals(graphs, ids):
    ordered_ids = sorted(ids)
    return {measure: [sum((Decimal(graphs[g][measure][i]) for g in ordered_ids), Decimal(0))
                      for i in range(len(ORDERS))] for measure in MEASURES}


def write_series(series):
    return {m: [format(v, ".20g") for v in values] for m,values in series.items()}


def combine(inputs):
    partners = inputs["factorized"]
    short = inputs["short"]
    if len(partners) != 28 or len(short) != 52:
        raise ValueError("Unexpected graph inventory")
    common = partners.keys() & short.keys()
    if (len(common) != 10 or
            any(partners[g]["class"] != "pure_gluon_partner" for g in common) or
            common != {g for g, row in short.items() if "calibration" in row["class"]}):
        raise ValueError("The shared native IDs do not match the calibration set")
    common_zero = [g for g in common if short[g]["class"].startswith("scaleless")]
    if len(common_zero) != 4:
        raise ValueError("Expected four scaleless graphs in the overlap")
    # D0310 and D0312 carry a scale. Their four-gluon tensor vanishes for the
    # transverse beam reference vectors used at this event.
    reference_zero = {"c32606de3841dc290798c2e0545ab862", "abd81756e9f45d83089a0c65a667ff04"}
    nonzero_overlap = common.difference(common_zero, reference_zero)
    if not reference_zero <= common or len(nonzero_overlap) != 4:
        raise ValueError("Incorrect polarization-dependent overlap")
    for g in reference_zero:
        if any(Decimal(v) != 0 for m in MEASURES for v in short[g][m]):
            raise ValueError("Shared four-gluon tensor should vanish for these reference vectors")
    shared_error = max(abs(Decimal(partners[g][measure][i]) - Decimal(short[g][measure][i]))
                       for g in common for measure in MEASURES for i in range(len(ORDERS)))
    if shared_error > Decimal("2e-20"):
        raise ValueError("Two independent evaluations of a shared graph disagree")

    new = short.keys() - common
    computed = [g for g in new if short[g]["class"].startswith("new_")]
    if len(computed) != 20 or sum(short[g]["class"] == "scaleless" for g in new) != 22:
        raise ValueError("Unexpected short-graph partition")
    combined = {**short, **partners}
    union = totals(combined, combined)
    source_sums = totals(short, new), totals(partners, partners)
    for m in MEASURES:
        if any(abs(x-y-z) > Decimal("1e-45") for x,y,z in zip(union[m],source_sums[0][m],source_sums[1][m])):
            raise ValueError("Disjoint graph totals fail to add to the union")
    worst_exp = Decimal(0)
    for i in range(len(ORDERS)):
        converted = sum(union["raw"][k]*(2*GAMMA)**(i-k)/factorial(i-k) for k in range(i+1))
        worst_exp = max(worst_exp, abs(converted-union["exp"][i]))
    if worst_exp > Decimal("2e-19"):
        raise ValueError("Exponential measure does not reproduce the sum of individual graphs")
    return {
        "scope": inputs["scope"], "orders": list(ORDERS), "unique_graphs": len(combined),
        "overlap_ids": sorted(common), "scaleless_overlap_ids": sorted(common_zero),
        "polarization_zero_overlap_ids": sorted(reference_zero),
        "nonzero_overlap_ids": sorted(nonzero_overlap),
        "overlap_graphs_across_five_flavour_assignments": 5 * len(common),
        "overlap_largest_abs_difference_GeV_minus2": str(shared_error),
        "measure_largest_abs_difference_GeV_minus2": str(worst_exp),
        "new_short": write_series(source_sums[0]),
        "unique_union": write_series(union),
        "would_be_double_counted": write_series(totals(partners,common)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path,
                        default=Path(__file__).with_name("two-loop-gg-short-light-union.json.gz"))
    parser.add_argument("--from-graphs", nargs=2, type=Path, metavar=("FACTORIZED", "SHORT"),
                        help="Check the archived projection against both original graph-level evaluations")
    parser.add_argument("--events", type=Path, default=Path(__file__).with_name("two-loop-complete-mixed-gg.json"))
    args = parser.parse_args()
    with gzip.open(args.input, "rt") as source:
        inputs = json.load(source)
    if args.from_graphs:
        fresh = read_projections(*args.from_graphs, args.events)
        if any(fresh[k] != inputs[k] for k in ("scope","factorized","short")):
            raise ValueError("Graph inputs differ from the archived projection")
    out = combine(inputs)
    if out["unique_union"] != inputs["expected_union"]:
        raise ValueError("Signed union differs from the archived result")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
