"""Persist the native mixed gg spin sums and their full signed helicity data."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def complex_value(value):
    return complex(value["re"], value["im"])


def load_native(path):
    text = path.read_text()
    # A serial Symbolica build may print its license banner before the result.
    return json.loads(text[text.index("{"):])


def add_external_spins(event, sources):
    row = sources.get(event["point"])
    if not row:
        return
    mt = event.get("mt_GeV", event.get("mt"))
    if not math.isclose(row["top_mass"], mt, rel_tol=5e-10):
        raise ValueError("different mass in the extra-spin source")
    inputs = event["one_loop_CDR_minus_HV_external_spin_ingredients"]
    comm = row["cdr_minus_hv_one_loop_epsilon_one_unit_gs"]
    h = complex_value(inputs["open_higgs_heavy"]) + complex_value(inputs["symmetric_closed_higgs_heavy"]) + complex_value(comm)
    light = complex_value(inputs["light"])
    residue = 1/(24*math.pi**2)
    result = {k: complex_value(z) for k,z in event["per_light"].items()}
    result["heavy_one_loop_epsilon_one"] += h
    result["bare_finite"] -= residue*(h+light)
    result["uv_renormalized_finite"] += residue*h
    encode = lambda z: {"re":z.real, "im":z.imag}
    previous = event.get("CDR_per_light")
    if previous:
        for k,z in result.items():
            ref = complex_value(previous["spin_sum"][k])
            if abs(z-ref)>1e-13*max(abs(z),event["born"]*1e-14):
                raise ValueError(f"inconsistent independent spin conversion in {k}")
    error = row.get("cdr_minus_hv_one_loop_epsilon_one_unit_gs_scalar_error")
    total = event.get("CDR_scalar_bounds_before_extra_commutator")
    if total is not None and error is not None:
        total = dict(total)
        for k in ("bare_finite", "uv_renormalized_finite"):
            total[k] += residue*error
    elif previous:
        total = previous.get("scalar_absolute_errors")
    else:
        total = None
    event["CDR_per_light"] = {"source":"benchmarks/renormalization/closed-higgs-commutator-cdr.json",
        "closed_H_commutator_extra_spin":comm,"total_one_loop_heavy_extra_spin":encode(h),
        "spin_sum":{k:encode(z) for k,z in result.items()},"scalar_absolute_errors":total}


def extract(event):
    rows = event.pop("helicities")
    if len(rows) != 16 or len({tuple(r["helicities"]) for r in rows}) != 16:
        raise ValueError(f"incomplete native spin data at {event['point']}")
    for field, total in event["per_light"].items():
        if total is None or any(r[field] is None for r in rows):
            raise ValueError(f"missing finite coefficient {field} at {event['point']}")
        summed = sum(complex_value(r[field]["interference"]) for r in rows)
        if abs(summed-complex_value(total)) > 2e-14*max(abs(summed), event["born"]*1e-14):
            raise ValueError(f"signed spin sum mismatch in {field}")
    return {"point": event["point"], "helicities": rows}


def compare_separate_classes(events, path):
    fields = ("bare_single","bare_finite","uv_renormalized_single","uv_renormalized_finite","hard_finite")
    with path.open() as f:
        measured = {(r["point"],r["helicity"]):r for r in csv.DictReader(f)}
    maximum = dict.fromkeys(fields, 0.)
    largest_absolute = 0.
    compared = 0
    for event in events:
        name = event["point"]
        if (name,"sum") not in measured:
            continue
        fixed = [("".join("+" if v>0 else "-" for v in h["helicities"]),
                  {k:h[k]["interference"] for k in fields}) for h in event["helicities"]]
        for spin,terms in [*fixed,("sum",event["per_light"])]:
            ref = measured[name,spin]
            for k in fields:
                z = complex(float(ref[k+"_real"]),float(ref[k+"_imag"]))
                diff = abs(complex_value(terms[k])-z)
                rel = diff/max(abs(z),event["born"]*1e-12)
                if diff>2e-10*event["born"]:
                    raise ValueError(f"independent {name}/{spin}/{k} comparison")
                maximum[k] = max(maximum[k], rel)
                largest_absolute = max(largest_absolute, diff)
                compared += 1
    if compared != 425:
        raise ValueError("missing independent class comparison")
    return {"source":"benchmarks/two-loop-complete-mixed-gg-crosscheck.csv",
            "signed_complex_coefficients":compared, "largest_absolute_GeV_minus2":largest_absolute,
            "maximum_relative_above_1e_minus12_spin_summed_Born":maximum}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("physical", type=Path)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--external-spins", type=Path, help="native restricted 20-parent CDR spin projection")
    parser.add_argument("--directory", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    result = load_native(args.physical)
    spin_sources = ({r["event"]:r for r in json.loads(args.external_spins.read_text())["events"]}
                    if args.external_spins else {})
    events = result["points"]
    expected = {"archived", "nearby2", "sqrt490", "sqrt750", "sqrt1200", "authors"}
    if {e["point"] for e in events} != expected or len(events) != len(expected):
        raise ValueError("incomplete six-event projection")
    if result["parents"]["unique_graphs"] != 50 or result["ordered_uv_and_ir_checks"] != 1152:
        raise ValueError("missing native parent or ordered UV/IR checks")
    result["separate_class_finite_comparison"] = compare_separate_classes(
        events, Path(__file__).resolve().parent/"two-loop-complete-mixed-gg-crosscheck.csv")
    for event in events:
        add_external_spins(event, spin_sources)
    rows = [extract(e) for e in events]
    if args.chen:
        chen = load_native(args.chen)
        point = chen["published_single_pole"]
        if point["published_rounding_units"] > 1 or chen["physical_phase_checks"] != 17:
            raise ValueError("published native mixed-pole comparison failed")
        add_external_spins(chen, spin_sources)
        rows.append(extract(chen))
        result["direct_published_point"] = chen
    sidecar = "two-loop-complete-mixed-gg-helicities.json.gz"
    payload = gzip.compress(json.dumps(rows, separators=(",", ":"), allow_nan=False).encode(), mtime=0)
    result["signed_helicity_file"] = {"path": sidecar, "rows": 16*len(rows),
                                      "sha256": hashlib.sha256(payload).hexdigest()}
    (args.directory/sidecar).write_bytes(payload)
    output = args.directory/"two-loop-complete-mixed-gg.json"
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(f"{output}: {len(rows)} complete events, {16*len(rows)} signed helicity rows")


if __name__ == "__main__":
    main()
