"""Archive the fixed-helicity calculation and its independent diagnostics."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

COLUMNS = ("box_finite", "one_loop_finite", "one_loop_epsilon_one", "bare_single",
           "bare_finite", "ren_single", "ren_finite", "hard_finite")


def label(signs):
    return "".join("+" if v > 0 else "-" for v in signs)


def put(row, name, value, factor=1.0):
    for component in "re", "im":
        row[f"{name}_{component}"] = f"{factor * value[component]:.16e}"


def anchor_rows(record):
    box, = [g["one_loop"] for g in record["groups"] if g["class"] == "Box"]
    sources = {"box_finite": (box, 3), "one_loop_finite": (record["one_loop_sum"], 3),
               "one_loop_epsilon_one": (record["one_loop_sum"], 4),
               "bare_single": (record["complete_mixed_commutator"], 3),
               "bare_finite": (record["complete_mixed_commutator"], 4),
               "ren_single": (record["renormalized_mixed_commutator"], 3),
               "ren_finite": (record["renormalized_mixed_commutator"], 4),
               "hard_finite": (record["minimal_ir_subtracted_mixed_commutator"], 4)}
    for i in range(17):
        tag = label(box["helicities"][i]["helicity"]) if i < 16 else "sum"
        row = {"point": "authors", "helicity": tag}
        for name, (data, n) in sources.items():
            value = data["helicities"][i]["signed_born_interference"] if i < 16 else data["spin_sum"]
            put(row, name, value[n])
        yield row


def independent_rows(controls):
    light_pole = -0.5 / (12 * math.pi ** 2)
    for event in controls:
        for i in range(17):
            data = event["helicities"][i] if i < 16 else event
            tag = label(data["helicity"]) if i < 16 else "sum"
            row = {"point": event["point"], "helicity": tag}
            for field, key in (("box_finite", "proper_box_finite_interference"),
                               ("one_loop_finite", "one_loop_finite_interference"),
                               ("hard_finite", "hard_finite_interference" if i < 16
                                else "hard_finite_signed_interference")):
                put(row, field, data[key])
            put(row, "bare_single", data["one_loop_finite_interference"], light_pole)
            put(row, "ren_single", data["one_loop_finite_interference"], -light_pole)
            yield row


def write_rows(rows, path):
    if len(rows) != len({(r["point"], r["helicity"]) for r in rows}):
        raise ValueError("duplicate fixed-helicity measurement")
    fields = ["point", "helicity"] + [f"{name}_{c}" for name in COLUMNS for c in ("re", "im")]
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def add_measured_orders(rows, full):
    """Fill physical positive-order measurements and preserve the independently checked anchor."""
    lookup = {(r["point"], r["helicity"]): r for r in rows}
    if len(full) != 6 or len({e["point"] for e in full}) != 6:
        raise ValueError("expected six distinct contour-backed evaluations")
    for event in full:
        if len(event["helicities"]) != 16:
            raise ValueError("incomplete contour-backed helicity evaluation")
        values = [(x["helicity"], x["signed"]) for x in event["helicities"]]
        values.append(("sum", event["signed_sum"]))
        for h, signed in values:
            row = lookup[(event["point"], h)]
            for name in COLUMNS[1:]:
                key = name.replace("ren_", "renormalized_") if h != "sum" else name
                v = signed[key]
                if name+"_re" in row:
                    old = complex(float(row[name+"_re"]), float(row[name+"_im"]))
                    new = complex(v["re"], v["im"])
                    if abs(new-old) > 2e-7 * max(abs(old), 1e-24):
                        raise ValueError(f"inconsistent {event['point']}/{h}/{name}")
                else:
                    put(row, name, v)


def massive_masks(physical, path):
    with path.open() as source:
        external = {(r['class'], r['helicity']): r for r in csv.DictReader(source)
                    if r['point'] == 'authors'}
    checked = {}
    for group in physical['groups']:
        name = group['class']
        native = group['one_loop']
        amplitudes = [(label(row['helicity']), row['signed_born_interference'][3])
                      for row in native['helicities']] + [('sum', native['spin_sum'][3])]
        comparisons = []
        for h, value in amplitudes:
            row = external[name.replace('(', '').replace(')', ''), h]
            born = float(row['born'])
            ref = complex(float(row['antisymmetric_re']), float(row['antisymmetric_im']))
            diff = abs(complex(value['re'], value['im']) - ref)
            relative = diff / max(abs(ref), 1e-12*born)
            if relative > 2e-7:
                raise ValueError(f'independent massive-parent mask differs on {name}/{h}: {relative}')
            comparisons.append(dict(helicity=h, external_re=ref.real, external_im=ref.imag,
                                    absolute_error=diff, error_over_born=diff/born,
                                    relative_above_1e_12_born=relative))
        checked[name] = comparisons
    return checked


def cdr_spin_sums(rows, boundary, finite_source):
    """Convert the inclusive spin sums with the native extra-dimensional external states."""
    values = {}
    scalar_errors = {}
    scale_changes = {}
    if boundary is not None:
        data = boundary['bare']
        if data['colour'] != 'AntisymmetricOctet' or data['graphs'] != 20:
            raise ValueError('incorrect external-state projector')
        v = data['signed'][data['epsilon_powers'].index(1)]
        values['authors'] = complex(v['re'], v['im']) / (16 * math.pi**2)
        scalar_errors['authors'] = data['scalar_abs_error'][data['epsilon_powers'].index(1)] / (16*math.pi**2)
    if finite_source is not None:
        for event in finite_source['events']:
            v = event['cdr_minus_hv_one_loop_epsilon_one_unit_gs']
            delta = event['difference_between_mu_mt_and_mu_one_unit_gs']
            scale_change = complex(delta['re'], delta['im'])
            shift = complex(v['re'], v['im']) + scale_change
            key = event['event']
            if key in values and abs(shift - values[key]) > 2e-7 * abs(values[key]):
                raise ValueError(f'inconsistent independent evanescent shift at {key}')
            if key not in values:
                values[key] = shift
            scalar_errors[key] = max(scalar_errors.get(key, 0), event['cdr_minus_hv_one_loop_epsilon_one_unit_gs_scalar_error'])
            scale_changes[key] = scale_change
    light_pole = -0.5 / (12*math.pi**2)
    result = {}
    for row in rows:
        point = row['point']
        if row['helicity'] != 'sum' or point not in values:
            continue
        if any(n+'_re' not in row for n in ('one_loop_epsilon_one', 'bare_finite', 'ren_finite')):
            continue
        def read(name):
            return complex(float(row[name+'_re']), float(row[name+'_im']))
        def parts(z):
            return dict(re=z.real, im=z.imag)
        derivative = values[point]
        shift = light_pole * derivative
        result[point] = dict(cdr_minus_hv_one_loop_epsilon_one=parts(derivative),
                             evanescent_input_scalar_error=scalar_errors[point],
                             observed_evanescent_scale_change=parts(scale_changes.get(point,0j)),
                             bare_finite_shift=parts(shift), uv_finite_shift=parts(-shift),
                             cdr_one_loop_epsilon_one=parts(read('one_loop_epsilon_one')+derivative),
                             cdr_bare_finite=parts(read('bare_finite')+shift),
                             cdr_uv_finite=parts(read('ren_finite')-shift),
                             cdr_hard_finite=parts(read('hard_finite')))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("physical", "ward", "controls", "output_directory"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--public", type=Path, help="six-point contour-backed public Rust replay")
    parser.add_argument("--masked", type=Path, help="six-point MadLoop times COLLIER hard cross-check")
    parser.add_argument("--cdr-anchor", type=Path, help="independent 20-parent CDR−HV probe at 1 TeV")
    parser.add_argument("--cdr", type=Path, help="multi-event CDR−HV finite-scalar probe")
    args = parser.parse_args()
    physical, ward, controls = [json.loads(x.read_text()) for x in
                                (args.physical, args.ward, args.controls)]
    record, = physical["measurements"]
    if physical["point"] != "authors" or record["ward_beam"] is not None:
        raise ValueError("expected the physical anchor calculation")
    if [m["ward_beam"] for m in ward["measurements"]] != [1, 2] or len(controls) != 5:
        raise ValueError("expected both Ward replacements and five independent scalar events")
    rows = [*anchor_rows(record), *independent_rows(controls)]
    full = json.loads(args.public.read_text()) if args.public else None
    if full is not None:
        add_measured_orders(rows, full)
    if len(rows) != 102:
        raise ValueError("incomplete fixed-helicity archive")
    args.output_directory.mkdir(parents=True, exist_ok=True)
    name = "closed-higgs-three-gluon"
    write_rows(rows, args.output_directory / f"{name}-helicities.csv")
    archive = {"physical_anchor": physical, "ward_anchor": ward["measurements"],
               "independent_scalar_events": controls}
    if full is not None:
        archive["six_contour_backed_public_evaluations"] = full
    mask_file = args.output_directory / 'oracle/two_loop_gg/closed_higgs_classes.csv'
    if mask_file.is_file():
        archive['independent_massive_parent_masks_at_authors'] = massive_masks(record, mask_file)
    if args.masked:
        masked = json.loads(args.masked.read_text())
        if len(masked) != 6 or any(len(e['rows']) != 17 for e in masked):
            raise ValueError('incomplete independent hard comparison')
        archive['independent_madloop_times_collier_hard'] = masked
    boundary = json.loads(args.cdr_anchor.read_text()) if args.cdr_anchor else None
    if boundary:
        archive['independent_closed_higgs_cdr_anchor'] = boundary
    cdr_file = args.cdr or args.output_directory / 'renormalization/closed-higgs-commutator-cdr.json'
    finite_cdr = json.loads(cdr_file.read_text()) if args.cdr or cdr_file.is_file() else None
    if boundary or finite_cdr:
        archive['inclusive_cdr_spin_sums'] = cdr_spin_sums(rows, boundary, finite_cdr)
        if finite_cdr and full is not None and len(archive['inclusive_cdr_spin_sums']) != 6:
            raise ValueError('incomplete inclusive CDR overlap with the six physical events')
        if finite_cdr:
            archive['inclusive_cdr_finite_scalar_source_sha256'] = hashlib.sha256(cdr_file.read_bytes()).hexdigest()
    payload = json.dumps(archive, separators=(",", ":"), sort_keys=True, allow_nan=False)
    with (args.output_directory / f"{name}-details.json.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
            stream.write((payload + "\n").encode())


if __name__ == "__main__":
    main()
