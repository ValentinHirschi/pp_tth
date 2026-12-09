"""Reconstruct the exact three frozen numerical tables and their route provenance."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tarfile

import mpmath as mp

HERE = Path(__file__).resolve().parent
RANKS = {"T1": 111, "T2": 19, "ZT2": 19}
NAMES = {
    "T1": ("T1_E_s0via1", "T1_E_s4", "T1_E_s1"),
    "T2": ("T2_E_s0via1", "T2_E_s4", None),
    "ZT2": ("ZT2_E_s0via1", "ZT2_E_s4import", "ZT2_E_s1"),
}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_routes():
    manifest = json.loads((HERE / "manifest.json").read_bytes())
    raw = (HERE / "native-routes.tar.gz").read_bytes()
    if digest(raw) != manifest["route_archive_sha256"]:
        raise ValueError("Route archive digest mismatch")
    with tarfile.open(HERE / "native-routes.tar.gz") as tar:
        seen = {}
        for m in tar:
            if not m.isfile() or m.name in seen:
                raise ValueError("Invalid route archive entry")
            seen[m.name] = tar.extractfile(m).read()
    if {k: digest(v) for k, v in seen.items()} != manifest["route_member_sha256"]:
        raise ValueError("Original route member digest mismatch")
    return seen


def cell(run, row, weight):
    item = run["masters"][row - 1]
    term = item["coefficients"][weight]
    if item["row"] != row or term["weight"] != weight:
        raise ValueError("Unordered native master or weight")
    return mp.mpc(term["re"], term["im"]), mp.mpf(term["abs_error"])


def freeze(event, raw, geometry):
    """The historical fixture's fixed headings are retained to reproduce its exact bytes."""
    keys = [n for family in NAMES.values() for n in family if n] + ["T2_EZ_s0via1", "T2_EZ_s4"]
    sources = {k: json.loads(raw[f"{event}/{k}.json"]) for k in keys}
    rows = []
    with mp.workdps(60):
        for family, (primary, secondary, third) in NAMES.items():
            for row in range(1, RANKS[family] + 1):
                weights = []
                for w in range(5):
                    z, e = cell(sources[primary], row, w)
                    z4, e4 = cell(sources[secondary], row, w)
                    delta = abs(z - z4)
                    error = max(e, delta)
                    cls = "exact_zero" if z == 0 else ("zero_within_error" if abs(z) <= error else "nonzero")
                    digits = int(mp.floor(-mp.log10(error / abs(z)))) if cls == "nonzero" else None
                    report = {"weight": w, "re": mp.nstr(z.real, 32), "im": mp.nstr(z.imag, 32),
                              "abs_error": mp.nstr(error, 3), "class": cls, "retained_relative_digits": digits,
                              "s4_route_abs_difference": mp.nstr(delta, 3),
                              "s4_route_difference_over_combined_error": float(delta / (e + e4 + mp.mpf("1e-40")))}
                    if third:
                        z1, e1 = cell(sources[third], row, w)
                        report["s1_route_difference_over_combined_error"] = float(abs(z - z1) / (e + e1 + mp.mpf("1e-40")))
                    if family == "ZT2":
                        zx, ex = cell(sources["T2_EZ_s0via1"], row, w)
                        report["crossed_T2_EZ_difference_over_combined_error"] = float(abs(z - zx) / (e + ex + mp.mpf("1e-40")))
                    weights.append(report)
                lineage = "native transport of 2024 AMFlow s0 boundary via s1; checked by native transport of 2024 DiffExp s4"
                if family == "ZT2" and row == 19:
                    lineage = ("native direct ZT2 transport of the 2024 AMFlow s0 boundary via s1 (no later import); "
                               "checked by native transport of the 2024 DiffExp s1 table (row 19 present), by the s4 route whose "
                               "row-19 boundary is the 2026 (arXiv:2611.12661) later-release import, and by crossed T2 at EZ")
                elif family == "ZT2":
                    lineage += "; also s1 DiffExp route and crossed T2(EZ) from both boundaries"
                elif family == "T1":
                    lineage += "; also s1 DiffExp route"
                rows.append({"label": f"{family}[{row}]", "family": family, "row": row, "lineage": lineage, "weights": weights})
    body = {
        "description": "Native complete planar two-loop ttH master bank (T1 111, T2 19, ZT2 19) at the archived 500 GeV event",
        "solver": "pp_tth::master_bank::two_loop_transport (RustFlow kernel) with the 2024 Febres Cordero et al. canonical (T2, ZT2) and auxiliary (T1) equations, arXiv:2312.08131v2 ancillary",
        "chart_v12_v23_v34_v45_v15_mt2_q2": geometry["chart"], "native_event_h_s_t13_t14_t23_t24": geometry["native"],
        "convention": "raw canonical masters, authors' row order, d^Dk/(i pi^(D/2)) per loop, mt^2 = mu^2 = 1, no exp(eps*gamma_E); weights 0..4 are eps^0..eps^4",
        "error_model": "abs_error = max(native error estimate of primary route, |primary - s4 route|)",
        "run_sha256": {k: digest(raw[f"{event}/{k}.json"]) for k in keys}, "labels": rows,
    }
    return json.dumps(body, indent=1).encode()


def within_error(candidate, frozen, event):
    """Independent runs must keep every class and lineage, and each value within the frozen modelled error."""
    differing, worst = 0, mp.mpf(0)
    for a, b in zip(candidate.pop("labels"), frozen.pop("labels"), strict=True):
        if (a["label"], a["lineage"]) != (b["label"], b["lineage"]):
            raise ValueError(f"{event}: label or lineage differs")
        for x, y in zip(a["weights"], b["weights"], strict=True):
            if x["class"] != y["class"]:
                raise ValueError(f"{event}: {a['label']} class differs")
            d = abs(mp.mpc(x["re"], x["im"]) - mp.mpc(y["re"], y["im"]))
            if d > mp.mpf(y["abs_error"]):
                raise ValueError(f"{event}: {a['label']} w{x['weight']} outside the frozen error")
            differing += x != y
            if d:
                worst = max(worst, d / mp.mpf(y["abs_error"]))
    if candidate != frozen:
        raise ValueError(f"{event}: table metadata differs")
    return {"entries_differing_in_any_printed_field": differing, "max_value_difference_over_frozen_error": mp.nstr(worst, 3)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--event", choices=["archived", "fresh", "paper1"], action="append")
    p.add_argument("--runs", type=Path, help="read independent native EVENT/NAME.json results, e.g. from run_native.py")
    p.add_argument("--output", type=Path, help="write reconstructed uncompressed JSON to this directory")
    args = p.parse_args()
    events = json.loads((HERE / "events.json").read_bytes())
    raw = read_routes()
    for e in args.event or events:
        if args.runs:
            raw.update({e + "/" + f.name: f.read_bytes() for f in (args.runs / e).glob("*.json")})
            expected_names = {n for ns in NAMES.values() for n in ns if n} | {"T2_EZ_s0via1", "T2_EZ_s4"}
            if not all((args.runs / e / (n + ".json")).is_file() for n in expected_names):
                raise ValueError(f"Incomplete regenerated core for {e}")
        result = freeze(e, raw, events[e])
        original = gzip.decompress((HERE / f"bank-{e}.json.gz").read_bytes())
        if args.runs:
            candidate, frozen = json.loads(result), json.loads(original)
            candidate.pop("run_sha256")
            frozen.pop("run_sha256")
            report = within_error(candidate, frozen, e)
        elif result != original:
            raise ValueError(f"{e}: original refreeze differs")
        if args.output:
            args.output.mkdir(parents=True, exist_ok=True)
            (args.output / (e + ".json")).write_bytes(result)
        print(f"{e}  {digest(result)}  149 rows  745 coefficients" + (f"  {json.dumps(report)}" if args.runs else "  byte-identical"))


if __name__ == "__main__":
    main()
