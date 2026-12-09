"""Archive the 47 existing native perturbations for a portable finite-square sensitivity replay."""

import argparse
import gzip
import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCHEMES = ("bare", "renormalized")
DELTA = Decimal("0.001")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def amplitudes(data, reference):
    hs = json.loads(data)["result"]["helicities"]
    if [h["helicities"] for h in hs] != [h["helicities"] for h in reference]:
        raise ValueError("The helicity order differs from the released fixture")
    return {
        s: [[[[z["re"], z["im"]] for z in p] for p in h[s + "_amplitudes"]] for h in hs]
        for s in SCHEMES
    }


def pack(exports, output):
    amp = (
        HERE.parent / "fixtures/squared_amplitudes_500gev_positive.json"
    ).read_bytes()
    release = json.loads(amp)["channels"]
    results = {
        "amplitude_fixture_sha256": sha(amp),
        "real_step_I1": str(DELTA),
        "source_sha256": {},
        "channels": {},
    }
    expected = {"base", *(f"r{r:02d}" for r in range(46))}
    if {p.parent.name for p in exports.glob("*/export_timing.json")} != expected:
        raise ValueError("Incomplete native sensitivity campaign")
    for ch, cols in (("gg", range(36, 82)), ("qqbar", range(20, 33))):
        new = results["channels"][ch] = {}
        refs = release[ch]["helicities"]
        base = json.loads((exports / "base" / f"in_{ch}.json").read_bytes())
        for tag in sorted(expected):
            col = (
                None
                if tag == "base" or int(tag[1:]) >= len(cols)
                else cols[int(tag[1:])]
            )
            box = exports / tag
            in_file, out_file = (
                box / f"in_{ch}.json",
                box / f"full_{ch}_archived_hybrid.json",
            )
            native_input = in_file.read_bytes()
            native_output = out_file.read_bytes()
            for path, raw in ((in_file, native_input), (out_file, native_output)):
                results["source_sha256"][str(path.relative_to(exports))] = sha(raw)
            source = json.loads(native_input)
            if col is not None:
                k = 1 - base["first_power"]
                with localcontext() as ctx:
                    ctx.prec = 60
                    if (
                        Decimal(source["values"][k][col][0])
                        != Decimal(base["values"][k][col][0]) + DELTA
                    ):
                        raise ValueError(f"Wrong perturbation in {ch}/{tag}")
                source["values"][k][col][0] = base["values"][k][col][0]
            if source != base:
                raise ValueError(f"An additional input changed in {ch}/{tag}")
            values = amplitudes(native_output, refs)
            for s in SCHEMES:
                for h, ref in zip(values[s], refs, strict=True):
                    depth = 5 if col is None else 3
                    if h[:depth] != ref[s][:depth]:
                        raise ValueError(
                            f"Unexpected change through order {depth - 3} in {tag}/{ch}/{s}"
                        )
            if col is not None:
                new[str(col)] = {s: [h[3:] for h in values[s]] for s in SCHEMES}
    data = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    # Suppress the filename and use the same OS header on Python 3.11 and later.
    with (
        output.open("xb") as stream,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=stream, compresslevel=9, mtime=0
        ) as packed,
    ):
        packed.write(data)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("native_exports", type=Path)
    arg.add_argument("new_file", type=Path)
    args = arg.parse_args()
    pack(args.native_exports, args.new_file)
