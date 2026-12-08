"""Rebuild the common high-sector input and apply its first seven-line reduction."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter

from replay_massless_four_line import FX, run

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    out = p.parse_args().new_directory
    out.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    packet = out / "two-loop-gg-d0937-d0496-shared-high-requests.json.gz"
    result = out / "two-loop-gg-d0937-d0496-shared-mask223.json.gz"
    source = run("shared_nonplanar_requests.py", "build", packet)
    ready = perf_counter()
    reduction = run("transfer_shared_mask223.py", packet, "--output", result)
    reduced = perf_counter()
    modular = run("verify_shared_mask223.py", packet, result)
    checked = perf_counter()
    for path in (packet, result):
        if gzip.decompress(path.read_bytes()) != gzip.decompress(
            (FX / path.name).read_bytes()
        ):
            raise ValueError(f"shared replay changed {path.name}")
    print(
        json.dumps(
            {
                "scope": "Read two archived native sources, verify and save the joint five- to eight-line request list, apply one existing symbolic seven-line map, check both graph transfers and two independent modular interpolations, then compare both logical outputs.",
                "source_packet": source,
                "seven_line_reduction": reduction,
                "modular_validation": modular,
                "source_process_seconds": ready - start,
                "reduction_process_seconds": reduced - ready,
                "modular_validation_process_seconds": checked - reduced,
                "end_to_end_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )
