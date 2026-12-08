"""Read the native and seven-line daughter requests for T1 sector 126."""

import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def sector_targets(graph):
    fx = ROOT / "reduction/fixtures"

    def read(tag):
        with gzip.open(fx / f"two-loop-gg-{graph}-{tag}.json.gz", "rt") as handle:
            return json.load(handle)

    upper, seven = read("complete-native-physical"), read("mask223-physical")
    if upper["source_graph"] != seven["graph"] or any(
        upper[k] != seven[k] for k in ("chart", "colour", "helicity")
    ):
        raise ValueError(
            "the two inputs must have the same graph, point, colour and helicity"
        )
    old = upper["exact_uncut"]["uncut_physical_laurent"][
        "top_and_proper_laurent_weights_binary64"
    ]
    rows = {tuple(r[0]) for r in old}
    rows.update(map(tuple, seven["triangular_ledger"]["unweighted_terminal_labels"]))
    sector = [
        n for n in rows if sum(1 << i for i, v in enumerate(n[:8]) if v > 0) == 222
    ]
    return upper["source_graph"], sector
