"""Fixed source locations in a clean checkout or git archive."""
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURES = HERE / "fixtures"
FULL = HERE.parent / "gg-factorized-top-current/fixtures/native-five.json.gz"
LIGHT = HERE.parent / "two-loop-gg-short-light-union.json.gz"
OPEN = HERE.parent / "gg-single-heavy-open-current"


def load_json(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)
