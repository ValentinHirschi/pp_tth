"""The closed-top engine and the event/Born code, laid out from public repository files only, byte-checked.

The producer imported, read-only, the 52-release engine (run_point, graphs_g, engine_g, atoms_g) and the k7q2 kin and
evaluate modules from private sibling directories.  The same bytes are public in
benchmarks/gg-single-heavy-closed-higgs-vp/fixtures (producer-record.json.gz, replay-inputs.json.gz).  prepare() writes
them, with the two events, under OUT/engine-tree in the relative layout they expect, after checking every sha256
against the hashes the class-D producer recorded (results/input_pins.json), and puts them on sys.path.
"""
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
VP52 = REPO / "benchmarks/gg-single-heavy-closed-higgs-vp/fixtures"
BRIDGE = "checks/native-campaign/gg-single-heavy-closed-higgs-gauge-bridge-20261209/scripts"
K7 = "checks/gg-ghost-light-schannel-born-20261208-k7q2"
SH33 = "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json"
PINS = {  # as recorded by the class-D producer (results/input_pins.json)
    BRIDGE + "/run_point.py": "ed7cdf933f7ca36765b5343d9823e0f3d38f8934a7a23769ded565956ab76742",
    BRIDGE + "/graphs_g.py": "567ea411105761d9f49a693e7a27e0e0498eec66c83d0c9bb98db054a80693e4",
    BRIDGE + "/engine_g.py": "6564e6261898473bdbb392779168cb887e9c73166ee558f1f25c8068e7bcc6a2",
    BRIDGE + "/atoms_g.py": "bb8a9e897bf761b71fb540859aed13c587707b2c9a716089bcce5405e6d8063d",
    K7 + "/kin.py": "bae34bd7b6ba2becaee0f7fafa32ad8e0df30088458ac50d00f7a77e6aa7b74d",
    K7 + "/evaluate.py": "8fc5f1b9eb79b05285e4d07370eafd900a46f10f24684a979c932fd90446eb37",
    SH33: "06dd1bc112469adf78f1d8fbb0826606a2b94d29213524f826a35579d99346aa",
    "benchmarks/two-loop-complete-mixed-gg.json": "7cdb1c72437e8450e39c38fb271a792c32f1c9ee9c77b22cec5de4bc81425318",
    "checks/two-loop-gg-full-labelled.json": "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994",
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sources():
    rec = json.loads(gzip.decompress((VP52 / "producer-record.json.gz").read_bytes()))
    inp = json.loads(gzip.decompress((VP52 / "replay-inputs.json.gz").read_bytes()))
    out = {}
    for name in PINS:
        if name.startswith(BRIDGE):
            b = rec["scripts/" + name.rsplit("/", 1)[1]].encode()
        elif name in inp:
            b = inp[name].encode()
        elif name == "checks/two-loop-gg-full-labelled.json":
            b = gzip.decompress((REPO / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz").read_bytes())
        else:
            b = (REPO / name).read_bytes()
        if sha(b) != PINS[name]:
            raise SystemExit(f"engine input differs from the producer's pin: {name}")
        out[name] = b
    return out


def prepare(out):
    """Lay out the tree under OUT/engine-tree (new or identical) and import the engine; returns the tree root."""
    tree = Path(out).resolve() / "engine-tree"
    for name, b in sources().items():
        p = tree / name
        if p.exists():
            if p.read_bytes() != b:
                raise SystemExit(f"existing engine-tree file differs: {p}")
            continue
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(p.name + f".tmp{os.getpid()}")
        tmp.write_bytes(b)
        os.replace(tmp, p)
    for d in (BRIDGE, K7):
        if str(tree / d) not in sys.path:
            sys.path.insert(0, str(tree / d))
    return tree
