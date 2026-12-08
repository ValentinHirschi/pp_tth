"""Run the committed sector-87 release modules with sector-151 bindings.

The sector-87 release modules are generic in the native five-slot one-loop
family; what makes them sector-87 code is only *which* sector constants they
import (``SECTOR``, the T1 rows, the master list, the corner words).  Sector
151 therefore does not copy them.  ``adopt(stem, namespace, **overrides)``
executes the committed ``reduction/cluster/<stem>.py`` inside the namespace of a
thin ``sector151_*`` stub after

  * checking its SHA-256 against ``PINNED`` (any edit of a reused module is a
    hard failure here, so a sector-151 replay can never silently run changed
    sector-87 code), and
  * aliasing ``sys.modules['sector87_<x>']`` to the stub ``sector151_<x>`` for
    every sector-151 module, so that ``from sector87_masters import ORDER`` in
    the reused code binds the sector-151 rows, ``from sector87_family import
    SECTOR`` binds 151, and so on.  The aliases are persistent inside a
    sector-151 process (sector-151 processes never need the sector-87 values),
    which also covers the function-level imports of the reused modules.

``overrides`` replace module constants after execution (e.g. ``MASTERS``);
none of the reused modules derives a module-level constant from them.  The
stub keeps its own ``__doc__`` and ``__name__``; a ``__main__`` stub calls
``main()`` itself after the overrides are in place.
"""

import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Committed sources (at 9331fa6) executed with sector-151 bindings.
PINNED = {
    "sector87_tables.py": "84b2ada60845433e902fa00919afbcc26b26bd82cb5ed251eabdbd8e05353a05",
    "sector87_evaluate.py": "cb46eb86d2ae3d25095f59ff836bfd46d0a4540effa9efdee27455dcc06b4363",
    "sector87_scalars.py": "e9a074f388ea067ada196662f91412471a0ee9e5f1d2d9578a93bd261a3a343d",
    "sector87_weights.py": "f09ea710be4d8b17796cac697b1203b600347dce9ae5c617f72e811cddc22963",
    "sector87_verify_ibp.py": "613816c62f83616663e6b84c8d78c30078e9feb179f0d45c1275ce169c15324a",
    "sector87_check_boundaries.py": "afe0d7adc4f771f1bcb5d12420b65b0a23c66786cebf7f7e52f84c2288d00daa",
    "sector87_release.py": "e7e298f162ed39e08c163177d611b121cd116182d3d9b57575a1e0d24590e493",
}
# Imported unchanged (sector independent), pinned for the manifest.
IMPORTED = {
    "sector87_family.py": "1c478900cb23ff487bb20e079a2f508de0104366f814c87710c96d58a578f75c",
    "sector87_masters.py": "eb1b9c7be1fa6ed2e74852731b2440db2354aec1a4dd4b962bc1ff70a03dae2d",
    "sector87_laporta.py": "b72930d6b18f415da272215ae34a191f3a995f1c47252f5f44cf8e48618a1810",
    "sector87_twoloop_ibp.py": "e52acc8029e3db44bb49f182c2197457055dc4d880124e27b1619f3c1d308332",
    "sector213_check_boundaries.py": "7b94241c14c68b73a6d818dd158d4f35fb0864ff4397e77027a105ee41dd64a0",
}


def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_pins():
    bad = [n for n, d in {**PINNED, **IMPORTED}.items() if sha_file(HERE / n) != d]
    if bad:
        raise ValueError(f"reused sector-87/213 modules changed since the pin: {bad}")
    return {**PINNED, **IMPORTED}


def alias(stem87, module):
    """Make ``import <stem87>`` resolve to the sector-151 module from now on."""
    sys.modules[stem87] = module


def adopt(stem87, namespace, **overrides):
    path = HERE / f"{stem87}.py"
    src = path.read_bytes()
    if hashlib.sha256(src).hexdigest() != PINNED[path.name]:
        raise ValueError(f"{path.name} differs from the pinned committed source")
    me = namespace["__name__"]
    canonical = "sector151_" + stem87.split("_", 1)[1]
    module = sys.modules[me]
    sys.modules[canonical] = module  # a __main__ stub is also importable under its own name
    alias(stem87, module)
    doc = namespace.get("__doc__")
    namespace["__name__"] = canonical  # the reused `if __name__ == "__main__"` must not fire
    exec(compile(src, str(path), "exec"), namespace)
    namespace["__name__"] = me
    namespace["__doc__"] = doc
    namespace.update(overrides)
    return module


def relabel_gz(path, schema, renames=(), extra=None):
    """Re-label a deterministic compact .json.gz written by a reused module."""
    import gzip
    import json

    doc = json.loads(gzip.decompress(Path(path).read_bytes()))
    doc = {renames.get(k, k) if renames else k: v for k, v in doc.items()} if renames else doc
    doc["schema"] = schema
    if extra:
        doc.update(extra)
    Path(path).write_bytes(gzip.compress(json.dumps(doc, separators=(",", ":")).encode(), mtime=0))
