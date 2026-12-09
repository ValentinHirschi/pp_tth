"""Which raw integration records feed which masters' primary/secondary representations (shared pinch records
correlate master errors; the per-master linear worst case used for S[1] is an upper bound regardless).
  python -B src/shared_pinches.py -> results/shared_pinches.json"""
import json, sys
from collections import defaultdict
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import collect as C  # noqa: E402

st = C.Store()
use = defaultdict(list)
for key, u in st.d["unique"].items():
    for which in ("primary", "secondary"):
        st.used = {}
        st.series(key, which)
        for lab in st.used:
            use[lab].append(f"{key}:{which}:gg{u['columns']['gg']}")
shared = {lab: v for lab, v in sorted(use.items()) if len({x.split(':')[0] for x in v}) > 1}
doc = {"records_feeding_more_than_one_master": shared, "n_shared": len(shared), "n_records_used": len(use)}
(CAMP / "results/shared_pinches.json").write_text(json.dumps(doc, indent=1) + "\n")
print("records used", len(use), "shared by >1 master", len(shared))
for k, v in list(shared.items())[:10]:
    print(k, v)
