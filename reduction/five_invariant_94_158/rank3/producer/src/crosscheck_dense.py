"""Independent cross-reconstruction check: the dense tensor-grid reconstruction in ORIGINAL
coordinates (rank<=2 campaign recon.py, h symbolic) mod p versus the sparse lower-set object
(adapted coordinates, lifted over Q, expanded to original variables) reduced mod p.  Every
coefficient must agree and the supports must be identical.
usage: python -B crosscheck_dense.py OBJ.json.gz DENSE_RES.json OUT.json"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import evalobj3, validate3
obj = evalobj3.load(sys.argv[1]); meta = json.loads(Path(sys.argv[2]).read_text())
z = np.load(Path(sys.argv[2]).with_suffix(".npz")); P = meta["prime"]
R, ex = validate3.expand_original(obj, obj.word)
names = ("eps", "h", "s", "t13", "t14", "t23", "t24"); perm = [meta["axes"].index(v) for v in names]
dense = {}
for e, k, r in zip(z["ent"], z["exp"], z["res"]):
    w, row = meta["entry_keys"][int(e)]
    dense[(row, tuple(int(k[i]) for i in perm))] = int(r)
mine = {}
for r in obj.rows:
    inv = pow(int(r["scale"]) % P, -1, P)
    for m, c in ex[r["row"]].terms():
        mine[(r["row"], tuple(m))] = int(c) % P * inv % P
mine = {k: v for k, v in mine.items() if v}
out = {"prime": P, "dense_terms": len(dense), "sparse_expanded_terms": len(mine), "same_support": set(dense) == set(mine),
       "unequal": sum(1 for k in dense if mine.get(k) != dense[k])}
Path(sys.argv[3]).write_text(json.dumps(out, indent=1) + "\n"); print(out)
sys.exit(0 if out["same_support"] and not out["unequal"] else 1)
