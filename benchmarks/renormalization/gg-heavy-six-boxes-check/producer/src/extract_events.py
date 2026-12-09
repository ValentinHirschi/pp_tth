"""Extract ONLY event kinematics (momenta, top mass, mu^2) from the release inputs.

No projection, class or check field is read, so the box predictions stay blind.
Usage: python -B extract_events.py INPUTS_JSON OUT_JSON
"""
import hashlib
import json
import sys

src, out = sys.argv[1], sys.argv[2]
raw = open(src, "rb").read()
d = json.loads(raw)
events = {}
for ev, n in d["native"].items():
    if not isinstance(n, dict) or "momenta" not in n:
        continue
    events[ev] = {
        "momenta_g1_g2_t_tbar_H": n["momenta"],
        "top_mass": n["top_mass"],
        "mu_squared": n["mu_squared"],
    }
fixture = {"source": src, "source_sha256": hashlib.sha256(raw).hexdigest(), "events": events}
json.dump(fixture, open(out, "w"), indent=1)
print(json.dumps({k: (v["top_mass"], v["mu_squared"]) for k, v in events.items()}))
