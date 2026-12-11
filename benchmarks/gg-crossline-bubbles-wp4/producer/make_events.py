"""Permuted copies of the two event fixtures (input data only): b = beams swapped (p1<->p2),
t = top and antitop swapped (p3<->p4), bt = both. A graph at sigma(E) equals its relabelled
(beam swap) or charge-conjugated (t swap) partner at E, up to a sign, which the checks report."""
import hashlib, json, os
F = "benchmarks/qqbar-bridge-partners/fixtures"
OUT = "benchmarks/gg-wp4-crossline-production/events"
for ev in ("archived", "authors1tev"):
    src = os.path.join(F, ev + "-point.json")
    d = json.load(open(src))
    p = d["momenta_GeV"]
    for tag, perm in (("b", [1, 0, 2, 3, 4]), ("t", [0, 1, 3, 2, 4]), ("bt", [1, 0, 3, 2, 4])):
        e = dict(d)
        e["name"] = ev + "-" + tag
        e["momenta_GeV"] = [p[i] for i in perm]
        e["provenance"] = {"derived_from": src, "source_sha256": hashlib.sha256(open(src, "rb").read()).hexdigest(),
                           "permutation_of_momenta": perm}
        with open(os.path.join(OUT, "%s-%s-point.json" % (ev, tag)), "x") as f:
            json.dump(e, f, indent=1)
print("ok")
