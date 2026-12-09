"""Write provenance.json: pinned public inputs, the producer/review hashes, code and data identity versus
the producer run directory, the driver-version history, and the sha256 of every shipped file.
Standard library only.

  python -B provenance_build.py PRODUCER_DIR PRODUCER_MILESTONE.json REVIEW.json

The producer directory and milestones are read, never written.  verify.py checks package_sha256.
"""
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common  # noqa: E402

SKIP = {"provenance.json"}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fsha(p):
    return sha(Path(p).read_bytes())


CODE = {  # package file -> (producer file, status)
    "algebra.py": ("algebra.py", None),
    "ibp.py": ("ibp.py", None),
    "compute.py": ("compute.py", "colour prefactor kept exact (i^(i_pow-1) x real x Gaussian-rational colour) instead of binary64"),
    "graphs.py": ("graphs.py", "exact SU(3) colour from colour.py (asserted equal to the binary64 Gell-Mann value to 1e-13)"),
    "route2.py": ("route2.py", "writes timings to a sidecar; physics unchanged (polynomials byte-identical)"),
    "check_numerators.py": ("check_numerators.py", "reads the exact colour; same hand-derived integrands"),
    "analyse.py": ("analyse.py", "rewritten: exact factors, both measures/scales/events, independent Born overlaps, "
                                 "calibration split, empirical error model, controls"),
    "common.py": ("common.py", "pins of compressed bytes and decoded payloads; deterministic writer with timing sidecars"),
    "census.py": ("census_incoming.py", "renamed; explicit release/calibration/control roles"),
    "derive.py": ("run_graphs.py", "cold driver on <= 2 workers; exact colour; producer-compatible integrand hash recorded"),
}
NEW = ["colour.py", "series.py", "gammaform.py", "poles.py", "mb.py", "anchors.py", "masters_det.py", "verify.py",
       "provenance_build.py", "run.sh"]


def main(prod, mile, review):
    prod = Path(prod)
    pk = {}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name not in SKIP:
            pk[str(p.relative_to(HERE))] = fsha(p)
    code = {}
    for mine, (theirs, why) in CODE.items():
        a, b = pk[mine], fsha(prod / theirs)
        code[mine] = {"producer_file": theirs, "producer_sha256": b, "package_sha256": a,
                      "status": "byte-identical" if a == b else "modified: " + why}
        if (a == b) != (why is None):
            raise SystemExit("code status of %s is stale" % mine)
    # ---- data identity versus the producer
    C = json.loads((HERE / "coeffs.json").read_text())
    data = {}
    for name in ("coeffs-final.json", "coeffs-replay.json"):
        Pc = json.loads((prod / name).read_text())["graphs"]
        same_m = all(C["graphs"][g]["masters"] == Pc[g]["masters"] for g in Pc)
        same_h = all(C["graphs"][g]["integrand_sha256_producer_compatible"] == Pc[g]["integrand_sha256"] for g in Pc)
        col = max(abs(complex(Fr(C["graphs"][g]["colour"][0]), Fr(C["graphs"][g]["colour"][1]))
                      - complex(*Pc[g]["colour"])) for g in Pc)
        if not (same_m and same_h and set(Pc) == set(C["graphs"])):
            raise SystemExit("coefficients differ from producer " + name)
        data["coeffs.json vs producer " + name] = {
            "producer_sha256": fsha(prod / name),
            "exact_master_coefficients": "identical for all %d graphs" % len(Pc),
            "integrand_sha256 (producer-compatible binary64 colour)": "identical",
            "colour": "exact Gaussian rationals; producer binary64 differs by at most %.1e" % col,
            "bytes": "different (exact colour fields; timings moved to coeffs.json.timings.json)"}
    R0 = json.loads((prod / "route2-polys.json").read_text())
    R1 = json.loads((HERE / "route2-polys.json").read_text())
    if R0["numerator_polys"] != R1["numerator_polys"] or R0["monomials"] != R1["monomials"]:
        raise SystemExit("route-2 polynomials differ")
    data["route2-polys.json vs producer route2-polys.json"] = {
        "producer_sha256": fsha(prod / "route2-polys.json"),
        "numerator_polys and monomials": "identical (exact rationals)",
        "bytes": "different only by fit_seconds (moved to the timings sidecar)"}
    N0 = json.loads((prod / "numerator-check.json").read_text())
    N1 = json.loads((HERE / "numerator-check.json").read_text())
    data["numerator-check.json vs producer"] = {
        "producer_sha256": fsha(prod / "numerator-check.json"),
        "max abs difference of the residuals": max(abs(N0[g] - N1[g]) for g in N0),
        "note": "residuals at binary64 level; D096/D104 change in the last bits because the colour is now exact"}
    for f in ("results.json", "census.json", "masters-check.json", "reduction-qmc.json"):
        data[f + " (producer)"] = {"producer_sha256": fsha(prod / f),
                                   "status": "not shipped; superseded by regenerated files with a new schema"}
    man = json.loads((prod / "manifest.json").read_text())
    doc = {
        "schema": "pp-tth/qqbar-incoming-nonabelian/provenance/1",
        "producer": {"milestone": {"path": "post-maintenance-20261209T0909Z/milestones/qqbar-coupled-incoming-nonabelian.json",
                                   "sha256": fsha(mile)},
                     "review": {"path": "post-maintenance-20261209T0909Z/milestones/qqbar-coupled-incoming-nonabelian-review.json",
                                "sha256": fsha(review)},
                     "run_directory": "checks/native-campaign/qqbar-coupled-incoming-nonabelian-fkqvgiok",
                     "manifest_sha256": fsha(prod / "manifest.json")},
        "public_inputs": {k: v for k, v in common.PINS.items()},
        "public_inputs_note": "gz inputs are pinned twice: sha256 of the compressed bytes in git and of the decoded payload "
                              "(the producer manifest's hashes of the .gz files are of the decoded payloads)",
        "producer_manifest_immutable_inputs": man["immutable_inputs_sha256"],
        "code_vs_producer": code,
        "new_code": {f: pk[f] for f in NEW if f in pk},
        "data_vs_producer": data,
        "driver_history": [
            "producer coeffs-final.json: triangle coefficients generated with an earlier compute.py (sha256 f75a...), the "
            "producer shipped compute.py b82d3529...; the producer's cold replay with b82d reproduced them exactly",
            "this package: compute.py %s (exact colour prefactor); derive.py regenerated all 14 graphs; exact masters "
            "identical to both producer files" % pk["compute.py"][:12],
            "producer results.json carried a stale check_masters.py hash; check_masters.py is not shipped here (replaced by "
            "masters_det.py: deterministic values and exact integrand grouping)",
            "producer verify --cold analysed coeffs-final.json; verify.py --cold here analyses the coefficients it "
            "regenerated (warm stage pointed at the cold directory)"],
        "package_sha256": pk,
    }
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("provenance.json: %d package files" % len(pk))


if __name__ == "__main__":
    main(*sys.argv[1:4])
