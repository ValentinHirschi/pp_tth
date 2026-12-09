"""Assemble the release fixtures from the producer campaign (maintainer step; the verifier never needs the campaign).

Every shipped producer file is stored gzip-compressed with a zero timestamp. Its decompressed bytes must match the
producer MANIFEST.sha256 entry, which is itself pinned. Superseded and redundant runs are pinned but not shipped.
Usage: python -B build.py PRODUCER_CAMPAIGN_DIR    (then python -B verify.py --write; python -B build.py --pin)
       python -B build.py --review REVIEW_MILESTONE REVIEW_EVIDENCE_DIR   independent values used by the error model
       python -B build.py --replay-inputs PP_TTH_ROOT    the three producer inputs outside git (for replay.py)
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
MANIFEST_SHA256 = "ba32694a1d61fa5bc97d113469db8e4c84c536995040c255bf77c4b8ed1368cd"
POINTS, SCALES, SETS = ("archived", "1TeV"), ("mt", "mu1"), ("real32", "tri8", "box12")

SHIPPED = (
    [f"results/methodA/{s}-{e}-{m}.json" for s in SETS for e in POINTS for m in SCALES]
    + ["results/controls/real32-archived-mt-n56.json"]
    + [f"results/variations/tri8-{e}-{m}-m64-c2.json" for e in POINTS for m in SCALES]
    + [f"results/variations/box12-{e}-mt-m4_48.json" for e in POINTS]
    + [f"results/controls/{s}-{e}-mt-ref_top.json" for s in SETS for e in POINTS]
    + [f"results/controls/{s}-archived-mt-eps1_to_p1.json" for s in SETS]
    + ["results/sibling/q1-bridge12-full-archived-mu1.json", "results/sibling/q1-tu-sym-archived-mu1.json"]
)
RECORD_PREFIXES = ("README.md", "results/selection.json", "results/overlap_scan.json", "results/selfenergy_exactD.json",
                   "results/summary.json", "results/checks/", "scripts/")
SUPERSEDED_REASON = {
    "results/superseded/tri8-archived-mt-n40.json": "real-Delta Gauss-Legendre rule applied to the complex-Delta H-triangle "
                                                    "families (no contour); invalid branch",
    "results/superseded/tri8-1TeV-mt-m64-lam1.json": "absolute deformation lam=1 GeV^-2 scale; inadequate at 1 TeV",
    "results/superseded/tri8-1TeV-mu1-m64-lam1.json": "absolute deformation lam=1; inadequate at 1 TeV",
    "results/superseded/tri8-archived-mt-m64-lam1.json": "absolute deformation lam=1; superseded by per-family lam_c/max|S|",
    "results/superseded/tri8-archived-mu1-m64-lam1.json": "absolute deformation lam=1; superseded by per-family lam_c/max|S|",
    "results/superseded/tri8-1TeV-mt-lamOverM0.5.json": "lam = 0.5/M deformation scale; inadequate at 1 TeV",
    "results/superseded/tri8-1TeV-mu1-lamOverM0.5.json": "lam = 0.5/M deformation scale; inadequate at 1 TeV",
    "results/superseded/tri8-archived-mt-lamOverM0.5.json": "lam = 0.5/M deformation scale; superseded",
    "results/superseded/tri8-archived-mu1-lamOverM0.5.json": "lam = 0.5/M deformation scale; superseded",
    "results/superseded/tri8-archived-mt-ref_top-lamOverM0.5.json": "lam = 0.5/M deformation scale; superseded",
    "results/superseded/box12-archived-mt-m48-lam0.5.json": "lam = 0.5/M box deformation at m4=48; superseded",
    "results/superseded/box12-archived-mt-lamOverM0.5-m48.json": "same run as m48-lam0.5 under its first name",
    "results/superseded/box12-archived-mt-ref_top-lamOverM0.5-m48.json": "lam = 0.5/M box deformation; superseded",
    "results/superseded/compare-box12-archived-mt-m48-lam0.5.json": "checks of the superseded box run",
    "results/superseded/bubble_check-archived.v1.json": "first bubble-check revision (no route-derived ggg parity)",
    "results/superseded/bubble_check-archived.v2.json": "second bubble-check revision (no route-derived ggg parity)",
}
REDUNDANT = {"results/methodA/bridge-archived-mt.json": "earlier 24-graph bridge-only run at archived, mu=m_t; identical "
                                                        "per graph and helicity to the real32 production subset"}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main(src):
    src = Path(src)
    man_bytes = (src / "MANIFEST.sha256").read_bytes()
    if sha(man_bytes) != MANIFEST_SHA256:
        raise SystemExit("producer manifest changed")
    manifest = {}
    for line in man_bytes.decode().splitlines():
        h, name = line.split(None, 1)
        manifest[name.lstrip("*").removeprefix("./")] = h
    for name, h in manifest.items():
        if sha((src / name).read_bytes()) != h:
            raise SystemExit(f"producer file changed: {name}")
    FIX.mkdir(exist_ok=True)
    shipped = {}
    for name in SHIPPED:
        raw = (src / name).read_bytes()
        out = FIX / ("producer-" + name.removeprefix("results/").replace("/", "-") + ".gz")
        out.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
        shipped[out.name] = {"producer_path": name, "sha256": manifest[name]}
    record = {name: (src / name).read_text() for name in manifest if name.startswith(RECORD_PREFIXES)}
    (FIX / "producer-record.json.gz").write_bytes(
        gzip.compress(json.dumps(record, sort_keys=True, indent=0).encode(), compresslevel=9, mtime=0))
    unshipped = {n: manifest[n] for n in manifest if n not in SHIPPED and n not in record}
    pins = {"manifest_sha256": MANIFEST_SHA256, "manifest_entries": len(manifest), "shipped": shipped,
            "record_files": {n: manifest[n] for n in sorted(record)},
            "superseded": {n: {"sha256": manifest[n], "reason": SUPERSEDED_REASON[n]}
                           for n in sorted(manifest) if n.startswith("results/superseded/")},
            "redundant": {n: {"sha256": manifest[n], "reason": r} for n, r in REDUNDANT.items()},
            "pinned_not_shipped": {n: h for n, h in sorted(unshipped.items())
                                   if not n.startswith("results/superseded/") and n not in REDUNDANT}}
    # measured deviation of each superseded/redundant result run from production (diagnostic only, not published)
    for group in ("superseded", "redundant"):
        for n, entry in pins[group].items():
            if "/methodA/" not in n and "/superseded/" not in n or "compare" in n or "bubble_check" in n:
                continue
            alt = json.loads((src / n).read_text())
            tag = n.split("/")[-1].split("-")
            prod_name = f"results/methodA/{tag[0] if tag[0] != 'bridge' else 'real32'}-{tag[1]}-{tag[2].split('.')[0]}.json"
            if alt.get("control", "none") != "none":
                prod_name = f"results/controls/{tag[0]}-{tag[1]}-{tag[2]}-{alt['control']}.json"
            prod = json.loads((src / prod_name).read_text())
            dev = {}
            for c, sub in alt["subsets"].items():
                if c not in prod["subsets"] or "|" in c or c == "all_selected" or c.startswith("ordering"):
                    continue
                a, b = sub["raw"]["complex"], prod["subsets"][c]["raw"]["complex"]
                dev[c] = {o: [abs(a[o][0] - b[o][0]) / max(abs(b[o][0]), 1e-300), abs(complex(*a[o]) - complex(*b[o]))]
                          for o in ("-1", "0", "1")}
            entry["compared_with"] = prod_name
            entry["class_deviation_rel_2Re_and_abs_complex"] = dev
    # literal producer cost: process seconds of every non-superseded run (shipped or pinned only)
    pins["run_timings_total_s"] = {}
    for n in sorted(manifest):
        if n.startswith("results/") and not n.startswith("results/superseded/") and n.endswith(".json"):
            d = json.loads((src / n).read_text())
            if isinstance(d, dict) and isinstance(d.get("timing"), dict) and "total" in d["timing"]:
                pins["run_timings_total_s"][n] = d["timing"]["total"]
    (FIX / "producer-pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(shipped), "shipped,", len(record), "recorded,", len(pins["superseded"]), "superseded,",
          len(pins["pinned_not_shipped"]), "pinned only")




REVIEW_SHA256 = "7dc2b267c6ce1501fbbd5b4fdf247d76a8b7913daea311ff87c841fdc8f73508"
REVIEW_AUDIT03_SHA256 = "e2b86808aaecdac43da0f27263c8c8df3e22d22125458213de9a88e9ae4f32b5"
OUTSIDE_GIT = {
    "checks/gg-ghost-light-schannel-born-20261208-k7q2/kin.py":
        "bae34bd7b6ba2becaee0f7fafa32ad8e0df30088458ac50d00f7a77e6aa7b74d",
    "checks/gg-ghost-light-schannel-born-20261208-k7q2/evaluate.py":
        "8fc5f1b9eb79b05285e4d07370eafd900a46f10f24684a979c932fd90446eb37",
    "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json":
        "06dd1bc112469adf78f1d8fbb0826606a2b94d29213524f826a35579d99346aa",
}


def review(milestone, evidence):
    """Copy the reviewer's independent class values (five non-box classes, 4 points, raw/exp, eps^-2..eps^1)."""
    mb = Path(milestone).read_bytes()
    ab = (Path(evidence) / "audit_03_triangles_and_born.json").read_bytes()
    if sha(mb) != REVIEW_SHA256 or sha(ab) != REVIEW_AUDIT03_SHA256:
        raise SystemExit("review milestone or audit_03 changed")
    m = json.loads(mb)
    a = json.loads(ab)["five_class_vs_producer"]
    values = {pt: {c: {tag: {o: [e["indep_2re"], e["indep_2im"]] for o, e in x.items()} for tag, x in w.items()}
                   for c, w in v.items()} for pt, v in a.items()}
    obj = {o["id"]: o for o in m["explicit_objections"]}["OBJ-1"]
    out = {"source": {"milestone_sha256": REVIEW_SHA256, "audit_03_triangles_and_born_json_sha256": REVIEW_AUDIT03_SHA256,
                      "field": "five_class_vs_producer[point][class][raw|exp][order].indep_2re/indep_2im",
                      "method": "reviewer's own first-principles 1-loop x exact-D VP sewing; 2D Feynman-parameter "
                                "contour for the H-triangle classes (zero producer imports)"},
           "review_OBJ1_as_signed": {"title": obj["title"], "count_exceedances": obj["count_exceedances"],
                                     "max_ratio": obj["max_ratio"]},
           "independent_2Re_2Im": values}
    (FIX / "review-independent.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print("review values:", sum(len(x) for v in values.values() for w in v.values() for x in w.values()), "series")


def replay_inputs(root):
    root = Path(root)
    files = {}
    for name, h in OUTSIDE_GIT.items():
        b = (root / name).read_bytes()
        if sha(b) != h:
            raise SystemExit(f"input changed: {name}")
        files[name] = b.decode()
    (FIX / "replay-inputs.json.gz").write_bytes(
        gzip.compress(json.dumps(files, sort_keys=True, indent=0).encode(), compresslevel=9, mtime=0))


def pin():
    """Maintainer: write provenance.json (repository inputs, producer and release-file pins)."""
    root = HERE.parents[1]
    prov = json.loads((HERE / "provenance.json").read_text())
    for name in prov["repository_inputs_sha256"]:
        prov["repository_inputs_sha256"][name] = sha((root / name).read_bytes())
    files = sorted(p.relative_to(HERE).as_posix() for p in HERE.rglob("*")
                   if p.is_file() and p.name != "provenance.json" and "__pycache__" not in p.parts)
    prov["release_files_sha256"] = {n: sha((HERE / n).read_bytes()) for n in files}
    (HERE / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--pin"]:
        pin()
    elif sys.argv[1] == "--review":
        review(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "--replay-inputs":
        replay_inputs(sys.argv[2])
    else:
        main(sys.argv[1])
