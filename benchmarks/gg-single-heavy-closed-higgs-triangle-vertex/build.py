"""Assemble the release fixtures from the producer campaign and the independent review (maintainer step only).

The verifier never needs the campaign or the review directory. Every shipped file is gzip-compressed with a zero
timestamp. Its decompressed bytes must equal the producer MANIFEST.sha256 entry (itself pinned) or the review's
pinned hash. A few text files contain machine paths; they ship as redacted copies (the substitutions in
redact(): the private checkout root, nix python paths, the literal '/nix/store/...'), with both the original and the redacted sha256 pinned. Only this script, run against the private
originals, can check the original hashes.

  python -B build.py producer PRODUCER_CAMPAIGN_DIR PRODUCER_HANDOFF_JSON
  python -B build.py review REVIEW_MILESTONE REVIEW_EVIDENCE_DIR
  python -B build.py release-run NAME FILE        a run made by replay.py for this release (plus_i0 control)
  python -B build.py --pin                        rewrite provenance.json release-file and repository-input pins
"""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
MANIFEST_SHA256 = "2dd3598e06ac21d39738ad401c5866743007c010717e9fb6a0a48255d97389d6"
HANDOFF_SHA256 = "269b276982753a693698ea842e9d81771c3c066ae05fb4f3cdc032e26d7904df"
REVIEW_SHA256 = "161608054d869dbdab578a76b0439dfab193776ba1dd3f0ca8d022b098681195"
BLIND_SHA256 = "08485e783b385aa2b13b23c84d79904a102e5b09b1faa07798ff2df1501630d2"

# Substitutions for shipped text (machine paths only; nothing else is changed). The private checkout root is taken
# from the campaign or milestone argument at run time and is never written anywhere.
PRIVATE_ROOT = None
NIX_PYTHON = re.compile(r"/nix/store/[0-9a-z]{32}-python3-3[.]14[.]7-env/bin/python3")
PRIVATE_PATTERNS = [re.compile(p) for p in (r"/nix/store/[0-9a-z]{32}", r"/home/[A-Za-z0-9_.-]+",
                                            r"/shared/[A-Za-z0-9_.-]+/", r"/tmp/claude-[0-9]", r"-home-[A-Za-z0-9]")]

SHIPPED = (
    [f"results/production/tri18-{e}-{m}.json" for e in ("archived", "1TeV") for m in ("mt", "mu1")]
    + [f"results/parents/tree-{e}-mt.json" for e in ("archived", "1TeV")]
    + [f"results/checks/{c}-{e}.json" for c in ("vertex_checks", "atom_check") for e in ("archived", "1TeV")]
    + [f"results/controls/{c}-archived-mt.json" for c in ("conj_bubble", "conj_massive", "eps1_to_p1", "ghost_sign",
                                                          "mass1.01", "quad_n56_m64_lam4", "ref_top")]
    + [f"results/controls/{c}-1TeV-mt.json" for c in ("quad_n56_m64_lam4", "ref_top")]
)
RECORD_PREFIXES = ("README.md", "results/selection_tri.json", "results/summary.json", "scripts/", "logs/")
SUPERSEDED = {
    "results/superseded/tree-archived-mt.json": "one-loop parents with the wrong one-loop prefactor i/(16 pi^2) instead of "
                                                "1/(16 pi^2) (a factor i); replaced by results/parents/ (MadLoop-confirmed)",
    "results/superseded/tree-1TeV-mt.json": "one-loop parents with the wrong one-loop prefactor i/(16 pi^2); replaced",
}
SUPERSEDED_CONTROL = {
    "results/controls/conj_massive-archived-mt.json":
        "closed-top 'i0 conjugated' control built with atoms_g conj_i0=True, which conjugates Delta(Z) only and keeps "
        "the -i0 contour Z and its Jacobian: a non-holomorphic integrand, not the +i0 branch. Shipped as a frozen record "
        "of the defect; replaced by the holomorphic plus_i0 runs of this release (fixtures/release-plus_i0-*)."}
REVIEW_FILES = {  # evidence-directory name -> shipped role
    "blind_predictions.json": "frozen blind prediction (written before the producer files were opened)",
    "audit_01_census.json": "independent census reclassification",
    "audit_02_vertex_qft.json": "exact-D vertex UV/ST checks",
    "audit_04_highprec_anchor_and_residuals.json": "30-digit S-contour anchor and residuals",
    "audit_04b_exact20dps_ref_and_uncertainty.json": "exact reference (the comparison values of the error model)",
    "audit_05_controls_gauge_st_conditioning.json": "independent controls, ST blindness, conditioning, +i0 branch",
    "audit_06_reproducibility_replay.json": "reviewer's isolated partial replays",
}
REVIEW_SCRIPTS = ("audit_01_census.py", "audit_02_vertex_qft.py", "audit_03_blind_predictions.py",
                  "audit_04_highprec_anchor_and_residuals.py", "audit_04b_exact20dps_ref_and_uncertainty.py",
                  "audit_05_controls_gauge_st_conditioning.py", "write_milestone.py",
                  "input_pins_before.sha256", "input_pins_after.sha256")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gz(b):
    return gzip.compress(b, compresslevel=9, mtime=0)


def redact(text):
    if PRIVATE_ROOT:
        text = text.replace(PRIVATE_ROOT, "<PP_TTH_ROOT>")
    text = NIX_PYTHON.sub("<NIX_PYTHON3_3.14.7_ENV>/bin/python3", text)
    text = text.replace("/nix/store/...", "<NIX_STORE>/...")
    bad = [p.pattern for p in PRIVATE_PATTERNS if p.search(text)]
    if bad:
        raise SystemExit(f"private string left after redaction: {bad}")
    return text


def text_entry(raw):
    """(shipped text, pin) for one text file; pin records the redaction when one was needed."""
    t = raw.decode()
    r = redact(t)
    pin = {"sha256": sha(raw)}
    if r != t:
        pin.update(redacted=True, shipped_sha256=sha(r.encode()))
    return r, pin


def load_pins():
    p = FIX / "pins.json"
    return json.loads(p.read_text()) if p.exists() else {}


def save_pins(pins):
    (FIX / "pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")


def producer(src, handoff):
    global PRIVATE_ROOT
    PRIVATE_ROOT = str(Path(src).resolve().parents[2])   # <root>/checks/native-campaign/<campaign>
    src, FIX_ = Path(src), FIX
    FIX_.mkdir(exist_ok=True)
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
    hb = Path(handoff).read_bytes()
    if sha(hb) != HANDOFF_SHA256:
        raise SystemExit("producer handoff changed")
    shipped = {}
    for name in SHIPPED:
        raw = (src / name).read_bytes()
        out = "producer-" + name.removeprefix("results/").replace("/", "-") + ".gz"
        text, pin = text_entry(raw)
        if pin.get("redacted"):
            raise SystemExit(f"unexpected private path in a result file {name}")
        (FIX_ / out).write_bytes(gz(raw))
        shipped[out] = {"producer_path": name, "sha256": manifest[name]}
    record, record_pins = {}, {}
    for name in sorted(manifest):
        if name.startswith(RECORD_PREFIXES):
            text, pin = text_entry((src / name).read_bytes())
            record[name] = text
            record_pins[name] = pin
    (FIX_ / "producer-record.json.gz").write_bytes(gz(json.dumps(record, sort_keys=True, indent=0).encode()))
    htext, hpin = text_entry(hb)
    (FIX_ / "producer-handoff.json.gz").write_bytes(gz(htext.encode()))
    pins = load_pins()
    pins["producer"] = {
        "campaign": "checks/native-campaign/gg-closed-higgs-vertex-triangles-20261209-1l6iaxQI",
        "manifest_sha256": MANIFEST_SHA256, "manifest_entries": len(manifest), "shipped": shipped,
        "record_files": record_pins,
        "handoff": {"path": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/"
                            "gg-closed-higgs-18-triangle-vertices.json", **hpin,
                    "status": "superseded producer record: its 'uncertainty' block (OBJ-1/2/3) and its "
                              "'per_graph_eps0' key name (OBJ-6) are replaced by this release"},
        "superseded_runs": {n: {"sha256": manifest[n], "reason": r} for n, r in SUPERSEDED.items()},
        "superseded_controls": {n: {"sha256": manifest[n], "reason": r} for n, r in SUPERSEDED_CONTROL.items()},
        "pinned_not_shipped": {n: h for n, h in sorted(manifest.items())
                               if n not in SHIPPED and n not in record and n not in SUPERSEDED},
        "redaction_rules": {"<PP_TTH_ROOT>": "absolute path of the private pp_tth checkout",
                            "<NIX_PYTHON3_3.14.7_ENV>": "nix store path of the producer's or reviewer's "
                                                        "python3 3.14.7 environment",
                            "<NIX_STORE>": "the literal '/nix/store' in the review's prose"},
    }
    # measured offset of the superseded parents from production parents (diagnostic only)
    for n in SUPERSEDED:
        alt = json.loads((src / n).read_text())
        prod = json.loads((src / n.replace("superseded/", "parents/")).read_text())
        a = complex(*alt["subsets"]["all_selected"]["raw"]["complex"]["0"])
        b = complex(*prod["subsets"]["all_selected"]["raw"]["complex"]["0"])
        pins["producer"]["superseded_runs"][n]["eps0_ratio_superseded_over_production"] = [(a / b).real, (a / b).imag]
    pins["producer"]["run_timings_total_s"] = {}
    for n in sorted(manifest):
        if n.startswith("results/") and n.endswith(".json") and not n.endswith("summary.json") \
                and not n.endswith("selection_tri.json"):
            d = json.loads((src / n).read_text())
            t = d.get("timing", {}).get("total") if isinstance(d.get("timing"), dict) else d.get("seconds")
            pins["producer"]["run_timings_total_s"][n] = t
    save_pins(pins)
    print(len(shipped), "shipped,", len(record), "recorded,", len(pins["producer"]["pinned_not_shipped"]), "pinned only")


def review(milestone, evidence):
    global PRIVATE_ROOT
    PRIVATE_ROOT = str(Path(milestone).resolve().parents[4])   # <root>/checks/native-campaign/<w>/milestones/<file>
    mb = Path(milestone).read_bytes()
    if sha(mb) != REVIEW_SHA256:
        raise SystemExit("review milestone changed")
    ev = Path(evidence)
    if sha((ev / "blind_predictions.json").read_bytes()) != BLIND_SHA256:
        raise SystemExit("blind prediction changed")
    m = json.loads(mb)
    if m["blinding_and_prior_exposure"]["blind_prediction_sha256"] != BLIND_SHA256:
        raise SystemExit("blind pin inside the review differs")
    mtext, mpin = text_entry(mb)
    (FIX / "review-milestone.json.gz").write_bytes(gz(mtext.encode()))
    files = {}
    for name in REVIEW_FILES:
        raw = (ev / name).read_bytes()
        text, pin = text_entry(raw)
        out = "review-" + name.removesuffix(".json").replace("_", "-") + ".json.gz"
        (FIX / out).write_bytes(gz(text.encode()))
        files[out] = {"evidence_name": name, "role": REVIEW_FILES[name], **pin}
    scripts, spins = {}, {}
    for name in REVIEW_SCRIPTS:
        text, pin = text_entry((ev / name).read_bytes())
        scripts[name] = text
        spins[name] = pin
    (FIX / "review-scripts.json.gz").write_bytes(gz(json.dumps(scripts, sort_keys=True, indent=0).encode()))
    pins = load_pins()
    pins["review"] = {
        "milestone_path": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/"
                          "gg-closed-higgs-18-triangle-vertices-independent.json",
        "milestone": mpin, "evidence_directory": m["evidence_artifacts"]["directory"],
        "blind_prediction_sha256": BLIND_SHA256, "files": files, "scripts": spins,
        "verdicts": m["verdicts"],
    }
    save_pins(pins)
    print(len(files), "review files,", len(scripts), "review scripts")


def release_run(name, path):
    raw = Path(path).read_bytes()
    text, pin = text_entry(raw)
    if pin.get("redacted"):
        raise SystemExit("private path in a release run")
    out = f"release-{name}.json.gz"
    (FIX / out).write_bytes(gz(raw))
    pins = load_pins()
    pins.setdefault("release_runs", {})[out] = {"sha256": sha(raw)}
    save_pins(pins)
    print(out, sha(raw))


def pin():
    root = HERE.parents[1]
    prov = json.loads((HERE / "provenance.json").read_text())
    for name in prov["repository_inputs_sha256"]:
        prov["repository_inputs_sha256"][name] = sha((root / name).read_bytes())
    files = sorted(p.relative_to(HERE).as_posix() for p in HERE.rglob("*")
                   if p.is_file() and p.name != "provenance.json" and "__pycache__" not in p.parts)
    prov["release_files_sha256"] = {n: sha((HERE / n).read_bytes()) for n in files}
    (HERE / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["--pin"]:
        pin()
    elif a[0] == "producer":
        producer(a[1], a[2])
    elif a[0] == "review":
        review(a[1], a[2])
    elif a[0] == "release-run":
        release_run(a[1], a[2])
    else:
        raise SystemExit(__doc__)
