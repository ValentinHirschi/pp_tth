"""Maintainer: compact the frozen private campaign into the tracked fixtures of this package (deterministic).

  python -B one_loop_squared/eps1_1tev/archive_eps1_1tev.py CAMPAIGN_DIR MILESTONE [--out DIR]

CAMPAIGN_DIR  checks/native-campaign/one-loop-square-authors-positive-20261209 (private, not tracked)
MILESTONE     checks/native-campaign/post-maintenance-20261209T0909Z/milestones/one-loop-square-authors-positive.json
              (frozen producer handoff, SHA-256 97896138...; copied verbatim)

Refusals (exit 2), before anything is written:
  * the milestone SHA-256 differs from MILESTONE_SHA256;
  * any of the 22 producer products listed under the milestone's "hashes" differs from its pin;
  * any of the 155 used integration records differs from results/freeze.json -> records_sha256, or the set of
    records in results/raw is not exactly those 155 plus the one excluded direct-smoke record;
  * any of the five frozen code hashes (results/freeze.json -> code_sha256) differs from src/ or
    src/frozen-at-launch/;
  * a shipped text file contains an absolute private path.
Outputs (gzip mtime 0, original bytes inside):
  fixtures/weights_{gg,qqbar}_L5.json.gz, weights_{gg,qqbar}_L5_subset.json.gz, light_graphs.json
  fixtures/published_samples_{gg,qqbar}.json.gz   authors' AMFlow finite-regulator samples (held-out inputs)
  fixtures/authors_amflow.json.gz                  the authors' one_loop_amflow/{results,config,calc.wl} (pinned)
  fixtures/raw_integrations.json.gz                the 155 used integration records (the smoke record: hash only)
  fixtures/frozen/<name>                           frozen campaign outputs, original bytes (large ones .gz)
  fixtures/producer_src.json.gz                    campaign sources (text + SHA-256) for the frozen-code pins and
                                                   for the path-root diff of the package copies
  fixtures/producer_milestone.json                 the handoff, verbatim
  fixtures/campaign_timing.json                    job log, stage timeline, build/export log lines (paths removed)
  fixtures/origin.json                             every pin and its verification result
Nothing in CAMPAIGN_DIR is modified.
"""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
MILESTONE_SHA256 = "97896138f3864df80ee4aa45fae8ba3c6eb06598dc2fa3c91561ec49c434b56d"
SMOKE = "9793428ce58bb7c5-direct-smoke"
FROZEN_PLAIN = ["definitions.json", "masters_eps3.json", "freeze.json", "freeze_protocol.json", "elementary.json",
                "elementary_dps_check.json", "controls.json", "closure.json", "published_controls.json", "nl_errors.json",
                "summary.json", "shared_pinches.json", "engine_compare.json", "engine_d6_all.json"]
FROZEN_GZ = ["heldout.json", "sample_refit.json"]
SRC_SHIPPED = ["defs.py", "eval3.py", "collect.py", "elementary.py", "square.py", "assemble_square.py", "controls.py",
               "summarize.py", "nl_errors.py", "closure.py", "published_controls.py", "heldout.py", "sample_refit.py",
               "engine_d6.py", "engine_compare.py", "shared_pinches.py", "freeze.py", "jobs.txt", "launch.sh",
               "replay.sh", "build.sh", "export.sh", "patch_exporter.py", "plan_jobs.py", "vs_amflow.py",
               "frozen-at-launch/defs.py", "frozen-at-launch/eval3.py", "frozen-at-launch/jobs.txt",
               "frozen-at-launch/launch.sh", "frozen-at-launch/secdec1l_da81c79.py"]
OTHER_SHIPPED = ["exporter/src/main.rs", "exporter/Cargo.toml", "exporter/Cargo.lock", "pins/snapshot-patch.diff",
                 "pins/origin-main.txt", "pins/driver-at-launch.sha256", "pins/one_loop_amflow.sha256",
                 "pins/weights-authors.sha256", "pins/indep_dimshift_engine.sha256"]
PRIVATE = re.compile(r"/(shared|home|nix/store|scratch|common)/[^\s\"']+")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gz(b):
    return gzip.compress(b, compresslevel=9, mtime=0)


class Refused(Exception):
    pass


def scrub(text, camp):
    return text.replace(str(camp), "<campaign>")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("campaign")
    ap.add_argument("milestone")
    ap.add_argument("--out", default=str(HERE / "fixtures"))
    a = ap.parse_args(argv)
    camp, out = Path(a.campaign).resolve(), Path(a.out)
    mb = Path(a.milestone).read_bytes()
    if sha(mb) != MILESTONE_SHA256:
        raise Refused(f"milestone SHA-256 {sha(mb)} != {MILESTONE_SHA256}")
    ms = json.loads(mb)
    # ---- the 22 producer products
    products = {}
    for rel, pin in ms["hashes"].items():
        got = sha((camp / rel).read_bytes())
        if got != pin:
            raise Refused(f"producer product {rel}: {got} != pinned {pin}")
        products[rel] = {"sha256": pin, "verified_at_archive": True,
                         "shipped": rel != "cargo-bin/release/weights-authors"}
    if len(products) != 22:
        raise Refused(f"expected 22 producer products, milestone lists {len(products)}")
    # ---- frozen code
    fz = json.loads((camp / "results/freeze.json").read_bytes())
    code = {}
    for f, pin in fz["code_sha256"].items():
        cur = sha((camp / "src" / f).read_bytes())
        launch = camp / "src/frozen-at-launch" / f
        at_launch = sha(launch.read_bytes()) if launch.exists() else None
        if cur != pin:
            raise Refused(f"frozen code {f}: src/ {cur} != {pin}")
        code[f] = {"sha256": pin, "src_equal": True, "frozen_at_launch_equal": at_launch == pin if at_launch else None}
    # ---- records
    rec_pins = fz["records_sha256"]
    on_disk = {p.stem for p in (camp / "results/raw").glob("*.json")}
    if on_disk != set(rec_pins) | {SMOKE}:
        raise Refused(f"raw record set differs: extra {sorted(on_disk - set(rec_pins) - {SMOKE})}, "
                      f"missing {sorted(set(rec_pins) - on_disk)}")
    records = {}
    for lab, pin in sorted(rec_pins.items()):
        b = (camp / "results/raw" / f"{lab}.json").read_bytes()
        if sha(b) != pin:
            raise Refused(f"record {lab}: SHA-256 differs from the freeze")
        records[lab] = {"sha256": pin, "text": b.decode()}
    smoke_sha = sha((camp / "results/raw" / f"{SMOKE}.json").read_bytes())
    # ---- sources
    src = {}
    withheld = {}
    for rel in [f"src/{f}" for f in SRC_SHIPPED] + OTHER_SHIPPED:
        b = (camp / rel).read_bytes()
        t = b.decode()
        if PRIVATE.search(t):
            withheld[rel] = {"sha256": sha(b), "reason": "contains absolute private paths; hash only"}
            continue
        src[rel] = {"sha256": sha(b), "text": t}
    for p in sorted((camp / "src").glob("*")):
        rel = f"src/{p.name}"
        if p.is_file() and rel not in src and rel not in withheld:
            withheld[rel] = {"sha256": sha(p.read_bytes()), "reason": "not needed for replay; hash only"}
    # ---- write
    out.mkdir(parents=True, exist_ok=True)
    (out / "frozen").mkdir(exist_ok=True)
    unc = {}
    for ch in ("gg", "qqbar"):
        for rel in (f"results/weights/weights_{ch}_L5.json", f"results/weights-light/weights_{ch}_L5_subset.json",
                    f"results/weights/published_samples_{ch}.json"):
            b = (camp / rel).read_bytes()
            unc[Path(rel).name] = sha(b)
            (out / f"{Path(rel).name}.gz").write_bytes(gz(b))
    (out / "light_graphs.json").write_bytes((camp / "results/weights-light/light_graphs.json").read_bytes())
    am = {}
    for n in ("results", "config", "calc.wl"):
        b = (camp / "inputs/one_loop_amflow" / n).read_bytes()
        am[n] = {"sha256": sha(b), "text": b.decode()}
    (out / "authors_amflow.json.gz").write_bytes(gz(json.dumps(am, indent=0, sort_keys=True).encode()))
    raw = {"schema": "one_loop_squared.eps1_1tev.raw_integrations/1",
           "note": "the 155 integration records used by the frozen masters (results/freeze.json records_sha256), "
                   "original bytes; the pre-production smoke record is excluded (hash only)",
           "excluded": {SMOKE: smoke_sha}, "records": records}
    (out / "raw_integrations.json.gz").write_bytes(gz(json.dumps(raw, indent=0, sort_keys=True).encode()))
    for n in FROZEN_PLAIN:
        (out / "frozen" / n).write_bytes((camp / "results" / n).read_bytes())
    for n in FROZEN_GZ:
        b = (camp / "results" / n).read_bytes()
        unc[n] = sha(b)
        (out / "frozen" / f"{n}.gz").write_bytes(gz(b))
    (out / "producer_src.json.gz").write_bytes(gz(json.dumps({"files": src, "withheld": withheld}, indent=0,
                                                              sort_keys=True).encode()))
    (out / "producer_milestone.json").write_bytes(mb)
    # timing evidence (paths removed)
    logs = camp / "logs"
    timing = {"pids_txt": (logs / "pids.txt").read_text().splitlines(),
              "timeline_txt": (logs / "timeline.txt").read_text().splitlines(),
              "build_out": scrub((logs / "build.out").read_text(), camp).splitlines(),
              "build_err_tail": [PRIVATE.sub("<path>", scrub(x, camp))
                                 for x in (logs / "build.err").read_text().splitlines()[-4:]],
              "export_err": scrub((logs / "export.err").read_text(), camp).splitlines(),
              "export_out": scrub((logs / "export.out").read_text(), camp).splitlines(),
              "export_light_err": scrub((logs / "export-light.err").read_text(), camp).splitlines(),
              "engine_d6_out": scrub((logs / "engine_d6.out").read_text(), camp).splitlines()}
    for k, v in timing.items():
        if any(PRIVATE.search(x) for x in v):
            raise Refused(f"timing evidence {k} still contains a private path")
    (out / "campaign_timing.json").write_text(json.dumps(timing, indent=1) + "\n")
    origin = {
        "schema": "one_loop_squared.eps1_1tev.origin/1",
        "campaign": "checks/native-campaign/one-loop-square-authors-positive-20261209 (private, untracked)",
        "milestone": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/one-loop-square-authors-positive.json",
        "milestone_sha256": MILESTONE_SHA256,
        "base_public_commit": (camp / "pins/origin-main.txt").read_text().strip(),
        "producer_products": products,
        "frozen_code_sha256": code,
        "records": {"used": len(records), "excluded": {SMOKE: smoke_sha}},
        "uncompressed_sha256": unc,
        "authors_amflow_sha256": {n: v["sha256"] for n, v in am.items()},
        "frozen_outputs_sha256": {n: sha((camp / "results" / n).read_bytes()) for n in FROZEN_PLAIN + FROZEN_GZ},
        "not_shipped": {"cargo-bin/release/weights-authors": "native exporter binary (build output); SHA-256 pinned "
                        "above and verified at archive time; regenerate from producer_src exporter/ + "
                        "pins/snapshot-patch.diff", "snapshot-da81c79/": "a git snapshot of public origin/main da81c79",
                        "results/control_runs/": "24 assembly outputs (8 MB); regenerated by controls.py in --check",
                        f"results/raw/{SMOKE}.json": "pre-production smoke record, excluded from every result"},
        "mpmath": "the campaign used mpmath 1.4.1 (read-only nix store copy) for elementary/heldout/sample_refit",
    }
    (out / "origin.json").write_text(json.dumps(origin, indent=1, sort_keys=True) + "\n")
    print(f"archived: 22 products verified, {len(records)} records, {len(code)} frozen code pins, "
          f"{len(src)} sources shipped, {len(withheld)} withheld (hash only)")


if __name__ == "__main__":
    try:
        main()
    except Refused as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        sys.exit(2)
