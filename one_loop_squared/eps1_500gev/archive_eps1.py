"""Maintainer: compact the frozen private campaign into the tracked fixtures of this package (deterministic).

  python -B one_loop_squared/eps1_500gev/archive_eps1.py CAMPAIGN_DIR [--out DIR]

CAMPAIGN_DIR is checks/native-campaign/one-loop-square-500-positive-20261209 (private, not tracked).
Every input is first checked against the SHA-256 pins of the frozen handoff milestone, then written as
  fixtures/weights_{gg,qqbar}_L5.json.gz            native depth-5 IBP weights (original bytes, gzip mtime 0)
  fixtures/weights_{gg,qqbar}_L5_subset.json.gz     closed-light-quark subset (30 gg / 10 q qbar graphs)
  fixtures/light_graphs.json                        the subset definition passed to the exporter
  fixtures/raw_integrations.json.gz                 the 167 production integration records, original bytes
  fixtures/{definitions,elementary,masters_eps3,controls}.json   frozen intermediates (original bytes)
  fixtures/campaign_summary.json                    frozen results/summary.json (original bytes)
  fixtures/campaign_timing.json                     job start/end log (logs/pids.txt) and build/export log lines
The three pre-production "smoke" records are excluded (summarize.py excluded them from costs; collect.py never
reads them). Nothing in CAMPAIGN_DIR is modified.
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

PINS = {  # from post-maintenance-20261209T0909Z/milestones/one-loop-square-500-positive.json (sha256 7afa03dd...)
    "results/weights/weights_gg_L5.json": "4b81d536bfbd54d4ade1c74720a1aa81b991dc6159c0032bd2a6ca5a1769dd92",
    "results/weights/weights_qqbar_L5.json": "18d1c775ac1da3a3524872d5844ce8d477f16f6169ed55689866fdbf4bbc1861",
    "results/weights-light/weights_gg_L5_subset.json": "d1eee463187de55caf0610699846a821cd108c1638bfea4ef1f7cfe3676c5e7c",
    "results/weights-light/weights_qqbar_L5_subset.json": "b6429f8401ca2fa3b865b642638d4d180dda8031c5d3a5970b0e834413e959dd",
    "results/masters_eps3.json": "693fbb8834f32fef39be825d4f305d1109def4c2b35a65ce9753356410887d30",
    "results/elementary.json": "9adcf5101bdbb98d80e2b024274d793702f6fc9d2c95657616153960bcb2e8f4",
    "results/definitions.json": "835444e0d7fc00ddc300117087e9e3b262789b37f1ec9e7ec546cf7bed15b8bd",
    "results/controls.json": "f8e005b1083df783a7cfb47b2992971dd315c50d3ea35b04f0f6920f4fd7aacf",
    "results/summary.json": "4a0244c9b51a3d001f883df6be507c444e740d21400845135ada34840252b81f",
    "src/secdec1l_806e96a.py": "02a26f6083e34830b94d42019d682d72268f6a100202cc244bb7b2dabc82697c",
    "src/eval3.py": "d0ffad868cce8d25e1a07c3954fdc62f0cfde502de0256295ee5b7f66287aacc",
    "src/collect.py": "ff78287add72e0383264fdc08e9b5cb14c4855fe86dfc24dbebd0fb4feff3f5f",
    "src/square.py": "8f14895481dd4b1f5910dd95de035b41db37a3d0f360ba6db082d971b45ba434",
    "src/assemble_square.py": "1ba38abda0bd6b43aa959be9c2c5ab17b53cc40f513dca0eefa882ddf935fc99",
    "src/elementary.py": "99437088cc715be778a4ba74802d2d810633370347d4fd09f53ab62f6ba3fbf2",
    "src/defs.py": "bfed5b788b886544d0efd08ca2f6a5be0e8fd79682f82e888fade899eedd28a1",
    "src/controls.py": "35ccc5c8fcebac6de58e523d2599536b3f4564da95849cf3be06e4d17f59e5c4",
    "exporter/src/main.rs": "2fc3d199b728ce60acfd7d6771cb9a5eed501f916ae293c4eba1d6021bc6b36c",
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def gz(b):
    return gzip.compress(b, compresslevel=9, mtime=0)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("campaign")
    ap.add_argument("--out", default=str(HERE / "fixtures"))
    a = ap.parse_args(argv)
    C, O = Path(a.campaign), Path(a.out)
    O.mkdir(parents=True, exist_ok=True)
    for p, h in PINS.items():
        got = sha((C / p).read_bytes())
        if got != h:
            raise SystemExit(f"refused: {p} sha256 {got} != frozen pin {h}")
    src_sha = {}
    for ch in ("gg", "qqbar"):
        b = (C / f"results/weights/weights_{ch}_L5.json").read_bytes()
        (O / f"weights_{ch}_L5.json.gz").write_bytes(gz(b))
        src_sha[f"weights_{ch}_L5.json"] = sha(b)
        b = (C / f"results/weights-light/weights_{ch}_L5_subset.json").read_bytes()
        (O / f"weights_{ch}_L5_subset.json.gz").write_bytes(gz(b))
        src_sha[f"weights_{ch}_L5_subset.json"] = sha(b)
    (O / "light_graphs.json").write_bytes((C / "results/weights-light/light_graphs.json").read_bytes())
    for n in ("definitions", "elementary", "masters_eps3", "controls"):
        (O / f"{n}.json").write_bytes((C / f"results/{n}.json").read_bytes())
    (O / "campaign_summary.json").write_bytes((C / "results/summary.json").read_bytes())
    recs = {}
    for f in sorted((C / "results/raw").glob("*.json")):
        if "smoke" in f.name:
            continue
        b = f.read_bytes()
        recs[f.stem] = {"sha256": sha(b), "text": b.decode()}
    used = json.loads((C / "results/masters_eps3.json").read_text())["records_sha256"]
    assert set(used) <= set(recs), "collect.py used a record that is not archived"
    assert all(recs[k]["sha256"] == v for k, v in used.items())
    unused = sorted(set(recs) - set(used))
    # the 12 unused records are the first, low-budget (2e6, tol 1e-10) lambda-2 D6 pentagon pass of jobs-2.txt,
    # superseded by tags c and d of jobs-3.txt; they count in the 167 integrations and the CPU total
    assert all(k.endswith("-d6-a") and json.loads(recs[k]["text"])["N"] == 5 for k in unused)
    doc = {"schema": "one_loop_squared.eps1_500gev.raw_integrations/1", "count": len(recs),
           "used_by_collect": len(used), "superseded_not_used": unused,
           "excluded_preproduction": sorted(f.stem for f in (C / "results/raw").glob("*smoke*.json")), "records": recs}
    (O / "raw_integrations.json.gz").write_bytes(gz((json.dumps(doc, indent=0, sort_keys=True) + "\n").encode()))
    # timing evidence: job log + the build/export log lines that carry measured wall times
    lines = {}
    for name in ("build-exporter.log", "build-exporter-2.log", "weights-L5.err", "weights-L5b.err", "weights-light.err",
                 "build-env.txt", "started_utc.txt"):
        t = (C / "logs" / name).read_text()
        keep = [l for l in t.splitlines() if re.search(r"Finished|wall|masters|chart|CARGO|cargo |rustc |^20", l)]
        lines[name] = keep
    timing = {"schema": "one_loop_squared.eps1_500gev.campaign_timing/1",
              "pids_txt": (C / "logs/pids.txt").read_text().splitlines(),
              "pids_txt_sha256": sha((C / "logs/pids.txt").read_bytes()), "log_lines": lines}
    (O / "campaign_timing.json").write_text(json.dumps(timing, indent=1) + "\n")
    origin = {"schema": "one_loop_squared.eps1_500gev.origin/1",
              "campaign": "checks/native-campaign/one-loop-square-500-positive-20261209 (private, untracked)",
              "milestone": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/one-loop-square-500-positive.json",
              "milestone_sha256": "7afa03dd2f8824ea8b45d28ef09dcf76c83819994c3eb7633c708c4395bfeca6",
              "base_public_commit": "806e96a10cf9ebded3982ad3990f979a4b074c43",
              "frozen_pins_matched": PINS, "uncompressed_sha256": src_sha,
              "private_sources_sha256": {p: h for p, h in PINS.items() if p.startswith(("src/", "exporter/"))},
              "private_binary_sha256": {"cargo-bin/release/weights-500": "a01d68a78ea850e274d12fcf6b5b621a32448959e89856f854f506f653a26de7"}}
    (O / "origin.json").write_text(json.dumps(origin, indent=1) + "\n")
    print("archived", len(recs), "integration records into", O)


if __name__ == "__main__":
    main()
