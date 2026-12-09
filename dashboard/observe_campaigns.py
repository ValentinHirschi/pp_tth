#!/usr/bin/env python3
"""Summarize three local AMF runs without starting a solver or exposing its logs."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re

from generate import HERE, json_bytes, write_atomic


ROOT = HERE.parent
CHECKS = ROOT / "checks"
FULL = CHECKS / "native-campaign"
PENTAGON = CHECKS / "d099-native-campaign"
MASTERS = {"gg": 82, "qqbar": 33, "d099": 21}
GROUP = re.compile(r"ttH native AMF group (\d+)/(\d+): (\d+)-line parent, (\d+) shared columns"
                   r"(?:, (\d+) in scalar cache)?")
SAMPLE = re.compile(r"AMF (?:epsilon|ε) sample (\d+)/(\d+)")


def stamp(seconds):
    return datetime.fromtimestamp(seconds, timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def metric(label, value, unit, kind="count"):
    return {"label": label, "value": value, "unit": unit, "kind": kind}


def process_identity(executable, args):
    if re.fullmatch(r"python(?:\d+(?:\.\d+)*)?", executable.name):
        words = [word for word in args[1:] if word not in ("-B", "-u", "-Bu", "-uB")]
        if not words:
            return None
        script, *settings = words
        if ROOT / script == CHECKS / "resume_full_native.py":
            if settings and settings[0] in ("qqbar", "gg") and all(x.isdecimal() for x in settings[1:]):
                return settings[0], "supervisor"
        if ROOT / script == PENTAGON / "idle_resume.py" and not settings:
            return "d099", "supervisor"
    if executable.parent == FULL and re.fullmatch(r"full_virtual-[0-9a-f]{16}", executable.name):
        if (len(args) >= 3 and args[1] in ("gg", "qqbar")
                and ROOT / args[2] == CHECKS / "full-qqbar-bank" and all(x.isdecimal() for x in args[3:])):
            return args[1], "solver"
    if executable.parent == PENTAGON and re.fullmatch(r"master_bank-[0-9a-f]{16}", executable.name):
        if args[1:] == ["physical", "gg-pentagon", "amf"]:
            return "d099", "solver"
    return None


def local_processes():
    roles = {key: set() for key in MASTERS}
    proc = Path("/proc")
    if not proc.is_dir():
        return roles
    for entry in proc.iterdir():
        if not entry.name.isdecimal():
            continue
        try:
            if entry.stat().st_uid != os.getuid() or (entry / "cwd").readlink() != ROOT:
                continue
            executable = (entry / "exe").readlink()
            if not executable.name.startswith(("python", "full_virtual-", "master_bank-")):
                continue
            with (entry / "cmdline").open("rb") as stream:
                args = [os.fsdecode(word) for word in stream.read(4096).split(b"\0") if word]
            identity = process_identity(executable, args)
            if identity:
                channel, role = identity
                roles[channel].add(role)
        except (OSError, ValueError):
            continue  # Processes can exit while /proc is being read.
    return roles


def newest(paths):
    dated = []
    for path in paths:
        try:
            stat = path.stat()
            if stat.st_size:
                dated.append((stat.st_mtime, path))
        except OSError:
            continue
    return sorted(dated, reverse=True)


def read_tail(path):
    with path.open("rb") as stream:
        stream.seek(max(0, os.fstat(stream.fileno()).st_size - 65536))
        return stream.read().decode("utf-8", errors="replace").splitlines()


def group_progress(channel):
    if channel == "d099":
        paths = [*PENTAGON.glob("idle-*.log"), *CHECKS.glob("master-bank-gg-pentagon-slice*.log")]
    else:
        paths = FULL.glob(f"{channel}-steps*-*.log")
    for modified, path in newest(paths):
        groups = {}
        sample = None
        try:
            for line in read_tail(path):
                match = GROUP.fullmatch(line)
                if match:
                    index, total, lines, size, cached = (int(v or 0) for v in match.groups())
                    if 1 <= index <= total <= MASTERS[channel] and 0 <= cached <= size <= MASTERS[channel]:
                        groups[index] = size
                        sample = None
                    else:
                        groups.clear()
                match = SAMPLE.fullmatch(line)
                if groups and match:
                    node, count = map(int, match.groups())
                    if 1 <= node <= count:
                        sample = node, count
        except OSError:
            continue
        if groups:
            metrics = [metric("Last reported group", index, f"of {total}"),
                       metric("Columns requested in this group", size, "columns")]
            if channel != "d099" and set(groups) == set(range(1, index + 1)):
                accepted = sum(groups[i] for i in range(1, index)) + cached
                metrics.append(metric("Accepted or reused in visited groups", accepted, f"of {MASTERS[channel]}"))
            if sample:
                metrics.append(metric("Last announced regulator node", sample[0], f"of {sample[1]}"))
            return stamp(modified), metrics
    return None, []


def last_slice(channel):
    if channel == "d099":
        return []
    pattern = re.compile(fr"{channel} \d{{8}}-\d{{6}} \d+ (\d+(?:\.\d+)?)s -?\d+ new samples (\d+)")
    for _, path in newest(FULL.glob(f"{channel}-*-campaign.log")):
        for line in reversed(read_tail(path)):
            match = pattern.fullmatch(line)
            if match:
                seconds, samples = match.groups()
                return [metric("Last finished slice, lock-held wall", float(seconds), "s", "wall"),
                        metric("New cache files reported in that slice", int(samples), "files")]
    return []


def completion(channel):
    candidates = (PENTAGON.glob("idle-*.json") if channel == "d099"
                  else [CHECKS / f"full-{channel}-completed.json"])
    for modified, path in newest(candidates):
        try:
            if path.stat().st_size > 16 * 1024 * 1024:
                continue
            report = json.loads(path.read_bytes())
            if channel == "d099":
                if (report["selection"] == "gg-pentagon" and report["masters"] == MASTERS[channel]
                        and report["source_digits"] >= 12 and report["warm_digits"] >= 8):
                    return stamp(modified)
                continue
            points = report["points"]
            if (sum(report["amf_group_sizes"]) == MASTERS[channel] and report["source_digits"] >= 12
                    and len(points) >= 2 and all(
                        p["result"]["channel"] == channel
                        and math.isfinite(p["madloop_comparison"]["maximum_over_born"])
                        and 0 <= p["madloop_comparison"]["maximum_over_born"] <= 1e-7 for p in points)):
                return stamp(modified)
        except (OSError, ValueError, KeyError, IndexError, TypeError):
            continue
    return None


def observe():
    """Return only the public snapshot. Read-only callers may cache this result."""
    with (HERE / "data.json").open(encoding="utf-8") as data:
        rows = json.load(data)["campaigns"]
    now = stamp(datetime.now(timezone.utc).timestamp())
    roles = local_processes()
    for row in rows:
        channel = row["id"]
        done = completion(channel)
        report_time, progress = group_progress(channel)
        if done:
            row.update(stage="Native result recorded", observed_at=now, checkpoint_at=done,
                       summary="A channel-matched completion file verifies the expected master count and numerical checks.",
                       measurements=[metric("Verified native source", MASTERS[channel], "columns")])
        elif roles[channel] or report_time:
            if "solver" in roles[channel]:
                stage = "Solver active"
            elif "supervisor" in roles[channel]:
                stage = "Supervisor waiting"
            else:
                stage = "No matching process observed"
            summary = ("The supervisor uses idle solver time for this 21-master pentagon."
                       if channel == "d099" else "Native auxiliary-mass-flow boundary at 500 GeV.")
            if report_time:
                summary += " Group and regulator counters come from the last numerical report. A node announcement precedes its completion."
            row.update(stage=stage, summary=summary, observed_at=now, progress_at=report_time,
                       measurements=progress + last_slice(channel))
        # A checkout without campaign data keeps the time and scope of its archived rows.
    return {"schema_version": 1, "observed_at": now, "campaigns": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="replace this file atomically (default: stdout)")
    output = parser.parse_args().output
    payload = json_bytes(observe())
    if output:
        write_atomic(output, payload)
    else:
        print(payload.decode(), end="")
