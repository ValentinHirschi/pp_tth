#!/usr/bin/env python3
"""Look through a work list: what is finished, what is missing, what it cost.

    collect.py PACKAGE LIST [--table FILE.tsv] [--values FILE.tsv] [--node EVENT --out FOLDER --data FOLDER]

Every result is compared with its digest; a damaged one is moved aside, so that the next
worker calculates the piece again. --values writes the table of the whole calls: value, error,
poles and the words about the paths, for every event and channel. With --node the finished transports and own flows to EVENT,
also those of the lists after --also, become a node, by `make-node` of twoloop_data. With --data, a data folder of the library, the
library itself says what is still missing at the event: its plan is made with and without
the node, and a block with the same start in both would still be carried.
A list may have `expected.json`, digests of the values from another machine; they are compared.
Exit status 0: nothing is missing; 1: pieces are missing; 2: a result was damaged or has other values.
"""
import argparse
import json
import math
import os
import subprocess
import sys
from collections import Counter
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

CHANNELS = {"quark": ["qqbar"], "gluon": ["gg"]}


def check(folder):
    """The sound results, and the names of the damaged ones, which are moved aside."""
    sound, damaged = {}, []
    done = os.path.join(folder, "done")
    for name in sorted(common.names(done)):
        place = os.path.join(done, name)
        try:
            ok = common.load(os.path.join(place, "ok.json"))
            good = ok["id"] == name and common.sha256(os.path.join(place, ok["result"])) == ok["sha256"]
        except (OSError, ValueError, KeyError, TypeError):
            good = False
        if good:
            sound[name] = ok
        else:
            damaged.append(name)
            number = 0
            while os.path.exists(os.path.join(done, f".damaged.{name}.{number}")):
                number += 1
            os.rename(place, os.path.join(done, f".damaged.{name}.{number}"))
    return sound, damaged


def table(path, pieces, sound):
    words = ("kind", "system", "placement", "start", "event", "eps", "digits")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(("id",) + words + ("state", "cpu_s", "forecast", "wall_s", "MB", "kernels")) + "\n")
        for name, piece in pieces.items():
            ok = sound.get(name)
            row = [name] + [str(piece[w]) for w in words]
            if ok:
                row += ["finished", ok["cpu_s"], piece["cpu_s"], ok["wall_s"], ok["peak_mb"], ok["kernels"]]
            else:
                row += ["missing", "-", piece["cpu_s"], "-", "-", "-"]
            f.write("\t".join(map(str, row)) + "\n")


VALUES = (
    "event", "channel", "s12", "t13", "t14", "t23", "t24", "value", "error", "allowed_error", "F0", "F1", "F2",
    "error_F0", "error_F1", "error_F2", "poles_agree", "worst_pole_over_error", "guarded", "systems", "paths",
    "refused_charts", "not_met", "exit_status", "cpu_s", "program", "data", "stored_points",
)  # fmt: skip


def values(path, folder, pieces, sound):
    """One line for every whole call. What is missing or must not be used says so in `not_met`."""
    lines = 0
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(VALUES) + "\n")
        for name, piece in pieces.items():
            if piece["kind"] != "whole call":
                continue
            row = {"event": piece["event"], "channel": piece["system"], "not_met": "not finished"}
            settings = common.load(os.path.join(folder, "settings", name + ".json"))
            row.update(zip(VALUES[2:7], settings["invariants"]))
            if name in sound:
                answer = common.load(os.path.join(folder, "done", name, "result.json"))
                row.update(of_answer(answer, piece["system"]))
                row.update(exit_status=sound[name].get("exit_status", 0), cpu_s=sound[name]["cpu_s"])
                lines += 1
            f.write("\t".join(str(row.get(word, "-")) for word in VALUES) + "\n")
    print(f"{path}: {lines} whole calls with an answer")


def of_answer(answer, channel):
    """The words of an answer of `twoloop-live` that decide whether and how its number can be used."""
    row = {}
    for result in answer["results"]:
        if result["channel"] == channel:
            row.update({word: repr(result[word]) for word in ("value", "error", "allowed_error")})
            for i, (x, e) in enumerate(zip(result["by_light_flavours"], result["errors"])):
                row.update({f"F{i}": repr(x), f"error_F{i}": repr(e)})
    poles = [p for group in answer["poles"] if group["channel"] == channel for p in group["poles"]]
    if poles:
        row["poles_agree"] = all(group["agree"] for group in answer["poles"])
        row["worst_pole_over_error"] = f"{max(p['difference'] / (p['error'] or 1e-300) for p in poles):.3g}"
    paths = answer.get("paths") or {}
    row["systems"] = paths.get("systems", "-")
    counts = [f"{word} {n}" for word, n in paths.items() if isinstance(n, int) and n and word != "systems"]
    row["paths"] = ", ".join(counts) or ("nothing named" if paths else "not stated")
    row["guarded"] = answer["guarded"]
    row["refused_charts"] = len(answer["refused"])
    row["not_met"] = " | ".join(map(one_line, answer["not_met"])) or "nothing"
    version = answer.get("version") or {}
    row["program"] = (version.get("program") or {}).get("commit", "-")
    row["data"] = (version.get("data") or {}).get("sha256", "not compared")
    row["stored_points"] = ",".join(sorted({p["name"] for p in version.get("stored_points", [])})) or "-"
    return row


def one_line(x):
    return " ".join((x if isinstance(x, str) else json.dumps(x)).split())


def run(package, program, words, text=None, refused=False):
    """Run a program of the package here, with its loader. `refused`: None if it does not want the event."""
    programs = common.load(os.path.join(package, "programs.json"))
    entry = programs[program]
    binary = entry.get("any") or entry["avx2"]
    lib = os.path.join(package, "lib")
    command = [os.path.join(lib, "ld-linux-x86-64.so.2"), "--library-path", lib]
    command = command if entry.get("loader", True) else []
    if entry.get("licence"):
        command = [os.path.expanduser(programs["licence_wrapper"])] + command
    environment = dict(os.environ, SYMBOLICA_HIDE_BANNER="1", RAYON_NUM_THREADS="1")
    command += [os.path.join(package, binary)] + words
    done = subprocess.run(command, input=text, capture_output=True, text=True, env=environment)
    if refused and done.returncode == 3 and "not supported" in done.stderr:
        return None
    if done.returncode:
        raise SystemExit(f"{program} ended with {done.returncode}: {done.stderr[-1000:]}")
    return done.stdout


def number(text):
    """A hexadecimal number of the results as (integer, power of two)."""
    mantissa, _, exponent = text.lower().lstrip("+-").partition("@")
    whole, _, part = mantissa.partition(".")
    value = int((whole + part) or "0", 16)
    return -value if text.startswith("-") else value, 4 * int(exponent or 0) - 4 * len(part)


def difference(a, b):
    """|a - b| / |b| of two complex numbers; 0 if both are zero."""
    parts = [number(x) for x in (*a, *b)]
    low = min(e for _, e in parts)
    w, x, y, z = (Fraction(v << (e - low)) for v, e in parts)
    above, below = (w - y) ** 2 + (x - z) ** 2, y * y + z * z
    if not above:
        return 0.0
    return math.sqrt(above / below) if below else math.inf


def compare(first, second):
    """Largest relative difference of two results of one block, and the same over both stated errors."""
    place = {tuple(m): i for i, m in enumerate(second["masters"])}
    worst, over = 0.0, 0.0
    for i, integral in enumerate(first["masters"]):
        j = place[tuple(integral)]
        for k, pair in enumerate(zip(first["I"][i], second["I"][j])):
            d = difference(*pair)
            e = first["report"]["relative_errors"][i][k] + second["report"]["relative_errors"][j][k]
            worst, over = max(worst, d), max(over, d / e if e else (math.inf if d else 0.0))
    return worst, over


def node(package, lists, event, out):
    """Write the node of an event from the finished transports and own flows to it.

    A block that both have given is compared, and taken from the own flow."""
    eps, ways, found, head = {}, [], {}, None
    for folder in lists:
        pieces, sound = common.pieces(folder), common.finished(folder)
        file = os.path.join(folder, "events.json")
        head = head or (common.load(file).get(event) if os.path.exists(file) else None)
        for name, piece in pieces.items():
            if piece["kind"] not in ("transport", "own flow") or piece["event"] != event or name not in sound:
                continue
            file = os.path.join(folder, "done", name, "result.json")
            block = (piece["system"], piece["placement"], piece["eps"])
            found.setdefault(block, {})[piece["kind"]] = (piece, file)
    if not head:
        raise SystemExit(f"no list knows the event {event}")
    for block, kinds in sorted(found.items()):
        results = {kind: common.load(file) for kind, (_, file) in kinds.items()}
        if len(results) == 2:
            worst, over = compare(results["transport"], results["own flow"])
            word = "" if over <= 10 else "   MORE THAN TEN TIMES THE STATED ERRORS"
            print(f"two calculations: {' '.join(block)}: difference {worst:.1e}, over errors {over:.1e}{word}")
        kind = "own flow" if "own flow" in kinds else "transport"
        (piece, file), result, label = kinds[kind], results[kind], block[2]
        if eps.setdefault(label, result["config"]["eps"]) != result["config"]["eps"]:
            raise SystemExit(f"{piece['id']}: other values of eps under the label {label}")
        ways.append({
            "system": block[0], "placement": block[1], "eps": label,
            "from": None if kind == "own flow" else piece["start"],
            "hops": 0 if kind == "own flow" else piece.get("hops", 1),
            "masters": result["masters"], "file": file,
        })  # fmt: skip
    if not ways:
        raise SystemExit(f"nothing finished at {event}")
    os.makedirs(out, exist_ok=True)
    settings = os.path.join(out, f"{event}.node-settings.json")
    common.write(settings, json.dumps(dict(head, name=event, eps=eps, ways=ways)))
    target = os.path.join(out, f"{event}.node")
    if os.path.exists(target):
        raise SystemExit(f"{target} exists")
    print(run(package, "make-node", [settings, target]).strip())
    print(f"node {event}: {len(ways)} blocks, {os.path.getsize(target)} bytes, sha256 {common.sha256(target)}")
    blocks = {(way["system"], way["placement"], way["eps"]) for way in ways}
    return target, head["invariants"], blocks


# An event that is no stored point and that the library accepts: there it must carry every block.
ANY_EVENT = ["281/25", "-619/200", "-3181/1000", "-382/125", "-141/40"]


def transports(answer):
    """From a plan: how many transports of each system and set of eps (its first value is 1/NAME)."""
    jobs = [job["name"].split("/") for job in answer["jobs"] if job["kind"] == "transport"]
    return Counter((part[0], "e" + part[-1]) for part in jobs)


def links(data, folder, event, target=None):
    """A folder of links to the data of the library, with or without one more node."""
    os.makedirs(os.path.join(folder, "nodes"), exist_ok=True)
    for entry in os.listdir(data):
        # The comparison with the index of a release is not wanted for an own node.
        if entry not in ("nodes", "index") and not os.path.lexists(os.path.join(folder, entry)):
            os.symlink(os.path.abspath(os.path.join(data, entry)), os.path.join(folder, entry))
    for entry in os.listdir(os.path.join(data, "nodes")):
        link = os.path.join(folder, "nodes", entry)
        if entry != event and not os.path.lexists(link):
            os.symlink(os.path.abspath(os.path.join(data, "nodes", entry)), link)
    link = os.path.join(folder, "nodes", event)
    if target and not os.path.lexists(link):
        os.symlink(os.path.abspath(target), link)


def still_missing(package, data, target, blocks, invariants, out):
    """Ask the library how many blocks the node lacks.

    First which ones it carries to any event: all that it knows of the two channels. Then, if
    it accepts the event of the node, which it would still carry there with the node."""
    links(data, os.path.join(out, "data-without"), os.path.basename(target))
    links(data, os.path.join(out, "data-with"), os.path.basename(target), target)

    def plan(kind, charts, where):
        question = {
            "data": os.path.join(out, "data-" + kind), "records": os.path.join(out, "records"),
            "invariants": where, "threads": 1, "unguarded": True, "memory": 600, "charts": charts,
            "plan": True, "own_data": True,
        }  # fmt: skip
        answer = run(package, "twoloop-live", [], json.dumps(question), refused=True)
        return None if answer is None else transports(json.loads(answer))

    missing = 0
    have = Counter((system, eps) for system, _, eps in blocks)
    for channel, charts in CHANNELS.items():
        wanted = plan("without", charts, ANY_EVENT)
        absent = wanted - have
        print(f"{channel}: the library wants {wanted.total()} blocks, {absent.total()} are not in the node")
        left = plan("with", charts, invariants)
        if left is None:
            print("   it refuses the event itself, so its use of the node is not tested")
        else:
            print(f"   with the node it would still carry {left.total()} blocks to the event")
            absent |= left
        missing += absent.total()
        for (system, eps), n in sorted(absent.items())[:20]:
            print(f"   missing: {system} {eps}, {n} of its placements")
    return missing


def compare_expected(folder, sound):
    """A list for a trial on a new machine has `expected.json`: piece -> digest of its values."""
    path = os.path.join(folder, "expected.json")
    if not os.path.exists(path):
        return []
    known = {name: value for name, value in common.load(path).items() if name in sound}
    wrong = [name for name, value in known.items() if sound[name]["values_sha256"] != value]
    print(f"{len(known) - len(wrong)} of {len(known)} results have exactly the expected values")
    for name in wrong:
        print("   OTHER VALUES:", name)
    return wrong


def main():
    sys.stdout.reconfigure(line_buffering=True)
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("package")
    parser.add_argument("list")
    parser.add_argument("--table")
    parser.add_argument("--values", help="table of the whole calls")
    parser.add_argument("--node", help="name of an event of the list")
    parser.add_argument("--also", nargs="+", default=[], help="more lists with results for the node")
    parser.add_argument("--out", help="folder for the node")
    parser.add_argument("--data", help="data folder of the library")
    options = parser.parse_args()
    package = os.path.abspath(options.package)
    folder = os.path.join(package, "lists", options.list)
    pieces = common.pieces(folder)
    sound, damaged = check(folder)
    missing = [name for name in pieces if name not in sound]
    used = sum(ok["cpu_s"] for name, ok in sound.items() if name in pieces)
    left = sum(pieces[name]["cpu_s"] for name in missing)
    print(f"{len(pieces)} pieces: {len(pieces) - len(missing)} finished with {used:.0f} CPU s, "
          f"{len(missing)} missing, forecast {left:.0f} CPU s")  # fmt: skip
    for name in damaged:
        print(f"DAMAGED and moved aside: {name}")
    for name in missing[:20]:
        print("   missing:", name)
    wrong = compare_expected(folder, sound)
    if options.table:
        table(options.table, pieces, sound)
    if options.values:
        values(options.values, folder, pieces, sound)
    if options.node:
        out = os.path.abspath(options.out)
        lists = [folder] + [os.path.join(package, "lists", name) for name in options.also]
        target, invariants, blocks = node(package, lists, options.node, out)
        if options.data:
            missing += ["in the node"] * still_missing(
                package, options.data, target, blocks, invariants, out
            )
    sys.exit(2 if damaged or wrong else 1 if missing else 0)


if __name__ == "__main__":
    main()
