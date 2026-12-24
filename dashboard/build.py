"""Build the static pp_tth report. Only the two JSON inputs can change its content."""
from collections import defaultdict
from datetime import date, datetime, timedelta, timezone
from getpass import getuser
from html import escape
import json
import math
from pathlib import Path
import re
import unicodedata

ROOT = Path(__file__).resolve().parent
REPO = "https://github.com/ValentinHirschi/pp_tth"
ARCHIVE = REPO + "/blob/5a429b350e537fa459ef7b86ea7e24d5d904db2d/dashboard/index.html"
UTC = timezone.utc
STATES = {"Released": "released", "Under test": "testing", "Fixed points only": "fixed"}
MAP = {"Released": "released", "In audit": "testing", "In progress": "working", "500 GeV only": "fixed"}
TIMED = {"born_poles", "one_loop", "two_light", "two_loop_poles", "quark_nl1"}
Q = '<i>q</i> <i class="bar" aria-label="antiquark">q</i>'
G = '<i>gg</i>'
CHANNELS = {"qqbar": Q, "gg": G, "both": "Both"}
NL = '<i>n</i><sub>l</sub>'
NH = '<i>n</i><sub>h</sub>'
TERMS = {f"n{p}": f"{NL}<sup>{p}</sup>" for p in range(3)}
TERMS.update(mixed=NL + NH, h2=NH + "<sup>2</sup>", qq=Q, mt="<i>m</i><sub>t</sub>",
             N2="<i>N</i><sup>2</sup>", Nnl="<i>N</i>" + NL, pz="<i>p</i><sub>z</sub>", pt="<i>p</i><sub>T</sub>",
             eps4='<span class="pole">1/ε<sup>4</sup></span>',
             eps2='<span class="pole">1/ε<sup>2</sup></span>',
             eps3='<span class="pole">1/ε<sup>3</sup></span>')
RUSTRED = "https://github.com/alphal00p/rustred/pull/53"
SCIENTIFIC = re.compile(r"[1-9](?:\.\d+)?e-\d+")
FINAL = '<i>t</i> <i class="bar top" aria-label="antitop">t</i> <i>H</i>'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def instant(value):
    require(re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}(:\d{2}(\.\d+)?)?Z", value),
            "Use a UTC timestamp ending in Z")
    return datetime.fromisoformat(value[:-1] + "+00:00")


def count(value):
    return type(value) is int and value >= 0


def number(value):
    return type(value) in (float, int) and math.isfinite(value) and value >= 0


# Public copy is plain text. Links and math markup are supplied only by the template.
PRIVATE = re.compile(
    r"[\\~@]|(?:^|[\s=:])/(?!\s)|/(?:home|shared|common|root|tmp|etc)/|"
    r"(?:^|[\W_])(?:user(?:name)?|account)\s*[:=]|symbolica_license|"
    r"(?:^|[\W_])(?:password|passwd|secret|token|bearer|login|hostname|"
    r"api[ _-]?key|licen[cs]e[ _-]?key|access[ _-]?key|ssh|private[ _-]?key)(?=$|[\W_])|"
    r"(?:github_pat_|gh[pousr]_|sk-|xox[baprs]-|AKIA)[\w-]+|[\w+=-]{32,}|"
    r"\b(?:\d{1,3}\.){3}\d{1,3}\b|\b[a-z][\w-]*\.(?!(?:json|md|py|rs)\b)[a-z]{2,}\b", re.I)
OVERCLAIM = re.compile(r"\b(?:prov(?:en|ed)|certifi(?:ed|cation)|validat(?:ed|ion)|confirmed|guaranteed)\b", re.I)


UNFINISHED = re.compile(
    r"\b(?:incomplete|not\s+yet|untested|tbd|none|n/a|pending|unknown|not checked|missing|"
    r"unchecked|failed|no check|unverified)\b", re.I)


def screen(data):
    login = getuser()
    for value in strings(data):
        line = unicodedata.normalize("NFKC", value)
        require(not PRIVATE.search(line) and not re.search(r"\b" + re.escape(login) + r"\b", line, re.I)
                and line.isprintable(), "Private or unsafe input")
        require(not OVERCLAIM.search(line) and not re.search(r"\bpassed\b", line, re.I),
                "Unsupported claim")


def strings(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        yield from obj
        for v in obj.values():
            yield from strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from strings(v)


def validate(data, now):
    screen({k: v for k, v in data.items() if k != "tools"})
    for name, note in data["tools"]:
        # Only the library audit may use this wording. Physics checks remain subject to the ban.
        if name == "pp_tth":
            note = note.replace(" · independent audit passed, small text fixes under way.", ".", 1)
        screen([name, note])
    stamp = instant(data["as_of"])
    require(stamp <= now, "State is in the future")
    amps = {}
    for a in data["amplitudes"]:
        key = a["id"]
        require(key not in amps and re.fullmatch("[a-z0-9_]+", key), "Invalid or duplicate amplitude")
        require(a["state"] in STATES and a["channel"] in CHANNELS, "Unknown state or channel")
        if a["state"] == "Released":
            check = a.get("check")
            require(isinstance(check, str) and len(check.strip()) >= 5
                    and not UNFINISHED.search(check),
                    "Released amplitude needs a check")
        if key in {"quark_nl1", "mixed", "heavy"}:
            require(a["state"] != "Released", "Finite one- and zero-light terms are not public")
        if key == "one_loop":
            require(a["state"] == "Released" and a["channel"] == "both"
                    and not {"repair", "research", "next"}.intersection(a), "Check one-loop release status")
        amps[key] = a
    require("one_loop" in amps and amps.get("square", {}).get("state") == "Released"
            and amps["square"]["channel"] == "both" and "events" not in amps["square"],
            "Check the one-loop and squared amplitude releases")
    require(amps["two_loop_poles"]["state"] == "Released" and data.get("fix") and data.get("beam_error"),
            "Missing pole release or precision warning")
    for row in data["older"]:
        require(row["id"] in TIMED and row["id"] in amps and row["channel"] in CHANNELS
                and amps[row["id"]]["state"] in ("Released", "Under test"),
                "Unknown older measurement")
        values = [row[k] for k in ("time", "upper", "median", "p95", "max") if k in row]
        require(values and all(number(n) and n > 0 for n in values) and values == sorted(values),
                "Check older timings")
        errors = [row[k] for k in ("error", "error_max") if row.get(k) is not None]
        require(all(number(n) for n in errors) and errors == sorted(errors), "Invalid older error")
    for ch in ("qqbar", "gg"):
        cells = data["map"][ch]
        require(set(cells) == {"n2", "n1", "n0"} and all(s in MAP for s in cells.values()),
                "Unknown map state")
        require(cells["n2"] == amps["two_light"]["state"], "Two-light state differs from table")
        if ch == "qqbar":
            check = amps["quark_nl1"].get("check")
            require(amps["quark_nl1"]["state"] == "Under test"
                    and cells["n1"] == "In audit"
                    and isinstance(check, str) and "Earlier stricter test failed" in check
                    and "Package under audit" in check,
                    "Quark verdict differs from table")
        else:
            require(cells["n1"] == "In progress", "Incorrect gluon state")
        require(cells["n0"] == "500 GeV only", "Only stored results for zero light loops")
        work = data["work"][ch]
        sums = [0, 0, 0]
        for label, total, calculated, agree in work["groups"]:
            require(count(total) and all(count(x) or x == "Running" for x in (calculated, agree)),
                    "Unknown group stage")
            counts = [total, 0 if calculated == "Running" else calculated, 0 if agree == "Running" else agree]
            require(counts[0] >= counts[1] >= counts[2], "Inconsistent graph stages")
            sums = [a + b for a, b in zip(sums, counts)]
        require(sums == [work[k] for k in ("total", "calculated", "agree")] and sums[0],
                "Graph groups do not match totals")
    quark, gluon = data["work"]["qqbar"], data["work"]["gg"]
    require(count(gluon["excluded"]) and gluon["listed"] == gluon["excluded"] + gluon["total"],
            "Gluon inventory differs")
    require(gluon.get("verdict") == "Test at new events has not started", "Check the new-event test status")
    paths = gluon["path_checks"]
    require(set(paths) == {"events", "total", "flagged", "rechecked", "unexamined"}
            and all(count(n) and n > 0 for n in paths.values())
            and paths["rechecked"] + paths["unexamined"] == paths["flagged"] <= paths["total"],
            "Path checks must distinguish examined from unexamined warnings")
    require(gluon["precision"] and gluon["estimates"], "Missing gluon precision")
    for key in ("verdict", "rehearsal", "repair", "fast", "complete", "risk", "rules",
                "control", "first", "forced", "timing", "run", "summary", "boxes", "triangles", "next"):
        require(gluon.get(key), "Missing gluon test status")
    for name, difference, estimate in gluon["precision"]:
        require(name and (difference or estimate), "Missing graph comparison")
        for value in (difference, estimate):
            if value is not None:
                require(isinstance(value, str) and SCIENTIFIC.fullmatch(value.removeprefix("≤"))
                        and 0 < float(value.removeprefix("≤")) < 1, "Invalid graph comparison")
    energies = set()
    for row in gluon["estimates"]:
        energy, compared, missing = row["gev"], row["compared"], row["missing"]
        require(count(energy) and energy > 0 and energy not in energies
                and SCIENTIFIC.fullmatch(row["error"]), "Invalid energy or finite-part estimate")
        energies.add(energy)
        require(count(compared) and compared <= gluon["calculated"]
                and all(count(n) for n in missing.values())
                and compared + sum(missing.values()) == gluon["total"],
                "Compared and missing gluon graphs must add up at each energy")
    sub = quark["independent"]
    require(all(count(n) for n in (quark["zero"], sub["written"], sub["remaining"]))
            and sub["written"] + sub["remaining"] + quark["zero"] == quark["total"],
            "Independent graph inventory differs")
    require(len(sub["by_group"]) == len(quark["groups"])
            and all(count(n) and n in (0, group[1]) for n, group in zip(sub["by_group"], quark["groups"]))
            and sum(sub["by_group"]) == sub["written"], "Independent group counts differ")
    sample = quark["sample"]
    energies = sample["energies"]
    require(isinstance(energies, list) and len(energies) == 8
            and all(count(n) and n > 0 for n in energies) and energies == sorted(set(energies))
            and all(count(sample[k]) for k in ("agreed", "compared", "refused"))
            and sample["agreed"] == sample["compared"] == 1696 and sample["refused"] == 0
            and quark["agree"] == quark["total"]
            and isinstance(quark.get("comparison"), list) and quark["comparison"] and all(quark["comparison"]),
            "Final comparison requires complete agreement on eight distinct events")
    second = quark.get("second", {})
    require("notice" not in quark and quark.get("verdict") == data["map"]["qqbar"]["n1"]
            and all(quark.get(k) for k in ("final_test", "scope", "limits", "next"))
            and second.get("verdict") == "Second test did not pass"
            and second.get("rounds") == "Round 1 failed. Round 2 incomplete."
            and all(second.get(k) for k in ("failure", "limits", "cause", "incomplete", "later", "coverage"))
            and isinstance(second.get("notes"), list) and second["notes"] and all(second["notes"]),
            "Missing quark verdict or limits")
    digits = data["digits"]
    require(digits.get("one_state") == "Released"
            and all(isinstance(digits.get(k), str) and digits[k].strip()
                    for k in ("one", "timing", "quark", "gluon", "poles", "audit"))
            and isinstance(digits.get("notes"), list) and digits["notes"] and all(digits["notes"]),
            "Missing digit request status or checks")
    first = quark["first"]
    require(first["state"] == "Incomplete" and all(count(n) for n in (
            first["failed"], first["judged"], first["events"]))
            and first["failed"] <= first["judged"] < first["events"], "Invalid test counts")
    stored_work = data["no_light"]
    for key in ("qqbar", "gg", "leading", "top"):
        t = stored_work[key]
        require(all(count(x) for x in t.values()) and t["total"] == t["done"] + t["open"],
                "Stored or missing counts differ")
    require(all(stored_work.get(k) for k in ("overview", "any_event", "next", "su3", "family", "cost", "method", "pilots",
                                             "gluon", "subleading", "top_plan", "audit", "software_next"))
            and all(isinstance(stored_work.get(k), list) and stored_work[k]
                    and all(isinstance(note, str) and note.strip() for note in stored_work[k])
                    for k in ("notes", "repeat", "method_notes", "gluon_notes", "top_notes")),
            "Missing method, measurements or plan for graphs without a light loop")
    validate_progress(stored_work)
    survey = stored_work["survey"]
    totals = [survey["total"], stored_work["qqbar"]["open"], stored_work["gg"]["open"]]
    groups = survey["groups"]
    require(count(survey["total"]) and isinstance(groups, list) and groups
            and all(isinstance(row, list) and len(row) == 4 and isinstance(row[0], str) and row[0].strip()
                    and all(count(n) for n in row[1:]) and 0 < row[1] <= row[2] + row[3] for row in groups)
            and len({row[0] for row in groups}) == len(groups)
            and [sum(row[i] for row in groups) for i in (1, 2, 3)] == totals,
            "Family survey must account for all families and open graphs in both channels")
    for subset in ("leading", "top"):
        require(all(stored_work[subset][k] <= stored_work["qqbar"][k]
                    for k in ("total", "done", "open")), "Invalid quark subset")
    for key, total in (("qqbar", quark["calculated"]), ("gg", gluon["calculated"]),
                       ("agreement", gluon["agree"]), ("independent", quark["independent"]["written"])):
        series = data["history"][key]
        require(series and series[max(series)] == total, "History disagrees with current counts")
        for day, n in series.items():
            require(date.fromisoformat(day) <= stamp.date(), "History in the future")
            maximum = {"qqbar": quark["total"], "independent": quark["total"] - quark["zero"]}.get(
                key, gluon["total"])
            require(count(n) and n <= maximum, "Invalid history")
    for entry in data["log"]:
        if entry.get("comparison"):
            require(entry.get("highlight") and entry.get("limits"), "Show the limits beside the comparison")
        require(count(entry.get("priority", 0)), "Invalid highlight priority")
        require(entry_time(entry) <= stamp, "Log in the future")
    return amps


def validate_progress(stored_work):
    total = stored_work["leading"]["total"]
    second_values = stored_work["second_values"]
    require(set(second_values) == {"blind", "not_blind", "integrals", "zero"}
            and all(count(n) for n in second_values.values()) and sum(second_values.values()) == total,
            "Second calculations must account for every leading-colour graph")
    graphs = stored_work["integral_graphs"]
    require(isinstance(graphs, list) and len(graphs) == second_values["integrals"]
            and all(isinstance(g, str) and re.fullmatch(r"D[1-9][0-9]*", g) for g in graphs)
            and len(set(graphs)) == len(graphs), "Integral comparisons need one unique ID per graph")
    blind = stored_work["blind_coverage"]
    require(set(blind) == {"individual", "sums_only", "pairs_only"}
            and all(count(n) for n in blind.values())
            and blind["pairs_only"] % 2 == 0 and sum(blind.values()) == second_values["blind"],
            "Count graphs checked individually, in group sums or in pairs exactly once")
    parts = stored_work["parts"]
    require(isinstance(parts, list) and len(parts) == 3
            and all(isinstance(row, list) and len(row) == 4 and count(row[1]) and row[1] > 0
                    and all(isinstance(row[i], str) and row[i].strip() for i in (0, 2, 3)) for row in parts)
            and len({row[0] for row in parts}) == len(parts)
            and sum(row[1] for row in parts) + second_values["zero"] == total,
            "Check the five parts against the leading-colour inventory and exact zeros")
    progress = stored_work["progress"]
    require(set(progress) == {"groups", "done", "finished", "numerators", "last_step", "second"}
            and all(count(n) for n in progress.values())
            and progress["groups"] > 0
            and progress["done"] <= progress["groups"]
            and progress["numerators"] <= progress["groups"]
            and progress["last_step"] <= progress["finished"] <= progress["groups"]
            and progress["second"] <= progress["finished"],
            "Check group counts and repeated steps at the two events")
    closure = stored_work["closure"]
    require(set(closure) == {"quark", "gluon"} and all(
            isinstance(row, list) and len(row) == 3 and all(count(n) for n in row)
            and row[0] <= row[1] <= row[2] and row[2] > 0 for row in closure.values()),
            "Closed groups cannot exceed the tried or available groups")


def validate_performance(perf, amps, now):
    screen(perf)
    require(perf["schema"] == "pp-tth-performance-v1", "Unknown performance format")
    require(instant(perf["measured_utc"]) <= now, "Performance date in the future")
    require(isinstance(perf["rows"], list) and perf["rows"], "Missing timing rows")
    if "quark_sample" in perf:
        sample = perf["quark_sample"]
        require(instant(sample["measured_utc"]) <= now and count(sample["points"]["count"])
                and sample["points"]["count"] > 0
                and len(sample["points"]["energy_TeV"]) == 2
                and all(number(v) for v in sample["points"]["energy_TeV"])
                and 0 < sample["points"]["energy_TeV"][0] <= sample["points"]["energy_TeV"][1],
                "Check quark package measurement date and sample")
    for row in perf["rows"]:
        require(row["id"] in TIMED and row["id"] in amps and row["channel"] in CHANNELS
                and amps[row["id"]]["state"] in ("Released", "Under test")
                and (row["setting"] in ("normal", "fine", "default")
                     or (row["id"] == "quark_nl1" and row["setting"] == "digits=16"))
                and row["call"] in ("fresh process", "loaded library"), "Unknown measurement")
        if row["id"] == "two_loop_poles" and row["channel"] == "gg":
            gluon_scope(row)
        if row["id"] == "quark_nl1" and "quark_sample" in perf:
            require(row["setting"] in ("default", "digits=16") and count(row["points"])
                    and 0 < row["points"] <= perf["quark_sample"]["points"]["count"]
                    and isinstance(row["cpu_samples_s"], list) and len(row["cpu_samples_s"]) == row["points"],
                    "Check package precision and sample size")
        require(amps[row["id"]]["channel"] in ("both", row["channel"]), "Inconsistent channel")
        times, energies = row["cpu_samples_s"], row["energies_TeV"]
        require(isinstance(times, list) and isinstance(energies, list) and len(times) == len(energies)
                and all(number(t) for t in times) and all(number(e) and e > 0 for e in energies)
                and energies == sorted(energies), "Invalid paired timing samples")
        if row["id"] == "quark_nl1" and "quark_sample" in perf:
            low, high = perf["quark_sample"]["points"]["energy_TeV"]
            require(low <= energies[0] <= energies[-1] <= high, "Quark event outside package sample")
        for k in ("points", "refused"):
            require(row[k] is None or count(row[k]), "Invalid event count")
        for k in ("cpu_s", "wall_s", "peak_ram_MB", "stated_rel_error"):
            stats = row[k] or {}
            values = [stats[q] for q in ("median", "p95", "max") if stats.get(q) is not None]
            require(all(number(v) for v in values) and values == sorted(values), "Invalid distribution")
        require(row["setup_cpu_s"] is None or number(row["setup_cpu_s"]), "Invalid setup time")


def entry_time(entry):
    return instant(entry["date"] + "T" + entry.get("time", "00:00") + "Z")


def sort_time(entry):
    # Approximate periods only affect order. Never print an invented observation time.
    slot = {"Morning": "09:00", "Afternoon": "14:00", "Evening": "19:00"}
    if entry.get("period") in slot and "time" not in entry:
        return entry_time(dict(entry, time=slot[entry["period"]]))
    return entry_time(entry)


def recent(entry, stamp):
    # Only mark a coarse observation if its whole possible interval is in the window.
    return stamp - timedelta(hours=24) < entry_time(entry) <= stamp


def scientific(value):
    base, exp = value.split('e-')
    factor = base + "×" if base != "1" else ""
    return f'<span class="pole">{factor}10<sup>−{exp}</sup></span>'


def words(text, counts=None):
    def substitute(match):
        key = match[1]
        if key in TERMS:
            return TERMS[key]
        if counts and key in counts:
            return str(counts[key])
        require(SCIENTIFIC.fullmatch(key), "Unknown math or count placeholder")
        return scientific(key)
    return re.sub(r"{([^{}]+)}", substitute, escape(text))


def badge(state):
    style = (STATES | MAP)[state]
    return f'<span class="state {style}"><b aria-hidden="true"></b>{state}</span>'


def details(title, content, cls=""):
    attr = f' class="{cls}"' if cls else ""
    return f'<details{attr}><summary>{title}</summary><div>{content}</div></details>'


def numeric(value):
    return f'<span class="num">{value}</span>'


def fmt(value):
    return f"{value:#.3g}".removesuffix(".") if value < 1000 else f"{value:,.0f}"


MISSING = '<span class="missing" aria-label="Not measured">—</span>'


def duration(t, *, tick=False):
    if t is None:
        return MISSING
    for scale, unit in [(1, "s"), (1e-3, "ms"), (1e-6, "µs"), (1e-9, "ns")]:
        if t >= scale or scale == 1e-9:
            label = f"{t / scale:,.0f}" if tick else fmt(t / scale)
            return label + " " + unit


def error(n):
    if n is None:
        return MISSING
    if not n:
        return "0"
    base, exp = f"{n:.1e}".split("e")
    return f'{base.removesuffix(".0")}×10<sup>{str(int(exp)).replace("-", "−")}</sup>'


def memory(n):
    return MISSING if n is None else fmt(n) + " MB"


def gluon_scope(row):
    # The benchmark kept its historical setting names after the API default changed.
    note = row.get("note") or ""
    require(isinstance(note, str), "Missing gluon benchmark note")
    if row["setting"] == "normal" and note.startswith("One call, all four poles"):
        return "4 HV"
    if row["setting"] == "default" and note.startswith("Option tree_poles_only:"):
        return "2 poles"
    raise ValueError("Check gluon pole scope against the one-call interface")


def measurements(data, perf):
    samples = {}
    for src in perf["rows"] if perf else []:
        # Only time the public entry point. Use the full sample over shorter machine checks.
        if src["id"] == "one_loop" and src["setting"] != "default":
            continue
        key = tuple(src[k] for k in ("id", "channel", "setting", "call"))
        if key not in samples or (src["points"] or 0) > (samples[key]["points"] or 0):
            samples[key] = src
    rows = []
    for src in samples.values():
        cpu = src["cpu_s"] or {}
        setting = "16 digits" if src["setting"] == "digits=16" else src["setting"]
        scope = None
        if src["id"] == "two_loop_poles" and src["channel"] == "gg":
            scope = gluon_scope(src)
            setting = "default"
        rows.append(dict(id=src["id"], channel=src["channel"], scope=scope,
                         call=("Loaded" if src["call"] == "loaded library" else "Fresh")
                              + ("" if setting == "default" else " · " + setting),
                         median=cpu.get("median"), p95=cpu.get("p95"), max=cpu.get("max"),
                         ram=(src["peak_ram_MB"] or {}).get("max"),
                         error=(src["stated_rel_error"] or {}).get("median"),
                         error_max=(src["stated_rel_error"] or {}).get("max"), source=src))
    # Replace the entire amplitude at once, including legacy joint calls.
    measured = {r["id"] for r in rows}
    rows.extend(dict(old, older=True) for old in data["older"] if old["id"] not in measured)
    order = {a["id"]: (a["state"] == "Under test", i) for i, a in enumerate(data["amplitudes"])}
    channels = ("both", "qqbar", "gg")
    return sorted(rows, key=lambda r: (
        order[r["id"]], channels.index(r["channel"]), r.get("scope") == "2 poles",
        r["call"].endswith(("fine", "16 digits")), r["call"].startswith("Loaded"),
    ))


def as_time(row):
    if "upper" in row:
        return f'{row["time"]}–{duration(row["upper"])}'
    return duration(row.get("median", row.get("time")))


def scale(rows):
    times = [r[k] for r in rows for k in ("time", "upper", "median", "p95", "max") if r.get(k)]
    lo = min(-6, math.floor(math.log10(min(times)))) if times else -6
    hi = max(3, math.ceil(math.log10(max(times)))) if times else 3
    return lo, hi


def plot(row, lo, hi):
    def position(value):
        return 100 * (math.log10(value) - lo) / (hi - lo)

    points = {k: position(row[k]) for k in ("time", "median", "p95", "max", "upper") if row.get(k)}
    marks = ""
    if points:
        start, end = min(points.values()), max(points.values())
        marks = f'<b class="line" style="left:{start:.4f}%;width:{end-start:.4f}%"></b>'
        for key, x in points.items():
            marks += f'<b class="{key}" style="left:{x:.4f}%"></b>'
    xs = sorted(x for k, x in points.items() if k not in ("time", "upper"))
    tight = " tight" if any(b - a < 4 for a, b in zip(xs, xs[1:])) else ""
    return f'<span class="track{tight}" aria-hidden="true">{marks}</span>'


def call_scope(rows):
    kinds = {r["call"].split(" · ")[0] for r in rows}
    lines = ["One core, momenta to result."]
    if "Fresh" in kinds:
        lines.append("Fresh calls include startup.")
    for kind in ("Loaded", "Library"):
        if kind in kinds:
            lines.append(f"{kind} calls exclude setup.")
    return " ".join(lines)


def setup_summary(groups):
    if not groups:
        return ""
    names = {"Loading of the Python module.": "Python import",
             "loading the Python module; nothing is prepared or kept for later events except quadrature rules": "Python import",
             "Reading of the fitted weights and of the stored massless bubble.": "Weights and bubble data"}
    parts = []
    combined = defaultdict(list)
    for what, values in groups.items():
        combined[names.get(what, what or "Other")].extend(values)
    for what, values in combined.items():
        low, high = min(values), max(values)
        span = duration(low) if low == high else f"{duration(low)}–{duration(high)}"
        parts.append(f"{escape(what)} {span}")
    return '<p><strong>One-time setup · CPU</strong> ' + " · ".join(parts) + '</p>'


def reading_label(row, amps):
    if row.get("scope"):
        return words(amps[row["id"]]["name"]) + " · " + {"4 HV": "all 4", "2 poles": "2 of 4"}[row["scope"]]
    return words(amps[row["id"]]["name"])


def introduction(data, rows):
    fresh = next((r for r in rows if r.get("scope") == "4 HV" and r["call"] == "Fresh"), None)
    timing = f' (median {as_time(fresh)} CPU with startup)' if fresh and fresh.get("median") else ""
    return words(data["intro"], {"pole_time": timing})


def chart(rows, amps, data):
    lo, hi = scale(rows)
    axis = "".join(f'<span style="left:{100*(p-lo)/(hi-lo):.4f}%">{duration(10**p, tick=True)}</span>'
                   for p in range(lo, hi+1))
    older = any(r.get("older") for r in rows)
    title = "CPU time" if not older else "Older measurements"
    measured = any("source" in r for r in rows)
    if older and measured:
        title = "CPU time and older measurements"
    body = ""
    internal = False
    for r in rows:
        a = amps[r["id"]]
        state = STATES[a["state"]]
        label = reading_label(r, amps)
        if state == "testing" and not internal:
            package = r.get("source", {}).get("setting") in ("default", "digits=16")
            status = "package under audit · busy server" if package else "internal use only"
            body += f'<div class="divider">Under test · {status}</div>'
            internal = True
        if measured and r.get("older"):
            label += ' <small>Older</small>'
        body += f'''<div class="reading {state}{" distribution" if r.get("p95") or r.get("max") else ""}">
          <div class="series">{label}</div><div class="channel">{CHANNELS[r["channel"]]}</div>
          <div class="mode">{escape(r["call"])}{" · default" if r.get("scope") == "4 HV" else ""}</div>{plot(r, lo, hi)}
          <div class="value"><span class="sr">{"Time" if "time" in r else "Median"} </span>{as_time(r)}</div><div class="tail"><span class="sr">P95 </span>{duration(r.get("p95"))}</div>
          <div class="tail"><span class="sr">Max </span>{duration(r.get("max"))}</div>
        </div>'''
    extra = '<span><b class="time"></b>Earlier time</span>' if any("time" in r for r in rows) else ""
    notes = []
    if older:
        notes.append("Earlier conditions varied.")
    if any(r.get("older") and r["call"] == "Fresh" for r in rows):
        notes.append("Fresh runs used 500 GeV.")
    if any(r.get("older") and r["id"] == "quark_nl1" for r in rows):
        notes.append("Quark tests use CPU time.")
    if any(r.get("scope") == "4 HV" for r in rows):
        notes.append(f'{G} · {words(amps["two_loop_poles"]["beam"])} '
                     f'<code>tree_poles_only</code> gives {TERMS["eps4"]} and {TERMS["eps3"]}.')
    samples = [f'{r["source"]["points"]} {r["source"]["setting"]}' for r in rows
               if r["id"] == "quark_nl1" and r.get("source", {}).get("points") is not None]
    if samples:
        sizes = " · ".join(dict.fromkeys(samples)).replace("digits=16", "at 16 digits")
        notes.append(f'Quark {TERMS["n1"]} · {sizes}.')
    setup = defaultdict(list)
    for r in rows:
        src = r.get("source", {})
        name = words(amps[r["id"]]["name"])
        if src.get("refused"):
            refused = src["refused"]
            total = f' of {src["points"] + refused}' if src["points"] is not None else ""
            notes.append(f'{name} · {CHANNELS[r["channel"]]} · {escape(r["call"])} refused '
                         f'{refused}{total} events.')
        if src.get("setup_cpu_s") is not None:
            setup[src["setup_what"]].append(src["setup_cpu_s"])
    preparation = setup_summary(setup)
    return f'''<figure class="chart">
      <figcaption><div><h3>Time per new point</h3><span>{title}</span></div>
        <div class="key">{badge("Released")}{badge("Under test")}{extra}
        <span><b class="median"></b>Median</span><span><b class="p95"></b>95th percentile</span>
        <span><b class="max"></b>Slowest</span></div></figcaption>
      <div class="plot" style="--steps:{hi-lo}">
        <div class="ruler"><span>Amplitude</span><span>Channel</span><span>Call</span>
          <div class="axis" aria-hidden="true">{axis}</div><span>{"Time" if extra else "Median"}</span><span>P95</span><span>Max</span></div>
        {body}
      </div>
      <div class="chartnote"><p class="verdict"><strong>Precision fix</strong> {words(data["fix"])} {words(data["beam_error"])}</p>Log scale · 10× per step.
      {" ".join(notes)}{preparation}</div>
    </figure>'''


def timing_details(rows, amps, perf):
    parts = []
    readings = []
    if perf:
        points = perf["points"]
        measured = instant(perf["measured_utc"])
        stamp = measured.strftime("%d %b %Y, %H:%M UTC")
        earlier = set()
        for row in rows:
            note = row.get("source", {}).get("note") or ""
            match = re.search(r"Measured (\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z)\.", note)
            if match:
                when = instant(match[1])
                if when.date() < measured.date():
                    earlier.add(when.strftime("%d %b"))
        if earlier:
            stamp += f' (includes earlier measurements from {", ".join(sorted(earlier))})'
        separate = perf.get("quark_sample")
        sample = ["Released calls" if separate else "Last measurement", stamp, escape(perf["machine"])]
        if points.get("count"):
            sample.append(f'{points["count"]} points')
        if points.get("energy_TeV") and None not in points["energy_TeV"]:
            sample.append("–".join(fmt(v) for v in points["energy_TeV"]) + " TeV")
        parts.append(f'<p>{" · ".join(sample)}. {escape(points["how"] or "")}</p>')
        if separate:
            qstamp = instant(separate["measured_utc"]).strftime("%d %b %Y, %H:%M UTC")
            qpoints = separate["points"]
            span = "–".join(fmt(v) for v in qpoints["energy_TeV"])
            parts.append(f'<p>Quark package · {qstamp} · {qpoints["count"]} random events at {span} TeV. '
                         'Log-uniform energy, 16 digits sampled across the range.</p>')
    for r in rows:
        src = r.get("source")
        note = []
        if src:
            wall = src["wall_s"] or {}
            if wall.get("median") is not None:
                times = " · ".join(duration(wall.get(k)) for k in ("median", "p95", "max"))
                label = reading_label(r, amps)
                readings.append(f'<tr><th scope="row">{label} · {CHANNELS[r["channel"]]} · '
                                f'{escape(r["call"])}</th><td>{src["points"] if src["points"] is not None else MISSING}</td>'
                                f'<td>{times}</td>'
                                f'<td>{duration(src["setup_cpu_s"])}</td></tr>')
            elif src["setup_cpu_s"] is not None:
                note.append(f'Setup {duration(src["setup_cpu_s"])} CPU.')
            if (src["setup_cpu_s"] is None and src["setup_what"]
                    and not src["setup_what"].lower().startswith("nothing is")):
                note.append(escape(src["setup_what"]))
        elif r.get("note") and r.get("setting") != "normal":
            note.append(escape(r["note"]))
        if note:
            parts.append(f'<p><strong>{words(amps[r["id"]]["name"])} · {CHANNELS[r["channel"]]} · '
                         f'{escape(r["call"])}</strong> {" ".join(note)}</p>')
    if readings:
        parts.append('<table class="wall"><caption>Wall time per point · median, P95, maximum. '
                     'Setup uses CPU time.</caption><thead><tr><th scope="col">Amplitude · call</th>'
                     '<th scope="col">Points</th><th scope="col">Wall time</th>'
                     '<th scope="col">Setup CPU</th></tr></thead>'
                     '<tbody>' + "".join(readings) + '</tbody></table>')
    for a in amps.values():
        if a.get("conditions") and any(r["id"] == a["id"] and "source" in r for r in rows):
            parts.append(f'<p><strong>{words(a["name"])}</strong> {words(a["conditions"])}</p>')
    return details("Measurement conditions", "".join(parts), "method") if parts else ""


def table(amps, rows):
    ram = any(r.get("ram") is not None for r in rows)
    errors = any(r.get(k) is not None for k in ("error", "error_max") for r in rows)
    headings = ["Amplitude", "State", "Channel · call", "Time"]
    if ram:
        headings.append("Peak RAM")
    if errors:
        headings.append("Stated error")
    headings.append("Check")
    head = "".join(f'<th scope="col">{h}</th>' for h in headings)
    groups, limits = [], []
    for key, a in amps.items():
        measures = [r for r in rows if r["id"] == key] or [{"channel": a["channel"]}]
        fixed = a["state"] == "Fixed points only"
        state = badge(a["state"])
        if fixed:
            state += f'<small>{escape(a["events"])}</small>'
        if a.get("limit"):
            limits.append(f'<strong>{words(a["name"])}</strong> {words(a["limit"])}')
        span = f'rowspan="{len(measures)}"'
        body = ""
        for i, r in enumerate(measures):
            body += "<tr>"
            if i == 0:
                body += (f'<th scope="rowgroup" {span}>{words(a["name"])}<small>{words(a["what"])}</small></th>'
                         f'<td {span} class="label">{state}</td>')
            channel = CHANNELS[r["channel"]]
            if r.get("call"):
                scope = f' · {r["scope"]}' if r.get("scope") else ""
                channel += f' <span>· {escape(r["call"]).lower()}{scope}</span>'
            body += f'<td class="which">{channel}</td>'
            metrics = [("Time", "n/a" if fixed else as_time(r))]
            if ram:
                metrics.append(("Peak RAM", memory(r.get("ram"))))
            if errors:
                stated = numeric(error(r.get("error")))
                if r.get("error") is None:
                    stated = MISSING
                if r.get("error_max") is not None:
                    stated += f' <span class="worst">max {error(r["error_max"])}</span>'
                metrics.append(("Stated error", stated))
            for title, value in metrics:
                empty = " empty" if value in (MISSING, "n/a") else ""
                body += f'<td class="metric{empty}" data-label="{title}">{value}</td>'
            if i == 0:
                body += f'<td class="check" {span}>{words(a["check"])}</td>'
            body += "</tr>"
        groups.append(f'<tbody>{body}</tbody>')
    notes = []
    if not ram:
        notes.append("Peak memory unmeasured.")
    if errors:
        notes.append("Stated errors are relative estimates (median and maximum), not bounds.")
    return f'''<div class="subheading"><h3>Named amplitudes</h3><a href="#call">How to call <span aria-hidden="true">↓</span></a></div>
      <table class="amplitudes" aria-label="Named amplitudes, performance on one core and checks">
        <thead><tr>{head}</tr></thead>{"".join(groups)}</table>
      <p class="limits">{" &nbsp; ".join(limits)}</p><p class="footnote">{" ".join(notes)}</p>'''


def calls(d):
    return f'''<div id="call" class="calls">
      <div><h3>Python · digits on request {badge(d["one_state"])}</h3>
      <p>{words(d["one"])} Use decimal strings for momenta.</p>
      <pre><code>import pp_tth
v = pp_tth.full_virtual("gg", momenta,
    "173.3", 125, "30625",
    last_epsilon_power=2,
    digits=30)["digits"]</code></pre>
      <p>{words(d["timing"])} Slower near edges.</p>
      <p>Numerical convergence only, no proof of the formulas. If short, see <code>reached_digits</code> (CLI exit 4).
      <a href="{REPO}/blob/main/oneloop_live/README.md#a-chosen-number-of-correct-digits">Precision limits ↗</a></p></div>
      <div><h3>All four HV poles in gg</h3>
      <pre><code>poles = pp_tth.full_gluon_poles(
    momenta, 173.3, 125, 173.3**2)</code></pre>
      <p>Includes its own one-loop input. Two highest poles only · <code>tree_poles_only=True</code>.
      <a href="{REPO}#all-gluon-poles-in-one-call">Pole conventions ↗</a></p>
      <p><code>python -m pip install ./python</code> from the checkout. Five four-vectors in GeV (beams, top, antitop, Higgs), μ<sup>2</sup> in GeV<sup>2</sup>. For <code>"qqbar"</code> put the quark first.
      One refused event stops the whole batch in either call.</p>
      <p>Without <code>digits</code>, full virtual is unchanged. One loop · 1/(16π²), unit vertex couplings, no initial-state average.
      <a href="{REPO}#full-virtual-at-any-event">One-loop conventions ↗</a></p></div>
    </div>'''


def coverage(data):
    head = "".join(f'<th scope="col">{TERMS[k]} <span>{title}</span></th>'
                   for k, title in (("n2", "Two light loops"), ("n1", "One light loop"), ("n0", "No light loops")))
    body = ""
    for ch in ("qqbar", "gg"):
        counts = data["no_light"][ch]
        cells = "".join(f'<td>{badge(data["map"][ch][key])}</td>' for key in ("n2", "n1"))
        cells += (f'<td>{badge(data["map"][ch]["n0"])}'
                  f'<span class="inventory">{counts["done"]:,} of {counts["total"]:,} released</span></td>')
        body += f'<tr><th scope="row">{CHANNELS[ch]} <span>→ {FINAL}</span></th>{cells}</tr>'

    return f'''<table class="map" aria-label="Finite two-loop coverage">
    <thead><tr><th scope="col">Finite terms</th>{head}</tr></thead><tbody>{body}</tbody></table>'''


def stage(label, value, total):
    quiet = " quiet" if value == total else ""
    bar = f'<progress aria-label="{label}" max="{total}" value="{value}"></progress>'
    value = f'{value} <span>/ {total}</span>'
    return f'<div class="stage{quiet}"><span>{label}</span><strong>{value}</strong>{bar}</div>'


def group_table(title, w):
    # When all groups agree, one column carries all three identical counts.
    complete = w["agree"] == w["total"]
    if complete and "independent" not in w:
        counts = "".join(f'<div><dt>{escape(name)}</dt><dd>{total}</dd></div>'
                         for name, total, _, _ in w["groups"])
        return f'<dl class="breakdown" aria-label="{title} graph groups">{counts}</dl>'
    columns = ["Graph group", "Graphs"] if complete else ["Graph group", "Total", "Calculated", "Agree"]
    if "independent" in w:
        columns.append("Independent")
    head = "".join(f'<th scope="col">{label}</th>' for label in columns)
    rows = ""
    for i, (name, total, done, agree) in enumerate(w["groups"]):
        counts = [total] if complete else [total, done, agree]
        if "independent" in w:
            counts.append(w["independent"]["by_group"][i])
        cells = "".join(f"<td>{n}</td>" for n in counts)
        rows += f'<tr><th scope="row">{escape(name)}</th>{cells}</tr>'
    return (f'<table class="groups" aria-label="{title} graph groups">'
            f'<thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table>')


def precision_table(w):
    rows = ""
    unavailable = '<span class="missing" aria-label="No number reported">—</span>'

    def value_cell(value):
        if not value:
            return unavailable
        return ("≤" if value.startswith("≤") else "") + scientific(value.removeprefix("≤"))

    for name, difference, estimate in w["precision"]:
        rows += (f'<tr><th scope="row">{escape(name)}</th><td>{value_cell(difference)}</td>'
                 f'<td>{value_cell(estimate)}</td></tr>')
    return f'''<table class="groups precision">
      <caption>Relative to each graph’s largest coefficient. {words(w["agreement_scope"])}</caption>
      <thead><tr><th scope="col">Graphs</th><th scope="col">Largest difference</th>
      <th scope="col">Largest stated error</th></tr></thead>
      <tbody>{rows}</tbody></table><p class="stage-note">{words(w["exception"])}</p>'''


def energy_checks(w):
    head, compared, errors = [], [], []
    for row in w["estimates"]:
        energy = f'{row["gev"]:,}'
        head.append(f'<th scope="col">{energy}</th>')
        compared.append(f'<td>{row["compared"]}</td>')
        errors.append(f'<td>{scientific(row["error"])}</td>')
    counts = ""
    if any(r["compared"] != w["total"] for r in w["estimates"]):
        counts = f'<tr><th scope="row">Graphs compared / {w["total"]}</th>{"".join(compared)}</tr>'
    return f'''<table class="groups energies" aria-label="Stated error of the finite sum by energy">
      <thead><tr><th scope="col">Energy (GeV)</th>{"".join(head)}</tr></thead>
      <tbody>{counts}
      <tr><th scope="row">Finite sum error</th>{"".join(errors)}</tr></tbody>
      </table><p class="error-label">{words(w["errors"])}</p>'''


def quark_counts(w):
    sample = w["sample"]
    return dict(results=f'{sample["agreed"]:,}', events=len(sample["energies"]),
                total=w["total"], groups=len(w["groups"]))


def work_card(ch, w):
    quark = ch == "qqbar"
    title = "Quark annihilation" if quark else "Gluon fusion"
    if quark:
        first, sub = w["first"], w["independent"]
        failed = "none failed" if first["failed"] == 0 else f'{first["failed"]} failed'
        second = w["second"]
        sample = w["sample"]
        counts = quark_counts(w)
        covered = sum(n > 0 for n in sub["by_group"])
        overview = (f'<p><strong>{words(w["final_test"], counts)}</strong> No refusals.</p>'
                    f'<p>“Independent” · one program, {covered} groups, {sub["written"]} of {w["total"] - w["zero"]} nonzero graphs. '
                    f'Separate programs cover {len(w["groups"]) - covered} groups '
                    f'({sub["remaining"]} nonzero and {w["zero"]} zeros).</p>'
                    f'<p>{words(w["limits"])}</p><p>{words(w["scope"])}</p>')
        energies = ", ".join(str(n) for n in sample["energies"])
        more = (f'<p><strong>New events</strong> √s = {energies} GeV. '
                f'{sample["agreed"]:,} of {sample["compared"]:,} values agree.</p>')
        more += "".join(f'<p>{words(text, counts)}</p>' for text in w["comparison"])
        more += (f'<p><strong>{escape(second["verdict"])}</strong> {escape(second["rounds"])}</p>'
                 f'<p>{words(second["failure"])} {words(second["limits"])} {words(second["cause"])}</p>'
                 f'<p>{words(second["incomplete"])}</p>'
                 f'<p>{words(second["later"])} {words(second["coverage"])}</p>')
        more += "".join(f'<p>{words(text)}</p>' for text in second["notes"])
        more += (f'<p><strong>First test</strong> {escape(first["state"])} · '
                 f'{first["judged"]} of {first["events"]} judged to 3 T, {failed}. '
                 f'{first["events"] - first["judged"]} lacked precise references.</p>')
        more += group_table(title, w) + f'<p>{words(w["published"])}</p>'
        caption = "Test limits and graph groups"
    else:
        if w["agree"] == w["total"] and all(r["compared"] == w["total"] for r in w["estimates"]):
            stages = stage(f'Calculated twice at {len(w["estimates"])} known energies', w["calculated"], w["total"])
        else:
            stages = stage("Calculated", w["calculated"], w["total"])
            stages += stage("Second calculation agrees", w["agree"], w["total"])
        control = words(w["control"], {"total": w["total"]})
        overview = (f'<p><strong>{escape(w["verdict"])}.</strong> {control}</p>'
                    f'<p>{words(w["run"])}</p><p><strong>First calculation</strong> {words(w["first"], w["path_checks"])}</p>')
        note = f'Of {w["listed"]} listed graphs, {w["excluded"]} vanish or belong to external legs.'
        caption = "Graph checks and test rules"
        checks = ("timing", "forced", "rehearsal", "repair", "fast", "rules", "risk", "boxes", "triangles", "complete", "summary")
        more = stages + "".join(f'<p>{words(w[key])}</p>' for key in checks)
        more += energy_checks(w) + precision_table(w)
        more += group_table(title, w) + f'<p>{note}</p>'
    more += "".join(f'<p>{words(text)}</p>' for text in w["notes"])
    return f'''<article class="work" id="{ch}">
        <h3>{title} <span>{CHANNELS[ch]} · {TERMS["n1"]}</span></h3>
        <div class="explain">{overview}
        <p><strong>{"Package" if quark else "Next"}</strong> {words(w["next"])}</p></div>
        {details(caption, more)}
    </article>'''


def precision_plan(d):
    labels = (("quark", Q + " · " + TERMS["n1"]),
              ("poles", G + " · two-loop poles"), ("gluon", G + " · finite " + TERMS["n1"]))
    rows = "".join(f'<p><strong>{label}</strong> {words(d[key])}</p>' for key, label in labels)
    more = "".join(f'<p>{words(text)}</p>' for text in [d["audit"], *d["notes"]])
    return f'''<article class="digits"><h3>Two-loop precision</h3>
        <div class="explain">{rows}</div>
        {details("Trial runs and precision limits", more)}</article>'''


def leading_table(d):
    counts = d["progress"]
    rows = "".join(f'<tr><th scope="row">{words(label, counts)}</th><td>{size}</td>'
                   f'<td>{words(first, counts)}</td><td>{words(second, counts)}</td></tr>'
                   for label, size, first, second in d["parts"])
    return f'''<table class="parts" aria-label="Leading colour by part and event">
      <thead><tr><th scope="col">Part</th><th scope="col">Graphs</th>
      <th scope="col">500 GeV</th><th scope="col">693.2 GeV</th></tr></thead>
      <tbody>{rows}</tbody></table>'''


def stored(d, tools):
    counts = d["leading"] | d["second_values"] | d["blind_coverage"]
    q, g = d["closure"]["quark"], d["closure"]["gluon"]
    survey = d["survey"]
    rows = "".join(f'<tr><th scope="row">{escape(label)}</th><td>{families}</td><td>{quarks:,}</td>'
                   f'<td>{gluons:,}</td></tr>' for label, families, quarks, gluons in survey["groups"])
    tool_text = ""
    for name, text in tools:
        link = f' <a href="{RUSTRED}">Pull request 53 ↗</a>' if name == "RustRed" else ""
        tool_text += f'<p><strong>{escape(name)}</strong> {words(text)}{link}</p>'
    tool_text += f'<p><strong>Next</strong> {words(d["software_next"])}</p>'
    progress = d["progress"]
    stages = {k: progress[k] for k in ("numerators", "last_step", "groups")}
    leading = f'<p><strong>Method audit</strong> {words(d["audit"])}</p>'
    if counts["integrals"]:
        graphs = ", ".join(d["integral_graphs"])
        leading += (f'<p>500 GeV · {escape(graphs)} had all finite-part integrals recalculated '
                    'with the same numerators and reduction.</p>')
    leading += "".join(f'<p>{words(text, stages)}</p>' for text in d["repeat"])
    leading += "".join(f'<p>{words(text, counts)}</p>' for text in d["notes"])
    cost = words(d["cost"], {"open": format(d["gg"]["open"], ",")})
    method = f'<p>{cost}</p>'
    method += "".join(f'<p>{words(text)}</p>' for text in [*d["method_notes"], *d["gluon_notes"]])
    top = "".join(f'<p>{words(text, d["top"])}</p>' for text in d["top_notes"])
    return f'''<div class="stored">
      <div><h3>No light loops <span>Quark · leading colour</span></h3>
      <p>{words(d["overview"], counts)}</p><p>{words(d["method"])}</p>
      <p><strong>Any event</strong> {words(d["any_event"])}</p>
      {leading_table(d)}
      <p><strong>500 GeV · our count, unaudited</strong> {counts["total"] - counts["zero"]} nonzero calculated twice + {counts["zero"]} exact zeros.
      Blind repeats cover {counts["blind"]} of {counts["total"]} · {counts["individual"]} individually,
      {counts["sums_only"]} in group sums only, {counts["pairs_only"]} in pairs only (ghost + gluon loop).
      {counts["not_blind"]} recalculated but not blind, {counts["integrals"]} with only integrals repeated.</p>
      <p>{words(d["next"])}</p>
      {details("Assembly and second values", leading)}</div>
      <div><h3>Open graphs <span>All colours · no light loops</span></h3>
      <p><strong>Still open, all colours</strong> {d["qqbar"]["open"]:,} quark and {d["gg"]["open"]:,} gluon graphs in {survey["total"]} integral families.</p>
      <p><strong>Quark</strong> {q[0]} of {q[2]} integral groups close.</p>
      <p><strong>Gluon</strong> {g[1]} of {g[2]} further families tried, {g[0]} close, {g[2] - g[1]} untried.</p>
      <p>{words(d["su3"])}</p>
      <p><strong>Gluon pilot</strong> {words(d["gluon"])}</p>
      <p><strong>One top loop</strong> {words(d["top_plan"], d["top"])}</p>
      <details><summary>Method, gluon and top-loop checks</summary><div>
      <p>{words(d["subleading"])}</p>
      <p><strong>Non-planar quark</strong> {words(d["pilots"])}</p>
      <p>{words(d["family"])}</p>{method}{top}
      <table class="survey" aria-label="Integral families and open graphs">
      <caption>Earlier family survey · counts only</caption>
      <thead><tr><th scope="col">What is needed</th><th scope="col">Families</th>
      <th scope="col">Quark</th><th scope="col">Gluon</th></tr></thead><tbody>{rows}</tbody>
      <tfoot><tr><th scope="row">Total</th><td>{survey["total"]:,}</td><td>{d["qqbar"]["open"]:,}</td>
      <td>{d["gg"]["open"]:,}</td></tr></tfoot></table></div></details>
      {details("Software updates", tool_text)}</div>
    </div>'''


def history(data):
    series = data["history"]
    days = sorted(set().union(*series.values()))[-7:]
    header = "".join(f'<th scope="col">{date.fromisoformat(day).strftime("%d")} <span class="month">{date.fromisoformat(day).strftime("%b")}</span></th>' for day in days)
    rows = ""
    for key, name in (("qqbar", Q + " calculated"), ("gg", G + " calculated"), ("agreement", G + " agree (known)"),
                      ("independent", Q + " independent")):
        w = data["work"]["qqbar" if key in ("qqbar", "independent") else "gg"]
        total = w["total"] - (w["zero"] if key == "independent" else 0)
        cells = ""
        for day in days:
            n = series[key].get(day)
            if n is None:
                cells += '<td>—</td>'
            else:
                cells += f'<td>{n}<span><b style="width:{100*n/total:.3f}%"></b></span></td>'
        rows += f'<tr><th scope="row">{name} <span>/ {total}</span></th>{cells}</tr>'
    return f'''<div class="daily"><h3>Graphs by day <span>{TERMS["n1"]}</span></h3>
      <table class="history"><thead><tr><th scope="col">Stage</th>{header}</tr></thead><tbody>{rows}</tbody></table></div>'''


def highlights(data, stamp):
    events = sorted((e for e in data["log"] if recent(e, stamp)), key=sort_time, reverse=True)
    chosen = sorted((e for e in events if e.get("highlight")), key=lambda e: e.get("priority", 100))
    return (chosen or events)[:3]


def logbook(data, stamp):
    events = sorted(data["log"], key=sort_time, reverse=True)
    visible = [e for e in events if recent(e, stamp)][:5]
    current, older = defaultdict(list), defaultdict(list)
    for e in events:
        if e in visible:
            current[e["date"]].append(e)
            visible.remove(e)
        else:
            older[e["date"]].append(e)

    def timeline(days):
        content = ""
        for day, entries in days.items():
            when = date.fromisoformat(day)
            entry = entries[0]
            if (len(entries) == 1 and when.year == stamp.year and not entry.get("time")
                    and not entry.get("period") and not recent(entry, stamp)):
                content += (f'<p class="past"><time datetime="{day}">{when.strftime("%d %b")}</time>'
                            f'<span>{words(entry["text"])}</span></p>')
                continue
            items = ""
            for e in entries:
                clock = e.get("time") or e.get("period", "")
                mark = '<span class="new" role="img" aria-label="Last 24 hours"></span>' if recent(e, stamp) else ""
                items += f'<li><time>{escape(clock)}</time><span>{words(e["text"])}</span>{mark}</li>'
            content += f'<div class="day"><h4>{when.strftime("%d %b %Y")}</h4><ul>{items}</ul></div>'
        return content

    return f'''<div class="log" id="log"><div><h3>Daily log <span>UTC</span><span class="legend"><b class="new"></b> Last 24 hours</span></h3>
      {timeline(current)}</div>{details("Other entries", timeline(older)) if older else ""}</div>'''


def latest(data, stamp):
    counts = quark_counts(data["work"]["qqbar"])
    lines = ""
    for e in highlights(data, stamp):
        limits = f'<span class="scope">{words(e["limits"])}</span>' if e.get("limits") else ""
        lines += f'<li>{words(e.get("highlight", e["text"]), counts)}{limits}</li>'
    return f'''<aside><a href="#log">Last 24 hours <span aria-hidden="true">↘</span></a>
    <ul>{lines or "<li>No changes recorded in this update.</li>"}</ul></aside>'''


def render(data, perf=None, now=None):
    now = now or datetime.now(UTC)
    amps = validate(data, now)
    if perf is not None:
        validate_performance(perf, amps, now)
    rows = measurements(data, perf)
    stamp = instant(data["as_of"])
    return f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light dark">
<meta name="referrer" content="no-referrer">
<meta name="robots" content="noindex, nofollow">
<title>pp → tt̄H · QCD amplitudes</title>
<link rel="icon" href="data:,">
<link rel="stylesheet" href="dashboard.css">
<script src="dashboard.js"></script>
</head>
<body id="top">
<a class="skip" href="#works">Skip to results</a>
<header>
  <div class="nav">
    <a class="brand" href="{REPO}" aria-label="pp_tth repository">
      <svg viewBox="0 0 42 36" aria-hidden="true"><path d="M2 5 19 18 2 31M36 2 19 18 36 34M19 18H40"/>
      <circle cx="19" cy="18" r="4"/></svg>pp_tth</a>
    <nav aria-label="Report"><a href="#works">What works today</a><a href="#underway">What is under way</a><a href="#log">Daily log</a></nav>
    <button type="button" id="theme" hidden aria-label="Dark mode" aria-pressed="false">
      <svg viewBox="0 0 24 24" class="moon" aria-hidden="true"><path d="M20.5 14A9 9 0 0 1 10 3.5 9 9 0 1 0 20.5 14Z"/></svg>
      <svg viewBox="0 0 24 24" class="sun" aria-hidden="true"><circle cx="12" cy="12" r="4"/>
      <path d="M12 1v3m0 16v3M1 12h3m16 0h3M4 4l2 2m12 12 2 2M4 20l2-2M18 6l2-2"/></svg>
    </button>
  </div>
  <div class="intro">
    <div><div class="stamp">Updated <time id="as-of" datetime="{data["as_of"]}">{stamp.strftime("%d %b %Y · %H:%M UTC")}</time>
    <span id="stale" hidden>Over 36 hours old</span></div>
    <h1><span aria-label="proton proton to top antitop Higgs"><i>pp</i> <em>→</em> {FINAL}</span> QCD amplitudes</h1>
    <p>{introduction(data, rows)}</p></div>
    {latest(data, stamp)}
  </div>
</header>
<main>
  <section id="works">
    <div class="works-heading"><h2>What works today</h2><p>{call_scope(rows)}</p></div>
    {chart(rows, amps, data)}
    {timing_details(rows, amps, perf)}
    {table(amps, rows)}
    <p class="notation">{NL} counts five light flavours, {NH} closed top loops. {TERMS["n1"]} includes {TERMS["mixed"]}.
    Threshold <i>T</i> = 2<i>m</i><sub>t</sub> + <i>m</i><sub>H</sub> = 471.6 GeV (173.3 GeV top, 125 GeV Higgs).</p>
    {calls(data["digits"])}
  </section>
  <section id="underway">
    <h2>What is under way</h2>
    {coverage(data)}
    <div class="pair">
      {work_card("qqbar", data["work"]["qqbar"])}
      {work_card("gg", data["work"]["gg"])}
      {precision_plan(data["digits"])}
    </div>
    {stored(data["no_light"], data["tools"])}
    <div class="diary">{history(data)}{logbook(data, stamp)}</div>
  </section>
</main>
<footer><a href="{ARCHIVE}">Earlier full record ↗</a><a href="#top">Back to top ↑</a></footer>
</body>
</html>
'''


def read_inputs():
    data = json.loads((ROOT / "status.json").read_text(encoding="utf-8"))
    path = ROOT / "performance.json"
    return data, json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


if __name__ == "__main__":
    try:
        html = render(*read_inputs())
    except (KeyError, ValueError, TypeError, AttributeError) as exc:
        raise SystemExit(f"Cannot build dashboard: {exc}") from exc
    (ROOT / "index.html").write_text(html, encoding="utf-8")
