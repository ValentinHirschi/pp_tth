"""Build the static pp_tth report. Only the JSON files of this folder and the results folder can change its content."""
from collections import defaultdict
from datetime import date, datetime, timedelta, timezone
from decimal import Decimal, ROUND_CEILING
from getpass import getuser
from hashlib import sha256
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
MAP = {"Released": "released", "In audit": "testing", "INCOMPLETE": "testing", "500 GeV only": "fixed", "Unreleased": "fixed"}
TIMED = {"born_poles", "one_loop", "two_light", "two_loop_poles", "quark_nl1"}
Q = '<i>q</i> <i class="bar" aria-label="antiquark">q</i>'
G = '<i>gg</i>'
CHANNELS = {"qqbar": Q, "gg": G, "both": "Both"}
NL = '<i>n</i><sub>l</sub>'
NH = '<i>n</i><sub>h</sub>'
TERMS = {f"n{p}": f"{NL}<sup>{p}</sup>" for p in range(3)}
TERMS.update(nl=NL, digits='<code>digits</code>', CF='<i>C</i><sub>F</sub>', CA='<i>C</i><sub>A</sub>', d33='<i>d</i><sub>33</sub>',
             mixed=NL + NH, h2=NH + "<sup>2</sup>", qq=Q, gg=G, mt="<i>m</i><sub>t</sub>",
             N4="<i>N</i><sup>4</sup>", N5="<i>N</i><sup>5</sup>",
             N2="<i>N</i><sup>2</sup>", Nnl="<i>N</i>" + NL, pz="<i>p</i><sub>z</sub>", pt="<i>p</i><sub>T</sub>",
             path_difference="2<sup>−60.6</sup>", path_limit="2<sup>−60</sup>",
             N3="<i>N</i><sup>3</sup>", N1="<i>N</i><sup>1</sup>", Nm1="<i>N</i><sup>−1</sup>",
             N0="<i>N</i><sup>0</sup>", Nm2="<i>N</i><sup>−2</sup>",
             eps1='<span class="pole">1/ε</span>',
             eps4='<span class="pole">1/ε<sup>4</sup></span>',
             eps2='<span class="pole">1/ε<sup>2</sup></span>',
             eps3='<span class="pole">1/ε<sup>3</sup></span>')
TERMS.update({name: f"<code>{name}</code>" for name in ("source_digits", "warm_digits", "oneloop-live", "points",
                                                        "anchor", "quark-nl1", "--digits")})
SCIENTIFIC = re.compile(r"[1-9](?:\.\d+)?e-\d+")
FINAL = '<i>t</i> <i class="bar top" aria-label="antitop">t</i> <i>H</i>'
TERMS.update(final=FINAL, gluon_process=f'<span class="process">{G} → {FINAL}</span>', process=f'<span class="process">{Q} → {FINAL}</span>',
             stt='<i>s</i><sub><i>t</i><i class="bar top" aria-label="antitop">t</i></sub>',
             mh="<i>m</i><sub>H</sub>")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def instant(value):
    require(re.fullmatch(r"\d{4}-\d{2}-\d{2}T(?:[01]\d|2[0-3]):[0-5]\d(:[0-5]\d(\.\d+)?)?Z", value),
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
# One weak point of the gluon number uses a word that is refused everywhere else.
OPEN_STARTS = "If their open start integrals (start values without another calculation) are as good as the confirmed ones (start values that agree with another calculation),"
# One sentence on the limit of the change uses a word of our files, one on the direct program a word that is refused everywhere else.
SEALED_LIMIT = "A limit for the change was formed from the stated errors and sealed before the opening; the change is inside it."
# Two sentences that always stand with the finite quark part of the near event, word for word. The first uses the same word of our files.
QUARK_WORDS = ("“Three of six groups failed the blind check at this event; a prediction from the threshold, sealed before its author knew which, fits; a half-way event shows a smooth change.”",
               "“Calculated once at this event. The poles are the test. The integrals were carried to this event from the first event by differential equations, so an error common to both events is not seen here.”")
# The only form in which the page says that the third blind test of the gluons with one light-quark loop passed: with what was compared, and where.
THIRD_PASS = re.compile(r"\bthird blind test passed for the bare sum at one event\b", re.I)
# The same for the blind test of the symmetry factors: with the number of graphs.
FACTOR_PASS = re.compile(r"\bblind test of symmetry factors passed for three graphs\b|\bSymmetry factor of gluon graphs, blind: passed for three graphs\b", re.I)
# The blind test of the same part after renormalisation: only with "at one event".
LIGHT_PASS = re.compile(r"\bbare and renormalised sums passed a blind test at one event\b|\bfinite sum after renormalisation passed a blind test at one event\b", re.I)
# The random sample of forty gluon graphs: only with its number and "at one event".
SAMPLE_PASS = re.compile(r"blind test of forty gluon graphs passed at one event\b", re.I)
# The eight chosen gluon graphs at 693 GeV: only with their number and the energy.
EIGHT_PASS = re.compile(r"blind test of eight gluon graphs passed at 693 GeV\b", re.I)
# The six gluon graphs at 600 GeV: only with their number and the energy.
SIX_PASS = re.compile(r"blind test of six gluon graphs passed at 600 GeV\b", re.I)
# The blind test of 117 quark graphs: "passed" only in one sentence with the run that failed before, and why.
QUARK_PASS = re.compile(r"failed on the first run, because the other session had written its numbers with too few digits; passed on the second run with the same numbers written out in full\b", re.I)
# The ten gluon graphs with symmetry factors 4 and 6: only with their number and "at one event".
RARE_PASS = re.compile(r"blind test of ten gluon graphs with symmetry factors 4 and 6 passed at one event\b", re.I)
# One sentence on the third test uses the word of our files too, in its card only.
THIRD_TEST = "Our side and the rules for pass and fail were sealed before it began."
LOST_TERMS = ("One integral had disagreed by 1.5 parts in 10¹¹, more than its stated error (31 December, 11:39 UTC). The cause was found in the direct program: it lost small terms when it added up to 230 million of them. "
              "59 integrals were made again with a repaired sum, and each was compared once more by a rule written before. The offset is gone, and this integral now agrees to 2 parts in 10¹³. The direct result for it still has too few digits to count as a full test. "
              "17 of the 59 repaired values moved by more than their earlier stated error, so the errors stated by the direct program had been too small.")
# The finite sum of the quarks at the second event: an entry in the log. "Passed" stands for the checks of this sum only.
NEWS_PASS = "All checks passed; some numbers changed too little to be judged (details). The estimated error is {1.2e-11} GeV⁻², below the goal of {6e-10}."
# The newest results, word for word: at most 175 words. What a good comparison does not test stands beside it, and a failed blind check as openly.
NEWS = [
    "Three of 27 published quark numbers lie beyond three quoted errors: one known exactly, one recalculated blind, both matching ours; one unexplained.",
    "Blind test of six gluon graphs passed at 600 GeV; eight chosen agreed at 693 GeV.",
    "Blind test of forty gluon graphs passed at one event, excluding more than about 7 per cent of faulty graphs (95 per cent confidence), for faults visible there at this accuracy.",
    "Blind test of 117 quark graphs at one event: failed on the first run, because the other session had written its numbers with too few digits; passed on the second run with the same numbers written out in full (8 failed at first; one undecided). All these blind tests: bare graphs, no proof for sums.",
    "Complete two-loop result at six events, provisional: no cross section. Most finite parts without light-quark loops calculated once; no integral group calculated directly at 600 GeV. All share start values: a common error stays hidden.",
    "Near event: blind checks FAILED in 3 of 12 gluon, 3 of 6 quark groups (details)."]
OVERCLAIM = re.compile(r"\b(?:prov(?:en|ed)|certifi(?:ed|cation)|validat(?:ed|ion)|confirmed|guaranteed|repaired|solved)\b", re.I)


UNFINISHED = re.compile(
    r"\b(?:incomplete|not\s+yet|untested|tbd|none|n/a|pending|unknown|not checked|missing|"
    r"unchecked|failed|no check|unverified)\b", re.I)


def screen(data):
    login = getuser()
    for value in strings(data):
        line = unicodedata.normalize("NFKC", value)
        require(not PRIVATE.search(line) and not re.search(r"\b" + re.escape(login) + r"\b", line, re.I)
                and line.isprintable(), "Private or unsafe input")
        # A fault that passed both checks went undetected. Keep screening all other uses.
        if isinstance(data, dict) and isinstance(data.get("no_light"), dict) and value == data["no_light"].get("dry_run"):
            line = line.replace("Both checks also passed faults that preserve the total,", "", 1)
        # The frozen second verdict explicitly denies a bound.
        if ("The allowances are not proven bounds." in line and isinstance(data, dict)
                and value in data.get("work", {}).get("gg", {}).get("verdict_lines", [])):
            line = line.replace("The allowances are not proven bounds.", "", 1)
        for sentence in (OPEN_STARTS, LOST_TERMS, NEWS_PASS):
            line = line.replace(unicodedata.normalize("NFKC", sentence), "", 1)
        line = SIX_PASS.sub("", EIGHT_PASS.sub("", RARE_PASS.sub("", QUARK_PASS.sub("", SAMPLE_PASS.sub("", LIGHT_PASS.sub("", FACTOR_PASS.sub("", THIRD_PASS.sub("", line))))))))
        require(not OVERCLAIM.search(line) and not re.search(r"(?<!\bnot )\bpassed\b", line, re.I),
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


def validate_updates(data, stamp):
    require(type(data.get("quark_released")) is bool, "Choose the quark release explicitly")
    release = data["release"]
    fields = ("inputs", "convention", "digits", "limits", "sample", "review", "untested", "separate", "beam", "patch", "patch_tests")
    require(all(isinstance(release.get(k), str) and release[k].strip() for k in fields),
            "Quark release needs scope, checks and limits")
    checks = release.get("checks")
    require(isinstance(checks, list) and len(checks) == 3
            and all(isinstance(item, str) for item in checks)
            and all(x in checks[0] for x in ("{results}", "{1e-6}"))
            and all(x in (data["work"]["qqbar"].get("differences") or "") for x in ("{2e-10}", "{6e-12}"))
            and "incomplete" in checks[1] and "failed" in checks[2] and "{7e-13}" in checks[2]
            and "does not explain" in checks[2], "Keep all three quark tests together")

    def observation(time):
        pattern = r"[0-2]\d:[0-5]\d"
        require(isinstance(time, str) and re.fullmatch(pattern, time), "Check UTC observation time")
        when = instant(f"2026-12-24T{time}Z")
        require(when <= stamp, "Observation in the future")
        return when

    if release["time"] is not None:
        observation(release["time"])
    commit = release["commit"]
    require(commit is None or isinstance(commit, str) and re.fullmatch("[0-9a-f]{7,12}", commit),
            "Use a short public release commit")
    test = data["gluon_test"]
    counts = ("events", "met", "tighter", "untested", "refused", "failed", "different", "numbers", "imprecise")
    require(isinstance(test, dict) and set(test) == {"verdict", "time", "follow_up", "comparison_time", "cause_time", *counts}
            and test["verdict"] == "FAIL" and test["time"] == "20:42"
            and all(count(test[k]) for k in counts)
            and test["met"] + test["untested"] + test["failed"] == test["events"]
            and [test[k] for k in counts] == [8, 6, 5, 1, 6, 1, 4, 5, 2],
            "Keep the blind gluon verdict and event counts intact")
    require(observation(test["time"]) < observation(test["follow_up"]) < observation(test["comparison_time"])
            < observation(test["cause_time"])
            and test["cause_time"] == "22:08"
            and "{follow_up}" in (data["work"]["gg"].get("late_check") or ""),
            "Keep the late check separate from the verdict")

    d = data["no_light"]
    a = d["all_colours"]
    require(isinstance(a, dict) and isinstance(a.get("date"), str) and isinstance(a.get("time"), str)
            and re.fullmatch(r"\d{2}:\d{2}", a["time"])
            and instant("2026-12-25T05:15Z") <= entry_time(a) <= stamp, "Check first-value observation time")
    checks = d.get("checks")
    fields = {"graphs", "individual", "paired", "grouped", "reruns", "missing", "unknown", "ratio", "signs"}
    require(isinstance(checks, dict) and set(checks) == {"date", "time", *fields}
            and isinstance(checks["date"], str) and isinstance(checks["time"], str)
            and re.fullmatch(r"\d{2}:\d{2}", checks["time"])
            and instant("2026-12-25T13:08Z") <= entry_time(checks) <= stamp
            and all(count(checks[k]) for k in fields)
            and checks["unknown"] + checks["ratio"] <= checks["graphs"]
            and checks["signs"] <= checks["paired"] and checks["signs"] % 2 == 0
            and checks["graphs"] == checks["individual"] + checks["paired"] + checks["grouped"]
            and checks["paired"] % 2 == 0, "Check the second-value inventory and comparison types")
    repeats = d.get("repeats")
    require(isinstance(repeats, dict) and set(repeats) == {"graphs", "agreeing", "accuracy"}
            and isinstance(repeats["accuracy"], str) and SCIENTIFIC.fullmatch(repeats["accuracy"])
            and count(repeats["graphs"]) and 109 <= repeats["graphs"] <= checks["graphs"]
            and count(repeats["agreeing"]) and repeats["agreeing"] + 1 == repeats["graphs"],
            "Blind repeats must be second calculations, with D382 reported separately")
    observation(d.get("pole_time"))
    require(d["pole_time"] == "22:55", "Check the date of the first pole test")
    rows = data["starting"]["rows"]
    work = data["work"]
    expected = [work["qqbar"]["total"], d["inventory"]["total"],
                d["qqbar"]["total"] - d["inventory"]["total"], work["gg"]["listed"], d["gg"]["total"]]
    require(isinstance(rows, list) and len(rows) == 5
            and all(isinstance(r, list) and len(r) == 4 and isinstance(r[0], str) and r[0].strip()
                    and all(count(x) for x in r[1:]) and r[1] == r[2] + r[3] for r in rows)
            and [r[1] for r in rows] == expected and [r[3] for r in rows] == [0, 0, 0, 16, 48]
            and sum(expected) == 4482 and all(data["starting"].get(k) for k in ("method", "limits", "untested")),
            "Starting expressions must cover all four lists and account for the 64 exceptions")
    third = d.get("third_event")
    require("third_event" in d and (third is None or isinstance(third, list) and len(third) == 3),
            "Third event needs three finite comparisons or null")
    if third is not None:
        observation(d.get("third_time"))
        require(all(isinstance(d.get(k), str) and d[k].strip() for k in ("third_news", "third_notes")),
                "Supply the comparison and its limits")
    require(isinstance(d["finite"], list) and len(d["finite"]) == 6, "Keep the first two events")
    finite = finite_rows(d)
    events = (1, 2) if third is None else (1, 2, 3)
    require(all(isinstance(r, list) and len(r) == 5 and type(r[0]) is int for r in finite)
            and [(r[0], r[1]) for r in finite] == [(i, k) for i in events for k in ("CF", "CA", "d33")],
            "Show all three structures for each published event")
    for event, basis, gap, ratio, uncertainty in finite:
        require(all(isinstance(x, str) and SCIENTIFIC.fullmatch(x) for x in (gap, uncertainty))
                and number(ratio) and ratio > 0,
                "Check finite differences and error ratios")
        if event == 1 and basis == "d33":
            require(ratio == 3.13, "Keep the first-event discrepancy")
        else:
            require(ratio <= 3, "Check the three-error limit")


def finite_rows(d):
    return d["finite"] + (d["third_event"] or [])


def log_time(data):
    """A dated correction may add to the log after the rest of the text was written."""
    return max(instant(data[k]) for k in ("as_of", "corrected_utc") if data.get(k))


def validate(data, now):
    screen(data)
    stamp = instant(data["as_of"])
    require(stamp <= now and log_time(data) <= now, "State is in the future")
    validate_updates(data, stamp)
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
        if key in {"mixed", "heavy"}:
            require(a["state"] != "Released", "These terms are available only at fixed points")
        if key == "heavy":
            require(a.get("check") == (
                        "Independent comparison of the published totals. For gluon boxes at order ε, "
                        "the check shares the numerator, reduction and Born projection. "
                        "An independent amplitude at that order is still missing."),
                    "Scope the double-heavy comparison to published totals")
        if key == "one_loop":
            require(a["state"] == "Released" and a["channel"] == "both"
                    and not {"repair", "research", "next"}.intersection(a), "Check one-loop release status")
        amps[key] = a
    require("one_loop" in amps and amps.get("square", {}).get("state") == "Released"
            and amps["square"]["channel"] == "both" and "events" not in amps["square"],
            "Check the one-loop and squared amplitude releases")
    require(amps["two_loop_poles"]["state"] == "Released" and data.get("fix") and data.get("beam_error")
            and "21:08 UTC" in (data.get("duplicate_digits") or "")
            and all(s in (data.get("duplicate_policy") or "") for s in ("{digits}", "{anchor}", "silently ignored"))
            and all(s in (data.get("request_errors") or "") for s in ("exit 1", "exit 2", "{--digits}")),
            "Missing pole release, precision guidance or anchor exception")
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
            released = data["quark_released"]
            require(amps["quark_nl1"]["state"] == ("Released" if released else "Under test")
                    and cells["n1"] == ("Released" if released else "In audit")
                    and data["work"][ch]["verdict"] == ("Released, reviewed" if released else "In audit"),
                    "Quark verdict differs from table")
        else:
            require(cells["n1"] == "INCOMPLETE", "Incorrect gluon state")
            require(cells["n0"] == "500 GeV only", "Check the gluon coverage")
            continue
        require(cells["n0"] == "Unreleased", "Check the quark coverage")
        work = data["work"][ch]
        stages = ("total", "calculated", "agree")
        sums = [0] * len(stages)
        for label, *values in work["groups"]:
            require(label and len(values) == len(stages) and count(values[0])
                    and all(count(n) or n == "Running" for n in values), "Unknown group stage")
            counts = [0 if n == "Running" else n for n in values]
            require(counts == sorted(counts, reverse=True), "Inconsistent graph stages")
            sums = [a + b for a, b in zip(sums, counts)]
        require(all(count(work[k]) for k in stages) and sums == [work[k] for k in stages] and sums[0],
                "Graph groups do not match totals")
    quark, gluon = data["work"]["qqbar"], data["work"]["gg"]
    fields = ("discrepancy", "finding", "method", "next", "future", "limits", "procedure", "floor",
              "shared", "late_check", "outside", "news", "record", "cause", "mechanism", "precision", "cause_record",
              "status", "second_status", "first_limits", "control", "repeat", "plan", "third", "run", "public_check",
              "rehearsal", "repeat_trials", "public_trials", "refusal", "audit", "audit_limits",
              "error_check", "third_check", "clearance", "authors", "common", "library", "formulas",
              "prior", "trial_limits", "safety", "high", "range", "scope", "tolerance", "judges", "records",
              "record_tests", "reader", "third_inputs", "triangles", "fault", "further_rules", "repairs",
              "pair_rule", "pair_cut", "replacements", "event", "timing", "needed", "trials", "branch_news", "comparison", "tables", "gate", "box_errors",
              "repeat_checks", "repeat_scope", "box_refusal", "box_rate", "cross_check", "public_818",
              "opening", "repairs_trial", "folder", "deadlines", "dress", "draw_trial", "texts", "madloop",
              "freeze_list", "six", "review", "open_repair", "package", "erratum", "reruns", "clock", "sensitivity")
    verdict = gluon.get("verdict_lines")
    require(isinstance(verdict, list) and all(isinstance(v, str) for v in verdict)
            and sha256(("\n".join(verdict) + "\n").encode()).hexdigest()
            == "79e3ecca691b871ad157f1bdf7c45dfd2825451cae035b6b06c6a672f35b6ec9",
            "Keep the fixed second verdict verbatim")
    require(set(gluon) == {"total", "calculated", "listed", "excluded", "verdict_lines", *fields}
            and all(isinstance(gluon[k], str) and gluon[k].strip() for k in fields),
            "Report the failure, cause and next steps")
    evidence = {
        "next": ("Second blind test: INCOMPLETE.", "One event was refused by the second program",
                 "no replacement was left.", "No compared number failed."),
        "freeze_list": ("Two readers independently", "obsolete draw ranges and rules",
                        "before sealing or opening", "higher energies", "closer to rest",
                        "automated and manual checks", "mismatch blocks the draw",),
        "six": ("16:12 UTC", "Six public events, first pass", "21–29 minutes on 26 cores", "no timeout", "638 GeV",
                "already counted among refusals", "2,298 of 2,299", "below 1%", "reserve at 707 GeV"),
        "needed": ("This is not a pass, and no agreement may be claimed from it.",
                   "The first blind test (24 December) FAILED."),
        "dress": ("26 Dec", "Public rehearsal, not a blind test", "Two draws agreed", "30 events accepted",
                  "88 minutes", "one of ten", "34 minutes", "INCOMPLETE as expected",
                  "2,879 rows", "7.9% of the limit", "No failed gate, reserve, refusal or cut-off run"),
        "draw_trial": ("25/25", "62,886 CPU s", "23/23 common events", "Planned stop untested"),
        "texts": ("Six independent readers", "same model", "118 text issues", "No limit, range or program changed",
                  "Two small checking programs rejected a correct result", "interrupted step", "Both corrected",
                  "48 correct made-up cases pass", "95 planted faults", "author's check", "no later report",
                  "independent repeats", "16 issues", "one number was too good", "two of the 20 checks rested on incomplete work",
                  "No limit, range, amplitude program or comparison rule changed"),
        "madloop": ("Two more events", "MadLoop", "first program", "tree and one loop", "Colour sums only"),
        "status": ("The second program", "understates some box errors", "No approval or guarantee"),
        "event": ("eight public events", "none blind", "Both frozen programs", "407 graphs agree at seven",
                  "second program refused 638 GeV",),
        "branch_news": ("26 Dec", "second program", "silent wrong branch", "two 1220 GeV sample points", "fixed",
                        "understates some box errors",),
        "timing": ("Timing condition met on 26 cores",),
        "fault": ("second program only", "21 other public runs", "one part in a thousand"),
        "further_rules": ("All three settings", "3 and 5 integration nodes", "stated error gave no warning"),
        "repairs": ("same five places", "every step", "every branch choice in this part",
                    "nine directions suffice", "angle remains sampled"),
        "review": ("external counter", "4,567,277 paths", "423 sample points", "50-digit code",
                   "all eight paths", "no complete event", "no proof", "three old faults and planted faults",
                   "real integrand", "four points where the older version had failed", "constant replaced",
                   "slightly different paths", "three public events (912, 1220 and 1263 GeV)",
                   "After the counter fix only the four points with disagreements", "three unanswered paths", "only the 50-digit check"),
        "open_repair": ("finite distance", "silently flip the sign", "does not check for jumps",
                        "auditor’s external counter"),
        "package": ("07:12 UTC", "good with remarks", "No approval", "two larger planted shifts", "accepted a smaller"),
        "erratum": ("1220 GeV", "without changing files", "135 points", "123 of 1,228,138",
                    "34 the sum would take", "742 the sum would refuse", "found none wrong"),
        "repeat_scope": ("500 GeV", "401 graphs", "50 top-loop graphs only as one sum", "five graphs",
                         "six light-quark triangles", "frozen program’s six boxes", "not a blind test"),
        "box_errors": ("three boxes", "1.4", "Of 28 tables ten use the frozen program",
                       "Of 21 in range 11 predate repair", "none inconclusive", "19/126", "9/21 events",
                       "10 of 28 public events", "1.72 to 1.89 at 600 GeV",
                       "{8.4e-8} belongs to 500 GeV", "{8.3e-8}", "{2e-7} of graph size",
                       "largest ratio was 0.32", "No fix before the test", "preset factor of 3",
                       "summed stated errors", "second’s printed error", "1/42", "500, 912 and 1315 GeV",
                       "638 and 1220 GeV", "added cut-off", "understates errors", "changes below {1e-16}",
                       "1263 GeV values match", "six excessive stated errors changed",
                       "{1.1e-7} of graph size at 1263 GeV", "{1.7e-7} at 1413 GeV, outside",
                       "1396 GeV table remains inconclusive"),
        "comparison": ("407 graphs", "1220, 1263 and 1315 GeV", "6.7%, 10.7% and 9.6%",
                       "At 1315 GeV the second program reached 63%", "limit for stated errors",
                       "half the limit for differences", "572, 600, 707 and 818 GeV", "7.9%", "No approval"),
        "trials": ("1220 GeV", "planned stop on 26 cores", "same command", "13 cores without manual repair",
                   "No switch before a third pass", "public draw", "same answers from both programs", "same events"),
        "run": ("refuses energies above 3.5 times", "also after the repair"),
        "box_refusal": ("Frozen second program", "refused 2 of 22 public events in range", "1/13 refused", "1/9",
                        "not a measured blind refusal rate", "2.9%", "2.5% at 912 GeV", "1263 GeV",
                        "75% of its limit",),
        "box_rate": ("26 Dec, 12:51 UTC", "Correction", "omitted the accepted 500 GeV event",
                     "3 refusals in 18 public events in range before repair", "2 in 18 after",
                     "572, 600 and 818 GeV complete", "1177 GeV six boxes only", "ten overlaps the 18", "3 of 10",),
        "first_limits": ("08:39 UTC fix on 25 Dec", "six of 11 public trials", "up to 12 of 5,746 points"),
        "reruns": ("all planned public events", "all three settings", "finite shifts were at most about {2e-16}",
                   "limit for differences {1e-6}",
                   "changed only three sample points", "two at 1220 GeV and one at 1263 GeV", "frozen program repeated",
                   "other events", "common to both versions"),
        "tables": ("67% of the limit for stated errors", "{2e-16} sample-point bound", "{1e-16}", "1396 GeV", "{1e-7}", "Only the first setting"),
        "opening": ("public rehearsals", "separate frozen comparison programs", "17,354 and 5,758 rows",
                    "INCOMPLETE as predicted", "fixed cut-off", "nine rows at six events",
                    "finite terms in four of six boxes", "1.9 times summed stated errors"),
        "repairs_trial": ("left processes running", "regenerated run list", "public trial seed",
                          "Planted cases tested each repair",),
        "folder": ("16:55 UTC", "132 files", "four contributors", "matched their digests",
                   "17:00", "nine checks unmet", "missing records or unclear text",
                   "no program fault", "Unrehearsed then", "third accuracy level", "multiple replacements",
                   "complete third calculation", "ten events together",),
        "deadlines": ("first blind test failed", "40 hours for the second draw and runs",
                      "08:00 UTC on 30 Dec", "were fixed beforehand"),
        "plan": ("600 GeV", "stop mid-pass", "first pass restarted from scratch",
                 "finished without manual repair", "1177 GeV", "gave no numbers", "All six boxes", "85%",),
        "clock": ("four timing limits", "cannot be split", "within two hours", "60.0 minutes", "idle time",
                  "90 and 115.4 minutes (above 115, corrected from 114.8)",
                  "105 better, 115 worse, 115 worst case", "whole first pass with the slowest known graph pair",
                  "half-share estimates", "72–78 minutes better case", "118 (corrected from 117)",
                  "1263 GeV on 26 cores", "51.2 minutes", "34,494 CPU s", "95–103", "101–106", "All four met",
                  "Every event type"),
        "gate": ("two cores", "all accepted as before",
                 "26 processes reproduced the 13-process table letter for letter"),
        "cross_check": ("717 simulated tests", "identical verdicts"),
        "sensitivity": ("24 Dec rounding failure", "old 16-digit step", "56 light-quark triangles", "4/6 ordinary", "4/4 chosen", "cannot tell"),
        "public_trials": ("0.13 and 0.16 at 1382 and 1409 GeV", "older second program"),
        "pair_cut": ("every kind of event", "1415 to 1320 GeV", "1.66 times the stated-error limit at 1413 GeV",
                     "1.13 at 1359 GeV", "0.63 at 1315 GeV", "stated errors alone"),
        "rehearsal": ("1/22 (19.8%)", "0/43 (6.7%)", "1/65 (7.1%)"),
        "refusal": ("0.17 of the limit for differences", "refused the event", "we claim no agreement"),
        "records": ("Verdicts and replacements matched", "1,317 simulated tests", "Same written rules",
                    "We aligned them in simulations", "Both verdicts can still be wrong"),
        "reader": ("including the late run", "INCOMPLETE"),
        "judges": ("Earlier comparison code accepted", "Both programs now reject",
                   "59 of 66 planted faults in earlier comparison code"),
        "repeat_checks": ("Before the branch fault came to light", "near the beam in the first program"),
        "public_818": ("all 64 tested graphs", "16 drawn, 48 extra", "not a blind test",),
    }
    require(all(term in gluon[key] for key, terms in evidence.items() for term in terms),
            "Keep the draw, repair, sample sizes and qualifications together")
    require(all(term in gluon["public_check"] for term in ("public event", "not a blind test", "undecided",
                                                        "older first program", "2,035 graph values", "incomplete"))
            and all("public" in gluon[k] and "not a blind test" in gluon[k] for k in ("public_trials", "third_check"))
            and "close to a plane with the beam" in gluon["refusal"] and "1.6 TeV" in gluon["refusal"]
            and all(term in gluon["second_status"] for term in ("ten events only", "Shared errors", "16-digit accuracy"))
            and all(term in gluon["pair_rule"] for term in ("top pair almost at rest", "476 GeV"))
            and "638 GeV" in gluon["box_refusal"]
            and "every kind of event" in gluon["pair_cut"] and "D0934" in gluon["box_refusal"]
            and all(term in gluon["safety"] for term in ("returned no numbers", "at most two replacements"))
            and "another agent" in gluon["shared"].lower() and "work orders" in gluon["authors"]
            and "We know of no accepted result that a wrong branch moved beyond its stated error." in gluon["reruns"]
            and "rules and files only" in gluon["cross_check"]
            and "older second program" in gluon["public_trials"] and "1595 GeV" in gluon["trial_limits"]
            and "at least five of the six triangles must agree at all orders" in gluon["third"]
            and "221 eligible" in gluon["third"] and "211 per event" in gluon["third"]
            and "With fewer the test is INCOMPLETE" in gluon["third"] and "D1024" in gluon["triangles"]
            and "sampled" in gluon["audit"] and "no approval" in gluon["audit"]
            and "blind comparison only" in gluon["clearance"] and "not for release or physics" in gluon["clearance"],
            "Keep the public comparison separate from the blind test")
    require(re.findall(r"\bD\d+", gluon["precision"]) == ["D0995", "D1021", "D1023", "D1024"]
            and "{2e-11}" in gluon["precision"] and "{cause_time}" in gluon["mechanism"],
            "Keep the four-graph precision check with the cause")
    require(all(count(gluon[k]) for k in ("total", "calculated", "listed", "excluded"))
            and gluon["total"] == gluon["calculated"] == 407
            and gluon["listed"] == gluon["excluded"] + gluon["total"] == 443,
            "Gluon inventory differs")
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
    require("notice" not in quark
            and all(quark.get(k) for k in ("scope", "coverage", "differences", "next"))
            and quark.get("final_test") == "All {results} values agree within {1e-6}."
            and quark.get("limits") == "The earlier, stricter test failed and remains unexplained."
            and second.get("verdict") == "Second test did not pass"
            and second.get("rounds") == "Round 1 failed. Round 2 incomplete."
            and all(second.get(k) for k in ("failure", "limits", "cause", "incomplete", "coverage"))
            and isinstance(second.get("notes"), list) and second["notes"] and all(second["notes"]),
            "Missing quark verdict or limits")
    validate_digits(data["digits"])
    first = quark["first"]
    require(first["state"] == "Incomplete" and all(count(n) for n in (
            first["failed"], first["judged"], first["events"]))
            and first["failed"] <= first["judged"] < first["events"], "Invalid test counts")
    stored_work = data["no_light"]
    validate_gluon_poles(stored_work.get("gluon_poles"))
    validate_finite(stored_work)
    require(sum(line.count("{1e-11} GeV⁻²") for line in strings(data)) == 1,
            "Quote the top-loop total only beside its rounding warning")
    for key in ("qqbar", "gg", "leading", "top"):
        t = stored_work[key]
        require(all(count(x) for x in t.values()) and t["total"] == t["done"] + t["open"],
                "Stored or missing counts differ")
    statements = ("light_code", "any_event", "acceptance", "next", "su3", "cost", "pilots", "gluon", "shared",
                  "top_plan", "audit", "errors", "repair", "prediction", "daily", "top_notes",
                  "limit", "sample", "threshold", "runtime", "before_release", "colours", "top_check",
                  "top_limit", "correction", "comparison", "nonplanar", "direct", "start_fix",
                  "pole_limit", "pole_method", "pole_record", "value_record", "conventions",
                  "constants", "seal_notes", "starts", "start_detail", "independent", "sum_plan", "schedule",
                  "failure", "integrands", "repeated", "remainder", "transport", "check_detail",
                  "count_correction", "recount", "independent_products", "comparison_types", "pending_checks", "planted", "check_result",
                  "shared_method", "check_summary", "zero_lists", "mass_check", "retry", "loop_test", "next_runs", "last_three",
                  "alternatives", "nine", "audit_limits", "ratio_detail", "missing_graphs",
                  "count_review", "blind_rule", "shared_algebra", "blind_limits", "sign_check", "count_rule", "count_method",
                  "count_now", "count_audit", "sealed", "rerun_detail", "new_checks",
                  "formula_news", "formula", "formula_limits", "products", "inventory_news", "chain_500", "chain_limits",
                  "chain_guard", "stored_693", "repeat_693", "wrong_event", "outer",
                  "pole_result", "event_gap", "new_groups", "second_event", "exchange", "paths_693", "correction_scope", "repeat_review", "repeat_history", "error_growth",
                  "repeat_reason", "error_screen", "angle", "last_news", "last_check", "last_limit", "last_paths", "dry_run", "equations",
                  "today", "transport_time", "missing_runtime", "growth", "transport_approval", "transport_audit",
                  "line_check", "transport_check", "cost_parts", "subtraction",
                  "rechecks", "affected", "first_review", "integral_trial", "integral_limits", "integral_summary", "top_next", "leading_summary", "leading_gap", "leading_plan", "open_status", "open_gap")
    require(all(isinstance(stored_work.get(k), str) and stored_work[k].strip() for k in statements)
            and all(isinstance(stored_work.get(k), list) and stored_work[k]
                    and all(isinstance(note, str) and note.strip() for note in stored_work[k])
                    for k in ("repeat", "gluon_notes", "additions")),
            "Missing method, measurements or plan for graphs without a light loop")
    require(all(term in stored_work["open_gap"] for term in
                ("above 1% of the largest", "that agrees", "smaller exceptions", "any disagreement keeps the sum closed"))
            and all(term in stored_work["sum_plan"] for term in
                    ("25 Dec, tightened 11:00 UTC", "all 48 pole tests required", "another program or method", "no bound on its error")),
            "Keep the threshold, agreement rule and unchecked-size warning")
    for key, required in {
        "shared_method": ("equations, elimination, series and long arithmetic code", "for many graphs"),
        "check_summary": ("shared code can hide the same error in both calculations",
                          "blind record for one power", "Older stated errors may change", "{1e-6} of graph size"),
        "next_runs": ("468–572 binary digits", "Sufficiency at the start remains unproved"),
        "rechecks": ("between two directions", "all 323 integrals", "first set of auxiliary values"),
        "first_review": ("first author checked all programs", "unsafe rule", "Runs restarted on 25 Dec",
                         "last step", "nothing about the starting values"),
        "affected": ("separate reviewer", "both calculations", "safer test", "changed no reported digit"),
        "chain_500": ("374 individually", "68 only as 34 sums of two", "Correction", "442 graphs at 500 GeV", "finite part", "658 results", "gluon and ghost loops", "{1e-6} of graph size",
                      "first for 47 of 71 groups", "No third calculation or sum", "Eleven graphs untested"),
        "chain_limits": ("500 GeV eleven graphs", "693 GeV ten missed the fit limit (nine from the 500 GeV list plus D651) and three", "{1e-22} fit residual", "one more order", "four still missed",
                         "larger stated errors", "{1e-10} limit on stated error", "{4e-8}", "{1.3e-9}",
                         "made or widened both acceptance rules after the misses"),
        "chain_guard": ("another group’s integrals", "met every internal test", "142 input files at each energy",
                        "match by content", "Planted wrong files are refused"),
        "angle": ("Three of nine", "{1e-10}", "indirect rotated path", "{1e-8} to {8e-4}", "too coarse",
                  "All three met the limit", "at another angle by direct calculation", "fixed before any result", "24 entries",
                  "{8e-18}", "Starts, paths, reduction, numerators and signs", "same at both angles",
                  "not tested by this", "Five more met the rule on repeat", "one in the full test", "All nine"),
        "last_paths": ("M183 (eight graphs)", "Mea3 (three)", "still calculating the remaining integrals",
                       "Checks can still fail"),
        "last_news": ("Last 11", "integrands and coefficients agree", "No finite sum", "D535 awaits the author’s coefficient file"),
        "last_check": ("second account", "exact integrands", "all integral coefficients", "last 11 graphs", "16 entries",
                       "relative coefficient difference", "{1.7e-33}"),
        "last_limit": ("modulo a prime", "common factor", "D535, set B", "repeat the comparison",
                       "author’s own file", "no graph values"),
        "dry_run": ("15:47 UTC", "independently written", "invented inputs only", "20 commands",
                    "both checks required", "28, then 47", "Nothing detects the same wrong finite part",
                    "both calculations of a graph", "agreeing sums are no proof",
                    "Both checks also passed faults that preserve the total,", "stated error 1000 times too small",
                    "finite part wrong by {5e-7} of its graph", "wrong event in a file header",),
        "equations": ("RustRed", "independent", "13,121 reduction rows across four groups", "108,556",
                      "One point modulo one prime", "only the equations",),
        "pending_checks": ("blindness based only on forbidden-file lists", "Final record pending"),
        "integral_trial": ("One 500 GeV point", "67 two-loop integrals and finite combinations", "five families",
                           "66 agree with differential equations", "about 99% coverage each", "1.2 stated errors",
                           "random error only", "median about {2e-6}", "largest {2.4e-4}"),
        "today": ("1,710 CPU s across four separate runs", "one new event", "442 graphs", "500 to 693 GeV"),
        "transport_time": ("971 CPU s, down from 42,100", "One run on a shared machine", "251 s elapsed on four cores"),
        "missing_runtime": ("Transport approved for internal use under conditions", "Unreleased",
                            "No public call or full-event run"),
        "transport_approval": ("28 Dec, 12:33 UTC", "Transport version 3", "internal use under conditions", "before and after", "another start", "paths are excluded", "one fewer digit"),
        "transport_audit": ("Pre-fix build", "22:43 UTC", "Independent audit", "HOLD", "Seven ways to understate errors",
                            "four aborts or silent acceptances", "two wrong refusals", "seven interim fixes",
                            "28,850 random cases", "One understated error remained", "13 tests still awaited a rerun then"),
        "line_check": ("34 of 402 lines", "missed a limit against sealed results", "368 met both", "D471, D473, D479, D481",
                       "{3e-12} to {9e-11}", "limit {1e-12}", "within sealed stated errors", "{eps3}",
                       "28 lines exceeded the sum of both stated errors", "1.3 to 17", "two among the eight", "{3e-21}",
                       "four times the printed error plus {1e-30}", "555 values from the 693 GeV repeats",
                       "not used to choose it", "none outside", "At 500 GeV that test was inconclusive",
                       "No sealed number changed", "Errors shared by all runs stay invisible"),
        "cost_parts": ("transport 971", "coefficients 521", "forming 402 lines 124", "products and insertions 94"),
        "transport_check": ("Measured before the interim audit fixes", "slowed small systems", "28 to 57",
                            "20,228 integrals", "71 charts", "two ε sets", "{5.3e-19} relative (limit {1e-18})",
                            "146 missed the stated-error limit", "all below {1e-20}", "14/142 met 24 digits",
                            "Shared starts can hide start errors", "That run did not verify the error estimates"),
        "growth": ("296-integral", "3 × 10¹²", "median 100", "36–37", "unavailable at 693 GeV",
                   "do not test coefficients, numerators or any finite sum", "refuse requests for 16 digits"),
        "stored_693": ("12:31 UTC", "all colour powers", "442 graphs", "658 results", "693 GeV",
                       "13:12–16:06 UTC", "All 52 repeats agree", "all powers and ε orders",
                       "{4.3e-17} of the largest order", "preset limit {1e-6}", "{7.4e-18}",
                       "25 more graphs", "were running then (28 December)", "Four results are sealed", "no comparison reported", "no longer used for new work", "turned out less exact (by our earlier count by up to {5e-20} of the integral)", "stated errors may be too small", "At least 20 of its results need larger errors too", "Not all results of the second set", "The poles of the first set were not examined"),
        "repeat_693": ("First sample", "cost and size", "not randomly", "42%",
                       "Shared code, graph list and conventions", "earlier leading-colour reports",
                       "even when values agree", "A search of the author's log",
                       "none of these graphs alongside", "six or more digits", "other forms could escape"),
        "second_event": ("693 GeV", "Second calculations agree for 52/442 graphs (chosen, not random)",
                         "No value enters the amplitude sum"),
        "shared_algebra": ("571 cases", "Overlapping counts", "Corrected on the page at 17:58 UTC on 26 Dec",
                           "wrongly said the third checks shared numerator algebra", "389 share none of numerator algebra",
                           "equations, long arithmetic or starting values", "In 73 cases the two calculations share numerator algebra",
                           "A third program with its own numerators agrees", "123 share equations"),
        "comparison": ("different AI model", "sealed 140 numbers before comparison", "one graph not blind",
                       "14 of 477 graphs", "shared conventions"),
        "nine": ("Those nine were", "D053 and D139", "11:46 UTC", "We require a record"),
        "exchange": ("22 of the 378 tested", "smaller than the shift", "378 of 402", "{3e-14}", "Sums require larger errors",
                     "D471, D473 and D481", "Shared errors", "can escape"),
        "wrong_event": ("numerical tests missed a planted wrong event", "{4e-5} of the largest order",
                        "file checks added before the first run reject it"),
        "paths_693": ("46 of 71 charts", "no true singularity", "other 25", "return or alternate paths", "each singularity", "2⁻⁶⁶",
                      "2⁻⁶⁰", "Neither 500 GeV starts nor regulator set B tested"),
        "subtraction": ("two derivations", "poles and finite subtraction", "15 numbers", "{2e-37}", "squared tree",
                        "{4e-48}", "500 GeV event rounding", "{3e-14}", "No graph tested"),
        "formula_news": ("{Nm2}, lowest colour power", "One sum of 12/453 graphs", "500 and 693 GeV",
                         "Total energy only",),
        "formula": ("through the finite part", "{3e-17}", "light quark line", "squared tree", "{CF}²", "arXiv:1004.3653",
                    "sealed at 10:31 UTC before summing", "{2.8e-15}", "{5e-17}", "{1e-6}"),
        "formula_limits": ("neither individual graphs nor angles", "boxes or top loops", "swap of incoming momenta",
                           "wrong sign", "two interchanged lines", "barely detected"),
        "products": ("35 graphs", "all agree individually", "{1.4e-7}", "run’s 500 GeV input differed from the record in the 16th digit",
                     "ten swapped assignments",
                     "Eight graphs"),
        "inventory_news": ("90 graphs", "one-loop parts", "84 have one-loop insertions", "174 distinct graphs",
                           "19 also enter an integral group"),
        "outer": ("up to two sets of auxiliary values", "39 to 47", "47 compared", "42 met", "For one of the four", "17 graphs of this family", "{7e-46}",
                  "five missed", "{3e-39}", "untested", "{1.4e-14}", "did not compare 36 groups", "67 graphs with agreeing first values",
                  "By analogy alone", "two untested groups (five graphs)", "other 34", "No repeat planned.", "New set pending", "{1.3e-45}",
                  "one of 705", "D313 and D533"),
        "blind_rule": ("D657 and D707", "loaded a public file", "neither value was printed or seen"),
        "pole_result": ("{N2}", "{N0}", "{Nm2}", "16 CPU seconds", "same published infrared constants",
                        "A new program", "separate code", "own tests missed three of 16",
                        "two smaller powers", "compare our graph sums", "no finite two-loop part"),
        "event_gap": ("last two families", "11 graphs", "sum at 500 GeV", "better starting values",
                      "assembly with one exact event definition", "six points",
                      "Second draft of the written rule ready", "No complete sum at any energy", "No physical value adopted"),
        "new_groups": ("Twelve groups of integrals", "in one family", "Four 500 GeV matches", "only integrals contributing",
                       "eleven are distinct", "reuses", "693 GeV", "{1e-22}", "{1e-18}",
                       "{3e-24}", "{8e-28}", "cannot fail", "17 of 34"),
        "correction_scope": ("Correction", "26 of 74 groups", "Only five", "other 21", "inner part", "within the old stated errors"),
        "repeat_review": ("no second reader", "32 of 74 groups", "stored second values", "Most covered only the inner part"),
        "repeat_reason": ("162 graphs", "151 have first values", "{1e-11}", "{7e-12}", "{6e-12}",
                          "many graphs share code", "cannot detect shared errors", "Eleven lack sealed first values"),
        "error_screen": ("only 6 of 75 groups", "much smaller differences", "16 are not covered", "13 are open and 40 undecidable",
                         "one extra group", "only where first values exist", "estimates, not bounds"),
        "schedule": ("D556 calculated in both sets", "only one graph in the unfinished family", "Unsealed, so it does not count"),
        "open_status": ("11 second values sealed", "none compared", "5/47 integral sets missed our limit"),
        "error_growth": ("D237, D248, D336 and D342", "second path from the start", "Both agree far below",
                         "stated errors may change", "{1e-6}"),
    }.items():
        require(all(term in stored_work[key] for term in required), f"Check scope of {key}")
    require(re.findall(r"\bD[0-9]+", stored_work["chain_limits"]) ==
            ["D168", "D171", "D316", "D324", "D336", "D342", "D635", "D637", "D638", "D643", "D650",
             "D471", "D473", "D479", "D651", "D471", "D473", "D481"], "Name both groups of exceptions to the program test")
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
    series_info = graph_series(data)
    require(set(data["history"]) == set(series_info), "Unknown history series")
    observations = history_counts(data)
    for key, (_, current, maximum) in series_info.items():
        series = observations[key]
        require(series and series[max(series)] == current, "History disagrees with current counts")
        for day, n in series.items():
            require(date.fromisoformat(day) <= stamp.date(), "History in the future")
            require(count(n) and n <= maximum, "Invalid history")
    for entry in data["log"]:
        if entry.get("date") == "2026-12-25" and entry.get("time") in ("08:17", "09:28"):
            require("counted too generously, corrected 10:14" in entry["text"],
                    "Mark the superseded second-value counts")
        if entry.get("date") == "2026-12-25" and entry.get("time") == "08:35":
            require("older first" in entry["text"].lower() and "no disagreement" in entry["text"],
                    "Identify the older program and keep the undecided comparisons separate")
            for line in (entry["text"], entry.get("highlight", entry["text"])):
                require("public" in line.lower() and "not a blind test" in line and "undecided" in line
                        and "2,035 graph values" in line and "incomplete" in line.lower(),
                        "The gluon comparison needs the public-event and blind-test limits")
        if entry.get("comparison"):
            require(entry.get("highlight") and entry.get("limits"), "Show the limits beside the comparison")
        require(type(entry.get("priority", 0)) in (int, float) and entry.get("priority", 0) >= 0, "Invalid highlight priority")
        require(type(entry.get("folded", False)) is bool, "Invalid log disclosure flag")
        require(entry_time(entry) <= log_time(data), "Log in the future")
    if data["quark_released"]:
        amps = {"quark_nl1": amps["quark_nl1"], **amps}
    return amps


def require_copy(section, evidence):
    for key, terms in evidence.items():
        require(isinstance(section, dict) and isinstance(section.get(key), str)
                and all(term in section[key] for term in terms), f"Check scope and limits · {key}")


def validate_gluon_poles(p):
    require_copy(p, {
        "new": ("371/3,077", "One closed top loop", "Higgs on the open top line"),
        "result": ("PASS at opening", "500 GeV", "among thirteen being rechecked",
                   "At midday on 29 December some error estimates exceeded their limits."),
        "powers": ("{N2}, {N0}, {Nm2}", "36/36", "12/12", "N = 3", "excluding {N4}"),
        "limits": ("not blind", "No finite part"),
        "scale": ("{eps1}", "allowed difference from the prediction", "same rounded input"),
        "precision": ("Exact input", "{3.1e-3}", "{4.4e-4}", "693 GeV"),
        "weak": ("{Nm2}", "{eps3} tests nothing", "12, 12 and 10", "second source", "only one of two sets of ε values"),
        "repair": ("second reader", "196", "too small", "Before opening"),
        "second_energy": ("693 GeV", "46/236", "without a second calculation", "test misses"),
        "path": ("paths without a threshold", "close pairs of poles", "current quark integrals only"),
        "coefficients": ("4,339 gluon coefficients", "196,717,551 terms", "49 more sealed sets"),
        "carried": ("{N5}", "without a closed top loop", "PASS at 500 GeV on 30 December, 01:41 UTC", "at 693 GeV on 30 December, 02:11 UTC", "poles only",
                    "not independent of each other", "suspended on 29 December", "checked paths", "rebuilt error tables",
                    "no blind test"),
        "paths": ("outgoing particles", "singularities", "solution itself may still be smooth",
                  "direct calculation", "does not show that a value is wrong"),
        "path_counts": ("State of 29 December", "since been made at both energies", "Every carried entry", "exact path check", "500 GeV",
                        "remains in the test cleared that check", "693 GeV most paths fail", "500 GeV alone",
                        "cannot proceed at 693 GeV alone", "30 December"),
        "second_path": ("57 of 115 paths", "without knowledge of the first", "wherever both give an answer",
                        "eleven paths by 13:05 UTC",
                        "orders 1 to 4", "without a match", "could not decide"),
        "replacements": ("State of 29 December", "500 GeV", "sum of errors", "at most 10%", "allowed difference", "New direct runs", "318 entries"),
        "condition": ("State of 29 December", "cannot reuse", "relaxed one condition before calculating any differences", "relaxed one condition", "also accept", "at most 0.01%", "at every pole", "one thousandth", "limit on the sum stays unchanged"),
        "recheck": ("At midday on 29 December the error estimate of one graph",
                    "opened N⁴ and N² tests at 500 GeV above their limit under the new rule",
                    "A new table for that graph now exists.", "We have not yet formed the test totals again.",
                    "The N⁴ test at 693 GeV was also above its limit.", "These are error estimates.",
                    "No difference of that size has been observed."),
        "withdrawn": ("withdrew the incomplete sums", "0.23 and 0.30", "allowed difference", "size factor",
                      "values themselves did not change"),
        "again_500": ("{N5}", "without a closed top loop", "PASS at 500 GeV on 30 December, 01:41 UTC", "at 693 GeV on 30 December, 02:11 UTC",
                      "suspended at 05:23 UTC on 29 December", "500 and 693 GeV",
                      "{eps1}", "circle around zero auxiliary mass", "value at zero can be smaller",
                      "39 times", "without a newer run", "four lines", "4,000 times", "or more",
                      "table was unfinished", "one third", "estimates, not bounds"),
        "reruns": ("23 runs tested exactly", "barely covered", "harmless", "independent method", "one run",
                   "4.6 times", "0.93", "now dropped"),
        "turns": ("150 terms", "turns around zero mass", "Neither the closing test nor the comparison",
                  "51 integrals", "0.988 to 1.001", "250 terms and no other change", "more than 1,000 times closer",
                  "Two readers agree", "Shown for this integral, not for others.", "third run", "old starting value",
                  "remaining difference to the coarse path"),
        "error_rule": ("Every new run", "stricter limit", "older runs", "51 integrals", "eight values of ε",
                       "at least 6,000 times larger than the true deviation", "Only one integral", "no bound",
                       "own size can underestimate"),
        "suspension": ("Result of 30 December, 01:41 UTC", "all four poles", "1,214 entries", "54 of them exactly zero",
                       "less than a hundred-thousandth of the allowed difference", "poles only", "nothing about the finite part",
                       "about 500 GeV only", "195 were not compared with their older value", "88 more", "other 67 agree within the errors", "same tables of values", "raised the limits for the errors to a third",
                       "after the sizes of the errors were known", "before the new difference", "extended the list of entries", "ten times the largest difference", "far above the limit",
                       "stated errors are larger, up to {1.4e-5}", "same lists of entries and the same prediction", "not these inputs apart",
                       "Errors that cancel in the sum are not seen", "suspended at both energies", "path checks",
                       "recalculation of the error tables", "once", "new runs and checks were complete"),
        "second_pass": ("Result of 30 December, 02:11 UTC", "PASS at 693 GeV", "all four poles", "same twelve numbers",
                        "one ten-millionth of the allowed difference", "stated errors are larger", "five millionths", "limit is a third",
                        "poles only", "nothing about the finite part", "not independent of the one at 500 GeV", "282 entries stay as they were",
                        "338 entries with new values", "184 were really tested", "72 were not compared", "For 64", "no valid error", "tests the arithmetic alone",
                        "For 18", "too uncertain", "share the values, the lists of entries and the prediction", "not these inputs apart",
                        "Errors that cancel in the sum are not seen", "widened the limits", "extended the list", "after the sizes of the errors were known",
                        "before the new differences", "far above the limit", "no blind test"),
        "again_693": ("original pole sums agreed with the predictions", "rule was not blind",
                       "same program and equations", "shared faults", "one random sample",
                      "same integral files", "extra allowance", "14 other lines", "comes from measurements",
                      "no proof that it bounds the error", "random errors at every step"),
        "earlier": ("twelve value files", "without a bound", "No incorrect value was found. That is no proof."),
        "test": ("{eps4}, {eps3}, {eps2} and {eps1}", "match the prediction", "both Born colour orders together and separately",
                 "{3.8e-10}", "same rounded input only", "{3.1e-3}"),
        "limits_detail": ("Errors that cancel", "No finite value adopted"),
        "checks": ("122, 58 and 16", "older, larger error", "1.949, 1.985 and 1.967"),
        "tail": ("39%, 62% and 65%", "untested", "72 limits", "ε⁹"),
        "numbers": ("{N4}", "12/12", "236 graphs", "226 nonzero", "10 zero", "223 graphs", "24 graphs"),
        "repeat": ("500 GeV only", "sealed its sum before", "same 12 tests", "{8.8e-8} of the tolerance"),
        "shared": ("own final step", "fit", "factorising graphs", "pole prediction",
                   "same two-loop integrals and stored two-loop coefficients", "choice of values",
                   "graph list", "integral families", "momentum routing and gauge"),
        "start": ("second start for only one of the two sets of ε values", "joint fit", "single program"),
        "transport": ("not an independent repeat", "starting values", "records", "starting flows",
                      "no direct second calculation", "74 graphs", "larger estimates count"),
        "stamp": ("29 Dec", "04:24 UTC"),
        "raised": ("Other groups remain partly untested", "thirteen opened tests",
                   "We have not settled whether their errors at opening lack the correction for zero mass.",
                   "If they do, their sums are larger."),
        "hold": ("predates the new rule", "on hold"),
        "settings": ("40,214", "40,103", "43%", "cut, endpoint and series orders"),
        "way": ("In one family", "2 of 14", "exact test", "Direct calculations", "other 12"),
        "fit": ("estimates", "fit residual", "smallest ε", "No such error has been found"),
        "rules": ("critical points", "exact calculation", "second source", "20 more graphs", "38 of 211",
                  "none at three others", "No further comparison"),
        "factors": ("693 GeV", "highest colour power", "582", "one-loop", "540"),
        "inventory": ("3,077", "3,313", "176", "44", "16 external"),
        "other_energy": ("693 GeV", "No stricter count"),
        "coverage": ("Gluon graphs", "N = 3", "500 GeV"),
        "correction": ("weakest integral", "about 50", "equivalent lines", "coefficients and colour factors"),
        "meaning": ("229 graphs", "auxiliary masses", "inequivalent", "blind spot", "ε values", "1,954 of 3,313"),
        "gaps": ("319", "D0742 and D0752", "set A", "set B", "91 and 1.6", "unknown"),
    })
    for key in ("result", "recheck", "condition"):
        require(all(term not in p[key] for term in ("now exceed limits at both energies",
                                                   "We are rebuilding the tables", "publicly before",
                                                   "stated errors exceed the limit in the opened pole tests")),
                "Check the date and scope of the opened tests")
    require(p.get("rows") == [
        ["N2", 500, 353, "3.8e-10", "3.9e-7"], ["N0", 500, 292, "6.0e-11", "1.1e-7"],
        ["Nm2", 500, 154, "3.0e-16", "8.7e-9"], ["N4", 500, 226, "1.4e-9", "8.5e-4"],
        ["N4", 693, 226, "1.9e-9", "1.2e-8"]], "Check nonzero graphs, differences and counted errors")
    classes = p.get("classes")
    expected = [
        ("Other method", 700, 365, 1065), ("possible shared error", 633, 258, 891),
        ("Two placements", 193, 238, 431), ("One source", 102, 4, 106),
        ("Second source on one ε set only", 60, 11, 71), ("No complete", 373, 89, 462), ("Zero", 31, 20, 51)]
    require(isinstance(classes, list) and len(classes) == len(expected)
            and all(isinstance(row, list) and len(row) == 4 and isinstance(row[0], str) and label in row[0]
                    and all(count(n) for n in row[1:]) and row[1:] == [zero, one, total] and zero + one == total
                    for row, (label, zero, one, total) in zip(classes, expected))
            and [sum(row[i] for row in classes) for i in (1, 2, 3)] == [2092, 985, 3077],
            "Check the integral classes and totals by closed top loops")


def validate_finite(d):
    require_copy(d, {"count_now": ("This count predates the new rule for singular points.",)})
    require_copy(d, {
        "top_limit": ("Page 158", "earlier relative error estimates", "inherit errors", "missing types",
                      "{1.1e-8}", "recalculating", "published digits",
                      "cannot resolve", "{d33}"),
        "top_budget": ("500 GeV", "two families", "156 graphs", "{1e-11} GeV⁻²", "3/2 on each integral error",
                       "rounded event",
                       "rounding along the path in η. We have not measured this rounding. It could exceed the total."),
        "top_runs": ("no proof of accuracy", "no independent check", "measuring",
                     "No graph has a measurement of rounding along the path in η.",
                     "189 of the 205 entries in the error table", "at least part of the path", "about 94 digits",
                     "one graph and one colour power", "rounding error larger than the total above",
                     "even larger than our goal", "We have ordered repeats with longer numbers."),
        "top_goal": ("full finite quark result", "{6e-10} GeV⁻²", "factor of 3/2", "no single line above",
                     "{6e-11} GeV⁻²", "after seeing the sizes", "before opening any value",
                     "owner has yet to approve", "only to pole tests"),
    })
    require(d["top_budget"].count("{1e-11}") == 1 and d["top_budget"].endswith(
        "{1e-11} GeV⁻² with a factor of 3/2 on each integral error. This excludes the shift to a rounded event "
        "and rounding along the path in η. We have not measured this rounding. It could exceed the total."),
        "Keep the unmeasured rounding risk beside the total")
    require_copy(d.get("start_errors"), {
        "title": ("What the error program misses",),
        "equal": ("same number of terms", "turn around zero mass", "hide errors"),
        "impact": ("1,539 of 1,576", "trial distance", "37 of the 1,576", "do not count", "quark entries remain open",
                   "gluon graphs stay on hold"),
        "turn_test": ("small family", "known answer", "disabled two safeguards", "38 terms", "comparison succeeded",
                      "finite part", "10⁹ times", "20 terms", "fail clearly", "at least 20 more terms", "older pairs"),
        "program": ("11:12 UTC", "one program", "all error tables", "versions 7 and 8", "small families",
                    "known answers", "25 runs", "1,112 estimates", "exceeded the true errors", "only 3.2",
                    "omitted one repetition", "ten times stricter"),
        "limits_program": ("small families only", "11:43 UTC", "version 10, now in use", "same 25 runs",
                           "3.2 without the stricter rule", "missing repetition", "about 32 with that rule"),
        "missing": ("one solution type missing", "up to 1.4 times the old estimate", "separate test",
                    "omitted two solution types", "2 of 37 runs", "up to 2.1 times", "33 times", "remain uncovered",
                    "stricter rule for possibly incomplete lists", "after seeing those runs", "11:25 UTC",
                    "covers all 37", "cannot test the rule independently"),
        "margin": ("568 of 1,549", "240 times the first", "every case tested", "at least about 100",
                   "tested rule without proof",
                   "two or more", "alone cannot bound", "did not cover a double logarithm at zero"),
        "large": ("Version 10", "no powers of η or logarithms", "170 of 640", "9,000",
                  "not yet in force", "factor of 10", "never the largest"),
        "stop": ("missed five planted runs", "outside a singular point", "agree and both be wrong",
                 "outside the same singular point", "Every run must also clear the exact pole test"),
        "loss": ("Neither the program nor the closing test", "digits lost",
                 "Runs that affect the result must now repeat that path at a different precision.", "36 integrals",
                 "13 and 6 words", "2⁻²²³", "about 67 digits"),
        "cancellation": ("cancellation", "from others after a run", "three such integrals", "one top loop",
                         "raised their errors", "separate sum", "dropped starting coefficient",
                         "shift in one ε value"),
        "precision": ("two made-up runs", "one stage used fewer bits", "4 words instead of 13",
                      "Version 10 missed this", "underestimated all 32 errors in each run", "about 19 million",
                      "11:50 UTC", "precision of each stage", "use the lowest precision",
                      "checking the real runs for this"),
        "known": ("We checked 1,040 stored files", "each occurrence", "22,737 of 152,299 entries", "about 15%",
                  "known exact formula", "1,872 must vanish", "zero test", "others agreed to at least 28 digits",
                  "Files on hold and some others remain unchecked",
                  "does not show that the two sets are independent", "same starting formulas", "shared factor"),
        "finding": ("lost digits", "missing terms", "outside a singular point"),
        "rule": ("nearest harmful point", "at least twice", "from zero"),
        "evidence": ("exact check", "no wrong value", "So far", "real integrals", "That is no proof."),
        "finite": ("No finite part counts as checked", "independent term count", "shared wrong factor"),
        "method": ("auxiliary mass", "10% and 100%", "measured distance alone no longer suffices", "Each run needs exact arithmetic", "exact test", "every solution is smooth", "exact check continues", "all stored runs"),
        "latest": ("incomplete", "an exact check", "every run in use"),
        "inside": ("08:50 UTC", "732", "517", "500 by at least", "19", "harmless"),
        "outside": ("120", "unmeasured", "58", "12 enclose", "6 enclose", "unknown kind"),
        "reading": ("18 made-up runs", "Without the key", "13 of 15", "12 of 15", "no false alarms", "3 clean", "too few"),
        "misses": ("all three", "only the finite part", "compared coefficients", "both cases", "counted twice",
                   "original record", "wrong factor", "first list of places"),
        "cause": ("understated", "another energy", "Randomly varying starts", "200,000", "1,000,000", "not a bound"),
        "repeat": ("600 GeV", "40 points", "271", "no usable stated error"),
        "outcome": ("withdrew all counts", "individual gluon entries", "closed top loop",
                    "recalculating the errors for both channels"),
        "ongoing": ("testing starts individually",),
        "limits": ("32 omitted", "16 missing entries from 11 graphs", "16 awaiting"),
        "detail": ("28 Dec", "3.1.2", "return trip", "provisional"),
        "sample": ("693 GeV", "24 of 142", "no accuracy"),
    })
    require_copy(d.get("finite_plan"), {
        "result": ("30 December, 03:33 UTC", "first complete finite number", "500 GeV", "provisional", "one event", "not a cross section",
                   "not adopted", "value is not shown", "limits stand at the top", "older"),
        "scope": ("State of 29 December", "639 graphs", "No finite sum"),
        "light": ("477 without closed quark loops",),
        "table": ("Two programs", "shared stored values", "658/674", "16 from 11 graphs"),
        "withdrawal": ("withdrew the sum of stated errors", "No replacement"),
        "lines": ("count of finished numbers is also withdrawn", "recalculating the estimates", "without changing the values"),
        "progress": ("Without closed quark loops", "674 finite numbers", "418 from runs in η", "137 products of one-loop parts", "119 bubble insertions"),
        "carried": ("47 of the 337 finite entries in Table 12", "11:14 UTC", "all 47 lacked"),
        "breakdown": ("withdrew the sum because", "a few entries", "working goal for the whole sum"),
        "size_rule": ("Without closed quark loops", "10:12 UTC", "omitted a size factor for small integrals"),
        "forecast": ("48 pole tests",),
        "heavy": ("156 with one closed top loop",),
        "poles": ("Both sums", "predicted beforehand", "24 poles", "153 of 156", "second finite values", "Three", "Four share"),
        "double": ("6 with two closed top loops",),
        "done": ("published finite totals", "500 GeV and 1 TeV", "independent comparison",
                 "six individual contributions", "not been compared separately"),
        "timing": ("600 GeV", "253 s", "2,925 CPU s", "without the repeat", "No usable stated error"),
        "shortfall": ("No complete event has been timed", "All quark times here", "measured and estimated, exclude", "11 of 453",
                      "162 with closed top loops"),
        "estimate": ("6 min with the repeat", "2 min after three planned changes"),
        "costs": ("253 s on 16 cores", "tables and start values loaded", "lack start values", "requested 36 digits", "71/77", "too imprecise for a usable stated error", "No independent calculation"),
        "gluon_cost": ("30 min", "factor of two either way", "Most start values are missing"),
        "families": ("14 of 15", "{eps3}", "{eps1}", "1.14 and 1.08", "doubled", "after seeing"),
        "detail": ("7,896", "selection alone", "0.572 and 0.539"),
        "top": ("Two derivations", "subtraction terms", "both top-loop groups", "1.84", "does not check the finite part", "nonblind", "{1.3e-14}"),
        "addition": ("joint test", "invented numbers", "four graphs"),
    })
    require_copy(d.get("programs"), {
        "public": ("RustFlow pull request 44", "merged", "06:47 UTC", "weak singular point",
                   "READ-SAME for the collocation library", "MERGE for the linear source", "1,373 successful",
                   "24 switched off", "Python, wasm and GitHub’s own check did not run",
                   "Its stated errors are estimates, and we claim no test of them.",
                   "They can also be too large by many orders of magnitude.", "cannot rule out underestimates"),
        "fast": ("auditor", "242 integrals", "2.8 times", "too large for finite parts", "comparisons only"),
        "repeat": ("108 gluon", "0.002", "71 quark", "0.025", "set A only", "smooth"),
        "fits": ("fit errors", "printed digits", "excludes integrals, coefficients and conventions"),
        "current": ("version 3.1.2", "above 24 digits", "through 50", "No independent comparison", "starting errors"),
    })


def validate_digits(d):
    require(d.get("state") == "Released" and isinstance(d.get("notes"), list) and d["notes"]
            and all(isinstance(t, str) and t.strip() for t in [d.get("sample"), d.get("missing"), *d["notes"]]),
            "Missing digit request status or checks")
    programs = ("full_virtual", "full_virtual", "one_loop_squared", "light_squared_double_virtual",
                "full_gluon_poles", "two_loop_light_poles", "born_and_poles")
    require(isinstance(d.get("rows"), list) and all(isinstance(r, list) and len(r) == 4 for r in d["rows"])
            and [r[0] for r in d["rows"]] == list(programs), "Missing digit request program")
    for name, label, low, high in d["rows"]:
        require(isinstance(label, str) and label.strip() and (low is None) == (high is None), "Incomplete timing row")
        if low is None:
            require(name in ("one_loop_squared", "light_squared_double_virtual"), "Missing CPU times")
            continue
        for value in (low, high):
            if isinstance(value, list):
                require(len(value) == 2 and all(number(n) for n in value) and 0 < value[0] <= value[1],
                        "Invalid CPU range")
            else:
                require(number(value) and value > 0, "Invalid CPU time")


def graph_series(data):
    q, g = data["work"]["qqbar"], data["work"]["gg"]
    a = colour_counts(data["no_light"])
    return {
        "qqbar": (Q + " calculated", q["calculated"], q["total"]),
        "independent": (Q + " independent", q["independent"]["written"], q["total"] - q["zero"]),
        "gg": (G + " calculated", g["calculated"], g["total"]),
        "all_colours": (Q + " first values", a["complete"], a["inventory"]),
        "checked": (Q + " second values", a["checked"], a["nonzero"]),
    }


def colour_counts(d):
    a, inventory = d["all_colours"], d["inventory"]
    remaining = a["total"] - a["first"]
    nonzero = inventory["total"] - inventory["zero"]
    checks = d["checks"]
    return dict(a, day=date.fromisoformat(a["date"]).strftime("%d %b"),
                inventory=inventory["total"], remaining=remaining, zero=inventory["zero"],
                complete=nonzero - remaining, nonzero=nonzero, checked=checks["graphs"])


def history_counts(data):
    # Each bar uses its own observation date and the same denominator across days.
    d = data["no_light"]
    a = colour_counts(d)
    history = data["history"].copy()
    for key, day, current in (("all_colours", a["date"], a["complete"]),
                              ("checked", d["checks"]["date"], a["checked"])):
        past = history[key]
        require(isinstance(past, dict) and all(t < day and count(n) and n <= current for t, n in past.items()),
                "Keep only earlier observations in the all-colour history")
        history[key] = {**past, day: current}
    require(history["all_colours"].get("2026-12-24") == 434,
            "Keep the full 24 Dec inventory, excluding exact zeros")
    return history


def validate_progress(stored_work):
    total = stored_work["leading"]["total"]
    second_values = stored_work["second_values"]
    require(set(second_values) == {"blind", "not_blind", "integrals", "zero"}
            and all(count(n) for n in second_values.values()) and sum(second_values.values()) == total,
            "Second calculations must account for every leading-colour graph")
    a = stored_work["all_colours"]
    require(stored_work["daily"] == "{zero} of the {inventory} graphs vanish exactly.", "Keep the inventory's exact zeros visible")
    for field, keys in (("value_record", ("first", "total", "remaining")),
                        ("count_now", ("checked", "nonzero", "remaining")),
                        ("check_summary", ("unknown",)),
                        ("sign_check", ("signs",)),
                        ("blind_limits", ("unknown",)),
                        ("ratio_detail", ("ratio",)),
                        ("comparison_types", ("checked", "time", "day", "individual", "paired", "grouped")),
                        ("repeated", ("graphs", "agreeing", "accuracy"))):
        require(all("{" + key + "}" in stored_work[field] for key in keys),
                "Keep the count, date and inventory linked to the observation")
    require(stored_work["count_correction"].count("For nine we had no blind second value on record.") == 1
            and "For nine we had no blind second value on record." not in stored_work["nine"],
            "State the correction to the nine blind records once")
    require("exclude" in stored_work["blind_rule"]
            and "internal" in stored_work["count_method"] and "same files" in stored_work["count_method"]
            and "selects the values itself" in stored_work["count_rule"],
            "Distinguish unknown records from exclusions and state the limits of the count")
    require("both calculations share" in stored_work["check_result"]
            and "28 of the 455" in stored_work["planted"] and "copy" in stored_work["planted"],
            "Keep both limits of the comparison program")
    require("D382" in stored_work["repeated"] and "within its stated error" in stored_work["repeated"],
            "Keep the D382 exception and its error qualification")
    require(set(a) == {"total", "first", "date", "time"} and count(a["first"]) and count(a["total"])
            and 115 <= a["first"] <= a["total"] == 126, "Check first finite values beyond leading colour")
    inventory = stored_work["inventory"]
    require(inventory == {"total": 477, "earlier": 351, "zero": 24}
            and all(count(n) for n in inventory.values())
            and inventory["total"] == inventory["earlier"] + a["total"],
            "Quark colour inventory differs")
    require(390 <= stored_work["checks"]["graphs"] <= colour_counts(stored_work)["complete"],
            "Second calculations require first values")
    checks = stored_work["checks"]
    for field, key in (("blind_limits", "unknown"), ("sign_check", "signs"),
                       ("pending_checks", "reruns"), ("missing_graphs", "missing")):
        names = re.findall(r"\bD[0-9]+\b", stored_work[field])
        require(len(names) == len(set(names)) == checks[key], "Check the named graphs against the count")
    open_fields = ("pending_checks", "missing_graphs", "loop_test", "last_three")
    open_graphs = re.findall(r"\bD[0-9]+\b", " ".join(stored_work[k] for k in open_fields))
    require(len(open_graphs) == len(set(open_graphs)) == colour_counts(stored_work)["nonzero"] - checks["graphs"],
            "Name each open graph exactly once")
    require(checks["graphs"] + checks["reruns"] + checks["missing"] == colour_counts(stored_work)["complete"],
            "Account for every graph with a first value")
    parts = stored_work["parts"]
    require(isinstance(parts, list) and len(parts) == 3
            and all(isinstance(row, list) and len(row) == 4 and count(row[1]) and row[1] > 0
                    and all(isinstance(row[i], str) and row[i].strip() for i in (0, 2, 3)) for row in parts)
            and len({row[0] for row in parts}) == len(parts)
            and sum(row[1] for row in parts) + second_values["zero"] == total,
            "Check the five parts against the leading-colour inventory and exact zeros")
    progress = stored_work["progress"]
    require(set(progress) == {"groups", "done", "finished", "second"}
            and all(count(n) for n in progress.values()) and progress["groups"] > 0
            and progress["done"] <= progress["groups"]
            and progress["second"] == progress["finished"] == progress["groups"],
            "Check group counts and second calculations at the two events")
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
        if "measured_digits" in row:
            m = row["measured_digits"]
            require(isinstance(m, dict) and isinstance(m.get("value"), str)
                    and re.fullmatch(r"[1-9]\d*", m["value"])
                    and isinstance(m.get("source"), str) and m["source"].strip() and count(m.get("points"))
                    and ((row["id"] in ("born_poles", "two_light", "two_loop_poles") and m.get("points") == 40)
                         or (row["id"] == "quark_nl1" and row["setting"] == "default"
                             and row["call"] == "loaded library" and m.get("points") == 11))
                    and isinstance(row["energies_TeV"], list) and row["points"] == len(row["energies_TeV"]) == 40
                    and row["refused"] == 0,
                    "Check measured digits, source and sample")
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
            if key == "accuracy":
                return scientific(counts[key])
            return escape(str(counts[key]))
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
    if data["quark_released"]:
        order["quark_nl1"] = (False, -1)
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


def timing_digits(row):
    src = row.get("source", row)
    setting = src.get("setting", "default")
    if "measured_digits" in src:
        target = "7 target, " if row["id"] == "quark_nl1" else ""
        return target + src["measured_digits"]["value"] + " measured"
    if row.get("scope"):
        # Historical gluon flags select the poles, not numerical precision.
        return "—"
    if setting == "digits=16":
        return "16 requested"
    if setting != "default":
        return setting
    if row["id"] == "quark_nl1":
        return "7 target"
    return "15–16 target" if row["id"] == "one_loop" else "—"


def call_scope(rows):
    kinds = {r["call"].split(" · ")[0] for r in rows}
    lines = []
    if "Fresh" in kinds:
        lines.append("<strong>Fresh</strong> starts a process.")
    if "Loaded" in kinds:
        lines.append("<strong>Loaded</strong> reuses the library.")
    if "Library" in kinds:
        lines.append("Library excludes setup.")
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
    if row["id"] == "two_loop_poles" and row["channel"] == "qqbar":
        return words(amps[row["id"]]["name"]) + " · " + TERMS["n1"]
    if row.get("scope"):
        return words(amps[row["id"]]["name"]) + " · " + {"4 HV": "all 4", "2 poles": "2 of 4"}[row["scope"]]
    return words(amps[row["id"]]["name"])


def chart(rows, amps, data):
    lo, hi = scale(rows)
    axis = "".join(f'<span style="left:{100*(p-lo)/(hi-lo):.4f}%">{duration(10**p, tick=True)}</span>'
                   for p in range(lo, hi+1))
    older = any(r.get("older") for r in rows)
    title = "One-core CPU time" if not older else "Older measurements"
    measured = any("source" in r for r in rows)
    if older and measured:
        title = "CPU time and older measurements"
    # One visible unit per row when all three times share their scale.
    # Mixed or incomplete measurements keep individual units.
    def timings(row):
        return as_time(row), duration(row.get("p95")), duration(row.get("max"))

    def same_unit(values):
        return all(" " in v for v in values) and len({v.rsplit(" ", 1)[1] for v in values}) == 1

    shared_unit = bool(rows) and not older and all(same_unit(timings(r)) for r in rows)
    unit_header = '<span role="columnheader">Unit</span>' if shared_unit else ""
    body = ""
    internal = False
    previous = None
    for index, r in enumerate(rows):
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
        # Paired rows share a heading and refer to it by ID on every screen.
        key = (label, r["channel"], r["call"].partition(" · ")[2], state)
        paired = key == previous and r["call"].startswith("Loaded")
        previous = key if r["call"].startswith("Fresh") else None

        def heading(kind, text, role):
            ref = f'aria-labelledby="{kind}-{index-1}"' if paired else f'id="{kind}-{index}"'
            return f'<div role="{role}" class="{kind}" {ref}><span>{text}</span></div>'

        values = timings(r)
        labels = [f' aria-label="{v}"' if shared_unit else "" for v in values]
        if shared_unit:
            unit = values[0].rsplit(" ", 1)[1]
            unit_cell = f'<div class="unit" role="cell">{unit}</div>'
            median, p95, maximum = (v.rsplit(" ", 1)[0] for v in values)
        else:
            median, p95, maximum = values
            unit_cell = ""
        body += f'''<div class="reading {state}{" distribution" if r.get("p95") or r.get("max") else ""}{" paired" if paired else ""}" role="row">
          {heading("series", label, "rowheader")}{heading("channel", CHANNELS[r["channel"]], "cell")}
          <div class="goal" role="cell">{escape(timing_digits(r))}</div>
          <div class="mode" role="cell">{escape(r["call"].partition(" · ")[0])}</div>{plot(r, lo, hi)}
          <div class="value" role="cell" data-label="{"Time" if "time" in r else "Median"}"{labels[0]}>{median}</div>
          <div class="tail" role="cell" data-label="95% below"{labels[1]}>{p95}</div>
          <div class="tail" role="cell" data-label="Slowest"{labels[2]}>{maximum}</div>{unit_cell}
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
        notes.append(words(amps["two_loop_poles"]["beam"]))
    guide = call_scope(rows)
    load_note = ""
    measured_calls = {r["id"] for r in rows if "measured_digits" in r.get("source", {})}
    measured_quark = "quark_nl1" in measured_calls
    measured_fast = bool(measured_calls - {"quark_nl1"})
    loaded = [r for r in rows if r["id"] == "quark_nl1" and "source" in r and r["call"].startswith("Loaded")]
    if loaded:
        load_note = (f'<p><strong>Quark {TERMS["n1"]} · timings</strong> '
                     'We attribute the time gap to machine load. We have not repeated the two calls at equal load. '
                     'Startup and loading took less than 0.1 s. '
                     'Fresh and Loaded give the same result at the same accuracy for a given setting.</p>')
        samples = {(r["source"]["setting"], r["source"]["points"]) for r in rows
                   if r["id"] == "quark_nl1" and "source" in r}
        if samples == {("default", 40), ("digits=16", 10)}:
            load_note += ("<p>We timed 40 events at the default 7-digit target and 10 with 16 digits requested. "
                          "With 10 events, the 95th percentile is the slowest time.</p>")
        setup_times = {r["source"]["setup_cpu_s"] for r in loaded}
        if len(setup_times) == 1 and None not in setup_times:
            load_note += f'<p>Loaded excludes {setup_times.pop():.3f} s to load the library once.</p>'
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
    if not older and any(r["source"]["setting"] == "digits=16" for r in rows) and all(
            r["source"]["points"] == (10 if r["source"]["setting"] == "digits=16" else 40) for r in rows):
        guide += " 40 events (10 requesting 16 digits)."
    if measured_quark and measured_fast:
        guide += (" Measured digits test rounding only. Formulas are shared. Quark remainder · 11 of 40 events compared"
                  " (Loaded only). Other measured rows · 40/40. Unmeasured · 16 requested, 15–16 target.")
    elif measured_calls:
        guide += " Measured minima over " + ("11 of 40 points." if measured_quark else "40 points.")
    preparation = setup_summary(setup)
    scope = ["From momenta to result."]
    if any(r["call"].startswith("Fresh") for r in rows):
        scope.append("Fresh includes startup.")
    if any(r["call"].startswith("Loaded") for r in rows):
        scope.append("Loaded excludes one-time setup.")
    scope_note = "<p>" + " ".join(scope) + "</p>"
    checks = ""
    if measured_quark:
        checks += (f"<p><strong>Quark {TERMS['n1']} · finite remainder</strong> Digits of the worst of the eight "
                   "printed sums, relative to its own size, at 11 of the 40 points, compared with the same program "
                   "at <code>digits</code> = 16.</p>"
                   "<p>We reran the loaded library only. The minimum was 10 digits at 0.550 TeV. At the ten points "
                   "timed with 16 digits, the minimum was 11 and the median 14. The other 29 points have only "
                   "the program’s own error estimate. The largest estimate over all 40 was "
                   f"{scientific('3.2e-10')} at 0.550 TeV.</p>"
                   "<p>Both settings share formulas and code, so this checks numerical accuracy only. For the four "
                   "sums where the default error dominates, the largest difference was 0.19 of the stated error. "
                   "For the other four, the reference error dominates. Differences reached 0.99 of the two "
                   "errors combined.</p>")
    if measured_fast:
        checks += ("<p><strong>40-point comparison</strong> Digits of the worst printed spin and colour sum at the worst "
                   "of the 40 points, real and imaginary part each relative to its own size, compared with values of "
                   "at least 16 digits from the option <code>digits</code> of the same project and from a separate "
                   "50-digit calculation.</p>"
                   f"<p>For {TERMS['n2']} we used the timed program of 23 Dec, not today’s library. "
                   "The option <code>digits</code> shares formulas with the fast calls. Only that option checked "
                   f"the ultraviolet shifts, quark two-loop poles and HV gluon poles at {TERMS['eps2']} and {TERMS['eps1']}. "
                   "These figures apply to the 40 points and do not cover the edge of phase space.</p>"
                   f"<p>Fresh and Loaded gave identical numbers at all 40 points for {TERMS['n2']} and at all five "
                   "points checked for each of the other five calls.</p>")
    if any(r["id"] == "born_poles" for r in rows):
        checks += "<p><strong>Earlier comparisons</strong> Born and poles · MadLoop, 5 points (170 values across both channels). No numerical difference is quoted.</p>"
    if any(r.get("scope") == "4 HV" for r in rows):
        checks += ("<p>All four gluon poles · independent check at 10 points, within 0.39 of the stated error. "
                   "Only the single pole has a stated numerical error.</p>")
    if any(r["id"] == "born_poles" or r.get("scope") == "4 HV" for r in rows):
        checks += "<p>These checks are separate from the timing sample.</p>"
    conditions = details("Benchmark details", checks + load_note + scope_note + preparation +
                         f'<p class="verdict"><strong>Precision fix</strong> {words(data["fix"])}</p>'
                         f'<p>{words(data["beam_error"])}</p><p>{words(data["duplicate_policy"])}</p>'
                         f'<p>{words(data["request_errors"])}</p>', "method")
    return f'''<figure class="chart">
      <figcaption><div><h3>Time per new point</h3><span>{title}</span></div>
        <div class="key">{badge("Released")}{badge("Under test") if internal else ""}{extra}
        <span class="marker"><b class="median"></b>Median</span><span class="marker"><b class="p95"></b>95th percentile</span>
        <span class="marker"><b class="max"></b>Slowest</span></div></figcaption>
      <p class="chartnote">{guide}</p>
      <div class="plot" role="table" data-units="{"row" if shared_unit else "cell"}" aria-label="CPU time per new point" style="--steps:{hi-lo}">
        <div class="ruler" role="row"><span role="columnheader">Amplitude</span><span role="columnheader">Channel</span><span role="columnheader">Digits</span><span role="columnheader">Call</span>
          <div class="axis" aria-hidden="true">{axis}</div><span role="columnheader"><b class="median"></b>{"Time" if extra else "Median"}</span><span role="columnheader"><b class="p95"></b>95% below</span><span role="columnheader"><b class="max"></b>Slowest</span>{unit_header}</div>
        {body}
      </div>
      <div class="chartnote"><p><strong>{words(data["duplicate_digits"])}</strong></p>
      {" ".join(notes)}</div>{conditions}
    </figure>'''


def event_time(f):
    return f'''<article id="event-time">
      <h3>One new event <span>No light-quark loop · 16 cores · Unreleased</span></h3>
      <dl class="event-cost">
        <dt>Measured</dt><dd>{words(f["timing"])} {words(f["shortfall"])}</dd>
        <dt>Estimated</dt><dd>{words(f["estimate"])} {words(f["gluon_cost"])}</dd>
      </dl>
    </article>'''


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


def quark_result(w):
    return f'<strong>{words(w["final_test"], quark_counts(w))} {words(w["limits"])}</strong>'


def table(amps, rows, quark):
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
        if key == "quark_nl1" and a["state"] == "Released":
            state += "<small>Reviewed</small>"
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
                check = words(a["check"])
                if key == "quark_nl1" and a["state"] == "Released":
                    check += ' <a href="#qqbar">All three tests ↑</a>'
                elif key == "quark_nl1":
                    check = f'{quark_result(quark)} {len(quark["sample"]["energies"])} new events. {check}'
                body += f'<td class="check" {span}>{check}</td>'
            body += "</tr>"
        groups.append(f'<tbody>{body}</tbody>')
    notes = []
    if not ram:
        notes.append("Peak memory unmeasured.")
    if errors:
        notes.append("Stated errors are relative estimates (median and maximum), not bounds.")
    return f'''<details class="named"><summary>Amplitudes, memory and errors</summary><div>
      <table class="amplitudes" aria-label="Named amplitudes, performance on one core and checks">
        <thead><tr>{head}</tr></thead>{"".join(groups)}</table>
      <p class="footnote">{" ".join(notes)}</p>
      <p class="limits">{" &nbsp; ".join(limits)}</p></div></details>'''


def calls(d):
    def timing(value):
        if value is None:
            return MISSING
        if isinstance(value, list):
            return "–".join(map(str, value))
        return str(value)

    rows = "".join(f'<tr><th scope="row">{words(label)} <code>{escape(name).replace("_", "_<wbr>")}</code></th>'
                   f'<td>{timing(low)}</td><td>{timing(high)}</td></tr>'
                   for name, label, low, high in d["rows"])
    notes = "".join(f'<p>{words(text)}</p>' for text in d["notes"])
    return f'''<div id="call" class="calls">
      <div><h3>Python examples</h3>
      <details><summary>Gluon poles</summary><div>
      <p>Five four-vectors in GeV as decimal strings (beams, top, antitop, Higgs). μ<sup>2</sup> in GeV<sup>2</sup>.</p>
      <pre><code>import pp_tth
poles = pp_tth.full_gluon_poles(
    momenta, "173.3", 125, "30625",
    digits=30)["digits"]</code></pre></div></details>
      <details><summary>One-loop example</summary><div>
      <p>One loop reaches ε² on request. Digits show numerical convergence for the printed event, no proof of the formulas.
      Check <code>reached_digits</code> (CLI exit 4 if short).
      <a href="{REPO}/blob/main/oneloop_live/README.md#a-chosen-number-of-correct-digits">Precision limits ↗</a></p>
      <pre><code>v = pp_tth.full_virtual("gg", momenta,
    "173.3", 125, "30625",
    last_epsilon_power=2,
    digits=30)["digits"]</code></pre>
      <p>For <code>"qqbar"</code> put the quark first. One refusal stops either batch.</p>
      <p>One loop · 1/(16π²), unit vertex couplings, no initial-state average.
      <a href="{REPO}#full-virtual-at-any-event">One-loop conventions ↗</a></p>
      <p>Gluon poles include their own one-loop input. For just the top two use <code>tree_poles_only=True</code> without <code>digits</code>.
      <a href="{REPO}#all-gluon-poles-in-one-call">Pole conventions ↗</a></p></div></details></div>
      <div><h3>1–130 digits on request {badge(d["state"])}</h3>
      <p>{words(d["missing"])}</p>
      <details><summary>Precision benchmarks</summary><div>
      <table class="requests" aria-label="CPU seconds per request by contribution and requested digits">
      <thead><tr><th scope="col">Contribution · CPU s</th><th scope="col">16 digits</th><th scope="col">30 digits</th></tr></thead>
      <tbody>{rows}</tbody></table>
      <p>{words(d["sample"])}</p>
      {notes}</div></details></div>
    </div>'''


def coverage(data):
    head = "".join(f'<th scope="col">{TERMS[k]} <span>{title}</span></th>'
                   for k, title in (("n2", "Two light loops"), ("n1", "One light loop"), ("n0", "No light loops")))
    body = ""
    for ch in ("qqbar", "gg"):
        counts = data["no_light"][ch]
        states = data["map"][ch]
        cells = f'<td>{badge(states["n2"])}</td>'
        if ch == "qqbar":
            cells += (f'<td>{badge(states["n1"])}</td><td>{badge(states["n0"])}'
                      f'<span class="range">Public tables cover {counts["done"]}/{counts["total"]} at 500 GeV (with top loops). No public call exists.</span></td>')
        else:
            cells += (f'<td><strong class="range verdict">FAIL · 24 Dec</strong>'
                      f'{badge(states["n1"])}<span class="range">We claim no result.</span></td>'
                      f'<td>{badge(states["n0"])}'
                      f'<span class="inventory">{counts["done"]:,} of {counts["total"]:,} released</span></td>')
        body += f'<tr><th scope="row">{CHANNELS[ch]} <span>→ {FINAL}</span></th>{cells}</tr>'

    return f'''<table class="map" aria-label="Finite two-loop coverage">
    <thead><tr><th scope="col">Finite terms</th>{head}</tr></thead><tbody>{body}</tbody></table>'''


def stage(label, value, total):
    quiet = " quiet" if value == total else ""
    bar = f'<progress aria-label="{label}" max="{total}" value="{value}"></progress>'
    value = f'{value} <span>/{total}</span>'
    return f'<div class="stage{quiet}"><span>{label}</span><strong>{value}</strong>{bar}</div>'


def group_table(title, w):
    complete = w["agree"] == w["total"]
    columns = ["Graph group", "Graphs"] if complete else ["Graph group", "Total", "Calculated", "Agree"]
    columns.append("Independent")
    head = "".join(f'<th scope="col">{label}</th>' for label in columns)
    rows = ""
    for i, (name, total, done, agree) in enumerate(w["groups"]):
        counts = [total] if complete else [total, done, agree]
        counts.append(w["independent"]["by_group"][i])
        cells = "".join(f"<td>{n}</td>" for n in counts)
        rows += f'<tr><th scope="row">{escape(name)}</th>{cells}</tr>'
    return (f'<table class="groups" aria-label="{title} graph groups">'
            f'<thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table>')


def quark_counts(w):
    sample = w["sample"]
    return dict(results=f'{sample["agreed"]:,}', events=len(sample["energies"]),
                total=w["total"], groups=len(w["groups"]))


def quark_details(w):
    first, sub, second = w["first"], w["independent"], w["second"]
    failed = "none failed" if first["failed"] == 0 else f'{first["failed"]} failed'
    covered = sum(n > 0 for n in sub["by_group"])
    energies = ", ".join(str(n) for n in w["sample"]["energies"])
    more = (f'<p><strong>New events</strong> √s = {energies} GeV.</p>'
            f'<p>“Independent” · one program, {covered} groups, {sub["written"]} of {w["total"] - w["zero"]} nonzero graphs. '
            f'Separate programs cover {len(w["groups"]) - covered} groups '
            f'({sub["remaining"]} nonzero and {w["zero"]} zeros).</p>')
    more += "".join(f'<p>{words(text)}</p>' for text in w["comparison"])
    more += (f'<p><strong>First test</strong> {escape(first["state"])} · '
             f'{first["judged"]} of {first["events"]} judged to 3 T, {failed}. '
             f'{first["events"] - first["judged"]} lacked precise references.</p>'
             f'<p><strong>{escape(second["verdict"])}</strong> {escape(second["rounds"])}</p>'
             f'<p>{words(second["failure"])} {words(second["limits"])} {words(second["cause"])}</p>'
             f'<p>{words(second["incomplete"])} {words(second["coverage"])}</p>')
    more += "".join(f'<p>{words(text)}</p>' for text in second["notes"])
    reference = " ".join(words(text) for text in [w["published"], *w["notes"]])
    return more + group_table("Quark annihilation", w) + f'<p>{reference}</p>'


def audit_card(w):
    return f'''<article class="work" id="qqbar">
      <h3>Quark annihilation <span>{Q} · {TERMS["n1"]}</span></h3>
      <div class="explain"><p>{quark_result(w)} {words(w["coverage"], quark_counts(w))}</p>
      <p>{words(w["differences"])}</p><p>{words(w["scope"])}</p>
      <p><strong>Package</strong> {words(w["next"])}</p></div>
      {details("Test limits and graph groups", quark_details(w))}</article>'''


def released_quark(data):
    w, r = data["work"]["qqbar"], data["release"]
    provenance = []
    if r["time"]:
        provenance.append(f'24 Dec {r["time"]} UTC')
    if r["commit"]:
        provenance.append(f'<a href="{REPO}/commit/{r["commit"]}">{r["commit"]}</a>')
    checks = "".join(f'<p>{words(text, quark_counts(w))}</p>' for text in r["checks"])
    more = ('<pre><code>import pp_tth\nresult = pp_tth.two_loop_light_finite(\n'
            '    "qqbar", momenta, 173.3, 125,\n    173.3**2, digits=16)</code></pre>'
            f'<p>{words(r["patch"])}</p><p>{words(r["patch_tests"])}</p><p>{words(r["review"])}</p>'
            f'<p>{words(r["convention"])} <code>quark-nl1 define</code> prints the scheme.</p>'
            f'<p>{words(r["separate"])}</p>'
            f'<p>{words(r["untested"])}</p>'
            f'<p>{words(r["sample"])}</p>'
            f'<p>{words(w["coverage"], quark_counts(w))} {words(w["differences"])}</p>' + quark_details(w))
    return f'''<article class="work" id="qqbar">
      <h3>Quark annihilation <span>{Q} · {TERMS["n1"]}</span>
      <span class="state released"><b aria-hidden="true"></b>Released, reviewed</span><span class="source">{" · ".join(provenance)}</span></h3>
      <div class="explain split">
      <div><p><code>two_loop_light_finite</code> {words(r["inputs"])}</p>
      <p>{words(r["digits"])}</p><p class="footnote">{words(r["limits"])}</p>
      <p>{words(r["beam"])}</p></div>
      <div class="checks">{checks}</div></div>
      {details("Python and tests", more)}</article>'''


def second_verdict(lines):
    """Render the fixed Markdown heading, paragraphs, lists and inline emphasis."""
    parts = []
    in_list = False
    for line in lines:
        item = line.startswith("- ")
        if item != in_list:
            parts.append("<ul>" if item else "</ul>")
            in_list = item
        if line:
            tag = "li" if item else "h4" if line.startswith("# ") else "p"
            text = escape(line[2:] if tag != "p" else line)
            text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
            text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
            parts.append(f"<{tag}>{text}</{tag}>")
    if in_list:
        parts.append("</ul>")
    return '<section class="blind-verdict">' + "\n".join(parts) + '</section>'


# Stands directly under the heading of the frozen card and is no part of its text.
FROZEN_WORDS = '<p class="dated">In this card on the two blind gluon tests, “author”, “agent”, “auditor” and “reader” mean sessions of an AI model, not people. The text of the card is frozen and stays as it was.</p>'


def gluon_card(w, test):
    counts = test | w
    history = f'''<p>On 24 Dec at {test["time"]} UTC, {test["failed"]} of {test["events"]} events failed.
      {words(w["discrepancy"], counts)} The second program refused {test["refused"]} graphs, leaving {test["untested"]} event untested.
      The other {test["met"]} met all limits and {test["tighter"]} met the tighter goal.</p>'''
    def topic(label, fields, intro=""):
        paragraphs = "".join(f'<p>{words(w[k], counts)}</p>' for k in fields)
        return f"<h4>{label}</h4>{intro}{paragraphs}"

    more = (
        second_verdict(w["verdict_lines"])
        + topic("Rehearsal before the draw", ("dress", "texts", "deadlines", "draw_trial", "freeze_list",
                                            "six", "plan", "opening", "repairs_trial", "folder"))
        + topic("Complete public events and timing", ("event", "timing", "comparison", "trials", "clock", "gate"))
        + topic("Branch choices and audit", ("branch_news", "fault", "further_rules", "repairs", "review", "open_repair", "package", "erratum",
                                         "reruns", "tables", "box_errors"))
        + topic("Public trials", ("public_trials", "trial_limits", "refusal", "high"))
        + topic("Refusals and replacements", ("rehearsal", "safety", "box_refusal", "box_rate", "replacements"))
        + topic("Rules for the blind test", ("second_status", "pair_rule", "pair_cut", "range", "scope", "tolerance", "repeat_trials"))
        + topic("Comparison programs", ("record_tests", "reader", "records", "cross_check", "judges"))
        + topic("Programs and checks", ("clearance", "repeat_checks", "madloop", "repeat_scope", "error_check",
                                        "first_limits", "control", "run", "audit", "audit_limits"))
        + topic("Third calculation", ("third_check", "triangles", "public_818", "third", "third_inputs"))
        + topic("Authors and shared inputs", ("shared", "formulas", "authors", "common", "library", "prior"))
        + topic("Why the first test failed", ("cause", "mechanism", "precision", "sensitivity", "future", "repeat", "finding",
                                                "method", "limits", "procedure", "floor", "late_check", "outside"), history)
    )
    return f'''<article class="work" id="gg">
      <h3>Gluon fusion <span>{G} · {TERMS["n1"]}</span></h3>
      {FROZEN_WORDS}
      <div class="explain">
      <p><strong class="verdict">{test["verdict"]} · 24 Dec · {test["failed"]}/{test["events"]} events failed, {test["untested"]} untested. Not approved. No gluon result or public call.</strong></p>
      <p>{words(w["next"])} {words(w["needed"])}</p>
      <p>{words(w["status"])}</p></div>
      {details("Blind test, trials and limits", more)}</article>'''


def starting_table(d):
    rows = "".join(f'<tr><th scope="row">{words(label)}</th><td>{total:,}</td>'
                   f'<td>{equal:,}</td><td>{other}</td></tr>' for label, total, equal, other in d["rows"])
    return f'''<details id="starting"><summary>Starting expressions · 64 incomparable graphs</summary>
      <div class="split"><table class="audit" aria-label="Independent derivation of starting integrands">
      <thead><tr><th scope="col">Channel</th><th scope="col">Graphs</th><th scope="col">Equal</th>
      <th scope="col">Not comparable</th></tr></thead><tbody>{rows}</tbody></table>
      <div><p>{words(d["method"])}</p><p>{words(d["limits"])}</p><p>{words(d["untested"])}</p></div></div>
      </details>'''


def top_card(d):
    rows = ""
    finite = finite_rows(d)
    within = sum(row[3] <= 3 for row in finite)
    pending = '<p>Third event in calculation.</p>' if d["third_event"] is None else ""
    for event, basis, gap, ratio, uncertainty in finite:
        flag = ' class="differs"' if ratio > 3 else ""
        rows += (f'<tr{flag}><th scope="row">{event}</th><td>{NH} {TERMS[basis]}</td>'
                 f'<td>{scientific(gap)}</td><td>{scientific(uncertainty)}</td><td>{ratio}</td></tr>')
    count_text = f"{within}/{len(finite)}"
    more = "".join(f'<p>{words(d[k])}</p>' for k in ("top_limit", "top_runs", "top_goal", "top_notes", "top_check"))
    if d["third_event"] is not None:
        more += f'<p>{words(d["third_notes"])}</p>'
    table = f'''<table class="audit" aria-label="Finite parts against published results">
      <thead><tr><th scope="col">Event</th><th scope="col">Term</th>
      <th scope="col">Relative gap</th><th scope="col">Published relative error</th><th scope="col">Gap / summed errors</th></tr></thead>
      <tbody>{rows}</tbody></table>'''
    events = "three" if d["third_event"] is not None else "two"
    current = "" if d["third_event"] is None else ("<p>On the size of our own errors see “Checks against published numbers” in the progress above.</p>")
    comparison = (f'<p>With the old error estimates, {count_text} finite parts agreed within 3 summed errors '
                  f'across {events} published events.</p>{current}<p>{words(d["top_plan"])}</p>')
    return f'''<article class="work" id="top-loop">
      <h3>One top loop <span>{Q} · {NH}</span></h3>
      <div class="explain">
      <p><strong class="verdict">Using the old errors at event 1, {TERMS["d33"]} differs by 3.1 summed errors. The cause is not known.</strong></p>{pending}
      <p>{words(d["top_budget"])}</p>
      <p>{words(d["top_next"])}</p></div>
      {details("Published comparison", comparison + table + more)}</article>'''


def leading_table(d):
    counts = d["progress"]
    rows = "".join(f'<tr><th scope="row">{words(label, counts)}</th><td>{size}</td>'
                   f'<td>{words(first, counts)}</td><td>{words(second, counts)}</td></tr>'
                   for label, size, first, second in d["parts"])
    return f'''<table class="parts" aria-label="Leading colour by part and event">
      <thead><tr><th scope="col">Part</th><th scope="col">Graphs</th>
      <th scope="col">500 GeV</th><th scope="col">693.2 GeV</th></tr></thead>
      <tbody>{rows}<tr><th scope="row">One call</th>
      <td colspan="3">Seven points · 480 GeV to 1 TeV · test conditions met, not public</td></tr></tbody></table>'''


def gluon_poles(p):
    tests = "".join(f'<tr><th scope="row">{TERMS[power]}</th><td>{energy}</td><td>{graphs}</td>'
                    f'<td>{scientific(gap)}</td><td>{scientific(error)}</td></tr>'
                    for power, energy, graphs, gap, error in p["rows"])
    classes = "".join(f'<tr><th scope="row">{escape(label)}</th><td>{zero:,}</td><td>{one:,}</td>'
                      f'<td>{total:,}</td></tr>' for label, zero, one, total in p["classes"])
    extra = "".join(f'<p>{words(p[key])}</p>'
                    for key in (
        "precision", "weak", "repair", "second_energy", "path",
        "test", "limits_detail", "checks", "tail", "numbers", "repeat", "shared", "start", "transport",
        "earlier", "rules", "factors"))
    return f'''<article id="gg-poles">
      <h3>Gluon poles <span>No closed light-quark loop</span></h3>
      <p class="warning">{words(p["carried"])}</p>
      <p><strong>{words(p["new"])}</strong> {words(p["result"])}</p>
      <p class="verdict">{words(p["limits"])}</p>
      <details><summary>Pole checks and limits</summary><div>
      <p id="gg-n5"><strong>{words("{N5}")} · 500 and 693 GeV</strong> {words(p["paths"])}</p>
      <p>{words(p["path_counts"])}</p>
      <p>{words(p["second_path"])}</p>
      <p>{words(p["replacements"])}</p>
      <p>{words(p["condition"])}</p>
      <p>{words(p["suspension"])}</p>
      <p>{words(p["second_pass"])}</p>
      <p>{words(p["withdrawn"])}</p>
      <p>{words(p["again_500"])}</p>
      <p>{words(p["reruns"])}</p>
      <p>{words(p["turns"])}</p>
      <p>{words(p["error_rule"])}</p>
      <p>{words(p["again_693"])}</p>
      <p class="warning">{words(p["recheck"])}</p>
      <p>{words(p["powers"])}</p>
      <table class="groups poles"><caption>{words(p["scale"])}</caption>
        <thead><tr><th scope="col">Colour<br>power</th><th scope="col">GeV</th><th scope="col">Nonzero<br>graphs</th>
        <th scope="col">Difference</th><th scope="col">Counted<br>error</th></tr></thead>
        <tbody>{tests}</tbody>
      </table>
      <p>{words(p["fit"])}</p><p>{words(p["raised"])}</p>
      {extra}
      </div></details>
    </article>
    <article id="gg-counts">
      <h3>{words(p["coverage"])} <span>{words(p["stamp"])}</span></h3>
      <table class="groups" aria-label="Graph counts by number of closed top loops">
        <thead><tr><th scope="col">Closed top loops</th><th scope="col">None</th><th scope="col">One</th><th scope="col">All</th></tr></thead>
        <tbody>{classes}</tbody>
        <tfoot><tr><th scope="row">Total</th><td>2,092</td><td>985</td><td>3,077</td></tr></tfoot>
      </table>
      <p>{words(p["hold"])}</p>
      <details><summary>Counting rules</summary><div>
        <p>{words(p["inventory"])} {words(p["other_energy"])}</p>
        <p>{words(p["coefficients"])}</p>
        <p>{words(p["settings"])}</p><p>{words(p["way"])}</p>
        <p>{words(p["correction"])}</p><p>{words(p["meaning"])}</p><p>{words(p["gaps"])}</p>
      </div></details>
    </article>'''


def finite_groups(f):
    return f'''<dl class="finite-steps">
        <dt>{words(f["light"])}</dt><dd>{words(f["table"])} {words(f["forecast"])}</dd>
        <dt>{words(f["heavy"])}</dt><dd>{words(f["poles"])}</dd>
        <dt>{words(f["double"])}</dt><dd>{words(f["done"])}</dd>
      </dl>'''


def stored(d):
    counts = d["leading"] | d["second_values"] | {"groups": d["progress"]["groups"]}
    twice = counts["blind"] + counts["not_blind"]
    nonzero = counts["total"] - counts["zero"]
    a = colour_counts(d)
    lower = ("Both lower poles need the remaining graphs." if a["remaining"]
             else "The two lower poles still need testing.")
    repeats = d["repeats"]
    checks = d["checks"]
    comparison = dict(a, **checks, day=date.fromisoformat(checks["date"]).strftime("%d %b"))
    covered = ("State of 26 December · Every graph with a sealed first value has an accepted second value."
               if checks["graphs"] == a["complete"] else
               f'Awaiting a blind repeat · {checks["reruns"]}. Without a valid second value · {checks["missing"]}.')
    missing = (f'<p><strong>No valid second value at {escape(checks["time"])} UTC</strong> '
               f'{words(d["missing_graphs"])}</p>' if checks["missing"] else "")
    f, programs, errors = d["finite_plan"], d["programs"], d["start_errors"]
    first = stage("First values", a["complete"], a["inventory"])
    second = stage("Second values", a["checked"], a["nonzero"])
    q, g = d["closure"]["quark"], d["closure"]["gluon"]
    inventory = d["inventory"] | {"leading": counts["total"]}
    leading = "".join(f'<p>{words(text, counts)}</p>' for text in
                      [d["shared"], *d["repeat"]])
    cost = words(d["cost"], {"open": format(d["gg"]["open"], ",")})
    method = " ".join(words(text) for text in d["gluon_notes"])
    return f'''<div class="stored">
      <div>{gluon_poles(d["gluon_poles"])}</div>
      <div><article id="start-errors">
      <h3>{words(errors["title"])}</h3>
      <p><strong>{words(errors["finding"])}</strong></p>
      <p class="warning">{words(errors["finite"])}</p>
      <details><summary>Runs and planted faults</summary><div>
        <p><strong>Error estimates</strong> · {words(errors["program"])}</p>
        <p>{words(errors["limits_program"])}</p>
        <p><strong>Missing solution types</strong> · {words(errors["missing"])}</p>
        <p>{words(errors["margin"])}</p>
        <p><strong>Stopping point</strong> · {words(errors["stop"])}</p>
        <p><strong>Constant term</strong> · {words(errors["large"])}</p>
        <p><strong>Precision along the path</strong> · {words(errors["loss"])}</p>
        <p>{words(errors["precision"])}</p>
        <p><strong>Other missed errors</strong> · {words(errors["cancellation"])}</p>
        <p>{words(errors["known"])}</p>
        <p><strong>Turns around zero mass</strong> · {words(errors["equal"])} {words(errors["turn_test"])}</p>
        <p>{words(errors["rule"])} {words(errors["evidence"])}</p>
        <p>{words(errors["method"])}</p>
        <p><strong>Exact checks</strong> · {words(errors["impact"])}</p>
        <p>{words(errors["latest"])}</p>
        <p>{words(errors["inside"])}</p><p>{words(errors["outside"])}</p>
        <p><strong>Blind reading</strong> · {words(errors["reading"])}</p>
        <p>{words(errors["misses"])}</p>
      </div></details>
      </article>
      <article id="qq-finite">
      <h3>Quark finite part <span>No light loops · 500 GeV</span></h3>
      <p><strong>{words(f["result"])}</strong></p>
      <p class="verdict">{words(f["scope"])}</p>
      <p><strong>{words(f["withdrawal"])}</strong></p>
      <p>{words(f["lines"])}</p>
      <details><summary>Methods and costs</summary><div>
      <p>{words(f["breakdown"])}</p>
      <p>{words(f["progress"])}</p>
      <p>{words(f["carried"])}</p>
      <p>{words(f["size_rule"])}</p>
      <p>{words(errors["limits"])}</p>
      <p><strong>Starting errors</strong> · {words(errors["cause"])}</p>
      <p>{words(errors["repeat"])} {words(errors["ongoing"])}</p>
      <p>{words(errors["outcome"])}</p>
      <p>{words(errors["detail"])}</p><p>{words(errors["sample"])}</p>
      {finite_groups(f)}
      <p class="verdict">{words(f["families"])}</p>
      <p>{words(f["detail"])}</p><p>{words(f["top"])}</p><p>{words(f["addition"])}</p>
      <p><strong>Time per new event</strong> · {words(f["costs"])}</p>
      <p><strong>Integral programs</strong> {words(programs["public"])}</p>
      <p>{words(programs["fast"])}</p><p>{words(programs["fits"])}</p>
      <p>{words(programs["repeat"])}</p>
      <p><strong>477 graphs without closed quark loops</strong></p>
      <div class="explain"><p>{words(d["count_now"], comparison)}</p>
      <p>{words(d["check_summary"], comparison)}</p></div>
      <div class="counts">{first}{second}</div>
      <div class="explain">
      <dl class="event-cost" aria-label="Time per new all-colour quark event">
        <dt>Measured</dt><dd>{words(d["today"])}</dd>
        <dt>Transport</dt><dd>{words(d["transport_time"])}</dd>
        <dt>Status</dt><dd>{words(d["missing_runtime"])}</dd>
      </dl>
      <p class="verdict">{words(d["open_status"])}</p>
      <p>{words(d["last_news"])}</p></div>
      <p class="verdict"><strong>Transport audit</strong> {words(programs["current"])}</p>
      <p>{words(d["transport_approval"])}</p>
      <p>{words(d["transport_audit"])}</p>
      <p class="verdict">{words(d["line_check"])}</p>
      <p><strong>Measured costs</strong> {words(d["cost_parts"])}</p>
      <p>{words(d["transport_check"])}</p>
      <p class="verdict">{words(d["growth"])}</p>
      <p><strong>Second event</strong> {words(d["second_event"])}</p>
      <p>{words(d["stored_693"])}</p>
      <p class="verdict">{words(d["angle"])}</p>
      <p>{words(d["repeat_693"])}</p>
      <p class="verdict">{words(d["exchange"])}</p>
      <p>{words(d["wrong_event"])}</p>
      <p>{words(d["paths_693"])}</p>
      <p><strong>Still missing</strong> {words(d["event_gap"])}</p>
      <p>{words(d["subtraction"])}</p>
      <p><strong>Program test at 500 GeV</strong> {words(d["chain_500"])}</p>
      <p>{words(d["chain_limits"])}</p>
      <p>{words(d["chain_guard"])}</p>
      <p><strong>Products and insertions</strong> {words(d["inventory_news"])}</p>
      <p>{words(d["products"])}</p>
      <p><strong>Published formula test</strong> {words(d["formula_news"])} {words(d["formula"])}</p>
      <p>{words(d["formula_limits"])}</p>
      <p><strong>Current count</strong> {words(d["comparison_types"], comparison)}</p>
      <p>{covered} {words(d["pending_checks"])}</p>{missing}
      <p><strong>No sealed first value</strong> {words(d["loop_test"])}</p>
      <p>{words(d["next_runs"])}</p><p>{words(d["last_three"])}</p>
      <p>{words(d["schedule"])}</p>
      <p>{words(d["last_check"])}</p>
      <p>{words(d["last_paths"])}</p>
      <p>{words(d["last_limit"])}</p>
      <p>{words(d["shared_method"])} {words(d["check_result"])}</p>
      <p class="verdict">{words(d["open_gap"])}</p>
      <p><strong>First sum rehearsal</strong> {words(d["dry_run"])}</p>
      <p><strong>Reduction equations</strong> {words(d["equations"])}</p>
      <p><strong>Second calculation</strong> {words(d["rechecks"])}</p>
      <p class="verdict">{words(d["correction_scope"])}</p>
      <p>{words(d["repeat_review"])}</p>
      <p><strong>Outer steps</strong> {words(d["outer"])}</p>
      <p>{words(d["repeat_history"])}</p>
      <p>{words(d["error_growth"])}</p>
      <p>{words(d["repeat_reason"])}</p>
      <p>{words(d["error_screen"])}</p>
      <p><strong>First calculation</strong> {words(d["first_review"])}</p>
      <p>{words(d["affected"])}</p>
      <p><strong>Direct check</strong> {words(d["integral_trial"])}</p>
      <p>{words(d["integral_limits"])}</p>
      <p><strong>How we count</strong> {words(d["count_method"])} {words(d["blind_rule"])} {words(d["count_rule"])}</p>
      <p>{words(d["count_review"])}</p>
      <p>{words(d["blind_limits"], comparison)}</p><p>{words(d["ratio_detail"], comparison)}</p>
      <p><strong>Six bubble pairs</strong> {words(d["sign_check"], comparison)}</p>
      <p class="verdict">{words(d["count_correction"])}</p>
      <p><strong>Which of the 390 were blind?</strong> {words(d["count_audit"])}</p>
      <p>{words(d["alternatives"])}</p><p>{words(d["nine"])}</p>
      <p>{words(d["rerun_detail"])}</p>
      <p><strong>Limits of the check</strong> {words(d["audit_limits"])}</p>
      <p><strong>What the calculations share</strong> {words(d["shared_algebra"])}</p>
      <p>{words(d["planted"])}</p>
      <p>{words(d["repeated"], repeats)}</p>
      <p>{words(d["daily"], a)}</p>
      <p>{words(d["retry"])}</p><p>{words(d["failure"])}</p>
      <p>{words(d["zero_lists"])}</p><p>{words(d["mass_check"])}</p>
      <p>{words(d["integrands"])}</p>
      <p>{words(d["sum_plan"])}</p>
      <p><strong>Poles at new events</strong> {words(d["pole_result"])}</p>
      <p>{words(d["new_groups"])}</p>
      <p>{words(d["transport"])}</p>
      <p>{words(d["prediction"])} {lower} <strong>{words(d["pole_limit"])}</strong></p>
      <p>{words(d["nonplanar"])}</p>
      <p>{words(d["pole_method"])}</p><p>{words(d["conventions"])}</p>
      <p class="verdict">{words(d["start_fix"])}</p>
      <p>{words(d["starts"])} {words(d["start_detail"])}</p>
      <p>{words(d["remainder"])}</p><p>{words(d["constants"])}</p><p>{words(d["independent"])}</p>
      <p>{words(d["comparison"])}</p><p>{words(d["direct"])}</p>
      <p>{words(d["audit"])}</p>
      <p><strong>Quark colour factors · {inventory["earlier"]} finished earlier + {a["total"]} in this set.</strong> {words(d["colours"], inventory)}</p>
      <p>{words(d["pilots"])}</p>
      <p><strong>Quark</strong> {q[0]} of {q[2]} integral groups close. {words(d["su3"])}</p>
      <p><strong>Gluon</strong> {g[1]} of {g[2]} further families tried, {g[0]} close, {g[2] - g[1]} untried. {words(d["gluon"])}</p>
      <p>{cost} {method}</p></div></details></article>
      <h3>Leading colour <span>Quarks without top loops</span></h3>
      <div class="explain">
      <p>{words(d["leading_summary"])}</p>
      <p class="verdict">{words(d["leading_gap"])}</p>
      </div>
      <details><summary>Tests and limits</summary><div>
      <p>{words(d["limit"])}</p>
      <p>{words(d["leading_plan"])}</p>
      <p>{words(d["runtime"])}</p><p>{words(d["any_event"])}</p><p>{words(d["sample"])}</p>
      <p>{words(d["threshold"])} {words(d["next"])}</p>
      <p>{words(d["before_release"])}</p><p>{words(d["acceptance"])}</p><p>{words(d["light_code"])}</p>
      <p><strong>Earlier steps without light loops</strong></p>
      {leading_table(d)}
      <p>500 GeV · {counts["blind"]} repeated without seeing the first value, {counts["not_blind"]} nonblind repeats, {counts["integrals"]} integral checks only, {counts["zero"]} exact zeros.</p>
      <p>693.2 GeV · all {nonzero} nonzero graphs calculated twice. The last {d["parts"][-1][1]} agree only as sums of {counts["groups"]} groups. At 500 GeV, {twice} calculated twice, some only in pair or group sums. Both counts unaudited.</p>
      {leading}
      <p><strong>Known errors</strong> {words(d["errors"])}</p></div></details>
      </div>
    </div>'''


def history(data):
    series = history_counts(data)
    days = sorted(set().union(*series.values()))[-7:]
    dates = [date.fromisoformat(day) for day in days]
    month = dates[0].strftime("%b") if len({day.month for day in dates}) == 1 else ""
    header = "".join(f'<th scope="col">{day:%d}</th>' if month else
                     f'<th scope="col">{day:%d} <span class="month">{day:%b}</span></th>' for day in dates)
    rows = ""
    for key, (name, _, total) in graph_series(data).items():
        name += " (" + TERMS["n0" if key in ("all_colours", "checked") else "n1"] + ")"
        name += f' <span>/{total}</span>'
        if key == "gg":
            name += '<br><strong class="verdict">FAIL · 24 Dec</strong>'
        if key == "checked" and "2026-12-25" in days:
            name += '<br><strong class="verdict">25 Dec corrected</strong>'
        cells = ""
        for day in days:
            n = series[key].get(day)
            if n is None:
                cells += '<td>—</td>'
            else:
                corrected = key == "checked" and day == "2026-12-25"
                mark = f' class="verdict" aria-label="{n} corrected"' if corrected else ""
                cells += f'<td{mark}>{n}<span><b style="width:{100*n/total:.3f}%"></b></span></td>'
        rows += f'<tr><th scope="row">{name}</th>{cells}</tr>'
    period = f"{dates[0].day}–{dates[-1].day} {month}" if month else "Graph counts"
    return f'''<div class="daily"><h3>Graphs by day</h3>
      <details><summary>{period} · <strong class="verdict">FAIL · 24 Dec</strong></summary><div>
      <table class="history"><thead><tr><th scope="col">{month or "Stage"}</th>{header}</tr></thead><tbody>{rows}</tbody></table></div></details></div>'''


def highlights(data, stamp):
    events = sorted((e for e in data["log"] if recent(e, stamp)), key=sort_time, reverse=True)
    # A failed test and failed blind checks stay in the headlines as long as there is other news, also after 24 hours.
    failed = [e for e in data["log"] if e.get("highlight", "").startswith("FAIL ·") and entry_time(e) <= stamp]
    checks = [e for e in data["log"] if "blind checks FAILED" in e.get("highlight", "") and entry_time(e) <= stamp]
    if events and failed:
        newest = max(failed, key=sort_time)
        events += [e for e in (newest, *checks) if not any(e is x for x in events)]
    chosen = sorted((e for e in events if e.get("highlight")),
                    key=lambda e: (not e.get("failure"), e.get("priority", 100)))
    return (chosen or events)[:10]


def logbook(data, stamp):
    events = sorted(data["log"], key=sort_time, reverse=True)
    visible = [e for e in events if not e.get("folded") and recent(e, stamp)][:2]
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
                label = words(e["text"], e.get("counts"))
                if e.get("failure"):
                    label = f'<strong class="verdict">{label}</strong>'
                items += f'<li><time>{escape(clock)}</time><span>{label}</span>{mark}</li>'
            content += f'<div class="day"><h4>{when.strftime("%d %b %Y")}</h4><ul>{items}</ul></div>'
        return content

    note = "<p>Bulletin 425 is board message 427.</p>" if "2026-12-29" in older else ""
    return f'''<div class="log" id="log"><div><h3>Daily log <span>UTC</span><span class="legend"><b class="new"></b> Last 24 hours</span></h3>
      {timeline(current)}</div>{details("Other entries", note + timeline(older)) if older else ""}</div>'''


def latest(data, stamp):
    counts = quark_counts(data["work"]["qqbar"])
    colours = colour_counts(data["no_light"])
    counts.update(checked=colours["checked"], nonzero=colours["nonzero"])
    lines = ""
    for e in highlights(data, stamp):
        limits = f'<span class="scope">{words(e["limits"])}</span>' if e.get("limits") else ""
        label = words(e.get("highlight", e["text"]), e.get("counts", counts))
        if e.get("failure") or label.startswith("FAIL ·"):
            label = f'<a class="verdict" href="#gg">{label}</a>'
        elif label.startswith("Gluon poles · " + TERMS["N5"]):
            label = f'<a href="#gg-n5">{label}</a>'
        elif label.startswith("Starting errors"):
            label = f'<a href="#start-errors">{label}</a>'
        elif label.startswith("Gluon poles ·"):
            label = f'<a href="#gg-poles">{label}</a>'
        elif label.startswith("Comparison with a published value ·"):
            label = f'<a href="#p-published-gluon">{label}</a>'
        elif label.startswith(("Gluons with one light-quark loop · The third", "Gluons with one light-quark loop · The finite sum after")):
            label = f'<a href="#p-gluon-light">{label}</a>'
        elif label.startswith(("Blind test of six gluon graphs", "Blind test of eight gluon graphs")):
            label = f'<a href="#what-is-left">{label}</a>'
        elif label.startswith("Blind test of 117 quark graphs"):
            label = f'<a href="#p-quark-rules">{label}</a>'
        elif label.startswith("All two-loop parts at 600 GeV ·"):
            label = f'<a href="#p-complete-event">{label}</a>'
        elif label.startswith("Three of 27 published quark numbers"):
            label = f'<a href="#g-published">{label}</a>'
        elif label.startswith("Correction:"):
            label = f'<strong class="verdict">{label}</strong>'
        elif label.startswith(("For gluons at 500 GeV", "Gluons at 500 GeV · Since")):
            label = f'<a href="#first-gluon-number">{label}</a>'
        elif label.startswith("Quarks ·"):
            label = f'<a href="#qq-finite">{label}</a>'
        lines += f'<li>{label}{limits}</li>'
    return f'''<aside><a href="#log">Latest developments <span aria-hidden="true">↘</span></a>
    <ul>{lines or "<li>No changes recorded in this update.</li>"}</ul></aside>'''


# The progress block. Campaign shorthand never reaches the public page.
INTERNAL = re.compile(r"\bHOLD\b|\bM[0-9a-f]{4,}|\bD\d{3,}|\b\d+-add\d*|\b(?:sha256|seal(?:s|ed)?)\b", re.I)
STEPS = {"done": "Done", "running": "Running", "waiting": "Waiting"}
# A step may also be open: a difference that nobody has explained yet.
STEP_WORDS = {**STEPS, "open": "Open"}
# The only words on what an error estimate means. They stand beside each of the two numbers and nowhere else.
ESTIMATE = "The error is an estimate, not a strict bound; it may be too small by a factor of a few, which would still be well below the goal."
ITEM = {"id", "group", "name", "unit", "total", "done", "running", "missing_text", "expected_text",
        "state", "source", "updated_utc"}
# Weak points of both numbers. Word for word.
def common_factor(kind):
    return (f"A common factor that is wrong only from the fourth order in ε on would not be seen by the poles. Two complete {kind} graphs agree with an exact formula through the finite part, "
            "so such a factor is excluded up to the single graphs; the step from the graphs to the sum is tested separately.")


COARSE = "Some integrals were calculated with coarser settings; the effect, measured for 333 graphs and assumed for 1,838 others (26 are in neither group), is far below the error."
# The third gluon number, word for word: what it is, its error and what is not in it, the sets of ε values, the poles.
NUMBER = (
    "Since 1 January, 04:33 UTC, a third number replaces the second as the provisional one. In 24 of the 2,197 two-loop graphs, integrals that had been calculated once were replaced by integrals calculated twice. Two programs agree in all 188 numbers. " + SEALED_LIMIT + " This says nothing about the graphs that did not change.",
    "The estimated error is about {9e-12} GeV⁻², 0.30 of that of the second number. " + ESTIMATE + " Not in it: three integrals of the finite part have no second value (07:03 UTC, 1 January); when the number was formed, ten were not protected in this way. Both sets of integrals come from the same program and author.",
    "104 two-loop graphs still have only one set of ε values.",
    "All pole sums cancel: 32 of 32 rows in one program, 34 of 34 in the other. The largest difference is 1.4 per cent of the limit. At 3 of 128 places the stated errors add up to more than the limit; these sums test little.")
BARE = "It is the bare amplitude, not renormalised. Correction, 1 January: until now this card called it the finite part after renormalisation and infrared subtraction; the paper that stands beside the third number says bare."
OPEN_TEN = "Ten integrals of the finite part were not protected by a second calculation when this number was formed. Two of them had a second value with too few digits, which left about {3e-10} GeV⁻² open beside the estimated error; both have one with enough digits now. No second value contradicts the first. The number stays as it is."
NUMBER_OF = "N: number of colours"
HEADLINE = NUMBER[0].split("one. ", 1)[0] + "one."
# Two pieces of news, each with its main limit.
TOP_LINES = [
    "Complete two-loop result at six events: provisional, no cross section; most finite parts without light-quark loops calculated once.",
    "Blind tests at single events agree: gluons with one light-quark loop (before: FAILED, INCOMPLETE), 117 quark graphs (first run FAILED), a few gluon graphs at 500, 600 and 693 GeV. Three published quark numbers differ, one unexplained."]
# How a wrong sign would be seen. Word for word.
SIGNS = ("How a single wrong sign would be seen: at one event only, by the poles for 13,494 of 15,166 lines, or by the comparison of the two events for 15,088. "
         "The same wrong sign at both events in the other 1,672 lines (319 graphs), or the same mistake in the finite part at both events, is seen by neither. "
         "There the test of the numerators and labels and the second calculations are the check, with gaps: 20 value files are outside the first, and most graphs have no part in the new second calculations.")
# The first complete number: what must always stand beside it. The value itself is not published.
RESULT = {"text": (ESTIMATE, "one event at 500 GeV", "provisional", "one part of one channel", "not a cross section", "not adopted",
                   "process is not finished", "The same part for gluons has a third number since 1 January, 04:33 UTC", "both the part without light-quark loops", "Closed top loops are included", "The gluon number is the bare amplitude, not renormalised", "not yet the physical result", "value is not shown", "project owner",
                   "after renormalisation and infrared subtraction in the minimal scheme"),
          "short": ("Weak points", "Limits of the 630 second values", "288 come from different equations", "212 lines are products or simple integrals", "130 use the same equations and the same added mass", "114 of them", "weakest kind", "For 157 lines", "all 114 integrals of the second calculation agree with the first one to about 37 digits; 91 of them also agree with calculations of other graphs, to 31 digits or better", "two calculations, not two independent programs", "for 343 of the 418 lines", "for the other 75 it is very probable", "212 products and simple integrals were not examined", "parts of the programs have a common origin", "says nothing about the error of the whole sum", "22 of 205 lines", "no usable second value", "share older parts of two programs", "unexplained difference from published numbers", "one of nine finite parts does not agree. A second one is in the part with one light-quark loop", common_factor("quark"),
                    "The effect on the second values was not calculated.", "For 144 lines both values come from coarser settings."),
          "agreed": ("frozen before", "24 pole sums", "no blind test", "one graph at one power", "For all 630 nonzero lines the finite part agrees within the errors with a second value that was calculated separately", "477 graphs without a closed top loop",
                     "248 when the number was opened", "382 in comparisons made afterwards", "No comparison at the finite order disagreed",
                     "Correction, 30 December", "553 lines", "For 18 of these that was wrong", "for most of the others it was checked only afterwards or not one by one", "about 04:30 UTC", "386 lines (364 and 22)", "all four poles", "absolute size", "same tables"),
          "weak": ("The last 20 of the 630 lines", "too weak to count", "too wide", "69 more lines, which had no second value that counts",
                   "Of the 630, 288 have", "other equations", "For the other 130 see the limits above", "weaker test", "may share a mistake", "75 lines of 50 bubble graphs", "same idea", "15 of these lines", "same textbook formula", "137 lines of 90 graphs", "another method", "Four of the lines", "with a reservation", "in the transport and the arithmetic", "For 19 of the 64", "have not recorded", "repeated for all quark runs only after", "205 lines", "22 were not compared", "no usable second value",
                   "382 lines were compared after the opening", "A further 69", "the last 20 at midnight", "fixed by 26 December", "rules were fixed before", "for them too the rule for “agree” was written down", "has not seen the number",
                   "share older parts of two programs", "common mistake would not be seen there", "Earlier states of the first values", "share their coefficients",
                   "estimated error", "fifty times below", "39 of the 205", "not measured", "one event", "not a cross section", "not adopted"),
          "more": ("72 lines", "no pole test protects", "may be too small", "two closed top loops", "only by the test at the finite order",
                   "not the tables", "about 80 integrals", "after the opening", "One older run behind the second value of eight lines", "25 of them only to 14 digits", "all 366", "weakest to 9 digits", "rest, on the way from the start to the event, on relations")}

# The overview at the top: one row for each open piece, before every other text.
OVERVIEW = {"done": "Done", "provisional": "Provisional", "running": "Running", "waiting": "Waiting", "open": "Open", "blind": "Blind checks failed",
            "compared": "Compared once", "problem": "Open problem", "none": "Not started"}


def overview_count(p, bar):
    """The count behind a bar of the overview. A bar names an item, a list of steps or its own two numbers."""
    items = {item["id"]: item for item in p["items"]}
    if set(bar) == {"item"}:
        item = items[bar["item"]]
        return item["done"], item["total"]
    if set(bar) == {"steps"}:
        steps = items[bar["steps"]]["steps"]
        return sum(step["state"] == "done" for step in steps), len(steps)
    require(set(bar) == {"done", "total"}, "Check the bars of the overview")
    return bar["done"], bar["total"]


def validate_overview(p):
    view = p["overview"]
    require(set(view) == {"headline", "news", "made", "rows", "limit"} and view["headline"] == TOP_LINES and view["news"] == NEWS and sum(len(text.split()) for text in NEWS) <= 175 and all(term in view["made"] for term in MADE), "Say which number is the provisional one, who made the calculations and what a separate check is")
    require("not the way to a cross section" in view["limit"] and "an estimate that may be too small, not a hard limit" in view["limit"] and "about three times larger" in view["limit"] and view["rows"], "Keep the limit of the overview")
    places = {"first-number", "first-gluon-number", "near-event", *(f"g-{g['id']}" for g in p["groups"]), *(f"p-{i['id']}" for i in p["items"])}
    for row in view["rows"]:
        require(set(row) - {"also"} == {"name", "link", "state", "bar", "text", "next"} and row["state"] in OVERVIEW and row["link"] in places
                and all(row[k].strip() for k in ("name", "text", "next")), "Check the rows of the overview")
        if "also" in row:
            require(set(row["also"]) == {"item", "text"} and row["also"]["text"].strip() and row["bar"] is not None, "Check the second count of the overview")
            done, total = overview_count(p, {"item": row["also"]["item"]})
            require(count(done) and count(total) and done <= total, "The second count of the overview does not add up")
        if row["bar"] is None:
            continue
        require(row["state"] not in ("problem", "open", "blind", "compared", "none"), "No bar for an open problem or for work that has not started")
        done, total = overview_count(p, row["bar"])
        require(count(done) and count(total) and done <= total and total and (row["state"] == "done") <= (done == total), "A bar of the overview does not add up")
        if "total" in row["bar"]:
            lines = f"For all {total} nonzero lines" if done == total else f"For {done} of the {total} nonzero lines"
            require(lines in " ".join(p["result"]["agreed"]), "The overview and the first number differ")
    require(all(row["state"] == "provisional" for row in view["rows"] if row["link"] in ("first-number", "first-gluon-number")), "A full bar does not finish the first number: it stays provisional")
    require(any(row["link"] == "g-published" and row["state"] == "problem" and all(term in row["text"] for term in ("Three of 27 beyond three quoted errors", "one has an exact formula on our side", "one recalculated blind, agrees with ours", "one unexplained (closed top loop)")) for row in view["rows"]), "Both published numbers that differ stand together")
    light = [row for row in view["rows"] if row["link"] == "g-gluon-light"]
    require(len(light) == 1 and light[0]["state"] == "open" and all(term in light[0]["text"] for term in ("Bare and renormalised sums passed a blind test at one event", "First blind test FAILED, second INCOMPLETE; both stay on record")) and "Other events and single graphs: not tested this way" in light[0]["next"],
            "The overview must show all three blind tests and what is not tested")
    require(any(row["state"] == "blind" and "FAILED in 3 of 12 gluon groups and 3 of 6 quark groups" in row["text"] and "an error common to these events would not be seen" in row["text"] for row in view["rows"]), "The overview must show the blind checks that failed at the near event")
    require(all(row["state"] == "compared" and all(term in row["name"] + row["text"] + row["next"] for term in ("leading power of N", "at one event", "Not tested: other powers of N, closed top loops, quarks, the carrying between events"))
                for row in view["rows"] if row["link"] == "p-published-gluon") and any(row["link"] == "p-published-gluon" for row in view["rows"]), "The comparison with a published value stands with its limits")
    # A card with an open step is an open problem at the top too.
    for item in p["items"]:
        if any(step["state"] == "open" for step in item.get("steps", ())):
            require(any(row["link"] == f"g-{item['group']}" and row["state"] == "problem" for row in view["rows"]), "The overview must show every open problem")


def day_time(moment, short=False):
    """'30 December, 16:00'. Midnight belongs to the day that ends: 24:00."""
    if moment.hour == moment.minute == 0:
        return day_time(moment - timedelta(minutes=1), short).replace("23:59", "24:00")
    return f"{moment.day} {moment.strftime('%b' if short else '%B')}, {moment.strftime('%H:%M')}"


# Every piece of work has a word for its state, not only a colour.
PIECES = {"done": "Done", "now": "Now", "waiting": "Not started", "failed": "Failed"}
SECOND_WORDS = {"done": "Finished", "running": "Running"}
CHIPS = {"running": "Running", "waiting": "Waiting", "open": "Open", "problem": "Open problem", "none": "Not started"}
MADE = ("made by sessions of an AI model, directed by the project owner", "A separate check means another session, nearly always of the same model, so both can share its mistakes.")


# The gluon number: its weak points stand word for word. The value, its size and its sign are not published.
GLUON_RESULT = {
    "text": (ESTIMATE, NUMBER[0], NUMBER[1], BARE, "one event at 500 GeV", "3,121 graphs count", "3,070 have a value and 51 are exactly zero", "all powers of the number of colours, with zero, one or two closed top loops",
             "The number is provisional", "one part of the two-loop term of one channel at one event", "not a cross section", "not adopted", "value is not shown", "nor its size or its sign", "project owner", "Its share of the number is not given",
             "This is not the gluon value that agrees with a published one", "The number here has not been compared with a published value."),
    "agreed": (NUMBER[3], "no blind test", "written separately by two AI sessions", "tests the adding up, not the input values: an error in the value of a graph would be in both"),
    "weak": (OPEN_TEN, "The start values were tested together for 24 graphs of three families. There the poles do not limit the start error. " + OPEN_STARTS + " the effect on the finite part is below {1.7e-15} GeV⁻². The other graphs were not tested in this way.",
             "Of the 2,197 two-loop graphs, 117 have an integral that enters the finite part but no pole and was calculated one way only (a direct calculation counts as a second one here); by a stricter rule (auxiliary mass on other lines) it is 146 (31 December, 16:07 UTC).",
             "45 of the weakest integrals have no usable second value", COARSE, common_factor("gluon"), "At 3 of 128 pole places our stated errors add up to more than the limit; the poles agree there within the limit as well.",
             NUMBER[2] + " There the errors rest on one set.", "243 values have no second value.", "Most of the programs and checks come from sessions of one AI model.")}


def validate_gluon_result(r):
    require(set(r) == {"title", "tag", "signs", *GLUON_RESULT} and r["signs"] == SIGNS and "two loops, one event" in r["title"] and r["tag"] == "Provisional", "Check the fields of the first gluon number")
    for name, terms in GLUON_RESULT.items():
        require(isinstance(r[name], list) and all(isinstance(x, str) and x.strip() for x in r[name]) and all(term in " ".join(r[name]) for term in terms), f"Keep the limits of the first gluon number: {name}")


def gluon_result_card(r):
    """The gluon number: what was added, then in a fold what agreed and what is weak. Never its value."""
    def points(name):
        return "".join(f"<li>{words(text)}</li>" for text in r[name])
    return f'''<article class="card result" id="first-gluon-number"><h3>{words(r["title"])}<span class="tag">{escape(r["tag"])}</span></h3>
      {"".join(f"<p>{words(text)}</p>" for text in r["text"])}
      {details("How a single wrong sign would be seen", f"<p>{words(r['signs'])}</p>")}
      {details(f'What agreed, and the {len(r["weak"])} weak points', f'<div class="sides"><div><h4>What agreed</h4><ul>{points("agreed")}</ul></div><div><h4>What is weak</h4><ul>{points("weak")}</ul></div></div>')}</article>'''


# The block "What is left" at the top. All its counts, times and states stand in left.json, and only there.
# The complete result at six events: what always stands beside it. The two long texts stand once, in its card; other places name the card.
COMPLETE_LIMITS = ("Provisional", "no cross section", "no real radiation", "this tests the adding, not the parts", "the finite parts without a light-quark loop were calculated only once, in both channels", "six single graphs agree in a blind test, no group of integrals was calculated directly", "an error common to all would not be seen")
LIMITS_693 = ("Provisional", "the finite gluon part was calculated only once", "both share the expressions for the graphs", "two of 28 groups")
FOUR_LIMITS = ("Provisional", "At the three new ones: no second calculation of the finite parts, no direct check, no second way by another event", "at the event drawn at random the finite quark part without a light-quark loop was calculated only once", "poles say nothing about the finite part")
COMPLETE = (
    "At six events all two-loop parts of gluon and quark collisions are added (1 January): at the event drawn at random and three new random events at 500 GeV, one at 693 GeV and one at 600 GeV. The parts are graphs without a light-quark loop, with one and with two, with and without closed top loops, renormalised and with the infrared poles subtracted, for three colours and five light flavours. Both programs add the same input files. The stated errors are too large for a sharp test in 22, 4 and 9 of 128 gluon sums at the three new random events, in 6 at 693 GeV and in 13 at 600 GeV; of the quark sums one tests little at 693 GeV and none at 600 GeV. 623 of the 2,280 stored gluon results at the six events have lines above their own error limit, a third of the allowed pole difference. All were named and read when they were accepted. For one of them, at 693 GeV, the reason had never been written down; it was allowed on 2 January, after the sum had been formed, because two separate calculations of the same integrals agree there.",
    "It is the interference of the two-loop and the lowest-order amplitude, each time at one event. Not in it are the squared one-loop amplitude, which is there as a separate result, and real radiation. It is not a cross section. It is provisional, and its values are not published. The integrals of all six events start from the same values at the first event at 500 GeV, so an error common to all would not be seen. At the event drawn at random the finite quark part without a light-quark loop was calculated only once. Random samples of single graphs in both channels agree there, for the quarks after a first run that failed; this is no second calculation of the sum. At the three new random events the finite parts were calculated only once; there is no direct check and no second way by another event, and only a few groups were carried a second time (three, three and twelve). At 693 GeV the finite gluon part was calculated only once, with a blind test of eight chosen single graphs, which agree (limits under “Finished”); directly checked there are only two groups of integrals with a closed top loop. Twelve groups there, whose stated errors were too large, were carried again on a way straight from 500 GeV, and nine, one of them among the twelve, were carried a second time; all agree. The integrals of one large pair of groups were interpolated from eight points near the event. On the finite quark parts there see “Finished”. At 600 GeV the finite parts without a light-quark loop were calculated only once, in both channels. Six single graphs checked blind there agree (limits under “Finished”); no group of integrals was calculated directly; no integral was interpolated. This event was chosen, not drawn, and its point was moved a little before any value was there, because three denominators in our recorded elimination were zero at the first choice; this is no physical singularity. The estimated relative errors are about 1 in 60,000 or smaller at all six events.")
COMPLETE_CARD = "What it is and what it does not show stands once, in the card “Complete two-loop result at six events”."
# A waiting row may have a word of its own in place of "Waiting", for example for a check that failed. It has the colour of an open problem.
# A running row may have a second count with its own bar (`also`), at the same time as the first.
OPEN_ROW = {"id", "name", "state", "done", "total", "unit", "at", "end", "note"}
# Some pieces are counted in steps, in a fixed order. Each step has a word for its state beside its part of the bar.
# All five steps can be done while parts of the event are missing: then the bar is full, and the note says that they are being calculated.
STILL = "are being calculated"
STEP_STATES = {"done": "done", "running": "running", "open": "not yet"}
# The way to a cross section: four stages. The last one has not begun, and nobody knows its length.
WAY_STATES = {"provisional", "running", "none"}
NO_LENGTH = "not known yet how many events are needed"
OPEN_STATES = {"running": ("running",), "waiting": ("waiting",), "open": ("open", "problem", "none")}
# The state of the gluons with one light-quark loop, word for word.
LIGHT_OPEN = "bare and renormalised sums passed a blind test at one event; first test FAILED, second INCOMPLETE stay on record; other events and single graphs not tested this way"
DATED = re.compile(r"%|per cent|\d:\d\d|\b(?:January|February|December)\b")


def validate_open(t, now=None):
    """Check left.json: a part never above its total, a state from the list, a time for every count, nothing finished. A piece without a fair count says so in its note and has no bar."""
    now = now or datetime.now(UTC)
    require(set(t) == {"schema", "now", "way", "finished", *OPEN_STATES} and t["schema"] == "pp-tth-left-v2", "Unknown file on what is left")
    for value in strings(t):
        require(not INTERNAL.search(value), "Internal name in the block on what is left")
    screen(t)
    stamp = instant(t["now"])
    require(stamp <= now + timedelta(minutes=5), "The block on what is left is in the future")
    require(t["running"] and t["open"], "Name what is running and what is open")
    require(len(t["way"]) == 4 and all(set(x) == {"name", "state", "text"} and x["state"] in WAY_STATES and x["name"].strip() and x["text"].strip() for x in t["way"]), "The way to a cross section has four stages")
    require(all((x["state"] == "none") == x["text"].startswith("NOT STARTED") and (x["state"] == "provisional") == ("provisional" in x["text"]) for x in t["way"])
            and t["way"][3]["state"] == "none" and NO_LENGTH in t["way"][3]["text"], "The integration has not started, and its length is not known; a number is provisional")
    for group in ("running", "waiting"):
        for row in t[group]:
            require(set(row) - ({"word"} if group == "waiting" else {"steps", "also"}) == OPEN_ROW and (row.get("word", "x") or "").strip() and row["state"] in OPEN_STATES[group] and all(isinstance(row[k], str) and row[k].strip() for k in ("id", "name"))
                    and all(row[k] is None or isinstance(row[k], str) and row[k].strip() for k in ("end", "note")), "Check the rows on what is left")
            counted = [row[k] is not None for k in ("done", "total", "unit", "at")]
            require(all(counted) or not any(counted) and (group == "waiting" or row["note"]), f"A count needs its total, its unit and its time: {row['name']}")
            if all(counted):
                require(count(row["done"]) and count(row["total"]) and row["total"] and (row["done"] < row["total"] or "steps" in row and row["done"] == row["total"] and STILL in (row["note"] or "")), f"A part must be below its total, and a finished piece belongs to the line Finished: {row['name']}")
                require(instant(row["at"]) <= stamp and row["unit"].strip(), f"A count is newer than its block: {row['name']}")
            if "also" in row:
                more = row["also"]
                require(all(counted) and isinstance(more, dict) and set(more) == {"done", "total", "unit"} and count(more["done"]) and count(more["total"]) and more["done"] < more["total"] and more["unit"].strip(), f"Check the second count: {row['name']}")
            if "steps" in row:
                require(row["steps"] and all(set(x) - {"word"} == {"name", "state"} and x["state"] in STEP_STATES and x["name"].strip() and x.get("word", "x").strip() and (x["state"] != "done" or x.get("word", "done").startswith("done")) for x in row["steps"])
                        and row["unit"] == "steps" and row["total"] == len(row["steps"]) and row["done"] == sum(x["state"] == "done" for x in row["steps"]) and any(x["state"] == "running" or x.get("word") == "next" for x in row["steps"]) or STILL in (row["note"] or ""), f"The steps and their count differ: {row['name']}")
            require(group == "running" or row["end"], f"Say what this waits for: {row['name']}")
            open_text(row, "end"), open_text(row, "note")
    names = [row["id"] for group in ("running", "waiting") for row in t[group]]
    require(len(set(names)) == len(names), "A row on what is left appears twice")
    for row in t["open"]:
        require(set(row) == {"name", "state", "more", "link"} and row["name"].strip() and row["state"] in OPEN_STATES["open"] and (row["more"] is None or row["more"].strip())
                and not any(DATED.search(str(x)) for x in row.values()), "No bar, no share and no date for an open problem or work without a count")
    require(any(row["link"] == "g-published" and row["state"] == "problem" and row["name"] == "One published number that differs, cause unknown" and all(term in row["more"] for term in ("one closed top loop", "one of nine finite parts", "a mistake of ours is not excluded", "one of 15 with one light-quark loop", "its test against the printed number stays FAILED")) for row in t["open"]), "Both published numbers that differ stand together")
    near = [row for row in t["waiting"] if row["id"] == "near-finite"]
    require(all("failed" in row.get("word", "") for row in near), "The block must show the blind check that failed at the near event")
    require(any(row["link"] == "g-gluon-light" and row["state"] == "open" and row["more"] == LIGHT_OPEN for row in t["open"]), "The block must show all three blind tests and what is not tested")
    require(any("blind checks FAILED in 3 of 12 and 3 of 6 groups".lower() in x.lower() and "FAILED" in x for x in t["finished"][:4]) and all("Not tested" in x and "Leading power of N only" in x for x in t["finished"] if "agrees with a published one" in x)
            and all(all(term in x for term in ("Not in this test: renormalisation, infrared subtraction, single graphs", "The first test FAILED, the second is INCOMPLETE")) for x in t["finished"] if THIRD_PASS.search(x))
            and all(all(term in x for term in ("Continuation of the third test on the same bare sums", "no single graphs", "The first test FAILED, the second was INCOMPLETE")) for x in t["finished"] if LIGHT_PASS.search(x))
            and all(all(term in x for term in ("provisional", "Bare amplitude at one event, no cross section", "three integrals have no second value")) for x in t["finished"] if x.startswith("Third gluon number"))
            and t["finished"][16].startswith("New build of the program") and "This says that the two builds do the same, not that the integrals are right" in t["finished"][16]
            and t["finished"][17].startswith("Second copy of the files") and all(term in t["finished"][17] for term in ("The whole result has not been made again from the copy", "It is on the same disk: it helps against deletion, not against a disk failure", "“Nothing is missing” can be said only after one event has run in full from the copy alone", "3 of 360 gluon groups of integrals and 2 of 77 quark groups at 600 GeV", "a small share", "this tests the copy, not the physics", "Not tried: the last steps, which open the result", "Not in the copy: the reductions at 500 GeV, without which the start values cannot be made again", "Two small programs that made the lists of the quark integrals at 600 and 693 GeV are not in it yet; they are being added", "Our search does not see names put together while a program runs, very long lists, or what some steps read beyond their settings"))
            and t["finished"][18].startswith("What the second copy had lacked, for all six events") and all(term in t["finished"][18] for term in ("about 16,000 files", "were in no part of the copy", "left out on purpose"))
            and t["finished"][0].startswith("One program has steps for a whole event") and all(term in t["finished"][0] for term in ("listed before it had read any program", "Several were not noticed", "The two worst went through every step as good: limits taken from another event, and a number cut short in a file of the gluons", "only after seven repairs", "no event has run in full", "an event with a vanishing denominator stops the program", "some decisions and checks are still made by hand", "This is no new test of the physics"))
            and t["finished"][4].startswith("Search for the same faults in the stored files") and all(term in t["finished"][4] for term in ("a mistake made before a file was written, or the same in both calculations, would not be seen", "The lines of the gluons were not formed again", "about 1,100 files of equations and records were not read", "The first version of the search missed some planted faults and was widened"))
            and t["finished"][5].startswith("Small test of the common start") and all(term in t["finished"][5] for term in ("none of the six", "less than one per cent, and only simple ones", "None has five or more lines (95 per cent of all)", "the limit was changed after the comparison, and the cause was not searched", "An error in the other integrals would not be seen", "went through at first without a test"))
            and t["finished"][24].startswith("The top loop on the outer light-quark legs") and all(term in t["finished"][24] for term in ("this follows from the formulas and was not run", "No pole test sees its finite constant"))
            and t["finished"][19].startswith("What a program for the cross section needs from us") and all(term in t["finished"][19] for term in ("This tests the conversion, not our two-loop numbers; both ways take the same constants from the literature", "only on invented numbers; no cross section is chosen or calculated", "This is a choice of scale and no error; our numbers do not change", "must use the same strong coupling, top Yukawa coupling and subtraction"))
            and t["finished"][1].startswith("Blind calculation of all 85 quark graphs") and all(term in t["finished"][1] for term in ("our renormalisation and infrared terms and the step between two schemes stand on both sides", "definitions are shared", "one event", "the same AI model on both sides", "stays FAILED"))
            and SIX_PASS.search(t["finished"][6]) and all(term in t["finished"][6] for term in ("six of about 3,000 graphs, no bound on faulty graphs", "in four of the six a fault below one to three parts in a thousand of a graph is not seen", "Bare graphs only", "no proof of the sum", "forty and ten graphs at one 500 GeV event, eight at 693 GeV, six at 600 GeV: no disagreement"))
            and EIGHT_PASS.search(t["finished"][8]) and all(term in t["finished"][8] for term in ("No random sample and no bound on faulty graphs: four were known from the test at 500 GeV, four were chosen because they are demanding", "For most of them the other session had no good second way of its own", "In some a fault below one or two parts in a thousand of a graph is not seen", "Bare graphs only", "no proof of the sum"))
            and t["finished"][2].startswith("Blind test of 117 quark graphs") and QUARK_PASS.search(t["finished"][2]) and all(term in t["finished"][2] for term in ("failed at first", "of thirty others, drawn by lot, first 21 agree and 8 fail, then 29 agree and none fails; one is undecided", "Bare graphs only; no proof for the sum"))
            and any("the cause is not known" in x for x in t["finished"] if x.startswith("The two events at the edge")) and all("No value is published" in x and "invented numbers" in x for x in t["finished"] if x.startswith("Form for giving"))
            and any(RARE_PASS.search(x) for x in t["finished"]) and all(all(term in x for term in ("Six agree, four are zero on both sides", "at this event", "not hard integrals", "The rule was fixed after the result of the other side and before the comparison")) for x in t["finished"] if RARE_PASS.search(x))
            and t["finished"][9].startswith("Event at 600 GeV: complete two-loop result") and all(term in t["finished"][9] for term in COMPLETE_LIMITS)
            and t["finished"][10].startswith("Event at 693 GeV: complete two-loop result") and all(term in t["finished"][10] for term in LIMITS_693)
            and t["finished"][11].startswith("Complete two-loop result at four events at 500 GeV") and all(term in t["finished"][11] for term in FOUR_LIMITS)
            and t["finished"][7].startswith("Blind test of forty gluon graphs") and all(term in t["finished"][7] for term in ("more than about 7 per cent of faulty graphs at 95 per cent confidence", "for faults that show at this event and at this accuracy", "It is no second calculation of the sum", "the rare symmetry factors 4 and 6 are not in it", "concern another part"))
            and all("10 of 360 groups" in x and "three costly ones were replaced" in x for x in t["finished"] if x.startswith("Direct check at the event drawn at random")) and all("Virtual part only" in x and "no cross section" in x and "not the inputs" in x for x in t["finished"] if x.startswith("Finite weight"))
            and all("rest on one way only" in x for x in t["finished"] if x.startswith("Squared one-loop part")) and all("only as eight groups" in x and "are not tested by it" in x for x in t["finished"] if x.startswith("List of all pieces"))
            and all("Factor 2 only, one event; factors 4 and 6 and graphs with a closed top loop are not in it" in x for x in t["finished"] if FACTOR_PASS.search(x)), "The block must name the failed blind checks and the limits of the comparisons")
    require(t["finished"] and all(isinstance(x, str) and x.strip() for x in t["finished"]), "Name what is finished in a short list")


def open_text(row, key):
    """The text beside a bar. {done}, {total} and {rest} stand for its own counts, so that a new count changes one number."""
    if row[key] is None:
        return ""
    # A day and its month stay on one line.
    text = re.sub(r"(\d) (January|February|December)", "\\1\u00a0\\2", row[key])
    if row["total"] is None:
        return words(text)
    return words(text, dict(done=f'{row["done"]:,}', total=f'{row["total"]:,}', rest=f'{row["total"] - row["done"]:,}'))


def open_steps(row):
    """A bar of equal parts, one for each step: full, half or empty, with its name and its state in words below."""
    said = [(x["name"], x["state"], x.get("word", STEP_STATES[x["state"]])) for x in row["steps"]]
    parts = "".join(f'<span class="{state}"><b></b><i>{words(name)}</i><em>{words(word)}</em></span>' for name, state, word in said)
    spoken = f'{row["done"]} of {row["total"]} steps done: ' + ", ".join(f"{name}: {word}" for name, _, word in said)
    return (f'<div class="parted" style="--n:{row["total"]}" role="progressbar" aria-label="{escape(row["name"])}" aria-valuemin="0" aria-valuemax="{row["total"]}" '
            f'aria-valuenow="{row["done"]}" aria-valuetext="{escape(spoken)}">{parts}</div>')


def open_meter(row):
    """The filled part of a running piece is striped: it is neither finished nor not started. That of a waiting piece is pale."""
    if "steps" in row:
        return open_steps(row)
    text = f'{row["done"]:,} of {row["total"]:,} {row["unit"]}'
    kind = "run" if row["state"] == "running" else "wait"
    return (f'<div class="meter" role="progressbar" aria-label="{escape(row["name"])}" aria-valuemin="0" aria-valuemax="{row["total"]}" aria-valuenow="{row["done"]}" '
            f'aria-valuetext="{escape(text)}, {CHIPS[row["state"]].lower()}"><span class="{kind}" style="width:{100 * row["done"] / row["total"]:.2f}%"></span></div>')


def open_time(row, stamp):
    """The hour of a count; with its day if that is not the day of the block."""
    at = instant(row["at"])
    return at.strftime("%H:%M") if at.date() == stamp.date() else day_time(at)


def open_row_count(row, stamp):
    """The second count of a row: its own bar, number and share."""
    more = dict(row, **row["also"])
    return (f'{open_meter(more)}<p class="count"><span><b>{more["done"]:,} of {more["total"]:,}</b> {words(more["unit"])}</span>'
            f'<span>{100 * more["done"] // more["total"]}% · {open_time(row, stamp)}</span></p>')


def open_row(row, stamp):
    """One piece of unfinished work: name, bar with its count and time, state, expected end."""
    much, note = "", f'<p class="note">{open_text(row, "note")}</p>' if row["note"] else ""
    if row["total"] is not None:
        # Rounded down, so that unfinished work never reads 100%. Steps have different lengths: their bar has no share.
        share = "" if "steps" in row or "steps" in row["unit"] else f'{100 * row["done"] // row["total"]}% · '
        much = (f'{open_meter(row)}<p class="count"><span><b>{row["done"]:,} of {row["total"]:,}</b> {words(row["unit"])}</span>'
                f'<span>{share}{open_time(row, stamp)}</span></p>')
        if "also" in row:
            much += open_row_count(row, stamp)
    else:
        much, note = note, ""
    label = "End" if row["state"] == "running" else "Waits for"
    end = open_text(row, "end") or "no date"
    return (f'<li class="{row["state"]}{" stepped" if "steps" in row else ""}" id="left-{row["id"]}"><strong>{words(row["name"])}</strong><div class="much">{much}</div>'
            f'<p class="end{" long" if "word" in row else ""}"><b class="chip {"problem" if "word" in row else row["state"]}">{words(row.get("word", CHIPS[row["state"]]))}</b><span><i>{label}:</i> {end}</span></p>{note}</li>')


# What the names of the events mean: one line below the rows, so that the bars come first.
EVENTS = ("Events: first (500 GeV); second (500 GeV, the Higgs boson turned by one degree); near (close to the first); half way (between the first and the near one); random (500 GeV, drawn at random); new random (500 GeV, drawn later); two more at 693 and 600 GeV. The first event is the start of all others; the third gluon number belongs to it, and it has no complete result. "
          "None of the six events with a complete result stands for a sample: one drawn point at the edge was skipped for the next (whether it is one of the two edge events left out, we cannot tell here), and the 600 GeV point was moved because three denominators vanished. For a cross section neither would be allowed. "
          "Group: integrals that are calculated together. Way: the path from an event with known values to a new one; the integrals are carried along it by differential equations.")


def finished_list(names):
    """The first four entries stand open, the others in a closed fold."""
    def points(part):
        return f'<ul>{"".join(f"<li>{words(x)}</li>" for x in part)}</ul>'
    return points(names[:4]) + (details(f"More that is finished ({len(names) - 4})", points(names[4:])) if names[4:] else "")


def way_band(stages):
    """The four stages from single events to a cross section, each with a word for its state."""
    items = "".join(f'<li class="{x["state"]}"><b aria-hidden="true"></b><div><strong><i>{k}</i> {words(x["name"])}</strong><span>{words(x["text"])}</span></div></li>' for k, x in enumerate(stages, 1))
    return f'<h4 class="to">The way to a cross section</h4><ol class="way">{items}</ol>'


def left_block(t):
    """What is unfinished, at one glance, before every table and every longer text."""
    stamp = instant(t["now"])
    def rows(group):
        return "".join(open_row(row, stamp) for row in t[group])
    later = "".join(f'<li><span><a href="#{row["link"]}">{words(row["name"])}</a>{"<span>" + words(row["more"]) + "</span>" if row["more"] else ""}</span><b class="chip {row["state"]}">{CHIPS[row["state"]]}</b></li>' for row in t["open"])
    pale = '<p class="how"><b class="wait" aria-hidden="true"></b><span>Pale: waiting.</span></p>' if any(row["total"] is not None for row in t["waiting"]) else ""
    waiting = f'\n    <h4>Waiting</h4><ul class="todo">{rows("waiting")}</ul>{pale}' if t["waiting"] else ""
    return f'''<article class="card left" id="what-is-left"><h3>What is left</h3>
    {way_band(t["way"])}
    <p class="about"><strong>{len(t["running"])} running, {len(t["waiting"])} waiting, {len(t["open"])} open.</strong> State of {day_time(stamp)}. All times are UTC. End times are forecasts.</p>
    <p class="how"><b class="did" aria-hidden="true"></b><span>Full: there</span><b class="run" aria-hidden="true"></b><span>Striped: running</span><b aria-hidden="true"></b><span>Empty: not yet</span></p>
    <h4>Running</h4><ul class="todo">{rows("running")}</ul>{waiting}
    <h4>Open or not started</h4><ul class="later">{later}</ul>
    <p class="about">{EVENTS}</p>
    <div class="ready"><b>Finished:</b>{finished_list(t["finished"])}<a href="#left-details">Details of what is left</a></div></article>'''


def validate_bars(part, now, rows):
    """Bars with counted parts, or the name of a row of left.json. If a part says what is still missing, the parts add up to the whole."""
    require(isinstance(part["bars"], list) and part["bars"], "Check the bars of the details")
    for b in part["bars"]:
        if "row" in b:
            require(set(b) == {"row", "note"} and b["row"] in rows and (b["note"] is None or b["note"].strip()), "A bar of the details names no row of the block")
            continue
        require(set(b) == {"name", "total", "so_far", "unit", "parts", "note"} and b["name"].strip() and b["unit"].strip() and count(b["total"]) and b["total"]
                and type(b["so_far"]) is bool and (b["note"] is None or b["note"].strip()) and b["parts"]
                and all(len(x) == 3 and x[0] in ("did", "check", "no", "open") and count(x[1]) and x[2].strip() for x in b["parts"]), "Check the bars of the details")
        n = sum(x[1] for x in b["parts"])
        require(n == b["total"] if b["so_far"] or any(x[0] == "open" for x in b["parts"]) else n <= b["total"], f"The parts do not add up: {b['name']}")
    require(instant(part["at"]) <= now, "A state of the details is in the future")


def validate_left(p, t):
    """The details of what is left: long texts and limits, each group in a fold. Counts of running work come from left.json."""
    r = p["left"]
    rows = {row["id"]: row for group in ("running", "waiting") for row in t[group]}
    require(set(r) == {"second", "small", "weakest", "event", "extra", "trials", "checks", "after", "graphs", "quarks", "number"} and isinstance(r["quarks"], str) and r["quarks"].strip(), "Check the details of what is left")
    now = max(instant(p["updated_utc"]), instant(t["now"]))
    def texts(part, *terms):
        require(isinstance(part["text"], list) and all(isinstance(x, str) and x.strip() for x in part["text"])
                and all(term in " ".join(part["text"]) for term in terms), "Keep the limits in the details of what is left")
    s = r["second"]
    require(set(s) == {"rows", "at", "text"} and s["rows"] and instant(s["at"]) <= now, "Check the second calculations")
    for row in s["rows"]:
        require(set(row) in ({"graphs", "state", "note"}, {"graphs", "state", "note", "row"}) and row["state"] in SECOND_WORDS and count(row["graphs"]) and row["graphs"]
                and (row["note"] is None or row["note"].strip()) and ((row["state"] == "running") == ("row" in row)) and ("row" not in row or row["row"] in rows), "Check the rows of the second calculations")
    require(any("the same lines for the auxiliary mass" in (row["note"] or "") and "no second calculation in another setup" in row["note"] for row in s["rows"]), "Say which second calculation uses the same setup")
    ready = sum(row["graphs"] for row in s["rows"] if row["state"] == "done")
    require(ready == 58, "All seven second calculations are finished")
    texts(s, f"All {sum(row['graphs'] for row in s['rows'][:4])} graphs of the first four calculations are in the second number", f"the {sum(row['graphs'] for row in s['rows'][4:])} graphs of the last three came later and are in the third number", "one set of sample points only", "a result outside the stated errors would show a mistake",
          "An error common to both calculations would not be seen")
    for name in ("small", "weakest", "event", "extra", "trials", "checks"):
        require(set(r[name]) == {"bars", "at", "text"}, "Check the parts of the details")
        validate_bars(r[name], now, rows)
    texts(r["small"], "with the auxiliary mass on other lines", "two were still running")
    texts(r["weakest"], "shares nothing with our equations", "All false values planted in the comparison were refused", "None disagrees.", "“No second value” does not mean wrong", "too few digits for a full test", "the second value has fewer digits than the error would need")
    texts(r["event"], "It does not confirm the gluon number.", "It does not see a fault that both events share.", "for one set of ε values", "The other set has no direct calculation", "so they are weaker tests", "Most integrals were calculated once at this event.", "The poles do not test the finite part.", "weaker tests at the lowest pole", "were calculated again")
    texts(r["extra"], "A mistake common to all events would not be seen.", "nothing stands out. 8 more gluon parts are open", "stand out only at {eps1}", "that is not the same as explained", "The 137 gluon lines are the named ones only.")
    texts(r["checks"], "This does not test the reduction, the integrals, the list of graphs, or a convention both sides share.", "are outside this test", "they are seven of about 3,000, at one event; for the other graphs this is no proof.", "not a deviation below one part in ten thousand", "One number of the third graph differs by 1.6 times its stated error", "labels of the last two groups there are not tested yet", "This tests only the simple program for products.", "It compares names, weights and signs, not values.", "A rule missing in both lists would not be seen.", "the six graphs with two light-quark loops")
    texts(r["trials"], "One passes nearer to a singular point than the rule allows", "no physical threshold is in the way", "Nine of the twelve groups stayed within it, three FAILED.", "Nobody had read the total or the size of a change at 22:52 UTC, 31 December.", "The prediction covers five of the twelve groups", "Not excluded: an error that all these events share, or one that changes smoothly between them.", "11 of 12 groups stayed within the limit and one FAILED",
          "three of the six groups FAILED", "nobody had read it at 22:52 UTC", QUARK_WORDS[0], QUARK_WORDS[1], "this test says little", "It does not see a mistake that grows evenly along the way", "FAILED here in two groups, as predicted", "This is a good result at a far event, and still no test of the finite part.", "In 144 of 360 groups the stated error is an estimate taken from the near event", "Two of them test little, because their stated error is large", "both sides share the equations, the colour factors and the recorded numerators", "Two rules for the error estimates were wrong", "Three families have no usable direct test.", "estimates taken over from the first event",
          "Its author knew which groups had failed, but no size.", "For the other two the test is not sharp", "the finite part of the near event would not have been used", "The poles do not test the finite part.", "weaker tests", "two of the four still test nothing", "so this is no independent check", "two of them by one path each",
          "the blind check of the groups says nothing, so there is none", "stay FAILED and INCOMPLETE",
          "352 of 360 groups are compared", "In 8,830 of them the stated error is too large to prove the accuracy asked for.", "8 groups are not in the count", "This tests the carrying only.", "It is closed, and nobody had read it at ", "was lost through a handling mistake of ours; a safeguard existed and was not used", "no gluon group was calculated directly there",
          "where 3 was allowed", "still acts 6 and 60 times more strongly on one way, and why is not known", "In 22 of 128 gluon sums and 2 of 12 quark sums the stated errors are larger than the limit, so these test less than wanted", "11, 8 and 16 of 72 pole sums there test less than wanted", "said FAIL for two of the twelve sums", "The first result stays on record.", "so this check rests on the list", "So two of 28 groups with a closed top loop are tested directly at 693 GeV, 26 are not.", "Poles say nothing about the finite part, nor about an error common to all events.", "five gave no result; these are the harder ones, so they are not covered by this test", "3 of 13 groups did not arrive", "What these tests do not say stands in the card")
    shown = [[x[:2] for x in b.get("parts", ())] for b in r["trials"]["bars"]]
    require(all(parts in shown for parts in ([["did", 9], ["no", 3]], [["did", 3], ["no", 3]], [["did", 11], ["no", 1]], [["did", 4], ["no", 2]])), "Show the groups that failed in the bars of the blind checks")
    require(set(r["after"]) == {"text"}, "Check the order of the work")
    texts(r["after"], "order of this work is decided")
    links = {f"g-{g['id']}" for g in p["groups"]}
    require(all(row["link"] in links for row in t["open"]), "An open piece has no card")
    g = r["graphs"]
    require(set(g) == {"total", "done", "at", "text"} and count(g["total"]) and count(g["done"]) and 0 < g["done"] <= g["total"] and instant(g["at"]) <= now,
            "Check the last graphs")
    texts(g, "does not mean a separate check")
    n = r["number"]
    require(set(n) == {"pieces", "text"} and len(n["pieces"]) == 8 and all(set(x) == {"text", "state", "when"} and x["text"].strip() and x["state"] in PIECES
            and (x["when"] is None or x["when"].strip()) for x in n["pieces"]), "Check the eight pieces to the number")
    states = [x["state"] for x in n["pieces"]]
    require((states[0] == "done") == (g["done"] == g["total"]), "The first piece and the last graphs differ")
    # Nothing is tested before the inputs are fixed, and nothing is opened before all six pieces before it are done.
    require(states[2] == "done" or set(states[3:]) == {"waiting"}, "Pole tests need fixed inputs")
    require(set(states[:6]) == {"done"} or set(states[6:]) == {"waiting"}, "The number stays closed until every test before it is done")
    require(states[6] == "done" or states[7] == "waiting", "The second program comes after the first")
    texts(n, "a failed pole test stops the work here, nothing is patched, and the number is not opened")


def validate_open_work(p):
    """The page is built only if bars, steps and the block on what is left agree. The count script may run before that block is edited."""
    r = p["left"]
    items = {item["id"]: item for item in p["items"]}
    values, g = items["gluon-values"], r["graphs"]
    require(values["total"] - values["done"] == g["total"] - g["done"], "The last graphs and the missing graphs differ")
    # The list of steps in the card and the eight pieces tell the same story.
    states = [x["state"] == "done" for x in r["number"]["pieces"]]
    steps = {step["text"]: step["state"] == "done" for step in items["gluon-number"]["steps"]}
    for start, done in (("A value for every graph", states[0]), ("The tables are fixed", states[2]), ("Pole tests at every power", all(states[3:6])),
                        ("The number is looked at for the first time", states[6])):
        found = [state for text, state in steps.items() if text.startswith(start)]
        require(found == [done], "The steps in the card and the eight pieces differ")


def clock(moment):
    return f"({day_time(instant(moment))} UTC)"


def second_row(k, row, rows):
    """One second calculation: a full bar when it is finished, the bar of its row in left.json while it runs."""
    text = SECOND_WORDS[row["state"]]
    note = f'<p class="at">{words(row["note"])}</p>' if row["note"] else ""
    if row["state"] == "done":
        bar = f'<div class="meter" role="img" aria-label="{escape(text)}"><span class="did" style="width:100.00%"></span></div>'
    else:
        run = rows[row["row"]]
        bar, text = open_meter(run), f'{text}: {run["done"]:,} of {run["total"]:,} {run["unit"]}'
        note += f'<p class="at">End: {open_text(run, "end") or "no date"}</p>'
    return (f'<li class="{row["state"]}"><strong>Calculation {k}<span>{row["graphs"]} graphs</span></strong><div>{bar}'
            f'<p>{escape(text)}</p>{note}</div></li>')


def second_calculations(s, rows):
    done = [row for row in s["rows"] if row["state"] == "done"]
    lines = "".join(second_row(k, row, rows) for k, row in enumerate(s["rows"], 1))
    return (f'<p class="amount"><span class="num">{len(done)} of {len(s["rows"])} finished, for {sum(row["graphs"] for row in done)} graphs</span><span>{clock(s["at"])}</span></p>'
            f'<ol class="runs">{lines}</ol>' + "".join(f"<p>{words(text)}</p>" for text in s["text"]))


def counted_bar(b, rows):
    """One bar with its parts. Each part has its number and its words beside the bar, not only a colour."""
    note = f'<p class="at">{words(b["note"])}</p>' if b["note"] else ""
    if "row" in b:
        row = rows[b["row"]]
        bar = f'{open_meter(row)}<p>{row["done"]:,} of {row["total"]:,} {words(row["unit"])} ({day_time(instant(row["at"]))} UTC)</p>' if row["total"] is not None else ""
        text = f'<p>{open_text(row, "note")}</p>' if row["note"] else ""
        return f'<li><strong>{words(row["name"])}</strong><div>{bar}{text}{note}</div></li>'
    whole = f'{b["total"]:,} {b["unit"]}'
    parts = "".join(f'<span class="{kind}" style="width:{100 * n / b["total"]:.2f}%"></span>' for kind, n, _ in b["parts"] if n and kind != "open")
    if len(b["parts"]) == 1:
        text = f'{b["parts"][0][1]:,} of {whole} {b["parts"][0][2]}'
        shown, spoken = f"<p>{words(text)}</p>", text
    else:
        shown = f'<p>{words(whole)}:</p><ul class="keys">' + "".join(f'<li><b class="{kind}" aria-hidden="true"></b><span>{n:,} {words(text)}</span></li>' for kind, n, text in b["parts"]) + "</ul>"
        spoken = f"{whole}: " + ", ".join(f"{n:,} {text}" for _, n, text in b["parts"])
    # Without a planned total a bar would look full. Then only the numbers stand here.
    bar = "" if b["so_far"] else f'<div class="meter" role="img" aria-label="{escape(spoken)}">{parts}</div>'
    return f'<li><strong>{words(b["name"])}</strong><div>{bar}{shown}{note}</div></li>'


def counted_bars(part, rows):
    return (f'<p class="at">{clock(part["at"])}</p><ul class="runs">{"".join(counted_bar(b, rows) for b in part["bars"])}</ul>'
            + "".join(f"<p>{words(text)}</p>" for text in part["text"]))


def last_graphs(g):
    """One line; a bar only while graphs are missing."""
    missing = g["total"] - g["done"]
    line = f"All {g['total']} of the last gluon graphs have arrived" if not missing else f"{g['done']} of the last {g['total']} gluon graphs have arrived, {missing} missing"
    bar = f'<div class="meter" role="img" aria-label="{g["done"]} of {g["total"]} graphs have arrived"><span class="did" style="width:{100 * g["done"] / g["total"]:.2f}%"></span></div>' if missing else ""
    return f'<p><strong>{line}</strong> {clock(g["at"])}. {" ".join(words(text) for text in g["text"])}</p>{bar}'


def road(n):
    """The eight pieces to the number. When all are done, one line with their times; before that, one bar of equal pieces with their states in words."""
    pieces = n["pieces"]
    done = sum(x["state"] == "done" for x in pieces)
    title = "To the first complete gluon number, 500 GeV"
    if done == len(pieces):
        times = "; ".join(f'{words(x["text"][0].lower() + x["text"][1:])} {words(x["when"])}' for x in pieces if x["when"])
        return f'<p><strong>{title}: all {done} pieces are done</strong> (31 December, UTC): {times}.</p>'
    row = "".join(f'<li class="{x["state"]}"><b aria-hidden="true"><i>{"✕" if x["state"] == "failed" else k}</i></b><div><strong>{words(x["text"])}</strong>'
                  f'<span class="state-word">{PIECES[x["state"]]}</span>{"<span>" + words(x["when"]) + "</span>" if x["when"] else ""}</div></li>' for k, x in enumerate(pieces, 1))
    return (f'<h4>{title}</h4><p class="amount"><span class="num">{done} of {len(pieces)} pieces done</span></p>'
            f'<ol class="road">{row}</ol>' + "".join(f"<p>{words(text)}</p>" for text in n["text"]))


def left_details(p, t):
    """The long texts on what is left, each group in a closed fold."""
    r, rows = p["left"], {row["id"]: row for group in ("running", "waiting") for row in t[group]}
    groups = (("Second calculations that make the error smaller", second_calculations(r["second"], rows)),
              ("Small second calculations, for graphs with a large or untested integral", counted_bars(r["small"], rows)),
              ("Weakest integrals: the direct calculations", counted_bars(r["weakest"], rows)),
              ("The second event", counted_bars(r["event"], rows)),
              ("The third and the fourth event, for numbers that change unusually", counted_bars(r["extra"], rows)),
              ("Three more events: the fifth one near the first, one half way to it, one drawn at random", f'<div id="near-event">{counted_bars(r["trials"], rows)}</div>'),
              ("Checks of single steps", counted_bars(r["checks"], rows)),
              ("The order of the work", "".join(f"<p>{words(text)}</p>" for text in r["after"]["text"])),
              ("Done: the way to the first gluon number", f'''{road(r["number"])}
    {last_graphs(r["graphs"])}
    <p>{words(r["quarks"])} <a href="#first-number">the card of the first quark number</a>.</p>'''))
    return f'''<article class="card left" id="left-details"><h3>Details of what is left</h3>
    {"".join(details(title, content) for title, content in groups)}</article>'''


def updated(p, t):
    """The time of the page: the newer one of its two data files."""
    return max(p["updated_utc"], t["now"], key=instant)


def validate_items(p, now=None, left=None):
    """Check progress.json together with left.json. Counts belong to bars, work without a fair count is a list of steps."""
    now, left = now or datetime.now(UTC), left or read_left()
    require(set(p) == {"schema", "updated_utc", "overview", "left", "overall", "result", "gluon_result", "groups", "items", "finished"}
            and p["schema"] == "pp-tth-progress-v1", "Unknown progress file")
    for value in strings(p):
        require(not INTERNAL.search(value.replace(SEALED_LIMIT, "", 1).replace(QUARK_WORDS[0], "", 1).replace(THIRD_TEST, "", 1)), "Internal name in the progress block")
    screen(p)
    updated = instant(p["updated_utc"])
    require(updated <= now + timedelta(minutes=5), "Progress update in the future")
    require(isinstance(p["overall"], str) and p["overall"].strip(), "Give the overall state")
    require(p["finished"] and all(isinstance(x, str) and x.strip() for x in p["finished"]), "Name the finished pieces")
    result = p["result"]
    require(set(result) == {"title", "tag", *RESULT} and "two loops, one event" in result["title"] and result["tag"] == "Provisional",
            "Check the fields of the first number")
    for name, terms in RESULT.items():
        require(isinstance(result[name], list) and all(isinstance(x, str) and x.strip() for x in result[name])
                and all(term in " ".join(result[name]) for term in terms), f"Keep the limits of the first number: {name}")
    groups = [g["id"] for g in p["groups"]]
    require(len(set(groups)) == len(groups) and all(set(g) == {"id", "title", "scope", "tag"} for g in p["groups"]),
            "Check the progress groups")
    ids = [item["id"] for item in p["items"]]
    require(len(set(ids)) == len(ids) and {i["group"] for i in p["items"]} == set(groups), "Check the progress items")
    for item in p["items"]:
        require(set(item) - {"steps", "fold", "parts", "note"} == ITEM and item["state"] in STEPS, f"Check the fields of {item['id']}")
        require(all(isinstance(item[k], str) for k in ("name", "missing_text", "expected_text", "source"))
                and item["name"].strip() and item["source"].strip(), f"Name and source needed for {item['id']}")
        require(instant(item["updated_utc"]) <= updated, f"{item['id']} is newer than the page")
        require("fold" not in item or isinstance(item["fold"], list) and item["fold"]
                and all(isinstance(x, str) and x.strip() for x in item["fold"]), f"Check the fold of {item['id']}")
        require("note" not in item or item["note"] and all(isinstance(x, str) and x.strip() for x in paragraphs(item["note"])), f"Check the note of {item['id']}")
        if "parts" in item:
            f = item["parts"]
            require("steps" in item and set(f) == {"title", "total", "rows", "note"} and f["title"].strip() and f["note"].strip() and count(f["total"])
                    and all(len(row) == 2 and row[0].strip() and count(row[1]) for row in f["rows"])
                    and sum(n for _, n in f["rows"]) == f["total"], f"The parts of {item['id']} do not add up")
        if "steps" in item:
            require(item["total"] is item["done"] is item["running"] is None and item["steps"]
                    and all(set(step) - {"below"} == {"text", "state"} and step["state"] in STEP_WORDS and step["text"].strip() and step.get("below", "x").strip()
                            for step in item["steps"]), f"Check the steps of {item['id']}")
        else:
            require(all(count(item[k]) for k in ("total", "done", "running")) and item["total"]
                    and item["done"] + item["running"] <= item["total"], f"Counts of {item['id']} do not add up")
            require(item["unit"].strip() and (item["state"] == "done") == (item["done"] == item["total"]),
                    f"Check unit and state of {item['id']}")
            require(item["state"] == "done" or item["missing_text"].strip() and item["expected_text"].strip(),
                    f"Say what is missing and when {item['id']} is expected")
    whole = next(item for item in p["items"] if item["id"] == "complete-event")
    require((whole["note"], whole["missing_text"]) == COMPLETE, "The complete result stands with what is not in it and what its agreement does not show")
    rules = next(item for item in p["items"] if item["id"] == "quark-rules")
    require(QUARK_PASS.search(rules["missing_text"]) and all(term in rules["missing_text"] + rules["note"] for term in ("it named no value and nothing about agreement", "In the undecided graph its own error is too large", "Of the 615 other graphs only thirty were tested", "It is no proof for the sum; renormalisation, subtraction and other energies are not in it", "this test explains none of them", "Against the rule of the test", "some signs are tested only by its own test")), "The blind quark test stands with both runs and its limits")
    light = next(item for item in p["items"] if item["id"] == "gluon-light")
    require(light["missing_text"] == "Open point: the first blind test (24 December) FAILED and the second is INCOMPLETE." and all(term in " ".join(paragraphs(light["note"])) for term in (
        THIRD_TEST, "The comparison was run once.", "renormalisation and infrared subtraction were not in the test", "It was one event, and sums were compared, not single graphs.", "Nothing follows for the graphs without a light-quark loop.",
        "sessions of the same model, which can share mistakes", "The first test FAILED and the second was INCOMPLETE", "both stay on record", "the 14 finite results to 3.5 in 10,000 or better", "it is no second test of the integrals", "One event, sums and not single graphs, the same definitions on both sides")), "The third blind test stands with its limits and beside the first two")
    validate_gluon_result(p["gluon_result"])
    validate_overview(p)
    validate_open(left, now)
    validate_left(p, left)


def paragraphs(note):
    """A note is one paragraph or a list of them."""
    return note if isinstance(note, list) else [note]


def below(step):
    """The second line of a step, for example a correction."""
    return f'<span class="below">{words(step["below"])}</span>' if "below" in step else ""


def progress_item(item):
    notes = ""
    if item["missing_text"]:
        notes += f'<p>{words(item["missing_text"])}</p>'
    if "note" in item:
        notes += "".join(f"<p>{words(text)}</p>" for text in paragraphs(item["note"]))
    if "parts" in item:
        f = item["parts"]
        rows = "".join(f'<tr><th scope="row">{words(name)}</th><td>{n:,}</td></tr>' for name, n in f["rows"])
        notes += (f'<table class="parts"><caption>{words(f["title"])}</caption><thead><tr><th scope="col">Second calculation</th><th scope="col">Graphs</th></tr></thead>'
                  f'<tbody>{rows}</tbody></table><p>{words(f["note"])}</p>')
    if item["expected_text"]:
        notes += f'<p class="when"><strong>Expected:</strong> {words(item["expected_text"])}</p>'
    if "fold" in item:
        notes += details("Method and limits", "".join(f"<p>{words(text)}</p>" for text in item["fold"]))
    # A card with nothing but steps needs no second heading.
    heading = f'<h4>{words(item["name"])}</h4>' if item["name"] != "Steps" else ""
    if "steps" in item:
        steps = "".join(f'<li class="{step["state"]}"><b aria-hidden="true"></b><span class="label">{STEP_WORDS[step["state"]]}</span>'
                        f'<span>{words(step["text"])}{below(step)}</span></li>' for step in item["steps"])
        return f'<div class="piece" id="p-{item["id"]}">{heading}<ul class="steps">{steps}</ul>{notes}</div>'
    done, running, total = item["done"], item["running"], item["total"]
    amount = f'{done:,} of {total:,} {item["unit"]}'
    checking = f'<span class="checking">+ {running:,} being checked</span>' if running else ""
    spoken = f'{amount} done' + (f', {running:,} being computed or checked' if running else "")
    # Rounded down, so that unfinished work never reads 100%.
    return f'''<div class="piece" id="p-{item["id"]}">{heading}
      <p class="amount"><span class="num">{amount}</span><strong>{100 * done // total}%</strong>{checking}</p>
      <div class="meter" role="progressbar" aria-label="{escape(item["name"])}" aria-valuemin="0" aria-valuemax="{total}" aria-valuenow="{done}" aria-valuetext="{escape(spoken)}"><span class="did" style="width:{100 * done / total:.2f}%"></span><span class="now" style="width:{100 * running / total:.2f}%"></span></div>
      {notes}</div>'''


# Limits of the second values that only a specialist needs: in a closed fold of the card, word for word.
SECOND_LIMITS = ("Limits of the 630 second values", "“Two values” means two calculations")
# Two weak points of the same kind, in a second fold.
MORE_LIMITS = ("A common factor that is wrong only from the fourth order", "Some integrals of the quark number too were calculated with coarser settings")


def result_card(r):
    """The first complete number: what it is, what agreed and what is weak. Never its value."""
    def points(name):
        return "".join(f"<li>{words(text)}</li>" for text in r[name])
    sides = (f'<div class="sides"><div><h4>What agreed</h4><ul>{points("agreed")}</ul></div>'
             f'<div><h4>What is weak</h4><ul>{points("weak")}</ul><h4>More limits</h4><ul>{points("more")}</ul></div></div>')
    return f'''<article class="card result" id="first-number"><h3>{words(r["title"])}<span class="tag">{escape(r["tag"])}</span></h3>
      {"".join(f"<p>{words(text)}</p>" for text in r["text"])}
      {"".join(f"<p>{words(text)}</p>" for text in r["short"] if not text.startswith(SECOND_LIMITS + MORE_LIMITS))}
      {details("Limits of the 630 second values, and what “two values” means", "".join(f"<p>{words(text)}</p>" for text in r["short"] if text.startswith(SECOND_LIMITS)))}
      {details("Two more weak points: a common factor, and coarser settings", "".join(f"<p>{words(text)}</p>" for text in r["short"] if text.startswith(MORE_LIMITS)))}
      <p><a href="#g-published">See the comparison with published numbers</a></p>
      {details("What agreed, what is weak, and the correction of 04:30 UTC", sides)}</article>'''


def news_lines(news):
    """The newest results above the table. The word “details” leads to the folds."""
    return "".join(f'<p class="news">{words(text)}</p>' for text in news).replace("(details)", '(<a href="#left-details">details</a>)')


def overview_block(p):
    """One row for each open piece: name, word of state, bar with its number, next date."""
    rows = ""
    for row in p["overview"]["rows"]:
        text, share, bar, also = words(row["text"]), "", "", ""
        if row["bar"] is not None:
            done, total = overview_count(p, row["bar"])
            amount = f"{done:,} of {total:,} {row['text']}"
            text, share = words(amount), f"<strong>{100 * done // total}%</strong>"
            bar = (f'<div class="meter" role="progressbar" aria-label="{escape(row["name"])}" aria-valuemin="0" aria-valuemax="{total}" '
                   f'aria-valuenow="{done}" aria-valuetext="{escape(amount)}"><span class="did" style="width:{100 * done / total:.2f}%"></span></div>')
            if "also" in row:
                done, total = overview_count(p, {"item": row["also"]["item"]})
                also = f'<p class="also">{done:,} of {total:,} {words(row["also"]["text"])}</p>'
        elif row["state"] not in ("none", "problem", "open", "blind", "compared"):
            bar = '<div class="meter empty" aria-hidden="true"></div>'
        rows += (f'<li class="{row["state"]}"><div class="what"><a href="#{row["link"]}">{words(row["name"])}</a><b>{OVERVIEW[row["state"]]}</b></div>'
                 f'<div class="much">{bar}<p><span>{text}</span>{share}</p>{also}</div><p class="next">{words(row["next"])}</p></li>')
    ready = ", ".join(name if name[:2].isupper() or name.startswith("QCD") else name[0].lower() + name[1:] for name in p["finished"])
    return (f'<div class="overview"><h3>Overview</h3>{news_lines(p["overview"]["news"])}<p class="made">{words(p["overview"]["made"])}</p><ul>{rows}</ul><p>{words(p["overview"]["limit"])}</p>'
            f'<p><a href="#finished">Finished</a>: {words(ready)}.</p></div>')


def progress_block(p, t=None):
    t = t or read_left()
    when = updated(p, t)
    stamp = instant(when)
    # A full bar becomes a tick below. It stays in its card while limits stand beside it.
    full = [item["name"] for item in p["items"] if "steps" not in item and item["state"] == "done" and not {"fold", "note"} & set(item)]
    cards = ""
    for group in p["groups"]:
        items = [item for item in p["items"] if item["group"] == group["id"] and item["name"] not in full]
        if not items:
            continue
        tag = f'<span class="tag">{escape(group["tag"])}</span>' if group["tag"] else ""
        cards += (f'<article class="card" id="g-{group["id"]}"><h3>{words(group["title"])}{tag}</h3>'
                  f'<p class="about">{words(group["scope"])}</p>{"".join(map(progress_item, items))}</article>')
    ticks = "".join(f'<li>{words(name)}</li>' for name in [*p["finished"], *full])
    return f'''<section id="progress">
    <div class="overall"><h2>Progress</h2><p class="stamp">Updated <time datetime="{when}">{stamp.strftime("%d %b %Y · %H:%M UTC")}</time></p></div>
    <div class="top"><p class="about">{NUMBER_OF}</p>{"".join(f'<p class="headline"><a href="#{link}">{words(text)}</a></p>' for link, text in zip(("p-complete-event", "p-gluon-light"), p["overview"]["headline"]))}</div>
    {left_block(t)}
    {overview_block(p)}
    {left_details(p, t)}
    <p class="lead">{words(p["overall"])}</p>
    {gluon_result_card(p["gluon_result"])}
    {result_card(p["result"])}
    <p class="legend-row" aria-hidden="true"><span><b class="did"></b>Done</span><span><b class="now"></b>Being computed or checked</span><span><b></b>Missing</span></p>
    <div class="cards">{cards}</div>
    <div class="ticks" id="finished"><h3>Finished</h3><ul>{ticks}</ul></div>
  </section>'''


def older(title, content):
    """The earlier page, unchanged, in a closed fold."""
    return f'<details class="older"><summary>{title}</summary>{content}</details>'


# The first part of the page: what can be calculated today, the results and the way to the goal.
RESULTS = REPO + "/tree/main/results/two-loop-500-600"
COST_COLOURS = ("one", "two", "three", "rest")


def read_goal():
    return json.loads((ROOT / "goal.json").read_text(encoding="utf-8"))


def read_five():
    return json.loads((ROOT.parent / "results" / "two-loop-500-600" / "results.json").read_text(encoding="utf-8"))


def today_rows(perf):
    """The measured rows that each line of the first table stands for."""
    found = {}
    for row in perf["rows"]:
        key = tuple(row[k] for k in ("id", "channel", "setting", "call"))
        if key not in found or row["points"] > found[key]["points"]:
            found[key] = row
    # A line can bring its own measurement, which the older tables of the record do not show.
    return [line["measured"] if "measured" in line else [found[tuple(ref[k] for k in ("id", "channel", "setting", "call"))] for ref in line["rows"]]
            for line in perf["today"]["rows"]]


def validate_front(perf, goal, five):
    # Its own clock: the front is newer than the record, which tests also build at earlier times.
    now = datetime.now(UTC)
    screen(goal)
    today, whole = perf["today"], perf["today"]["complete"]
    require(goal["schema"] == "pp-tth-goal-v1" and instant(goal["updated_utc"]) <= now and instant(today["updated_utc"]) <= now,
            "First part of the page: unknown format or a date in the future")
    require(sum(part["cpu_s"] for part in whole["parts"]) == whole["cpu_s"] and len(whole["parts"]) == len(COST_COLOURS),
            "The parts of the cost do not give the total")
    made, call = whole["measured"], perf["one_call"]
    require(abs(sum(part["measured_cpu_s"] for part in whole["parts"]) - made["cpu_s"]) <= 50 and call["cpu_s"] < made["cpu_s"] < whole["cpu_s"],
            "The measured parts do not give the measured total")
    check_new_point(perf["new_point"], made)
    check_one_call(call, whole, five)
    require(whole["library"] is False or not any(b["name"] == "Python call for the complete part" and b["done"] < b["total"] for b in goal["bars"]),
            "The complete part cannot be in the library while its bar is not full")
    for lines in today_rows(perf):
        require(lines and all(row["cpu_s"]["median"] > 0 for row in lines), "A line without a measurement")
    for bar in goal["bars"]:
        require(count(bar["done"]) and count(bar["total"]) and 0 <= bar["done"] <= bar["total"] and bar["total"] > 0, "Check the bars of the goal")
    require(len(goal["unknown"]) <= 6, "At most six sentences on what is not known")
    require(five["schema"] == "pp-tth-two-loop-results-v1" and five["state"] == "provisional"
            and [p["point"] for p in five["points"]] == [1, 2, 3, 4, 5]
            and all(p["sqrt_s_GeV_nominal"] < 650 for p in five["points"]), "Check the five results")


def check_one_call(call, whole, five):
    """One measured call: its steps give its time, its values lie within the stated errors of the published ones, its conditions stand beside it."""
    require(call["kind"] == "measured" and all(word in call["conditions"] for word in ("one set", "limit on the stated error switched off", "crowded", "not cleared", "Not released")), "A run time stands with its conditions")
    require(sum(step["cpu_s"] for step in call["steps"]) == call["cpu_s"] == sum(part["one_call_cpu_s"] for part in whole["parts"]), "The steps of the call do not give its run time")
    point = next(p for p in five["points"] if abs(p["sqrt_s_GeV_nominal"] - call["sqrt_s_GeV"]) < .1)
    for key, channel in (("gg", "gg"), ("qq", "qqbar")):
        value, stated = (Decimal(call["channels"][key][k]) for k in ("F", "stated"))
        require(0 < stated and abs(value - Decimal(point[channel]["averaged"]["F"]["value"])) <= stated, "The call does not agree with the published value")
        require(call["channels"][key]["poles"][0] == call["channels"][key]["poles"][1] > 0, "A channel with a wrong pole is not a result")


def check_new_point(point, made):
    """The result at the new point: its parts give the sum, it stays preliminary, and its run time is the one in the table of times."""
    require(point["state"] == "PRELIMINARY" and point["sqrt_s_GeV"] != 693 and "guard" in point["status"], "The new result is preliminary and says why")
    for channel in point["channels"].values():
        v = {k: Decimal(channel[k]) for k in ("F0", "F1", "F2", "F", "error")}
        require(abs(v["F0"] + 5 * v["F1"] + 25 * v["F2"] - v["F"]) <= v["error"] and v["error"] > 0, "The parts of the new result do not give its sum")
    require(not any(row["new_point"] and row.get("stored") for row in point["runs"]), "A run at a stored point is not a run to a new point")
    rows = [row for row in point["runs"] if row["new_point"]]
    require({row["channel"] for row in rows} == {"gg", "qq"} and abs(sum(row["cpu_s"] for row in rows) - made["cpu_s"]) <= 50,
            "The run times of the new point do not give the measured total")
    require(all(count(row["poles"][0]) and row["poles"][0] == row["poles"][1] > 0 for row in point["runs"]), "A channel with a wrong pole is not a result")


def plain_time(seconds):
    """Two digits and a unit that a reader knows."""
    for size, unit in ((3600, "h"), (60, "min"), (1, "s"), (.001, "ms")):
        if seconds >= {"min": 120, "s": .1}.get(unit, size):
            break
    value = seconds / size
    digits = 0 if value >= 10 else 1 if value >= 1 else 2
    return f"{value:.{digits}f} {unit}"


def time_span(values):
    low, high = plain_time(min(values)), plain_time(max(values))
    if low == high:
        return low
    return f"{low.split()[0]} to {high}" if low.split()[1] == high.split()[1] else f"{low} to {high}"


def about_power(value):
    base, exp = f"{value:.0e}".split("e")
    return f'<span class="pole">{base} × 10<sup>−{abs(int(exp))}</sup></span>'


def accuracy_of(lines):
    stated = [row["stated_rel_error"]["median"] for row in lines if (row["stated_rel_error"] or {}).get("median")]
    if stated:
        return f"{about_power(max(stated))} <small>median stated error</small>"
    if not all("measured_digits" in row for row in lines):
        return "not measured"
    return f'{min(int(row["measured_digits"]["value"]) for row in lines)} digits, measured'


def measured_on(row, perf):
    found = re.search(r"Measured (\d{4}-\d\d-\d\d)", row["note"] or "")
    return found[1] if found else perf["quark_sample"]["measured_utc"][:10]


def digits_on(lines):
    """The digits were measured on a later day than the times."""
    days = {re.search(r"\d+ \w{3} \d{4}", row["measured_digits"]["source"])[0] for row in lines if "measured_digits" in row}
    return f" <small>digits {' and '.join(sorted(days))}</small>" if days and not any((row["stated_rel_error"] or {}).get("median") for row in lines) else ""


def day_of(text):
    day = date.fromisoformat(text)
    return f"{day.day} {day:%b %Y}"


def hours(seconds):
    return f"{seconds / 3600:.1f}" if seconds < 36000 else f"{seconds / 3600:.0f}"


def in_digits(value, error):
    """In units of 10^-8, with two digits of the error."""
    v, e = Decimal(value).scaleb(8), Decimal(error).scaleb(8)
    last = e.adjusted() - 1
    return f"{v.quantize(Decimal(1).scaleb(last)):f}".replace("-", "−"), f"{e.quantize(Decimal(1).scaleb(last), rounding=ROUND_CEILING):f}"


def bar_of(parts, whole):
    """One bar of CPU time to scale; parts are (colour, name, seconds)."""
    return '<div class="cost" aria-hidden="true">' + "".join(
        f'<span class="{colour}" style="width:{100 * seconds / whole:.2f}%" title="{escape(name)}: {seconds:,} CPU seconds"></span>' for colour, name, seconds in parts if seconds >= whole / 1000) + "</div>"


def news_block(perf, goal, five):
    """One call for one complete point: its time first, then its conditions, where the time goes, and its values beside the published ones."""
    call, when = perf["one_call"], perf["today"]["updated_utc"]
    names = {"gg": G, "qq": Q}
    point = next(p for p in five["points"] if abs(p["sqrt_s_GeV_nominal"] - call["sqrt_s_GeV"]) < .1)
    numbers = "".join(f"<div><dt>{words(name)}</dt><dd><strong>{value}</strong> <span>{words(more)}</span></dd></div>" for name, value, more in (
        ("CPU time", f'{hours(call["cpu_s"])} h', f'on one core ({call["cpu_s"]:,} s)'),
        ("Elapsed", plain_time(call["elapsed_s"]), f'on {call["cores"]} cores'),
        ("Memory", f'{call["memory_GiB"]} GiB', "at most")))
    steps = "".join(f'<tr><th scope="row"><b class="{s["colour"]}"></b>{words(s["name"])}</th><td>{s["cpu_s"]:,} s</td><td>{100 * s["cpu_s"] / call["cpu_s"]:.{0 if s["cpu_s"] > 1000 else 1}f}%</td></tr>' for s in call["steps"])
    # The small steps share one colour and one piece of the bar; the table has each of them.
    groups = [(s["colour"], s["name"], s["cpu_s"]) for s in call["steps"] if s["colour"] != "rest"]
    groups.append(("rest", "Everything else", sum(s["cpu_s"] for s in call["steps"] if s["colour"] == "rest")))
    values = ""
    for key, channel in (("gg", "gg"), ("qq", "qqbar")):
        c, p = call["channels"][key], point[channel]["averaged"]["F"]
        old, error = in_digits(p["value"], p["error"])
        new = f'{Decimal(c["F"]).scaleb(8).quantize(Decimal(old.replace("−", "-"))):f}'.replace("-", "−")
        values += (f'<tr><th scope="row">{names[key]}</th><td data-head="This call"><strong>{new}</strong></td><td data-head="published">{old} <small>± {error}</small></td>'
                   f'<td data-head="difference">{words(c["off"])}</td><td data-head="stated error">{words(c["stated_words"])}</td><td data-head="poles right">{c["poles"][0]} of {c["poles"][1]}</td></tr>')
    return f"""<section id="news">
    <div class="overall"><h2>{words(call["title"])}</h2><p class="stamp">Updated <time id="as-of" datetime="{when}">{instant(when).strftime("%d %b %Y · %H:%M UTC")}</time>
    <span id="stale" hidden>Over 36 hours old</span></p></div>
    <dl class="numbers">{numbers}</dl>
    <p class="first">{words(call["news"])} <strong class="not">Conditions:</strong> {words(call["conditions"])}</p>
    <h3>Where the time goes</h3>
    {bar_of(groups, call["cpu_s"])}
    <table class="five steps-of-call"><thead><tr><th scope="col">Step</th><th scope="col">CPU time</th><th scope="col">Share</th></tr></thead><tbody>{steps}</tbody></table>
    <h3>Its values beside the published ones</h3>
    <table class="five fresh"><thead><tr><th scope="col">{call["sqrt_s_GeV"]} GeV</th><th scope="col">F, 10<sup>−8</sup> GeV<sup>−2</sup></th><th scope="col">Published</th><th scope="col">Difference</th><th scope="col">Error the call states</th><th scope="col">Poles right</th></tr></thead><tbody>{values}</tbody></table>
    <p class="about">{words(call["about_values"])}</p>
    <p class="about">{words(goal["first"])}</p>
  </section>"""


def speed_block(perf):
    """One complete point before, without its search for paths, at 874 GeV and in one call. A measured number and a forecast never look the same."""
    whole, call = perf["today"]["complete"], perf["one_call"]
    made, parts = whole["measured"], whole["parts"]
    total = whole["cpu_s"]
    bare = total - parts[0]["cpu_s"]

    def bar(key, first=0):
        return bar_of([(colour, part["name"], part[key]) for colour, part in list(zip(COST_COLOURS, parts))[first:]], total)

    def cell(head, seconds):
        return f'<td data-head="{head}">{f"{seconds:,} s <small>measured</small>" if seconds else "not done"}</td>'
    rows = ""
    for colour, part in zip(COST_COLOURS, parts):
        rows += (f'<tr><th scope="row"><b class="{colour}"></b>{words(part["name"])}</th><td data-head="Older programs">{part["cpu_s"]:,} s <small>{words(part["kind"])}</small></td>'
                 + cell("At 874 GeV", part["measured_cpu_s"]) + cell("At 600 GeV", part["one_call_cpu_s"]) + "</tr>")
    rows += (f'<tr class="whole"><th scope="row">Sum</th><td data-head="Older programs">{total:,} s, {hours(total)} h <small>{words(whole["cpu_kind"])}</small></td>'
             f'<td data-head="At 874 GeV">{made["cpu_s"]:,} s, {hours(made["cpu_s"])} h <small>measured</small></td><td data-head="At 600 GeV">{call["cpu_s"]:,} s, {hours(call["cpu_s"])} h <small>measured</small></td></tr>')
    return f"""<section id="speed">
    <h2>CPU hours for one complete point</h2>
    <p>{words("{gg} and {qq} together, one core:")}</p>
    <div class="versus"><p><strong>Older programs {hours(total)} h</strong> <span class="not">forecast</span> <span>from measured parts; without the search for safe paths {hours(bare)} h</span></p>{bar("cpu_s")}
    <p><strong>At 874 GeV {hours(made["cpu_s"])} h</strong> <span class="yes">measured</span>, <span>{words(made["how"])}</span></p>{bar("measured_cpu_s")}
    <p><strong>At 600 GeV {hours(call["cpu_s"])} h</strong> <span class="yes">measured</span>, <span>{words(call["how"])}</span></p>{bar("one_call_cpu_s")}</div>
    <p class="about">{words(whole["like"])}</p>
    <table class="speed"><thead><tr><th scope="col">Step, CPU seconds</th><th scope="col">Older programs</th><th scope="col">At 874 GeV, two calls a channel</th><th scope="col">At 600 GeV, one call</th></tr></thead><tbody>{rows}</tbody></table>
    <p class="about">{words(whole["at_stored"])}</p>
  </section>"""


def point_block(perf):
    """The preliminary result at the new point, its status beside it, and all whole channels."""
    point = perf["new_point"]
    names = {"gg": G, "qq": Q, "both": words("{gg} and {qq}")}

    def small(text):
        return f"{Decimal(text).scaleb(8).normalize():f}".replace("-", "−")
    values = ""
    for key, c in point["channels"].items():
        v, e = in_digits(c["F"], c["error"])
        values += (f'<tr><th scope="row">{names[key]}</th><td data-head="F"><strong>{v}</strong> <small>± {e}</small></td>'
                   + "".join(f'<td data-head="F{"₀₁₂"[n]}">{small(c[f"F{n}"])}</td>' for n in range(3)) + "</tr>")
    runs = ""
    for r in point["runs"]:
        runs += (f'<tr{" class=at-new" if r["new_point"] or r.get("stored") else ""}><th scope="row">{r["energy"]} GeV, {names[r["channel"]]}{f" <small>{words(r["more"])}</small>" if "more" in r else ""}</th><td data-head="Poles right">{r["poles"][0]} of {r["poles"][1]}</td>'
                 f'<td data-head="Finite part compared with">{words(r["compared"])}</td><td data-head="CPU time">{r["cpu_s"]:,} s, {hours(r["cpu_s"])} h</td>'
                 f'<td data-head="Elapsed">{plain_time(60 * r["elapsed_min"])}, {r["cores"]} cores</td><td data-head="Memory">{r["memory_GiB"]} GiB</td></tr>')
    where = ", ".join(f'<span class="process">{name} = {value.replace("-", "−")}</span>' for name, value in point["invariants"].items())
    return f"""<section id="point">
    <h2>{words(point["title"])}</h2>
    <p>{words(point["news"])} <strong class="not">{point["state"]}:</strong> {words(point["status"])}</p>
    <table class="five fresh"><thead><tr><th scope="col">{point["sqrt_s_GeV"]} GeV</th><th scope="col">F, 10<sup>−8</sup> GeV<sup>−2</sup></th><th scope="col">F<sub>0</sub></th><th scope="col">F<sub>1</sub></th><th scope="col">F<sub>2</sub></th></tr></thead><tbody>{values}</tbody></table>
    <p class="about">{words(point["about_values"])}</p>
    <p class="about">{words(point["about_point"])} {where}.</p>
    <details class="all-runs"><summary>{words(f'All {len(point["runs"])} runs of whole channels: poles, comparison, time, memory')}</summary>
    <table class="today runs-table"><thead><tr>{"".join(f'<th scope="col">{h}</th>' for h in ("Energy, channel", "Poles right", "Finite part compared with", "CPU time", "Elapsed", "Memory"))}</tr></thead><tbody>{runs}</tbody></table>
    <p class="about">{words(point["about_runs"])}</p></details>
  </section>"""


def unsettled_block(goal):
    """What is open: the paths, a second calculation, and the events that are refused."""
    fix, energies = goal["correction"], goal["energies"]
    return f"""<section id="unsettled">
    <h2>What is not settled</h2>
    <ul class="unknown">{"".join(f"<li><strong>{words(head)}</strong> {words(text)}</li>" for head, text in goal["unsettled"])}</ul>
    <div id="energies"><h3>{words(energies["title"])}</h3><p class="about">{words(energies["text"][0])}</p>
    <table class="five shares"><thead><tr><th scope="col">Collision energy</th>{"".join(f'<th scope="col">{e:,} GeV</th>' for e, _ in energies["shares"])}</tr></thead>
    <tbody><tr><th scope="row">Can be calculated</th>{"".join(f"<td>{s}%</td>" for _, s in energies["shares"])}</tr></tbody></table>
    {"".join(f'<p class="about">{words(text)}</p>' for text in energies["text"][1:])}</div>
    <div class="fix" id="correction"><h3>{words(fix["title"])}</h3>{"".join(f"<p>{words(text)}</p>" for text in fix["text"])}</div>
  </section>"""


def today_block(perf, five):
    today, whole = perf["today"], perf["today"]["complete"]
    heads = ("Quantity", "Points", "In the library", "CPU time per point", "Elapsed time", "Relative accuracy", "Date")

    def kept(text):
        return text.replace(Q, f'<span class="process">{Q}</span>')

    def line(cells, cls=""):
        first, *rest = cells
        body = "".join(f'<td data-head="{head}"><span>{cell}</span></td>' for head, cell in zip(heads[1:], rest))
        return f'<tr{cls}><th scope="row">{first}</th>{body}</tr>'
    rows = ""
    for entry, lines in zip(today["rows"], today_rows(perf)):
        rows += line((kept(words(entry["name"])), entry["points"], '<b class="yes">yes</b>' if entry["library"] else '<b class="not">no</b>',
                      time_span([r["cpu_s"]["median"] for r in lines]), time_span([r["wall_s"]["median"] for r in lines]) + ", 1 core",
                      accuracy_of(lines), " and ".join(sorted({day_of(measured_on(r, perf)) for r in lines})) + digits_on(lines)))
    errors = [abs(float(p[c]["summed"]["F"]["error"]) / float(p[c]["summed"]["F"]["value"])) for p in five["points"] for c in ("gg", "qqbar")]
    call = perf["one_call"]
    rows += line((kept(words(whole["name"])), whole["points"], '<b class="not">no</b>',
                  f'{hours(call["cpu_s"])} h <small>({call["cpu_s"]:,} s, measured in one call at 600 GeV); new point {hours(whole["measured"]["cpu_s"])} h, measured; older programs about {hours(whole["cpu_s"])} h, {whole["cpu_kind"]}</small>',
                  f'{plain_time(call["elapsed_s"])}, {call["cores"]} cores <small>(one call; older programs {whole["elapsed_min"]} min, {whole["cores"]} cores, {whole["elapsed_kind"]})</small>',
                  f'{about_power(min(errors))} to {about_power(max(errors))} <small>(estimate, the five)</small>', day_of(whole["date"])), ' class="whole"')
    squared = next(entry for entry in today["rows"] if "measured" in entry)["measured"][0]
    light = next(row for row in perf["rows"] if (row["id"], row["setting"], row["call"]) == ("quark_nl1", "default", "loaded library"))
    alone = next(row for row in perf["rows"] if (row["id"], row["setting"], row["call"]) == ("quark_nl1", "digits=16", "fresh process"))
    return f'''<section id="today">
    <h2>What you can calculate today, and how long it takes</h2>
    <table class="today"><thead><tr>{"".join(f'<th scope="col">{head}</th>' for head in heads)}</tr></thead><tbody>{rows}</tbody></table>
    <p class="about">Medians of {perf["points"]["count"]} random points from 0.5 to 5.5 TeV (16 digits: 10 points; squared one-loop part: {squared["points"]} points, as a program of its own), otherwise called from a loaded library, on one core of a busy machine ({perf["machine"].split(",")[0]}). The time depends on the load: the same call with 16 digits took {plain_time(alone["cpu_s"]["median"])} when the machine was busier. Points near an edge of phase space can take longer or be refused, with a reason. The largest stated error of the {words("{nl}")} part is {about_power(light["stated_rel_error"]["max"])}. Fixed masses and scale there: top mass and scale 173.3 GeV, Higgs mass 125 GeV.</p>
  </section>'''


def five_block(five, goal):
    def value(entry):
        v, e = Decimal(entry["value"]).scaleb(8), Decimal(entry["error"]).scaleb(8)
        last = max(e.adjusted() - 1, -7)
        return f"{v.quantize(Decimal(1).scaleb(last)):f}".replace("-", "−"), f"{e.quantize(Decimal(1).scaleb(last), rounding=ROUND_CEILING):f}"
    rows = ""
    for p in five["points"]:
        (gluon, e1), (quark, e2) = (value(p[c]["averaged"]["F"]) for c in ("gg", "qqbar"))
        rows += (f'<tr><th scope="row">{p["point"]}</th><td>{f'{p["sqrt_s_GeV_nominal"]:.1f}'.removesuffix(".0")} GeV</td>'
                 f'<td>{gluon} <small>± {e1}</small></td><td>{quark} <small>± {e2}</small></td></tr>')
    return f'''<section id="five">
    <h2>Five complete two-loop results, provisional</h2>
    <table class="five"><thead><tr><th scope="col">Point</th><th scope="col">Collision energy</th><th scope="col">{G}</th><th scope="col">{Q}</th></tr></thead><tbody>{rows}</tbody></table>
    <p class="about">Two-loop amplitude times Born, 2 Re Σ M<sub>0</sub>* M<sub>2</sub>, in 10<sup>−8</sup> GeV<sup>−2</sup>, averaged over the initial state, five light quarks. The square of the one-loop amplitude and real radiation are not inside, so this is not a cross section.</p>
    <p><a href="{RESULTS}">Momenta, conventions and all digits ↗</a></p>
    <h3>What is not known</h3>
    <ul class="unknown">{"".join(f"<li>{words(text)}</li>" for text in goal["unknown"])}</ul>
  </section>'''


def goal_block(goal, perf):
    whole = perf["today"]["complete"]
    bars = [f'''<div class="piece"><h4>{words(b["name"])}</h4>
      <p class="amount"><span class="num">{b["done"]:,} of {b["total"]:,}</span> <span>{words(b["unit"])}</span>{f"""<strong>{100 * b["done"] // b["total"]}%</strong>""" if b.get("percent", True) else ""}</p>
      <div class="meter" role="progressbar" aria-label="{escape(b["name"])}" aria-valuemin="0" aria-valuemax="{b["total"]}" aria-valuenow="{b["done"]}"><span class="did" style="width:{100 * b["done"] / b["total"]:.2f}%"></span></div>
      <p class="about">{words(b["note"])}</p></div>''' for b in goal["bars"]]
    speed = f'''<div class="piece"><h4>Hours for one complete point</h4>
      <p class="amount"><span class="num">{hours(whole["cpu_s"])} → {hours(whole["measured"]["cpu_s"])} → {hours(perf["one_call"]["cpu_s"])} CPU hours</span> <span><span class="not">forecast</span>, measured, measured</span></p>
      <p class="about">{words(goal["speed_note"])}</p></div>'''
    return f'''<section id="goal">
    <div class="overall"><h2>How far it is to one call for any point</h2><p class="stamp">State of <time datetime="{goal["updated_utc"]}">{instant(goal["updated_utc"]).strftime("%d %b %Y · %H:%M UTC")}</time></p></div>
    <p class="about">{words(goal["goal"])}</p>
    <div class="goal-bars">{"".join([speed, *bars])}</div>
    <p class="about">{words(goal["rustflow"])}</p>
  </section>'''


def render(data, perf=None, now=None, progress=None, left=None, goal=None, five=None):
    now = now or datetime.now(UTC)
    progress, left = progress or read_progress(), left or read_left()
    validate_items(progress, left=left)
    validate_open_work(progress)
    amps = validate(data, now)
    front = ""
    if perf is not None:
        validate_performance(perf, amps, now)
        if "today" in perf:
            goal, five = goal or read_goal(), five or read_five()
            validate_front(perf, goal, five)
            front = news_block(perf, goal, five) + speed_block(perf) + point_block(perf) + unsettled_block(goal) + goal_block(goal, perf) + today_block(perf, five) + five_block(five, goal)
    rows = measurements(data, perf)
    stamp = instant(data["as_of"])
    # An editorial update may retain the previous physics headlines. Its
    # timestamp still advances the log's 24-hour markers. Expire on next update.
    news_stamp = log_time(data)
    for entry in data["log"]:
        if "highlights_as_of" in entry and entry_time(entry) == stamp:
            news_stamp = instant(entry["highlights_as_of"])
            require(news_stamp <= stamp, "Headlines in the future")
    test = data["gluon_test"]
    gluon = data["work"]["gg"]
    failure = f'{test["verdict"]} · {gluon["news"]}'
    event = dict(date="2026-12-24", time=test["time"], text=failure, folded=True,
                 highlight=failure, priority=0, failure=True)
    comparison = dict(date="2026-12-24", time=test["comparison_time"], text=gluon["record"])
    cause = dict(date="2026-12-24", time=test["cause_time"], text=gluon["cause_record"])
    top = data["no_light"]
    a = colour_counts(top)
    count_event = dict(date=a["date"], time=a["time"], text=top["value_record"], counts=a)
    poles = dict(date="2026-12-24", time=top["pole_time"], text=top["pole_record"])
    data = dict(data, log=[event, cause, comparison, poles, count_event, *data["log"]])
    if top["third_event"] is not None:
        event = dict(date="2026-12-24", time=top["third_time"], text=top["third_news"],
                     highlight=top["third_news"], priority=1)
        data = dict(data, log=[event, *data["log"]])
    if data["quark_released"] and data["release"]["time"]:
        event = dict(date="2026-12-24", time=data["release"]["time"],
                     text="Quark {n1} · finite remainder released, reviewed.",
                     highlight="Quark {n1} · finite remainder released, reviewed.", priority=4)
        data = dict(data, log=[event, *data["log"]])
    works = f'''<section id="works">
    <div class="works-heading"><h2>What works today</h2><p><a href="#call">Python ↓</a></p></div>
    {chart(rows, amps, data)}
    {event_time(data["no_light"]["finite_plan"])}
    {timing_details(rows, amps, perf)}
    {released_quark(data) if data["quark_released"] else ""}
    {starting_table(data["starting"])}
    {table(amps, rows, data["work"]["qqbar"])}
    <p class="notation">{NL} counts five light flavours, {NH} closed top loops. Threshold <i>T</i>=471.6 GeV.</p>
    {calls(data["digits"])}
  </section>'''
    underway = f'''<section id="underway">
    <h2>What was under way on 29 December</h2>
    <p class="dated">Apart from the log this is older. The finite gluon part, open then, is there now, provisional; see above.</p>
    {coverage(data)}{audit_card(data["work"]["qqbar"]) if not data["quark_released"] else ""}
    <div class="pair">
      {gluon_card(data["work"]["gg"], data["gluon_test"])}
      {top_card(data["no_light"])}
    </div>
    {stored(data["no_light"])}
    <div class="diary">{history(data)}{logbook(data, log_time(data))}</div>
  </section>'''
    corrected = ""
    if data.get("corrected_utc"):
        when = instant(data["corrected_utc"])
        corrected = (f' The first complete quark number is of 30 Dec 2026, 03:33 UTC. The first complete gluon number is of 31 Dec 2026, 06:27 UTC. The results of the {TERMS["N5"]} gluon pole test are of 30 Dec 2026, 01:41 UTC (500 GeV) and 02:11 UTC (693 GeV). '
                     f'The text about them was changed on <time datetime="{data["corrected_utc"]}">'
                     f'{when.strftime("%d %b %Y · %H:%M UTC")}</time>.')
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
<a class="skip" href="#news">Skip to the new run time</a>
<header>
  <div class="nav">
    <a class="brand" href="{REPO}" aria-label="pp_tth repository">
      <svg viewBox="0 0 42 36" aria-hidden="true"><path d="M2 5 19 18 2 31M36 2 19 18 36 34M19 18H40"/>
      <circle cx="19" cy="18" r="4"/></svg>pp_tth</a>
    <nav aria-label="Report"><a href="#news">New</a><a href="#speed">Speed</a><a href="#unsettled">Open</a><a href="#goal">Goal</a><a href="#today">Run times</a><a href="#five">Results</a><a href="#record">Record</a></nav>
    <button type="button" id="theme" hidden aria-label="Dark mode" aria-pressed="false">
      <svg viewBox="0 0 24 24" class="moon" aria-hidden="true"><path d="M20.5 14A9 9 0 0 1 10 3.5 9 9 0 1 0 20.5 14Z"/></svg>
      <svg viewBox="0 0 24 24" class="sun" aria-hidden="true"><circle cx="12" cy="12" r="4"/>
      <path d="M12 1v3m0 16v3M1 12h3m16 0h3M4 4l2 2m12 12 2 2M4 20l2-2M18 6l2-2"/></svg>
    </button>
  </div>
  <h1><span aria-label="proton proton to top antitop Higgs"><i>pp</i> <em>→</em> {FINAL}</span> QCD amplitudes</h1>
</header>
<main>
  {front}
  <details class="older" id="record"><summary>Record of checks · tests, limits, history and daily log</summary>
  <p class="dated">This is the page of 2 January 2027, 00:20 UTC, word for word. Since then five of the six results are open; only the one at 693 GeV is closed. Where the text says that no value is shown or published, it speaks of the time before, with one exception: the first 500 GeV event, for which the gluons without a light-quark loop were added up, is not one of the five, and its number is still not shown. One sentence on the size of an error at 693 GeV was taken out. The way to a cross section, still listed here, is no longer a goal.</p>
  {progress_block(progress, left)}
  <section id="results"><h2>Results so far</h2>
    <p>{words(data["intro"])}</p>
  </section>
  <div id="details"><h2>Details</h2>
  <p class="dated">Text of <time datetime="{data["as_of"]}">{stamp.strftime("%d %b %Y · %H:%M UTC")}</time>. Where it differs from the progress above, the progress is newer.{corrected} In this older text “author”, “agent”, “auditor” and “reader” mean sessions of an AI model, and “independent” means separate work, nearly always by the same model.</p>
  {older("Latest developments and tests that failed", latest(data, news_stamp))}
  {older("What works today · timing, precision and Python", works)}
  {older("What was under way on 29 December · graph counts, pole tests, blind tests and daily log", underway)}
  </div>
  </details>
</main>
<footer><a href="{ARCHIVE}">Earlier full record ↗</a><a href="#top">Back to top ↑</a></footer>
</body>
</html>
'''


def read_progress():
    return json.loads((ROOT / "progress.json").read_text(encoding="utf-8"))


def read_left():
    """The counts, times and states of the block "What is left"."""
    return json.loads((ROOT / "left.json").read_text(encoding="utf-8"))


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
