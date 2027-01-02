"""The complete two-loop part against the published results, through Python and through the command line.

Long, and only on request: the data must be there (``pp_tth data fetch``), and ``PP_TTH_TWO_LOOP_TESTS`` names the cases, separated by
commas: ``quarks-T2`` and ``quarks-N600`` (about 1,000 CPU seconds each), ``gluons-N600`` (about 3,000), ``new`` (a point that is not stored,
only the graphs with one closed top loop, about 100), ``symmetric`` (the same graphs at a point with charts from neighbours, about 300),
``second-start`` (the same graphs with two starts, about 500) and ``quarks-E640`` (all of the quarks at a point that is not stored, about 1,500).
``PP_TTH_THREADS`` sets the threads. ``PP_TTH_ALL_SETS=1`` takes all values of eps, in twice the time. With ``PP_TTH_SAVE``, a folder, a repeated run takes
the finished parts.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import pp_tth

ROOT = Path(__file__).parents[2]
CASES = os.environ.get("PP_TTH_TWO_LOOP_TESTS", "").split(",")
THREADS = int(os.environ.get("PP_TTH_THREADS", "4"))
ALL_SETS = bool(os.environ.get("PP_TTH_ALL_SETS"))
WHOLE = "2Re(2loop tree*)"
# The split of a channel, and the names of its parts in results.tsv
PARTS = {WHOLE: "F", f"{WHOLE}[nl^0]": "F0", f"{WHOLE}[nl^1]": "F1", f"{WHOLE}[nl^2]": "F2"}


def case(name):
    return pytest.mark.skipif(name not in CASES, reason=f"long: set PP_TTH_TWO_LOOP_TESTS={name}")


@pytest.fixture
def save(tmp_path):
    return os.environ.get("PP_TTH_SAVE", str(tmp_path))


def published(channel, point):
    """Value and error of F, F0, F1 and F2, averaged."""
    with open(ROOT / "results/two-loop-500-600/results.tsv") as file:
        rows = [r for r in csv.DictReader(file, delimiter="\t") if (r["channel"], r["point"]) == (channel, str(point)) and r["average"] != "1"]
    return {r["quantity"]: (float(r["value_GeV^-2"]), float(r["error_GeV^-2"])) for r in rows}


def invariants(point):
    return json.loads((ROOT / "example/points.json").read_text())["points"][point - 1]


def compare(numbers, channel, point):
    """``numbers``: {term: (value, error)} against the published ones within three of both errors."""
    for term, quantity in PARTS.items():
        (value, error), (stored, its) = numbers[term], published(channel, point)[quantity]
        print(f"{channel} point {point} {term}: {value:.10e} +- {error:.1e}, published {stored:.10e} +- {its:.1e}")
        # The published numbers end at a digit, so 1e-9 of them is no difference.
        largest = max(abs(x[0]) for x in published(channel, point).values())
        assert abs(value - stored) <= 3 * (error + its) + 1e-9 * abs(stored), term
        assert error <= 1e-5 * largest, term


def through_python(channel, name, point, save):
    log = pp_tth.progress.Recorder()
    calc = pp_tth.Calculator(precision=1e-5, threads=THREADS, memory=32, save=save, all_sets=ALL_SETS, progress=log)
    terms = [*PARTS, f"{WHOLE}[nl^0 nh^0]", f"{WHOLE}[nl^0 nh^1]", f"{WHOLE}[nl^0 nh^2]"]
    ask = {"invariants": invariants(point), "channel": channel, "terms": terms}
    out = calc.evaluate(**ask, scheme="subtracted", normalization="averaged", detailed=True)
    print(out.to_text())
    assert not any(out["failures"])
    compare({t: (out["values"][t][0, -1], out["errors"][t][0, -1]) for t in PARTS}, name, point)
    values = {t: out["values"][t][0, -1] for t in terms}
    assert sum(values[t] for t in terms[4:]) == pytest.approx(values[terms[1]], rel=1e-12)
    report = out["two_loop"][0]
    assert report["ways"] == 0 and report["poles_compared"] > 0 and report["not_met"] == []
    assert log.last["status"] == "done"
    # Another scheme and another scale of the same point cost nothing more, and the poles are those predicted from one loop.
    for scheme, mu in (("bare", 173.3), ("renormalised", 250)):
        more = calc.evaluate(**{**ask, "terms": [WHOLE, f"{WHOLE}[poles]"]}, scheme=scheme, mu_r=mu, detailed=True)
        assert more["two_loop"] == out["two_loop"]  # the same calculation
        a, b = (more["values"][t][0, :4] for t in more.powers)
        np.testing.assert_allclose(a, b, rtol=1e-6)


def through_the_command_line(channel, name, point, save):
    program = Path(sys.executable).with_name("pp_tth")
    command = [program, "eval", "--channel", channel, "--scheme", "subtracted", "--normalization", "averaged", "--json"]
    command += [x for t in PARTS for x in ("--term", t)]
    command += ["--invariants", " ".join(map(str, invariants(point))), "--threads", str(THREADS), "--memory", "32", "--save", save]
    command += ["--all-sets"] if ALL_SETS else []
    done = subprocess.run(command, capture_output=True, text=True)
    print(done.stderr)
    assert done.returncode in (0, 4), done.stderr
    wire = json.loads(done.stdout)
    print(wire["two_loop"])
    compare({t["name"]: (t["values"][0][-1], t["errors"][0][-1]) for t in wire["terms"]}, name, point)


@case("quarks-T2")
def test_quarks_at_500_gev(save):
    through_python("qq~", "qqbar", 1, save)
    through_the_command_line("qq~", "qqbar", 1, save)


@case("quarks-N600")
def test_quarks_at_600_gev(save):
    through_the_command_line("qq~", "qqbar", 5, save)
    through_python("qq~", "qqbar", 5, save)


@case("gluons-N600")
def test_gluons_at_600_gev(save):
    through_python("gg", "gg", 5, save)


@case("new")
def test_a_new_point_with_the_graphs_of_one_top_loop(save):
    # By powers of N, from the run of the complete channel with the program twoloop-live on 2 January 2027; summed, with 1/(16 pi^2)^2.
    point = ["509/20", "-15031/1740", "-271/29", "-172/15", "-97683/13340"]
    stored = {-1: -1.3822036356736646e-6, 1: 4.645987047240205e-7}
    term = f"{WHOLE}[nl^0 nh^1]"
    calc = pp_tth.Calculator(threads=THREADS, save=save, all_sets=ALL_SETS)
    with pytest.warns(pp_tth.PrecisionWarning, match="has not been checked for singular points"):
        out = calc.evaluate(invariants=point, channel="qq~", terms=term, scheme="subtracted", normalization="averaged")
    assert out[term][0, -1] == pytest.approx(sum(3.0**n * v for n, v in stored.items()) / 36, rel=1e-4)
    full = calc.evaluate(invariants=point, channel="qq~", terms=term, scheme="subtracted", detailed=True)
    print(full.to_text())
    assert not full["two_loop"][0]["guarded"]


def data_with(folder, *points):
    """A data folder with only these stored points, made of links."""
    default = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local/share") / "pp_tth"
    data = Path(os.environ.get("PP_TTH_DATA_DIR") or default).resolve()
    for part in data.iterdir():
        if part.name not in ("nodes", "index"):
            (folder / part.name).symlink_to(part)
            continue
        (folder / part.name).mkdir()
        for file in part.iterdir():
            if (part.name == "index" and not file.name.startswith("node-")) or file.name.split(".")[0].removeprefix("node-") in points:
                (folder / part.name / file.name).symlink_to(file)
    return folder


@case("second-start")
def test_a_second_start_is_another_stored_point_or_tests_nothing(save, tmp_path_factory):
    command = [Path(sys.executable).with_name("pp_tth"), "eval", "--channel", "qq~", "--term", f"{WHOLE}[nl^0 nh^1]", "--scheme", "subtracted", "--json"]
    command += ["--invariants", "12 -147/50 -19/5 -399/100 -2919/1000", "--threads", str(THREADS), "--start", "N600", "--second-start"]
    # With N600 alone the second start has no other point, and one way must not count as two that agree: who asks for tested ways gets no number.
    # With T2 beside it both are used, also where N600 itself is the nearest.
    # The second time, in a new process, with the finished parts of the first.
    for points, strict in [(("N600",), ["--require-guarded"]), (("N600", "T2"), [])]:
        env = os.environ | {"PP_TTH_DATA_DIR": str(data_with(tmp_path_factory.mktemp("data"), *points))}
        for _ in range(2):
            done = subprocess.run([*command, *strict, "--save", f"{save}/{len(points)}"], capture_output=True, text=True, env=env)
            print(points, done.returncode, done.stderr)
            report = json.loads(done.stdout)["two_loop"][0]
            if strict:
                assert done.returncode == 1 and report is None and "no second way" in done.stderr
            else:
                print(report)
                assert done.returncode == 0 and sorted(report["start"]) == sorted(points)


@case("symmetric")
def test_a_symmetrical_point_takes_charts_from_its_neighbours(save):
    # Top and antitop with equal energies, the Higgs boson at right angles to the beams. By powers of N, from the run of the complete
    # channel with the program twoloop-live on 2 January 2027; summed, with 1/(16 pi^2)^2.
    point = ["12", "-3", "-4", "-4", "-3"]
    stored = {-1: -1.628032937851093e-06, 1: 1.3785530410260514e-06}
    term = f"{WHOLE}[nl^0 nh^1]"
    calc = pp_tth.Calculator(threads=THREADS, save=save, all_sets=ALL_SETS)
    out = calc.evaluate(invariants=point, channel="qq~", terms=term, scheme="subtracted", normalization="averaged", detailed=True)
    print(out.to_text())
    value, error = out["values"][term][0, -1], out["errors"][term][0, -1]
    assert abs(value - sum(3.0**n * v for n, v in stored.items()) / 36) < 3 * error + 1e-8 * abs(value)
    assert out["two_loop"][0]["from_neighbours"] and "interpolated from points close by" in out.to_text()


@case("quarks-E640")
def test_quarks_at_a_new_point(save):
    """The example of the README, against the program twoloop-live with all values of eps and a start from N600, 2 January 2027."""
    momenta = [
        [320, 0, 0, 320],
        [320, 0, 0, -320],
        [253.83812712294042, -95.48061935423833, -41.10143774452227, 153.60673137706655],
        [176.70205016313068, 34.27739579490229, -2.328469480267188, -3.219145733361799],
        [209.45982271392887, 61.20322355933603, 43.42990722478946, -150.38758564370474],
    ]
    stored = {WHOLE: 3.11225427675642e-08, f"{WHOLE}[nl^0]": 2.7938760128143887e-07, f"{WHOLE}[nl^1]": -2.0712645407536113e-08}
    calc = pp_tth.Calculator(threads=THREADS, memory=32, save=save, all_sets=ALL_SETS)
    out = calc.evaluate([momenta], channel="qq~", terms=list(stored), scheme="subtracted", normalization="averaged", detailed=True)
    print(out.to_text())
    for term, value in stored.items():
        assert abs(out["values"][term][0, -1] - value) <= 3e-5 * stored[f"{WHOLE}[nl^0]"], term
    assert not out["two_loop"][0]["guarded"]
