"""Ctrl-C, threads and progress displays."""

import io
import os
import signal
import threading
import time

import pytest

import pp_tth

T2 = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"]
TREE = "|tree|^2"

# What runs long enough to be stopped: the slow term, and many digits of the others.
LONG = [
    ("qq~", "2Re(2loop tree*)[nl^1]", "subtracted", 1e-5, 0.3),
    ("qq~", "2Re(2loop tree*)[nl^1]", "subtracted", 1e-5, 2.0),
    ("qq~", "2Re(2loop tree*)[nl^1]", "subtracted", 1e-30, 4.0),
    ("gg", "|1loop|^2", "subtracted", 1e-100, 1.0),
    ("gg", "2Re(2loop tree*)[poles]", "renormalised", 1e-60, 1.0),
]


@pytest.mark.parametrize("channel, term, scheme, precision, after", LONG)
def test_an_interrupt_stops_within_two_seconds(channel, term, scheme, precision, after):
    calc = pp_tth.Calculator(precision=precision, threads=2)
    sent = []

    def interrupt():
        sent.append(time.monotonic())
        os.kill(os.getpid(), signal.SIGINT)

    timer = threading.Timer(after, interrupt)
    timer.start()
    try:
        with pytest.raises(KeyboardInterrupt):
            calc.evaluate(invariants=[T2] * 50, channel=channel, terms=term, scheme=scheme)
        seconds = time.monotonic() - sent[0]
    finally:
        timer.cancel()
    print(f"{term} at {precision}: stopped after {seconds:.2f} s")
    assert seconds < 2.0
    # The calculator works as before.
    fine = pp_tth.Calculator(precision=1e-8)
    a = fine.evaluate(invariants=T2, channel=channel, terms=TREE)
    assert a[TREE][0, 0] > 0


def test_a_stopped_slow_term_leaves_nothing_behind():
    calc = pp_tth.Calculator(precision=1e-5)
    term = "2Re(2loop tree*)[nl^1]"
    ask = {"invariants": T2, "channel": "qq~", "terms": term, "scheme": "subtracted"}
    before = calc.evaluate(**ask)[term].tolist()

    def stop(state):
        if state["elapsed"] > 1.0 and not state["finished"]:
            raise RuntimeError("enough")

    with pytest.raises(RuntimeError, match="enough"):
        calc.evaluate(progress=stop, **{**ask, "invariants": [T2] * 50})
    assert calc.evaluate(**ask)[term].tolist() == before


def test_threads_give_the_same_numbers():
    ask = {"invariants": [T2] * 3, "channel": "gg", "terms": [TREE, "2Re(1loop tree*)", "|1loop|^2"]}
    a, b = (pp_tth.Calculator(threads=n).evaluate(**ask) for n in (1, 3))
    for term in a:
        assert (a[term] == b[term]).all()


def test_progress():
    log = pp_tth.progress.Recorder()
    pp_tth.Calculator(precision=1e-40, progress=log).evaluate(invariants=[T2] * 2, channel="gg", terms="|1loop|^2", scheme="bare")
    assert log.last["status"] == "done" and log.last["finished"] and log.last["fraction"] == 1.0
    assert log.last["points_total"] == 2 and log.last["calculations_total"] == 2 and "g g > t t~ h" in log.last["title"]
    line = io.StringIO()
    display = pp_tth.progress.TerminalDisplay(stream=line, delay=0)
    for state in log.states:
        display(state)
    assert "calculations" in line.getvalue() or len(log.states) == 1
    with pytest.raises(pp_tth.KinematicsError):
        pp_tth.Calculator(progress=log).evaluate(invariants=["5", *T2[1:]], channel="gg", terms=TREE)


def test_a_forecast_goes_before_the_share_of_the_calculations():
    state = {"calculations_done": 1, "calculations_total": 2, "fraction": 0.25, "elapsed": 100.0, "left": 300.0, "status": "running", "detail": "charts, 3 of 90 jobs"}
    assert pp_tth.progress.eta(state) == 300.0
    assert pp_tth.progress.describe(state) == "1/2 calculations · charts, 3 of 90 jobs · 1 min 40 s · about 5 min 00 s left"


def test_calls_from_several_threads():
    calc, out = pp_tth.Calculator(), []
    workers = [threading.Thread(target=lambda: out.append(calc.evaluate(invariants=T2, channel="gg", terms=TREE)[TREE][0, 0])) for _ in range(4)]
    [w.start() for w in workers]
    [w.join() for w in workers]
    assert len(set(out)) == 1 and len(out) == 4


def test_lines_for_a_file():
    file = io.StringIO()
    display = pp_tth.progress.LineDisplay(stream=file)
    state = {"calculations_done": 0, "calculations_total": 1, "fraction": 0.1, "status": "running", "detail": "charts", "title": "x"}
    for elapsed in (1, 9.9, 10, 30, 69.9, 70.1, 100):
        display({**state, "elapsed": elapsed})
    display({**state, "elapsed": 101, "status": "done", "finished": True})
    assert len(file.getvalue().splitlines()) == 3
    # A short call says nothing.
    file = io.StringIO()
    pp_tth.progress.LineDisplay(stream=file)({**state, "elapsed": 1, "status": "done", "finished": True})
    assert file.getvalue() == ""
