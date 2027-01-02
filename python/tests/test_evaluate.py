"""Points, terms, numbers, errors and warnings of ``Calculator.evaluate``."""

import csv
import json
import pickle
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import pp_tth

T2 = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"]
N600 = [12, Fraction(-147, 50), Decimal("-3.8"), -3.99, "-73/25"]
# The event of quark_nl1/tests/stored_event.txt
STORED = ["36000000/3003289", "-276357/50000", "-158649/100000", "-158287/100000", "-100881/20000"]
TREE, LOOP = "|tree|^2", "2Re(1loop tree*)"
calc = pp_tth.Calculator(precision=1e-8)


ROOT = Path(__file__).parents[2]
# The first published point: momenta with 45 digits
T2_MOMENTA = list(json.loads((ROOT / "results/two-loop-500-600/events.json").read_text())["points"][0]["momenta_GeV"].values())


def test_the_numbers_are_those_of_the_calls_for_one_event():
    pytest.importorskip("pp_tth._one_event")
    for channel, old in (("gg", "gg"), ("qq~", "qqbar")):
        out = calc.evaluate(invariants=T2, channel=channel, terms=[TREE, LOOP], scheme="renormalised")
        one = pp_tth.full_virtual(old, "NL1v1 " + " ".join(T2) + " 1", "173.3", 125, "30032.89", last_epsilon_power=1, digits=12)["digits"]["sums"]
        assert out[TREE].shape == (1, 1) and out[LOOP].shape == (1, 4)
        assert out[TREE][0, 0] == pytest.approx(float(one["born"][0]["value"]), rel=1e-10)
        for power, x in zip(out.powers[LOOP], one["renormalized"]):
            assert x["epsilon_power"] == power
            # that call has the factor 1/(16 pi^2), this one not
            assert out.coefficient(LOOP, power)[0] == pytest.approx(float(x["value"]) * 16 * np.pi**2, rel=1e-8)


def test_the_light_quark_term_is_the_stored_one():
    name = "2Re(2loop tree*)[nl^1]"
    out = pp_tth.Calculator(precision=1e-7).evaluate(invariants=STORED, channel="qq~", terms=name, scheme="subtracted")
    assert out.powers[name] == [-4, -3, -2, -1, 0] and not out[name][0, :4].any()
    assert out[name][0, 4] == pytest.approx(1.683649972907705299e-7 * (16 * np.pi**2) ** 2, rel=1e-7)


def test_the_light_quark_terms_are_those_of_the_published_results():
    points = json.loads((ROOT / "example/points.json").read_text())["points"]
    with open(ROOT / "results/two-loop-500-600/results.tsv") as file:
        stored = {(r["channel"], r["quantity"], int(r["point"])): float(r["value_GeV^-2"]) for r in csv.DictReader(file, delimiter="\t") if r["average"] == "1"}
    for channel, old, term, quantity in (
        ("gg", "gg", "2Re(2loop tree*)[nl^2]", "F2"),
        ("qq~", "qqbar", "2Re(2loop tree*)[nl^2]", "F2"),
        ("qq~", "qqbar", "2Re(2loop tree*)[nl^1]", "F1"),
    ):
        # from 1e-8 on the one with n_l^1 takes another, slower way
        out = pp_tth.Calculator(precision=1e-7).evaluate(invariants=points, channel=channel, terms=term, scheme="subtracted")
        expected = [stored[old, quantity, i] * (16 * np.pi**2) ** 2 for i in range(1, 6)]
        np.testing.assert_allclose(out.coefficient(term, 0), expected, rtol=1e-7)


def test_every_kind_of_number_and_shape():
    a = calc.evaluate(invariants=[T2, N600], channel="gg", terms="tree2")["tree2"]
    assert a.shape == (2, 1) and a.dtype == np.float64
    b = calc.evaluate(invariants=np.array([12, -2.94, -3.8, -3.99, -2.92]), channel="g g > t t~ h", terms=[TREE])[TREE]
    assert b[0, 0] == a[1, 0]  # a float is the decimal number it shows
    m = T2_MOMENTA
    texts = calc.evaluate(m, channel="gg", terms=TREE)[TREE]
    floats = calc.evaluate(np.array(m, dtype=float)[None], channel="gg", terms=TREE)[TREE]
    for x in (texts, floats):
        assert x.shape == (1, 1) and x[0, 0] == pytest.approx(a[0, 0], rel=1e-11)


def test_exchanged_beams():
    m = T2_MOMENTA
    swapped = [m[1], m[0], *m[2:]]
    a = calc.evaluate(m, channel="qq~", terms=LOOP)[LOOP]
    b = calc.evaluate(swapped, channel="q~q", terms=LOOP)[LOOP]
    np.testing.assert_allclose(a, b, rtol=1e-8)


def test_scale_per_point_and_matrix_element():
    out = calc.evaluate(invariants=[T2, T2], channel="qq~", terms=LOOP, mu_r=[173.3, "250"])
    assert list(out.mu_r) == [173.3, 250.0] and out[LOOP][0, 2] != out[LOOP][1, 2]
    p = pp_tth.Parameters()
    a = calc.evaluate(invariants=T2, channel="gg", terms=TREE)[TREE][0, 0]
    b = calc.evaluate(invariants=T2, channel="gg", terms=TREE, normalization="matrix-element")[TREE][0, 0]
    assert b == pytest.approx(a * (4 * np.pi * p.alpha_s) ** 2 * (p.mt / p.vev) ** 2 / 256, rel=1e-12)


def test_detailed_gives_errors_digits_and_failures():
    low = ["5", *T2[1:]]
    out = pp_tth.Calculator(precision=1e-25, threads=2).evaluate(invariants=[T2, low], channel="gg", terms=[TREE, LOOP], detailed=True)
    assert not out.all_met and out["failures"][0] is None and set(out["failures"][1]) == {TREE, LOOP}
    assert out["met"][LOOP][0].all() and out["errors"][LOOP][0, 2] <= 1e-25 * abs(out["values"][LOOP][0, 2])
    assert np.isnan(out["values"][TREE][1, 0]) and not out["met"][TREE][1, 0]
    assert len(out["digits"][TREE][0][0]) > 24 and float(out["digits"][TREE][0][0]) == pytest.approx(out["values"][TREE][0, 0], rel=1e-15)


def test_exceptions():
    def refused(kind, text, **change):
        arguments = {"invariants": T2, "channel": "gg", "terms": TREE, **change}
        with pytest.raises(kind, match=text):
            calc.evaluate(**arguments)

    refused(pp_tth.KinematicsError, "point 0 of 1", invariants=["5", *T2[1:]])
    assert issubclass(pp_tth.KinematicsError, ValueError) and issubclass(pp_tth.LicenceError, RuntimeError)
    refused(pp_tth.UnsupportedError, "only together with", terms="2Re(2loop tree*)[N^1]")
    refused(ValueError, "unknown term", terms="tree")
    refused(ValueError, "unknown channel", channel="qg")
    refused(ValueError, "unknown scheme", scheme="x")
    refused(ValueError, "shape", invariants=[1, 2, 3])
    refused(ValueError, "finite", invariants=[float("nan"), *T2[1:]])
    refused(ValueError, "mu_r has 3 values for 1 points", mu_r=[1, 2, 3])
    refused(TypeError, "either momenta or invariants", momenta=[[0] * 4] * 5)
    refused(TypeError, "progress", progress=3)
    for shape in ((5, 3), (2, 5, 3), (4, 4), (0,)):
        with pytest.raises(ValueError, match="shape"):
            calc.evaluate(np.ones(shape), channel="gg", terms=TREE)
    for bad in ({"precision": 0}, {"threads": 0}):
        with pytest.raises(ValueError):
            pp_tth.Calculator(**bad)
    for bad in ({"mt": -1}, {"n_light": 6}, {"mh": "x"}):
        with pytest.raises(ValueError):
            pp_tth.Parameters(**bad)
    with pytest.raises(TypeError):
        pp_tth.Parameters(mt=True)


def test_a_missed_precision_is_a_warning():
    # Doubles have 16 digits: with momenta that are so rounded, 20 digits cannot be there.
    m = np.array(T2_MOMENTA, dtype=float)
    with pytest.warns(pp_tth.PrecisionWarning, match="miss the relative precision") as caught:
        pp_tth.Calculator(precision=1e-20).evaluate(m, channel="gg", terms=TREE)
    assert caught[0].filename == __file__


def test_parameters():
    p = pp_tth.Parameters("1733/10", 125, n_light=4)
    assert p == pp_tth.Parameters(n_light=4) and p != pp_tth.Parameters() and p.inputs()["mt"] == "173.3"
    assert pickle.loads(pickle.dumps(p)) == p and eval(repr(p), {"Parameters": pp_tth.Parameters}) == p
    third = pp_tth.Parameters(mt="520/3")
    assert pickle.loads(pickle.dumps(third)).inputs() == third.inputs() and eval(repr(third), {"Parameters": pp_tth.Parameters}) == third
    assert pp_tth.Calculator(p).parameters == p and "n_light=4" in repr(pp_tth.Calculator(p))


def test_an_event_in_one_plane_is_refused_with_a_sentence():
    energy, higgs = 693.2, 125.0
    top = (energy - higgs) / 2
    x = (top**2 - 173.3**2) ** 0.5
    rest = [[energy / 2, 0, 0, energy / 2], [energy / 2, 0, 0, -energy / 2], [top, 0.8 * x, 0, 0.6 * x], [top, -0.8 * x, 0, -0.6 * x], [higgs, 0, 0, 0]]
    calc = pp_tth.Calculator()
    assert calc.evaluate(rest, channel="qq~", terms="|tree|^2")["|tree|^2"][0, 0] > 0
    for term, text in [("2Re(1loop tree*)", "momenta in one plane"), ("2Re(2loop tree*)", "all momenta lie in one plane.*take one close by")]:
        with pytest.raises(pp_tth.KinematicsError, match=text):
            calc.evaluate(rest, channel="qq~", terms=term, scheme="subtracted")


def test_licence_status():
    status = pp_tth.licence_status()
    assert status["needed"] is True and "complete two-loop part" in status["summary"]


def test_the_complete_two_loop_part_says_which_data_it_needs(tmp_path):
    empty = pp_tth.Calculator(data=tmp_path / "none", save=tmp_path / "save", memory=8)
    with pytest.raises(pp_tth.MissingDataError, match="pp_tth data fetch --channel qqbar"):
        empty.evaluate(invariants=N600, channel="qq~", terms="2Re(2loop tree*)", scheme="subtracted")
    # Another mass is refused before the data are looked for.
    other = pp_tth.Calculator(pp_tth.Parameters(mt="172.5"), data=tmp_path / "none")
    with pytest.raises(pp_tth.UnsupportedError, match="1250/1733"):
        other.evaluate(invariants=N600, channel="qq~", terms="2Re(2loop tree*)", scheme="subtracted")
    with pytest.raises(pp_tth.MissingDataError):
        pp_tth.data("install", str(tmp_path / "no.tar"))
