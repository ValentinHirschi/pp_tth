"""Tables, JSON, CSV, the list of terms, and the stubs."""

import ast
import csv
import inspect
import io
import json
import pickle
from pathlib import Path

import numpy as np
import pp_tth_evaluation
import pytest

import pp_tth
from pp_tth import _one_event

T2 = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"]
TERMS = ["|tree|^2", "2Re(1loop tree*)[nl^1]"]
calc = pp_tth.Calculator()
plain = calc.evaluate(invariants=[T2, T2], channel="gg", terms=TERMS, scheme="bare")
detailed = calc.evaluate(invariants=[T2, ["5", *T2[1:]]], channel="gg", terms=TERMS, scheme="bare", detailed=True)


def rows(text):
    return list(csv.DictReader(io.StringIO(text)))


def test_csv_and_json_hold_the_numbers(tmp_path):
    table = rows(plain.to_csv(tmp_path / "a.csv"))
    assert (tmp_path / "a.csv").read_text() == plain.to_csv() and len(table) == 2 * 5
    for row in table:
        k = plain.powers[row["term"]].index(int(row["eps"]))
        assert float(row["value"]) == plain[row["term"]][int(row["point"]), k]
    wire = json.loads(plain.to_json(tmp_path / "a.json"))
    assert json.loads((tmp_path / "a.json").read_text()) == wire
    assert wire["values"][TERMS[1]] == plain[TERMS[1]].tolist() and wire["channel"] == "gg" and wire["parameters"]["mt"] == "173.3"

    states = [r["state"] for r in rows(detailed.to_csv())]
    assert states[5:] == ["failed"] * 5 and states[0] == "met"
    wire = json.loads(detailed.to_json())  # no NaN in it
    assert wire["values"][TERMS[0]][1] == [None] and "threshold" in wire["failures"][1][TERMS[0]] or wire["failures"][1][TERMS[0]]


def test_tables():
    for out in (plain, detailed, pp_tth.terms()):
        page = out._repr_html_()
        assert page.count("<table>") == page.count("</table>") == 1 and page.count("<tr>") == page.count("</tr>") and "|tree|^2" in page
        assert out._mime_() == ("text/html", page) and "|tree|^2" in out.to_text()
    assert "failed" in detailed._repr_html_() and "failed: " in detailed.to_text()
    many = calc.evaluate(invariants=[T2] * 50, channel="gg", terms=TERMS[0])
    assert "⋮" in many._repr_html_() and np.ptp(many[TERMS[0]]) == 0


def test_context_and_pickle():
    assert plain.sqrt_s[0] == pytest.approx(500, abs=1e-9) and plain.scheme == "bare" and plain.seconds > 0
    with pytest.raises(KeyError):
        plain.coefficient(TERMS[0], 1)
    copy = pickle.loads(pickle.dumps(detailed))
    assert type(copy) is pp_tth.Evaluation and copy.powers == detailed.powers and copy["failures"] == detailed["failures"]


def test_the_list_of_terms():
    everything = pp_tth.terms()
    assert len(everything) == 16 and everything["tree2"]["name"] == "|tree|^2" == everything["|tree|^2"]["name"]
    missing = [t for t in everything if not any(t["schemes"].values())]
    assert "2Re(2loop tree*)" in [t["name"] for t in missing] and all("not there yet" in t["reason"] for t in missing)
    for row in everything:
        assert pp_tth.term_name(row["id"]) == row["name"] and row["powers"] == list(range(row["powers"][0], row["powers"][-1] + 1))
    assert "2Re(2loop tree*)[poles]" in pp_tth.terms("gg").names and "2Re(2loop tree*)[poles]" not in pp_tth.terms("qq~").names
    assert "2Re(2loop tree*)[nl^1]" in pp_tth.terms("u u~ > t t~ h", "hard").names
    assert len(json.loads(everything.to_json())) == len(rows(everything.to_csv())) == 16


@pytest.mark.parametrize("module", [_one_event, pp_tth_evaluation])
def test_stubs_have_what_the_extension_has(module):
    name = module.__name__.split(".")[-1]
    path = Path(pp_tth.__file__).with_name("_one_event.pyi") if module is _one_event else Path(module.__file__).with_name("__init__.pyi")
    tree = ast.parse(path.read_text())
    stubs = {n.name: n for n in tree.body if isinstance(n, (ast.ClassDef, ast.FunctionDef))}
    assert set(stubs) == {n for n in dir(module) if not n.startswith("__") and n != name}

    def names(node):
        a = node.args
        return [x.arg for x in a.posonlyargs + a.args + a.kwonlyargs if x.arg != "self"]

    for name, node in stubs.items():
        if isinstance(node, ast.FunctionDef):
            assert names(node) == list(inspect.signature(getattr(module, name)).parameters), name
            continue
        for method in (m for m in node.body if isinstance(m, ast.FunctionDef)):
            there = getattr(getattr(module, name), method.name)
            if not method.decorator_list and not method.name.startswith("__"):
                assert names(method) == [p for p in inspect.signature(there).parameters if p != "self"], (name, method.name)
    assert set(pp_tth.__all__) <= set(dir(pp_tth))
