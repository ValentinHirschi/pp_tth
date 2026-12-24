"""All four gg two-loop poles in one call, through JSON and Python, against the two calls joined by hand.

python -B tests/full_gluon_poles_one_call.py target/release/pp_tth target/release/libpp_tth.so

Events: tests/full_gluon_events.json (ten events from 0.5 to 5.4 TeV and the first MadLoop event) and the published anchor.
Mistakes in the conversion are planted in the Rust tests, src/two_loop_ir/full_gluon/live/tests.rs.
"""
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]
POLES = "fourth", "third", "double", "single"


def main():
    binary, extension = (Path(s).resolve() for s in sys.argv[1:])
    spec = importlib.util.spec_from_file_location("pp_tth", extension)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    def program(check=True, **request):
        q = subprocess.run([binary], input=json.dumps(request), text=True, capture_output=True)
        assert check == (q.returncode == 0), q.stderr
        return json.loads(q.stdout) if check else q.stderr

    def rows(x):
        return [[complex(z["re"], z["im"]) for z in (i[k] for k in POLES)]
                for i in [h["interference"] for h in x["helicities"]] + [x["hv_spin_sum"]]]

    def close(x, y):
        """Program and module may differ in the last digits: they can use different mathematical libraries."""
        assert x.keys() == y.keys() and x["one_loop_hard_source"] == y["one_loop_hard_source"]
        for t in "hv_spin_sum", "cdr_spin_sum":
            for k in POLES:
                a, b = x[t][k], y[t][k]
                assert (a is None) == (b is None)
                if a is not None:
                    assert abs(complex(a["re"] - b["re"], a["im"] - b["im"])) < 1e-13 * math.hypot(b["re"], b["im"])

    stored = json.loads((root / "tests/full_gluon_events.json").read_text())
    anchor = module.published_anchor()
    groups = [(stored["events"], stored["top_mass"], stored["higgs_mass"], stored["mu_squared"]),
              ([anchor["momenta"]], anchor["top_mass"], anchor["higgs_mass"], anchor["top_mass"]**2)]
    worst = stated = 0.
    for events, mt, mh, mu2 in groups:
        base = dict(channel="gg", top_mass=mt, higgs_mass=mh, mu_squared=mu2, n_light=5)
        one = program(**base, contribution="full_gluon_poles", points=events)
        loop = program(**base, contribution="full_virtual", last_epsilon_power=1, points=events)
        factor = 16 * math.pi**2
        for i, (p, x, m) in enumerate(zip(events, one, loop, strict=True)):
            assert x["hv_spin_sum"]["highest_complete_epsilon_power"] == -1
            assert x["cdr_spin_sum"]["highest_complete_epsilon_power"] == -2
            assert x["one_loop_hard_source"].startswith("computed at this event through epsilon^1")
            finite, positive = ([[{k: v * factor for k, v in z.items()}
                                  for z in h["hard_amplitudes"][m["epsilon_powers"].index(n)]]
                                 for h in m["helicities"]] for n in (0, 1))
            hard = dict(kind="colour_amplitudes", finite=finite, epsilon_one=positive)
            two = module.full_gluon_poles(p, mt, mh, mu2, one_loop_hard=hard)
            assert "computed_one_loop" not in two and two["one_loop_hard_source"].startswith("supplied")
            a, b = rows(x), rows(two)
            for k, name in enumerate(POLES):
                top = max(abs(v[k]) for v in b)
                miss = max(abs(u[k] - v[k]) for u, v in zip(a, b, strict=True)) / top
                worst = max(worst, miss)
                assert miss < 1e-13, (i, name, miss)
            errors = x["computed_one_loop"]
            for k, name in ((2, "double"), (3, "hv_single")):
                e = errors[name]["spin_sum"]
                assert 0 < e["abs_error"] and 0 < e["input_error"]
                stated = max(stated, e["abs_error"] / abs(a[-1][k]))
            if i % 5 == 0:
                close(module.full_gluon_poles(p, mt, mh, mu2), x)
    # The last group is the published anchor; its poles from the anchor route are in the README and in full_gluon_poles.py.
    single = one[0]["hv_spin_sum"]["single"]
    assert abs(complex(single["re"], single["im"]) - (0.1961818816192741 + 0.1546216941879279j)) < 2e-11

    p = events[0]
    base["contribution"] = "full_gluon_poles"
    short, = program(**base, tree_poles_only=True, points=[p])
    close(short, module.full_gluon_poles(p, mt, mh, mu2, tree_poles_only=True))
    assert short["hv_spin_sum"]["highest_complete_epsilon_power"] == -3 and short["one_loop_hard_source"] is None
    assert all(short["hv_spin_sum"][k] == one[0]["hv_spin_sum"][k] for k in POLES[:2])
    given = dict(re=0.25, im=-0.125)
    cdr, = program(**base, points=[dict(momenta=p, cdr_hard_epsilon_one=given)])
    assert cdr["cdr_spin_sum"]["highest_complete_epsilon_power"] == -1
    close(cdr, module.full_gluon_poles(p, mt, mh, mu2, cdr_hard_epsilon_one=(0.25, -0.125)))
    # All momenta in one plane with the beams: the one-loop program has no reliable number.
    e = math.sqrt(17)
    plane = [[6, 0, 0, 6], [6, 0, 0, -6], [e, 4, 0, 0], [e, -4, 0, 0], [12 - 2 * e, 0, 0, 0]]
    flat = dict(base, top_mass=1, higgs_mass=12 - 2 * e, mu_squared=1, points=[plane])
    assert "point 1: singular event" in program(False, **flat)
    try:
        module.full_gluon_poles(plane, 1, 12 - 2 * e, 1)
        raise AssertionError("an event without a one-loop answer was answered")
    except ValueError as reason:
        assert "singular event" in str(reason)
    supplied = dict(momenta=p, one_loop_hard=dict(kind="finite_interference", finite=[given] * 16))
    for change, reason in ((dict(points=[supplied], tree_poles_only=True), "uses no one-loop input"),
                           (dict(points=[p], tree_poles_only=True, anchor=p), "without an anchor"),
                           (dict(points=[p], n_light=4), "n_light = 5"),
                           (dict(points=[p], last_epsilon_power=0), "only when a gg anchor is supplied")):
        assert reason in program(False, **dict(base, **change))
    print(json.dumps(dict(events=len(stored["events"]) + 1, largest_difference_to_two_calls=worst,
                          largest_stated_relative_error=stated)))


if __name__ == "__main__":
    main()
