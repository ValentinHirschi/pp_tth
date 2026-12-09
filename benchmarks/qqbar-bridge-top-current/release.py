"""Rebuild the released eleven-graph quark bridge table from its fixtures, verify it and run negative controls.

Standard library only.  From the repository root:
    python -B -I benchmarks/qqbar-bridge-top-current/release.py            # verify results.json and pinned inputs
    python -B -I benchmarks/qqbar-bridge-top-current/release.py --mutations
    python -B -I benchmarks/qqbar-bridge-top-current/release.py --graph D126
"""
import argparse
import copy
import contextlib
import hashlib
import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import assemble  # noqa: E402
import evidence  # noqa: E402
import external_control  # noqa: E402
import map_graphs  # noqa: E402

MODULES = (assemble, evidence, external_control)
PINNED = ("fixtures", "assemble.py", "evidence.py", "external_control.py", "map_graphs.py", "census.py", "bridge.py", "regenerate.py")


def build():
    out = assemble.build()
    out["external_controls"] = external_control.calculate()
    out["evidence"] = evidence.calculate(out)
    return out


def text(obj):
    return json.dumps(obj, indent=1, sort_keys=True, allow_nan=False) + "\n"


def digests():
    files = {}
    for name in PINNED:
        path = HERE / name
        for f in sorted(path.rglob("*") if path.is_dir() else [path]):
            if f.is_file():
                files[str(f.relative_to(HERE))] = hashlib.sha256(f.read_bytes()).hexdigest()
    inputs = {name: hashlib.sha256((ROOT / "benchmarks" / name).read_bytes()).hexdigest() for name in assemble.PREVIOUS}
    return {"package": files, "repository_benchmarks": inputs}


def verify():
    manifest = json.loads((HERE / "provenance.json").read_text())
    assemble.require(manifest["sha256"] == digests(), "pinned package or repository input changed")
    stored = (HERE / "results.json").read_text()
    t = time.perf_counter()
    rebuilt = text(build())
    assemble.require(rebuilt == stored, "rebuilt results differ from results.json")
    return time.perf_counter() - t


@contextlib.contextmanager
def mutated(fixture, change):
    original = map_graphs.read

    def patched(path):
        data = original(path)
        if Path(path).name == fixture:
            data = copy.deepcopy(data)
            change(data)
        return data
    try:
        for m in (map_graphs, *MODULES):
            m.read = patched
        yield
    finally:
        for m in (map_graphs, *MODULES):
            m.read = original


def _central(ev):
    return assemble.CASE[ev][0]


def _graph(data, ev, name):
    for sc in data[_central(ev)]["scales"].values():
        for g in sc["graphs"].values():
            if g["name"] == name:
                yield sc, g


def swap_top_tensors(d):
    for sc in d[_central("authors")]["scales"].values():
        words = sc["currents"]
        words["ta~G~H~atb"], words["ta~H~G~atb"] = words["ta~H~G~atb"], words["ta~G~H~atb"]


def flip_loop_sign(d):
    for _, g in _graph(d, "archived", "D148"):
        g["raw_BM2"] = [[-x, -y] for x, y in g["raw_BM2"]]


def wrong_bubble_branch(d):
    for sc in d[_central("archived")]["scales"].values():
        sc["pi"] = [[x, -y] for x, y in sc["pi"]]


def conjugate_nonabelian_colour(d):
    for _, g in _graph(d, "authors", "D045"):
        g["colour"] = [g["colour"][0], -g["colour"][1]]


def drop_range_refinement(d):
    del d["authors1tev-N44-boxu3p6"]


def flatten_grid_variation(d):
    ref = d[_central("authors")]["scales"]
    for mu, sc in d["authors1tev-N34-prod"]["scales"].items():
        sc["total"] = ref[mu]["total"]


def duplicate_directed_id(d):
    d["routes"].append(copy.deepcopy(d["routes"][0]))


def corrupt_single_eps1_source(d):
    row = d["sources"]["review_exact_pv_cheng_wu"]["events"]["authors"]["ta~H~a-Gtb"]["central"]["1"]
    row[0] *= 1 + 1e-4


def corrupt_collier_eps0(d):
    r = d["collier-qq.json"]["authors1tev"]["per_word"]["ta~G~H~atb"]["0"]["collier"]
    r[1] *= 1 + 1e-6


MUTATIONS = (
    ("swap D125/D126 top tensors at 1 TeV (sum preserving)", "production-and-refinements.json.gz", swap_top_tensors),
    ("flip the loop sign of D148", "production-and-refinements.json.gz", flip_loop_sign),
    ("conjugate the time-like bubble branch", "production-and-refinements.json.gz", wrong_bubble_branch),
    ("conjugate the non-Abelian colour of D045", "production-and-refinements.json.gz", conjugate_nonabelian_colour),
    ("drop the 1 TeV box-range refinement", "production-and-refinements.json.gz", drop_range_refinement),
    ("remove the 1 TeV grid variation", "production-and-refinements.json.gz", flatten_grid_variation),
    ("duplicate a directed five-flavour ID", "qqbar-native-five.json.gz", duplicate_directed_id),
    ("shift the only independent eps^1 of D127 at 1 TeV", "independent-eps1.json.gz", corrupt_single_eps1_source),
    ("shift a COLLIER eps^0 coefficient", "external-controls.json.gz", corrupt_collier_eps0),
)


def mutations():
    stored = (HERE / "results.json").read_text()
    report = {}
    for label, fixture, change in MUTATIONS:
        with mutated(fixture, change):
            try:
                changed = text(build()) != stored
                how = "rebuilt table differs" if changed else None
            except (ValueError, KeyError, AssertionError, ZeroDivisionError) as err:
                how = f"rejected: {err!r}"[:160]
        assemble.require(how is not None, f"negative control not detected: {label}")
        report[label] = how
    return report


def graph(name):
    r = json.loads((HERE / "results.json").read_text())
    out = {}
    for ev, rows in r["events"].items():
        for label, row in rows.items():
            for gid, g in row["graphs"].items():
                if name in (gid, g["name"], g["top_word"]):
                    out.setdefault("identity", {"two_loop_id": gid, "name": g["name"], "top_word": g["top_word"], "kappa": g["kappa"],
                                                "flavour_ids": r["flavour_orbits"][gid]})
                    out.setdefault(ev, {})[label] = {"raw": g["raw"], "exp": g["exp"]}
            word = out.get("identity", {}).get("top_word")
            if word:
                out.setdefault("independent_eps1", {})[ev] = r["evidence"]["independent_eps1"][ev]["words"][word]
    assemble.require(bool(out), "unknown graph")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="refreeze results.json and provenance.json (maintainers)")
    ap.add_argument("--mutations", action="store_true", help="run the negative controls")
    ap.add_argument("--graph", help="print one graph by directed ID, name or top word")
    ap.add_argument("--json", type=Path, help="write a check report")
    args = ap.parse_args()
    if args.graph:
        print(json.dumps(graph(args.graph), indent=1))
        return
    if args.write:
        (HERE / "results.json").write_text(text(build()))
        (HERE / "provenance.json").write_text(text({"sha256": digests()}))
    report = {"verify_seconds": verify()}
    print(f"results.json and {sum(map(len, digests().values()))} pinned inputs verified in {report['verify_seconds']:.2f} s")
    if args.mutations:
        report["negative_controls"] = mutations()
        for k, v in report["negative_controls"].items():
            print(f"detected  {k}: {v}")
    if args.json:
        args.json.write_text(text(report))


if __name__ == "__main__":
    main()
