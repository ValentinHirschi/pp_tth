"""Compare the signed native routings against an independent GammaLoop DOT export.

First run family_inventory with `both --routes --output /tmp/ttH-routes.json`.
Then run this script with the route file and either --gammaloop /path/to/gammaloop
or --dot-dir /path/to/a/previous/export. The reference executable used for the
published 134/40 census has SHA-256 c7cacffc63b6088f8530e906ab305c2dbd53c9062b96179fff1d6cb54afaea75.
"""
import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


PARTICLES = {"g": 21, "ghG": 9000005, "d": 1, "u": 2, "s": 3,
             "c": 4, "b": 5, "t": 6, "H": 25}
PHYSICAL = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
            (0, 0, 0, 1), (1, 1, -1, -1))
VETO = "--filter-selfenergies true --numerator-grouping no_grouping"
GROUPING = ("--symmetrize-initial-states true --symmetrize-final-states true "
            "--symmetrize-left-right-states true "
            "--allow-symmetrization-of-external-fermions-in-amplitudes true "
            "--numerator-grouping group_identical_graphs_up_to_scalar_rescaling")


def export(executable, root):
    for channel, incoming in [("gg", "g g"), ("qqbar", "d d~")]:
        work = root / channel
        work.mkdir()
        commands = ["import model sm-no_b_mass"]
        for name, flags in [("amputated", VETO), ("original", GROUPING)]:
            commands.append(f"generate amp {incoming} > t t~ h | g ghG u d s c b t h "
                            f"QCD==4 QED==1 [{{1}}] {flags} --only-diagrams --process-name {name}")
        commands.append("save dot dots")
        subprocess.run([executable, "run", "-c", ";".join(commands)], cwd=work, check=True)


def momentum(expression):
    # GammaLoop writes negative terms as -1*P(...), including after a plus.
    terms = re.findall(r"(?:(-?\d+)\*)?([KP])\((\d+),a___\)", expression)
    if expression != "0" and not terms:
        raise ValueError(f"unrecognized momentum {expression}")
    loop = 0
    shift = [0] * 4
    for coefficient, kind, index in terms:
        coefficient = int(coefficient or 1)
        if kind == "K":
            if index != "0":
                raise ValueError(f"unexpected loop index in {expression}")
            loop += coefficient
        else:
            for i, value in enumerate(PHYSICAL[int(index)]):
                shift[i] += coefficient * value
    return loop, tuple(shift)


def read_dot(path):
    vertices = {}
    external = [None] * 5
    edges = []
    for line in path.read_text().splitlines():
        vertex = re.match(r'\s*v(\d+)\s+\[int_id="([^"]+)"', line)
        if vertex:
            vertices[int(vertex[1])] = vertex[2]
        if "->" not in line:
            continue
        nodes = re.search(r"(v\d+|exte\d+)(?::\d+)?\s*->\s*(v\d+|exte\d+)", line)
        a, b = nodes.groups()
        if a.startswith("ext") or b.startswith("ext"):
            leg, attach = (a, b) if a.startswith("ext") else (b, a)
            external[int(leg[4:])] = int(attach[1:])
            continue
        particle = re.search(r'particle="([^"]+)"', line)[1]
        pdg = PARTICLES[particle.rstrip("~")] * (-1 if particle.endswith("~") else 1)
        loop, shift = momentum(re.search(r'lmb_rep="([^"]+)"', line)[1])
        edges.append((pdg, int(a[1:]), int(b[1:]), loop, shift))
    if None in external:
        raise ValueError(f"{path} lacks one of the five external labels")
    return vertices, external, edges


def read_native(route):
    vertices = {int(i): rule for i, rule in route["vertices"].items()}
    edges = [(e["pdg"], e["source"], e["target"], e["native_loop_sign"],
              tuple(e["native_shift"])) for e in route["edges"]]
    return vertices, route["external_vertices"], edges


def graph_key(vertices, external, edges):
    # Fix vertex order as far as the labelled externals and SM vertex rules
    # allow. In the remaining automorphisms, compare edge species, fermion and
    # ghost arrows and the full signed momentum on every internal edge.
    labelings = []
    best_labels = None
    for perm in permutations(vertices):
        labels = {vertex: i for i, vertex in enumerate(perm)}
        prefix = tuple(vertices[v] for v in perm), tuple(labels[v] for v in external)
        if best_labels is None or prefix < best_labels:
            best_labels, labelings = prefix, [labels]
        elif prefix == best_labels:
            labelings.append(labels)

    origins = {tuple(loop*x for x in r) for _, _, _, loop, r in edges if loop}
    choices = []
    for labels in labelings:
        for origin in origins:
            for sign in (-1, 1):
                ordered = []
                for pdg, src, dst, loop, r in edges:
                    a, b = labels[src], labels[dst]
                    reversal = a > b if abs(pdg) in (21, 25) else pdg < 0
                    orient = -1 if reversal else 1
                    shift = tuple(orient*(x-loop*y) for x, y in zip(r, origin))
                    ends = (b, a) if reversal else (a, b)
                    ordered.append((abs(pdg), *ends, orient*sign*loop, shift))
                choices.append(tuple(sorted(ordered)))
    return best_labels, min(choices)


def singular_parts(edges):
    tadpole = False
    external_self_energy = False
    for pdg, src, dst, loop, r in edges:
        if src == dst:
            if abs(pdg) != 21:
                raise ValueError("unexpected massive or non-gluon self-loop in reference")
            tadpole = True
        if loop:
            continue
        mass = abs(pdg) if abs(pdg) in (6, 25) else 0
        for p, expected_mass in zip(PHYSICAL, (0, 0, 6, 6, 25)):
            if mass == expected_mass and (r == p or r == tuple(-x for x in p)):
                external_self_energy = True
    return tadpole, external_self_energy


def compare(routes, root):
    counts = {"gg": (134, 182, 164), "qqbar": (40, 41, 39)}
    for channel, (grouped_size, ungrouped_size, native_size) in counts.items():
        native = {r["id"]: graph_key(*read_native(r)) for r in routes[channel]["routes"]}
        reference = {}
        for mode, expected in [("original", grouped_size), ("amputated", ungrouped_size)]:
            graphs = list((root/channel/"dots/processes/amplitudes"/mode/"default").glob("*.dot"))
            if len(graphs) != expected:
                raise ValueError(f"{channel} {mode} expected {expected}, found {len(graphs)}")
            categories = Counter()
            for path in graphs:
                data = read_dot(path)
                tadpole, on_shell = singular_parts(data[2])
                categories[tadpole, on_shell] += 1
                if mode == "amputated" and not tadpole:
                    reference[path.stem] = graph_key(*data)
            print(channel, mode, sorted(categories.items()))
        if len(native) != native_size or Counter(native.values()) != Counter(reference.values()):
            raise ValueError(f"{channel}: edge-by-edge labelled graphs or signed routings differ")
        names = {value: name for name, value in reference.items()}
        examples = {r["name"]: names[native[r["id"]]] for r in routes[channel]["routes"]
                    if r["name"] in ("D099", "D10", "D12")}
        print(f"{channel}: {len(native)} labelled graphs match including all edge momenta", examples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("routes", type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--dot-dir", type=Path)
    source.add_argument("--gammaloop", type=Path)
    args = parser.parse_args()
    data = json.loads(args.routes.read_text())["channels"]
    if args.dot_dir:
        compare(data, args.dot_dir)
    else:
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            export(args.gammaloop.resolve(), directory)
            compare(data, directory)
