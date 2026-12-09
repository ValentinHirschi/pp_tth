"""Test the light-box spin-degree bound from its graph and direct contractions at four spin dimensions."""
import itertools
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

from boundary import BENCH, ROOT, read
from sources import require


def pairings(slots):
    if not slots:
        yield ()
        return
    first, *others = slots
    for i, other in enumerate(others):
        remaining = others[:i] + others[i+1:]
        for rest in pairings(remaining):
            yield ((first, other), *rest)


def light_box_degree(report):
    graph = report["native_graph"]
    require(len(graph["closed_quark_edges"]) == 1 and graph["closed_quark_flavours"] in ([1], [2], [3], [4], [5]),
            "Expected one massless quark trace")
    closed_edges = set(graph["closed_quark_edges"][0])
    edges = graph["edges"]
    loop = [edge for edge in edges if edge["edge"] in closed_edges]
    loop_vertices = {edge[k] for edge in loop for k in ("source", "target")}
    require(len(loop) == len(loop_vertices) == 4 and None not in loop_vertices, "Expected a four-propagator quark box")
    flavour = graph["closed_quark_flavours"][0]
    require(all(not edge["external"] and abs(edge["pdg"]) == flavour for edge in loop),
            "Expected four internal massless propagators of the trace flavour")
    successor = {edge["source"]: edge["target"] for edge in loop}
    require(set(successor) == set(successor.values()) == loop_vertices, "Trace edges do not preserve quark flow")
    start = min(loop_vertices)
    vertices_in_order = [start]
    for _ in range(3):
        vertices_in_order.append(successor[vertices_in_order[-1]])
    require(len(set(vertices_in_order)) == 4 and successor[vertices_in_order[-1]] == start,
            "Closed quark flow must follow a single four-vertex circuit")
    gluons = [edge for edge in edges if abs(edge["pdg"]) == 21]
    require(len(gluons) == 4, "Additional gluon can carry a contracted Lorentz index")
    incidence = Counter(v for e in gluons for v in (e["source"], e["target"]) if v in loop_vertices)
    require(incidence == {v:1 for v in loop_vertices}, "Each box vertex must carry exactly one gluon index")
    for v in loop_vertices:
        require(sum(v in (e["source"], e["target"]) for e in loop) == 2, "Massless trace does not circle the four vertices")
    open_ports = [g for g in gluons if not g["external"]]
    beams = [g for g in gluons if g["external"]]
    require(len(open_ports) == len(beams) == 2, "Expected two fixed beam polarizations and two internal Lorentz indices")
    open_vertices = []
    for edge in open_ports:
        ends = {edge["source"], edge["target"]} - loop_vertices
        require(len(ends) == 1, "Internal gluon must reach the open top line")
        target = ends.pop()
        top_edges = [e for e in edges if abs(e["pdg"]) == 6 and target in (e["source"], e["target"])]
        require(len(top_edges) == 2, "Open end is not a single top–gluon vertex")
        open_vertices.append(target)
    require(len(set(open_vertices)) == 2, "Incorrect open gamma-port count")
    top = [e for e in edges if abs(e["pdg"]) == 6]
    higgs = [e for e in edges if e["pdg"] == 25]
    require(len(edges) == len(loop) + len(gluons) + len(top) + len(higgs) and len(higgs) == 1 and higgs[0]["external"],
            "Extra particle or vertex could change the open spin chain")
    yukawa = next(v for v in (higgs[0]["source"], higgs[0]["target"]) if v is not None)
    external_top = [e for e in top if e["external"]]
    internal_top = [e for e in top if not e["external"]]
    external_ports = [next(v for v in (e["source"], e["target"]) if v is not None) for e in external_top]
    internal_links = {frozenset((e["source"], e["target"])) for e in internal_top}
    require(sorted(e["pdg"] for e in external_top) == [-6, 6] and sorted(external_ports) == sorted(open_vertices) and
            len(internal_top) == 2 and internal_links == {frozenset((yukawa, v)) for v in open_vertices},
            "Open gamma ports must attach to the external top pair and scalar Yukawa chain")
    # Four fixed propagator slashes, two fixed polarizations, two free gamma indices.
    # Normalized traces of eight gamma matrices expand into the 105 complete metric pairings.
    slots = ["rho", "sigma", "polarization1", "polarization2", "k1", "k2", "k3", "k4"]
    terms = list(pairings(slots))
    paired = sum(("rho", "sigma") in t for t in terms)
    require((len(terms), paired) == (105, 15), "Incorrect normalized Dirac trace expansion")
    return {"native_id":graph["id"], "loop_edges":sorted(closed_edges),
            "external_gluon_edges":sorted(g["edge"] for g in beams), "internal_top_gluon_edges":sorted(g["edge"] for g in open_ports),
            "normalized_eight_gamma_trace_pairings":len(terms), "pairings_with_both_indices_fixed_by_vectors":len(terms)-paired,
            "pairings_leaving_one_gamma_sandwich":paired, "upper_degree_in_Ds":1}


def direct_spin_checks(binary, restored, work):
    work.mkdir()
    result = {}
    for graph in ("D0937", "D0939", "D0496"):
        anchor = read(BENCH/f"two-loop-{graph}-uncut-scalar-numerator.json.gz")
        payload = {k:anchor[k] for k in ("native_id", "helicity_index", "ordered_colour_index", "point", "witnesses")}
        exact = {}
        for dimension in (6, 7, 8, 9):
            file = work/f"{graph}-D{dimension}.json"
            file.write_text(json.dumps({**payload, "spin_dimension":dimension})+"\n")
            env = {**os.environ, "RAYON_NUM_THREADS":"1", "PP_TTH_POINT_INDEX":"0", "SYMBOLICA_HIDE_BANNER":"1"}
            process = subprocess.run([BENCH/"with-symbolica", binary, "two-loop-scalar-native-check", restored/(graph+".dot"), file],
                                     cwd=ROOT, env=env, check=True, capture_output=True)
            measured = json.loads(process.stdout)
            require(measured["native_id"] == anchor["native_id"] and measured["spin_dimension"] == dimension and
                    measured["helicity_index"] == 11 and measured["ordered_colour_index"] == 2 and
                    len(measured["points"]) == len(payload["witnesses"]) == 4, "Incomplete direct native dimension evaluation")
            exact[dimension] = measured
        controls = []
        for i in range(4):
            probes = [exact[d]["points"][i] for d in (6, 7, 8, 9)]
            require(all(p["cartesian_and_mu"] == payload["witnesses"][i]["cartesian_and_mu"] for p in probes),
                    "Direct HEPKit dimension checks used different Cartesian coordinates")
            vals = [complex(p["direct_HEPKit"]["re"], p["direct_HEPKit"]["im"]) for p in probes]
            target7,target9 = (vals[0]+vals[2])/2, (3*vals[2]-vals[0])/2
            errors = [abs(vals[1]-target7),abs(vals[3]-target9)]
            scaled = [errors[j]/(1+abs(vals[k])) for j,k in enumerate((1,3))]
            require(max(scaled)<1e-8, "Independent direct spin contractions fail the affine test")
            controls.append({"cartesian_and_mu":probes[0]["cartesian_and_mu"], "direct_H11_colour2_by_Ds_6_7_8_9":
                              [[v.real,v.imag] for v in vals],"D7_D9_affine_prediction_abs_residual":errors,
                             "D7_D9_affine_residual_over_one_plus_direct":scaled,
                             "native_scalar_vs_DOT_residual_over_one_plus_direct":[p["scaled_error"] for p in probes]})
        result[graph] = {"training_dimensions":[6,7,8], "held_out_dimension":9, "controls":controls,
                         "maximum_D7_D9_affine_scaled_residual":[max(c["D7_D9_affine_residual_over_one_plus_direct"][j] for c in controls) for j in (0,1)],
                         "maximum_scalar_vs_DOT_scaled_residual_by_Ds":[exact[d]["largest_scaled_error"] for d in (6,7,8,9)]}
    return result


def raw_H11_quadratic_at_witnesses(witnesses, archive_path):
    """Evaluate the original unbounded Cartesian c₂ with signed, compensated binary64 summation."""
    import math
    import tarfile

    terms = [([],[]) for _ in witnesses]
    seen = set()
    with tarfile.open(archive_path,"r|xz") as stream:
        for member in stream:
            if member.name != "D0937-H11-source.jsonl":
                continue
            for row in map(json.loads,stream.extractfile(member)):
                powers = tuple(row["powers"])
                require(len(powers)==11 and powers not in seen,"Repeated or malformed H11-source Cartesian monomial")
                seen.add(powers)
                coeff = row["epsilon_coefficients"][2][11][2]
                for w,(reals,imags) in zip(witnesses,terms,strict=True):
                    monomial = math.prod(x**k for x,k in zip(w["cartesian_and_mu"],powers,strict=True))
                    reals.append(monomial*coeff["re"])
                    imags.append(monomial*coeff["im"])
            break
    require(len(seen)==3616,"Missing original H11 source monomials")
    return [complex(math.fsum(a),math.fsum(b)) for a,b in terms]


def check_raw_H11_quadratic(values, witnesses):
    require(len(values)==len(witnesses)==4,"Missing H11 fixed-chart probes")
    diffs=[]
    for v,w in zip(values,witnesses):
        diff=abs(v-complex(*w["unconstrained_complex_epsilon2"]))
        require(diff <= 5e-14*abs(v), "Unbounded H11 fixed-chart quadratic differs from the original Cartesian polynomial")
        diffs.append(diff)
    return diffs
