"""Resolve the hard input required by the three published Wang gg simple poles.

Run with Python -B and NumPy. The eight tree graphs below use explicit Dirac
traces in six dimensions. The independent MadLoop colour pairs and the published
singlet/octet soft matrix are read from the oracle reproducer.
"""
import csv
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent / "oracle" / "two_loop_gg"
sys.path.insert(0, str(ORACLE))
from authors_hv_single import COLOURS, anomalous_dimensions, ordered_matrix


def clifford():
    one = np.eye(2, dtype=complex)
    zero = np.zeros_like(one)
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    four = [np.block([[one, zero], [zero, -one]])]
    four += [np.block([[zero, s], [-s, zero]]) for s in pauli]
    chiral = 1j * four[0] @ four[1] @ four[2] @ four[3]
    gamma = np.array([np.kron(g, one) for g in four]
                     + [1j * np.kron(chiral, s) for s in pauli[:2]])
    metric = np.array([1, -1, -1, -1, -1, -1])
    for i, j in itertools.product(range(6), repeat=2):
        np.testing.assert_array_equal(gamma[i] @ gamma[j] + gamma[j] @ gamma[i],
                                      2 * (i == j) * metric[i] * np.eye(8))
    return gamma, metric


def tree_densities(event, internal_mass=1.):
    """Return doubled Born density coefficients with the external top mass fixed to one."""
    gamma, metric = clifford()
    identity = np.eye(8)
    def slash(v):
        return np.einsum("i,ijk->jk", metric*v, gamma)
    def dot(v, w):
        return np.dot(metric*v, w)
    def propagator(q):
        return (slash(q) + internal_mass*identity) / (dot(q, q) - internal_mass**2)
    p1, p2, top, anti, higgs = [np.pad(np.array(p)/event["mt_GeV"], (0, 2))
                                 for p in event["momenta_E_px_py_pz_GeV"]]
    for beam in (p1, p2):
        if np.linalg.norm(beam[[1, 2, 4, 5]]) > 1e-12:
            raise ValueError("the supplied beam frame must have its collision axis along z")
    incoming = [p1, p2, -higgs]
    top_sum, anti_sum = slash(top) + identity, slash(anti) - identity
    transverse = np.eye(6)[[1, 2, 4, 5]]
    sums = []
    for extra_axes in (0, 1, 2):
        overlap = np.zeros((2, 2), dtype=complex)
        for e, f in itertools.product(transverse[:2+extra_axes], repeat=2):
            vertices = [slash(e), slash(f), identity]
            q = (dot(e, f) * (p1-p2) + 2*dot(e, p2)*f - 2*dot(f, p1)*e) / (2*dot(p1, p2))
            current = propagator(top+higgs) @ slash(q) + slash(q) @ propagator(-anti-higgs)
            ordered = [current, -current]
            for a, b, c in itertools.permutations(range(3)):
                line = (vertices[a] @ propagator(top-incoming[a]) @ vertices[b]
                        @ propagator(top-incoming[a]-incoming[b]) @ vertices[c])
                order = (a, b, c)
                j = int(order.index(1) < order.index(0))
                ordered[j] = ordered[j] + line
            # The doubled interference exactly cancels the 1/2 spectator
            # multiplicity of the explicit 8-component Dirac representation.
            for i, j in itertools.product(range(2), repeat=2):
                overlap[i, j] += np.trace(top_sum @ ordered[j] @ anti_sum @ gamma[0]
                                          @ ordered[i].conj().T @ gamma[0])
        sums.append(overlap)
    # S(n)=S(0)+n [S(1)-S(0)]+n(n-1) [S(2)-2 S(1)+S(0)]/2; n=-2 epsilon.
    quadratic = sums[2]-2*sums[1]+sums[0]
    return [sums[0], -2*(sums[1]-sums[0])+quadratic, 2*quadratic]


def complex_pair(z):
    return {"re": float(z.real), "im": float(z.imag)}


def main():
    with (ORACLE / "gg_one_loop_colour_bilinears.csv").open() as stream:
        colours = list(csv.DictReader(stream))
    with (ORACLE / "boosted_interferences.csv").open() as stream:
        tables = list(csv.DictReader(stream))
    events = json.loads((ORACLE / "boosted_born.json").read_text())["events"]
    beta, gp = 23/3, -24
    cusp1 = 3*(268/9-4*math.pi**2/3)-80*0.5*5/9
    eye = np.eye(3)
    results = []
    for event in events:
        label = event["point"]
        density = tree_densities(event)
        chart = [1, (event["mH_GeV"]/event["mt_GeV"])**2, *event["native_chart_over_mt2"]]
        g0, g1 = map(np.array, anomalous_dimensions(chart))
        z3 = gp/8*(g0-1.5*beta*eye)
        z2 = (g0@g0-2*beta*g0)/8 - 6*cusp1/16*eye
        def project(i, op):
            return np.sum(density[i]*np.array(ordered_matrix(op))[:2, :2])
        born = project(0, eye).real/2
        universal = project(0, g1/4) + project(1, z2) + project(2, z3)
        mixing = 0j
        born_residual = 0.
        signed_matrix = ordered_matrix(g0/2)
        rows = [r for r in colours if r["point"] == label and r["helicity"] == "sum"]
        if len(rows) != 6:
            raise ValueError(f"missing complex colour-bilinear components at {label}")
        for row in rows:
            i, j = (COLOURS.index(row[key]) for key in ("born_colour", "loop_colour"))
            mixing += signed_matrix[i][j] * complex(float(row["stripped_ms_H1_0_re"]),
                                                    float(row["stripped_ms_H1_0_im"]))
            if j < 2:
                ref = complex(float(row["raw_born_re"]), float(row["raw_born_im"]))
                born_residual = max(born_residual, abs(ref-density[0][i,j])/born)
        if born_residual > 5e-12:
            raise ValueError("four-dimensional uncontracted Born colour cross-check failed")
        table = next(t for t in tables if t["point"] == label and t["epsilon_power"] == "-1"
                     and t["evaluation"] == "exact")
        cinque = 2*(event["mt_GeV"]/1000)**2*float(table["sum_5l_1h"])-4*math.pi**2*born/3
        required = (universal.real+mixing.real-cinque)/6
        info = {"point": label, "born": born, "physical_born_colour_residual_over_born": born_residual,
                "born_epsilon_one": project(1,eye).real/2, "born_epsilon_two": project(2,eye).real/2,
                "universal_cdr_born_part": complex_pair(universal), "finite_colour_mixing": complex_pair(mixing),
                "published_converted_real": cinque, "cdr_hard_epsilon_one_real_required_by_table": required}
        if label == "boost1":
            native = json.loads((HERE / "full-gluon-cdr-boost1.json").read_text())
            native_hard = native["hard"]["cdr_hard_epsilon_one"]
            direct = complex(native_hard["re"], native_hard["im"])
            signed = native["cdr"]["single"]
            reconstruction = universal + mixing - 6*direct
            residual = abs(reconstruction-complex(signed["re"],signed["im"]))/born
            if residual > 2e-8:
                raise ValueError("mixed independent reconstruction disagrees with the native pole")
            info.update(native_inclusive_hard_epsilon_one=native_hard,
                        native_minus_required_hard_real=direct.real-required,
                        native_Soft_and_mixing_reconstruction_residual_over_born=residual)
        results.append(info)
    print(json.dumps({"observable":"CDR spin-summed, unaveraged 2<B|M2> simple pole, five active light flavours and one decoupled top, mt=mu=1, a² stripped",
                      "formula":"V[-1]=U_CDR+2<B|Gamma0 H[0]>/2-6*H1_CDR[+1]. The 2x2 trace is independent of the native amplitude; finite colour comes from MadLoop.",
                      "light_flavour_degrees":"These are sums at n_l=5, n_h=1. Per-degree tests for n_l², n_l¹ and the inferred n_l⁰ at 2 TeV are in wang-light-flavour-simple.json.",
                      "references":["https://arxiv.org/abs/2202.02913","https://arxiv.org/abs/2402.00431"],
                      "events":results}, indent=2))


if __name__ == "__main__":
    main()
