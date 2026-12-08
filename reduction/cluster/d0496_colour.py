"""Exact ordered-colour direction of a native gg -> t tbar H graph and its check on raw Cartesian data.

Written for the D0496 all-helicity release (reduction/NONPLANAR_D0496_HELICITIES.md) and applied to
the D0937 light box as a control. Nothing here depends on D0496 beyond the graph record passed in.

The ordered basis is (T^a T^b)_{ij}, (T^b T^a)_{ij}, delta^{ab} delta_{ij} with a, b the beams and
i (top), j (antitop). Every cubic gluon or ghost vertex contributes one f, so orientation
conventions change only the overall sign. The direction of the colour vector is therefore fixed by
the graph alone and does not assume any ratio.
"""

import itertools
import json
from fractions import Fraction as Q
from string import ascii_letters

import numpy as np

QUARKS = {1, 2, 3, 4, 5, 6}


def generators():
    lam = np.zeros((8, 3, 3), complex)
    lam[0][0, 1] = lam[0][1, 0] = 1
    lam[1][0, 1], lam[1][1, 0] = -1j, 1j
    lam[2][0, 0], lam[2][1, 1] = 1, -1
    lam[3][0, 2] = lam[3][2, 0] = 1
    lam[4][0, 2], lam[4][2, 0] = -1j, 1j
    lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2], lam[6][2, 1] = -1j, 1j
    lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    t = lam / 2
    f = np.zeros((8, 8, 8))
    for a, b, c in itertools.product(range(8), repeat=3):
        f[a, b, c] = (-2j * np.trace((t[a] @ t[b] - t[b] @ t[a]) @ t[c])).real
    return t, f


def graph_tensor(graph):
    """Colour tensor C[a,b,i,j] of the native graph, up to one overall sign."""
    t, f = generators()
    edges = {e["edge"]: e for e in graph["edges"]}
    letters = iter(ascii_letters)
    name = {e: next(letters) for e in edges}
    vertices = {}
    for e in edges.values():
        for end in ("source", "target"):
            if e[end] is not None:
                vertices.setdefault(e[end], []).append(e)
    factors, subscripts = [], []
    for v, incident in sorted(vertices.items()):
        pdgs = sorted(abs(e["pdg"]) for e in incident)
        gluons = [e for e in incident if e["pdg"] == 21]
        quarks = [e for e in incident if abs(e["pdg"]) in QUARKS]
        if pdgs == [21, 21, 21]:
            factors.append(f)
            subscripts.append("".join(name[e["edge"]] for e in gluons))
            continue
        if len(quarks) != 2 or len(incident) != 3:
            raise ValueError(f"unsupported colour vertex {v}: {pdgs}")

        def flows_out(e):
            # Particle flow follows source -> target for pdg > 0 and is reversed for pdg < 0.
            return (e["source"] == v) == (e["pdg"] > 0)

        (out,) = [e for e in quarks if flows_out(e)]
        (inn,) = [e for e in quarks if not flows_out(e)]
        if len(gluons) == 1:
            factors.append(t)
            subscripts.append(
                name[gluons[0]["edge"]] + name[out["edge"]] + name[inn["edge"]]
            )
        elif [abs(e["pdg"]) for e in incident if e not in quarks] == [25]:
            factors.append(np.eye(3))
            subscripts.append(name[out["edge"]] + name[inn["edge"]])
        else:
            raise ValueError(f"unsupported colour vertex {v}: {pdgs}")
    ext = {e["external_index"]: name[e["edge"]] for e in edges.values() if e["external"]}
    output = ext[0] + ext[1] + ext[2] + ext[3]
    return np.einsum(",".join(subscripts) + "->" + output, *factors, optimize=True)


def ordered_basis():
    t, _ = generators()
    return [
        np.einsum("aij,bjk->abik", t, t),
        np.einsum("bij,ajk->abik", t, t),
        np.einsum("ab,ik->abik", np.eye(8), np.eye(3)),
    ]


GRAM = [
    [Q(16, 3), Q(-2, 3), Q(4)],
    [Q(-2, 3), Q(16, 3), Q(4)],
    [Q(4), Q(4), Q(24)],
]


def check_gram():
    basis = ordered_basis()
    gram = np.array([[np.vdot(x, y) for y in basis] for x in basis])
    exact = np.array([[float(x) for x in row] for row in GRAM])
    return float(abs(gram - exact).max())


def colour_direction(graph, reference=None):
    """Return exact rational multipliers m with m[reference] = 1 and the fit residuals."""
    tensor = graph_tensor(graph)
    basis = ordered_basis()
    matrix = np.array([b.ravel() for b in basis]).T
    coefficients, *_ = np.linalg.lstsq(matrix, tensor.ravel(), rcond=None)
    residual = float(abs(matrix @ coefficients - tensor.ravel()).max())
    scale = float(abs(tensor).max())
    if residual > 1e-13 * max(1, scale):
        raise ValueError("graph colour tensor lies outside the ordered gg->tt basis")
    if reference is None:
        reference = int(np.argmax(abs(coefficients)))
    ratios = coefficients / coefficients[reference]
    exact = []
    for z in ratios:
        if abs(z.imag) > 1e-12:
            raise ValueError("complex colour ratio")
        q = Q(float(z.real)).limit_denominator(10_000)
        if abs(float(q) - z.real) > 1e-12:
            raise ValueError("colour ratio is not a small rational")
        exact.append(q)
    return {
        "reference_colour_index": reference,
        "multipliers": exact,
        "unnormalized_coefficients_up_to_sign": [
            [float(z.real), float(z.imag)] for z in coefficients
        ],
        "basis_fit_residual": residual,
        "tensor_max_abs": scale,
    }


def check_cartesian(path, multipliers, reference):
    """Maximum deviation of every Cartesian colour component from m_c * N_reference."""
    m = np.array([float(x) for x in multipliers])
    worst_abs = np.zeros((3, 16))
    largest = np.zeros((3, 16))
    rows = 0
    raw_quadratic = 0.0
    with open(path) as stream:
        for line in stream:
            row = json.loads(line)
            v = np.array(
                [
                    [[complex(z["re"], z["im"]) for z in hel] for hel in order]
                    for order in row["epsilon_coefficients"]
                ]
            )
            if v.shape != (3, 16, 3):
                raise ValueError("unexpected Cartesian shape")
            raw_quadratic = max(raw_quadratic, float(abs(v[2]).max()))
            # Exact affine spin bound of the D_s=6,8 interpolation, as in the scalar converter.
            v[0] -= 2 * v[2]
            v[1] -= 3 * v[2]
            v[2] = 0
            predicted = v[:, :, reference : reference + 1] * m[None, None, :]
            worst_abs = np.maximum(worst_abs, abs(v - predicted).max(axis=2))
            largest = np.maximum(largest, abs(v).max(axis=2))
            rows += 1
    return {
        "Cartesian_rows": rows,
        "comparison": "after the affine spin bound (a,b,c)->(a-2c,b-3c,0)",
        "raw_quadratic_order_maximum_before_bound": raw_quadratic,
        "complex_components_compared": rows * 3 * 16 * 3,
        "max_abs_deviation_by_epsilon_order": worst_abs.max(axis=1).tolist(),
        "max_abs_component_by_epsilon_order": largest.max(axis=1).tolist(),
        "max_deviation_over_helicity_scale_by_epsilon_order": (
            worst_abs / np.maximum(largest, 1e-300)
        ).max(axis=1).tolist(),
    }


def beam_exchange_asymmetry(graph):
    """max |C[a,b,i,j] - C[b,a,i,j]| / max |C| of the graph colour tensor (Bose symmetry of the beams)."""
    tensor = graph_tensor(graph)
    return float(abs(tensor - tensor.transpose(1, 0, 2, 3)).max() / abs(tensor).max())


def read_graph(path, graph_id):
    with open(path) as stream:
        for line in stream:
            r = json.loads(line)
            if (
                r.get("stage") == "cartesian_and_transverse_polynomial"
                and r["native_graph"]["id"] == graph_id
            ):
                return r
    raise ValueError("native graph report not found")
