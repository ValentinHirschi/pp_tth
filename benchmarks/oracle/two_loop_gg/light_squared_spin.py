"""Independent D-dimensional tree and Born–commutator Dirac traces.

Use Clifford matrices at D=4,6,8,10 with tr(1)=4 for each spin trace.
The two external gluons give a polynomial of degree two in D. Both incoming
Ward replacements also act on every transverse axis in each integer dimension.
"""

import functools
import itertools
import time

import numpy as np


@functools.cache
def clifford(d):
    pauli = [
        np.array(a, dtype=complex)
        for a in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])
    ]
    eye = np.eye(2, dtype=complex)
    euclidean = []
    for j in range(d // 2):
        for local in pauli[:2]:
            word = functools.reduce(
                np.kron, [pauli[2]] * j + [local] + [eye] * (d // 2 - j - 1)
            )
            euclidean.append(word)
    return np.array([euclidean[0]] + [1j * g for g in euclidean[1:]])


@functools.cache
def colour_gram():
    # tr(T^a T^b)=delta_ab/2 in the defining SU(3) representation.
    t = []
    for i in range(3):
        for j in range(i + 1, 3):
            u = np.zeros((3, 3), complex)
            u[i, j] = 1.0
            t += [(u + u.conj().T) / 2, (u - u.conj().T) / (2j)]
    t.extend([np.diag([1, -1, 0]) / 2, np.diag([1, 1, -2]) / (2 * np.sqrt(3))])
    gram = np.zeros((2, 2), complex)
    for a, b in itertools.product(t, repeat=2):
        pair = [a @ b, b @ a]
        for i, j in itertools.product(range(2), repeat=2):
            gram[i, j] += np.vdot(pair[i], pair[j])
    return gram.real


def ward_replacements(p1, p2, transverse, diagrams, measure, dot, physical_size, shift):
    """Measure each projected open Dirac chain with either gluon momentum inserted."""
    wall_start = time.perf_counter_ns()
    cpu_start = time.process_time_ns()
    unit_beams = (p1 / p1[0], p2 / p2[0])
    s = 2 * dot(p1, p2)
    by_leg = np.zeros((2, 3))
    by_sector = [0.0, 0.0]
    checks = [0, 0]
    smallest_term = float("inf")
    for direction in transverse:
        extra = int(np.any(direction[4:]))
        for leg in range(2):
            other = 1 - leg
            partner = direction if shift == 0 else direction + shift * unit_beams[other]
            e1, e2 = (unit_beams[0], partner) if leg == 0 else (partner, unit_beams[1])
            if shift:
                # A gauge-equivalent partner makes both scalar terms of J
                # nonzero, including when its transverse axis is evanescent.
                pair = abs(dot(e1, e2))
                longitudinal = abs(2 * dot(e1, p2) * dot(e2, p1) / s)
                smallest_term = min(smallest_term, pair, longitudinal)
            ordered, current = diagrams(e1, e2)
            sizes = np.array([measure(a) for a in (*ordered, current)]) / physical_size
            by_leg[leg] = np.maximum(by_leg[leg], sizes)
            by_sector[extra] = max(by_sector[extra], float(np.max(sizes)))
            checks[extra] += 3
    assert checks == [12, 6 * (len(p1) - 4)]
    largest = float(np.max(by_leg))
    assert np.isfinite(largest) and largest < 3e-11, (len(p1), shift, largest)
    if shift:
        assert smallest_term > 1e-6, (len(p1), smallest_term)
    return {
        "checks": sum(checks),
        "checks_with_extra_dimensional_partner": checks[1],
        "max_relative_residual": largest,
        "max_relative_by_replaced_leg_and_structure": by_leg.tolist(),
        "max_relative_4d_partner_residual": by_sector[0],
        "max_relative_extra_dimensional_partner_residual": by_sector[1]
        if checks[1]
        else None,
        "min_abs_commutator_projector_term": smallest_term if shift else None,
        "wall_seconds": (time.perf_counter_ns() - wall_start) * 1e-9,
        "process_cpu_seconds": (time.process_time_ns() - cpu_start) * 1e-9,
    }


def at_dimension(momenta, mass, d, ward=None):
    p1, p2, pt, pb, h = np.pad(np.asarray(momenta, dtype=float), ((0, 0), (0, d - 4)))
    g = np.ones(d)
    g[1:] = -1.0

    def dot(p, q):
        return np.dot(g * p, q)

    gamma = clifford(d)
    one = np.eye(gamma.shape[-1])
    norm = 4 / one.shape[0]

    def slash(q):
        return np.einsum("i,ijk->jk", g * q, gamma)

    def propagator(q):
        return (slash(q) + mass * one) / (dot(q, q) - mass**2)

    def bar(a):
        return gamma[0] @ a.conj().T @ gamma[0]

    u = slash(pt) + mass * one
    v = slash(pb) - mass * one

    def inner(left, right):
        return norm * np.trace(u @ right @ v @ bar(left))

    q = p1 + p2
    s = dot(q, q)
    incoming = [p1, p2, -h]
    left = [propagator(pt - k) for k in incoming]
    right = [propagator(k - pb) for k in incoming]

    def heavy(vertex):
        return left[2] @ vertex + vertex @ right[2]

    # qq colour norm two, interference contributes a further two.
    heavy_mu = [heavy(g[i] * gamma[i]) for i in range(d)]
    light = 4 * (np.outer(p1, p2) + np.outer(p2, p1) - np.diag(g) * dot(p1, p2))
    qq = (
        4
        * sum(
            light[i, j] * inner(heavy_mu[i], heavy_mu[j])
            for i, j in itertools.product(range(d), repeat=2)
            if light[i, j] != 0
        )
        / s**2
    )
    # Construct a physical axial basis transverse to the two incoming gluons.
    transverse = []
    for e in np.eye(d)[1:]:
        w = e - (dot(e, p2) * p1 + dot(e, p1) * p2) / dot(p1, p2)
        for old in transverse:
            w += old * dot(w, old)
        length = -dot(w, w)
        if length > 1e-12:
            transverse.append(w / np.sqrt(length))
    assert len(transverse) == d - 2
    beam_difference = heavy(slash(p1 - p2)) / s

    def diagrams(e1, e2):
        pair = dot(e1, e2)
        forward, backward = dot(e1, p2), dot(e2, p1)
        current = beam_difference * (pair - 2 * forward * backward / s)
        three = (
            heavy(slash(pair * (p1 - p2) + 2 * forward * e2 - 2 * backward * e1)) / s
        )
        ordered = [three.copy(), -three.copy()]
        vertices = [slash(e1), slash(e2), one]
        for perm in itertools.permutations(range(3)):
            a, b, c = perm
            k = int(perm.index(0) > perm.index(1))
            ordered[k] += vertices[a] @ left[a] @ vertices[b] @ right[c] @ vertices[c]
        return ordered, current

    gram = colour_gram()
    tree = 0j
    comm = 0j
    physical_size = 0.0
    reference_wall_ns = 0
    reference_cpu_ns = 0

    def measure(a):
        return np.linalg.norm(u @ a @ v)

    for e1, e2 in itertools.product(transverse, repeat=2):
        ordered, jmat = diagrams(e1, e2)
        if ward is not None:
            wall_start = time.perf_counter_ns()
            cpu_start = time.process_time_ns()
            physical_size = max(physical_size, *map(measure, [*ordered, jmat]))
            reference_wall_ns += time.perf_counter_ns() - wall_start
            reference_cpu_ns += time.process_time_ns() - cpu_start
        for a, b in itertools.product(range(2), repeat=2):
            tree += 2 * gram[a, b] * inner(ordered[a], ordered[b])
        for a in range(2):
            comm += 2 * (gram[a, 0] - gram[a, 1]) * inner(ordered[a], jmat)
    if ward is not None:
        assert physical_size > 0 and np.isfinite(physical_size)
        axial = ward_replacements(
            p1, p2, transverse, diagrams, measure, dot, physical_size, 0.0
        )
        shifted = ward_replacements(
            p1, p2, transverse, diagrams, measure, dot, physical_size, 3 / 8
        )
        ward.update(
            ward_checks=axial["checks"],
            max_relative_ward_residual=axial["max_relative_residual"],
            axial_partner=axial,
            gauge_shifted_partner=shifted,
            reference_norm_wall_seconds=reference_wall_ns * 1e-9,
            reference_norm_process_cpu_seconds=reference_cpu_ns * 1e-9,
        )
    return np.array([qq, tree, comm])


def epsilon_overlaps(momenta, mass, extra_check=False, ward=None):
    dimensions = {}

    def evaluate(d):
        diagnostic = {} if ward is not None else None
        result = at_dimension(momenta, mass, d, ward=diagnostic)
        if diagnostic is not None:
            dimensions[str(d)] = diagnostic
        return result

    f0, f1, f2 = [evaluate(d) for d in (4, 6, 8)]
    c2 = (f2 - 2 * f1 + f0) / 2
    c1 = f0 + c2 - f1
    if extra_check:
        f3 = evaluate(10)
        assert np.max(np.abs(f3 - (f0 - 3 * c1 + 9 * c2))) < 2e-11 * np.max(np.abs(f0))
    if ward is not None:
        # These two fields retain the original four-dimensional axial benchmark.
        ward["ward_checks"] = dimensions["4"]["ward_checks"]
        ward["max_relative_ward_residual"] = dimensions["4"][
            "max_relative_ward_residual"
        ]
        ward["ward_by_dimension"] = dimensions
    return np.array([f0, c1, c2]).T
