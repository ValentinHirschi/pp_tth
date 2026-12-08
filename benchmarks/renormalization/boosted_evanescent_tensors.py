"""Independent pre-IBP integration of the boosted CDR minus HV numerator.

Four-dimensional Cartesian tensor integrals come from COLLIER. A power b of
the positive extra-dimensional norm contracts its metric coefficients with
(-1)^b n(n+2)...(n+2b-2), n=-2 epsilon. At five points the metric moments
use convergent six/eight-dimensional Feynman parameters to avoid a
four-dimensional tensor representation ambiguity.
"""

import argparse
import gzip
import itertools
import json
import math
import subprocess
from collections import defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np

METRIC = np.array([1.0, -1.0, -1.0, -1.0])


def gram_matrix(header):
    h = Fraction(header["h"])
    s, a, b, c, d = map(Fraction, header["chart"])
    stt = 4 + h - s - a - b - c - d
    return [
        [0, s / 2, (1 - a) / 2, (1 - b) / 2],
        [s / 2, 0, (1 - c) / 2, (1 - d) / 2],
        [(1 - a) / 2, (1 - c) / 2, 1, (stt - 2) / 2],
        [(1 - b) / 2, (1 - d) / 2, (stt - 2) / 2, 1],
    ]


def read_polynomials(path, flavours=None):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        header = json.loads(next(stream))
        graphs = [json.loads(line) for line in stream]
    if header["powers"] != ["k0", "kx", "ky", "kz", "mu2"] or header[
        "epsilon_power_order"
    ] != [0, 1, 2, 3]:
        raise ValueError("unsupported Cartesian or Laurent order")
    if not graphs or len({g["graph"] for g in graphs}) != len(graphs):
        raise ValueError("empty or repeated graph input")
    if flavours is not None and (
        set(flavours) != {g["graph"] for g in graphs}
        or any(pdg not in (None, 1, 2, 3, 4, 5, 6) for pdg in flavours.values())
    ):
        raise ValueError(
            "the closed-cycle PDG labels must cover exactly the input graphs"
        )
    groups = {}
    for graph in graphs:
        props = graph["family"]["propagators"]
        powers = graph["denominator_powers"]
        if powers[: len(props)] != [1] * len(props) or any(powers[len(props) :]):
            raise ValueError(f"unsupported nonunit propagators in {graph['graph']}")
        # Each canonical numerator is in K with one denominator shift zero.
        # Make this propagator COLLIER's zero slot without another translation.
        props = sorted(props, key=lambda p: (any(p["shift"]), p["mass"], p["shift"]))
        if any(props[0]["shift"]):
            raise ValueError("no zero momentum shift")
        key = tuple((p["mass"], tuple(p["shift"])) for p in props)
        group = groups.setdefault(
            key, {"graphs": [], "rank": 0, "terms": {}, "closed": {}}
        )
        group["rank"] = max(group["rank"], graph["rank"])
        group["graphs"].append(graph["graph"])
        pdg = flavours[graph["graph"]] if flavours is not None else None
        closed = group["closed"].setdefault(pdg, {}) if pdg is not None else None
        for powers, series in graph["terms"]:
            if (
                len(powers) != 5
                or min(powers) < 0
                or sum(powers[:4]) + 2 * powers[4] > graph["rank"]
                or len(series) != 4
            ):
                raise ValueError(f"invalid numerator powers in {graph['graph']}")
            idx = tuple(powers)
            coeff = group["terms"].setdefault(idx, np.zeros(4, complex))
            values = np.array([complex(*z) for z in series])
            if not np.all(np.isfinite(values)):
                raise ValueError(f"non-finite numerator in {graph['graph']}")
            coeff += values
            if closed is not None:
                closed.setdefault(idx, np.zeros(4, complex))[:] += values
    return header, groups


def observable_metadata(header, groups):
    graphs = {name for group in groups.values() for name in group["graphs"]}
    reference = json.loads(Path(__file__).with_name("gg-one-loop-closed-pdgs.json").read_bytes())
    observable = "Spin-summed 2<B|M1_bare> CDR minus HV"
    projection = header.get("colour_projection")
    if projection is None and graphs == reference.keys():
        return {
            "observable": observable + " in 5F gluon fusion",
            "light_flavour_scope": "Five massless flavours and one massive top. The result includes the flavour-independent and linear terms. The quadratic light-flavour coefficient at one loop is zero.",
        }
    if graphs <= reference.keys() and all(reference[name] is None for name in graphs):
        flavour = "Zero closed light or top loops. These graphs contribute to n_l^0 only."
    else:
        flavour = "Only the supplied graph subset is integrated. Its quadratic light-flavour coefficient at one loop is zero."
    metadata = {
        "observable": f"{observable} for {len(graphs)} gluon-fusion graphs",
        "light_flavour_scope": flavour,
    }
    if projection is not None:
        metadata["observable"] += " with the exported colour projection"
        metadata["colour_projection"] = projection
    return metadata


def group_kinematics(key, header):
    masses = [float(m == "top") for m, q in key]
    if any(m not in ("top", "zero") for m, q in key):
        raise ValueError("unrecognized internal mass")
    shifts = np.array([q for m, q in key])
    q = shifts @ np.array(header["momenta"][:4])
    gram = gram_matrix(header)
    n = len(key)
    dist = np.zeros((n, n))
    for i, j in itertools.combinations(range(n), 2):
        v = shifts[i] - shifts[j]
        dist[i, j] = dist[j, i] = float(
            sum(
                int(v[k]) * int(v[l]) * gram[k][l]
                for k, l in itertools.product(range(4), repeat=2)
            )
        )
    if (
        np.max(
            abs(
                dist
                - np.einsum(
                    "ijk,k,ijk->ij",
                    q[:, None, :] - q[None, :, :],
                    METRIC,
                    q[:, None, :] - q[None, :, :],
                )
            )
        )
        > 2e-11
    ):
        raise ValueError("physical momenta and exact invariants disagree")
    return np.array(masses), q, dist


def run_collier(
    executable, groups, header, log_directory=None, mode=2, allow_partial=False
):
    inputs = []
    for idx, (key, g) in enumerate(groups.items()):
        m, q, dist = group_kinematics(key, header)
        n = len(key)
        # COLLIER uses cyclic adjacent intervals, then cyclic distance two.
        pairs = [
            (j, (j + k) % n)
            for k in range(1, n // 2 + 1)
            for j in range(n if 2 * k != n else n // 2)
        ]
        invariants = [dist[i, j] for i, j in pairs]
        fields = [
            idx,
            n,
            g["rank"],
            *m,
            *([0.0] * (5 - n)),
            *q[1:].flatten(),
            *([0.0] * (4 * (5 - n))),
            *invariants,
            *([0.0] * (10 - len(pairs))),
        ]
        inputs.append(" ".join(map(str, fields)))
    command = [executable.resolve()]
    if log_directory is not None:
        log_directory.mkdir(parents=True, exist_ok=True)
        command.append(log_directory.resolve())
    else:
        command.append("")
    command.append(str(mode))
    proc = subprocess.run(
        command,
        input="\n".join(inputs) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    values = defaultdict(dict)
    for row in proc.stdout.splitlines():
        fields = row.split()
        if len(fields) != 12 or fields[0] not in ("C", "M"):
            continue
        code = fields[0]
        group, *indices = map(int, fields[1:6])
        num = list(map(float, fields[6:]))
        values[group][code, tuple(indices)] = np.array(
            [complex(num[i], num[i + 1]) for i in (0, 2, 4)]
        )
    if len(values) != len(groups) and not allow_partial:
        diagnostic = "\n".join((proc.stdout + "\n" + proc.stderr).splitlines()[-12:])
        raise ValueError(
            f"missing Cartesian tensor families in COLLIER output\n{diagnostic}"
        )
    return values


@cache
def metric_pairings(powers):
    # Physical Cartesian metric is diagonal. Each choice counts every
    # distinct Wick pairing once and leaves the ordered unpaired indices.
    result = []
    for js in itertools.product(*(range(a // 2 + 1) for a in powers)):
        weight = 1.0
        residual = []
        for mu, (power, j) in enumerate(zip(powers, js)):
            residual.extend([mu] * (power - 2 * j))
            weight *= (
                math.factorial(power)
                / (math.factorial(power - 2 * j) * 2**j * math.factorial(j))
                * METRIC[mu] ** j
            )
        result.append((sum(js), tuple(residual), weight))
    return result


def metric_form(powers, b, q, table):
    # For one through four propagators the chord-metric tensor basis is
    # independent. Indices of T count metric pairs then chord multiplicities.
    result = np.zeros(3, complex)
    for pairs, unused, weight in metric_pairings(powers):
        for labels in itertools.product(range(1, len(q)), repeat=len(unused)):
            factor = math.prod(q[a, mu] for a, mu in zip(labels, unused))
            if not factor:
                continue
            count = tuple(labels.count(a) for a in (1, 2, 3))
            result += weight * factor * table["M", (b + pairs, *count)]
    return result


def collier_sector(terms, q, table):
    out = np.zeros(4, complex)
    vanishing = 0.0
    for powers, coeff in terms.items():
        b = powers[-1]
        if b == 0:
            vanishing = max(vanishing, abs(coeff[0]))
            tensor = table["C", powers[:4]]
            factors = [(s, coeff[s]) for s in (1, 2, 3)]
        elif len(q) <= 4:
            tensor = metric_form(powers[:4], b, q, table)
            n = np.polynomial.Polynomial([0.0, -2.0])
            angular = np.polynomial.Polynomial([(-1.0) ** b])
            for j in range(b):
                angular *= n + 2 * j
            factors = [
                (s + t, coeff[s] * a)
                for t, a in enumerate(angular.coef)
                if a
                for s in range(len(coeff))
                if s + t <= 3
            ]
        else:
            continue
        for p, weight in factors:
            for k, value in enumerate(tensor, -2):
                if -2 <= p + k <= 1:
                    out[p + k + 2] += weight * value
    return out, vanishing


def moment_polynomial(terms):
    # For N=5 and b>=1, (−epsilon)_b=−(b−1)! epsilon+...
    # The induced D=6 or 8 integrals with the remaining Cartesian moment
    # are convergent. The Gaussian p=1 moment gives -g^{mu nu}/2.
    result = defaultdict(complex)
    for powers, coeff in terms.items():
        b = powers[-1]
        if b == 0:
            continue
        for pairs, unused, weight in metric_pairings(powers[:4]):
            dimension = 4 + 2 * b + 2 * pairs
            factor = -math.factorial(b - 1) * (-0.5) ** pairs * weight
            result[dimension, unused] += factor * coeff[0]
    return result


def sobol(bits, seed):
    directions = np.zeros((32, 4), np.uint32)
    for i in range(32):
        directions[i, 0] = 1 << (31 - i)
    for col, (degree, a, start) in enumerate(
        ((1, 0, [1]), (2, 1, [1, 3]), (3, 1, [1, 3, 1])), 1
    ):
        for i, v in enumerate(start):
            directions[i, col] = v << (31 - i)
        for i in range(degree, 32):
            w = directions[i - degree, col] ^ (directions[i - degree, col] >> degree)
            for k in range(1, degree):
                if (a >> (degree - 1 - k)) & 1:
                    w ^= directions[i - k, col]
            directions[i, col] = w
    sequence = np.arange(2**bits, dtype=np.uint32)
    gray = sequence ^ (sequence >> 1)
    points = np.zeros((len(gray), 4), np.uint32)
    for i in range(bits):
        points[((gray >> i) & 1) != 0] ^= directions[i]
    shift = np.random.default_rng(seed).integers(0, 2**32, size=4, dtype=np.uint32)
    return ((points ^ shift).astype(float) + 0.5) * 2**-32


def pentagon_sector(matrix, q, moments, points, height=3.0, endpoint=2.0):
    result = 0j
    scale = np.max(abs(matrix))
    for start in range(0, len(points), 8192):
        u = points[start : start + 8192]
        t = u**endpoint / (u**endpoint + (1 - u) ** endpoint)
        weight = np.prod(endpoint * t * (1 - t) / (u * (1 - u)), axis=1)
        for i in range(5):
            axes = [j for j in range(5) if j != i]
            x = np.ones((len(u), 5))
            x[:, axes] = t
            grad = (x @ matrix)[:, axes]
            local = t * (1 - t)
            z = x.astype(complex)
            z[:, axes] -= 1j * (height / scale) * local * grad
            f = np.einsum("ij,ij->i", z @ matrix, z) / 2
            if np.max(f.imag) > 1e-11:
                raise ValueError("wrong Feynman sheet")
            big_u = z.sum(axis=1)
            mean = -(z @ q) / big_u[:, None]
            jac = local[:, :, None] * matrix[np.ix_(axes, axes)][None, :, :]
            ix = np.arange(4)
            jac[:, ix, ix] += (1 - 2 * t) * grad
            det = np.linalg.det(np.eye(4)[None, :, :] - 1j * (height / scale) * jac)
            pol = np.zeros(len(u), complex)
            for (dim, axes_order), coefficient in moments.items():
                power = 5 - dim // 2
                if power not in (1, 2):
                    raise ValueError("nonfinite shifted pentagon")
                scalar = -math.factorial(power - 1) * big_u ** (5 - dim) / f**power
                monomial = math.prod(mean[:, mu] for mu in axes_order)
                pol += coefficient * scalar * monomial
            result += np.sum(weight * det * pol)
    return result / len(points)


def analytic_light_epsilon_one(header):
    """The finite one-flavour three-gluon current times one extra beam axis."""
    from wang_cdr_simple_parts import clifford

    gamma, metric = clifford()
    identity = np.eye(8)
    p1, p2, top, anti, higgs = (np.pad(p, (0, 2)) for p in header["momenta"])

    def dot(p, q):
        return np.dot(metric * p, q)

    def slash(p):
        return np.einsum("i,ijk->jk", metric * p, gamma)

    def propagator(p):
        return (slash(p) + identity) / (dot(p, p) - 1)

    # Distinct extra axes and physical/extra pairs annihilate the light
    # current. Both beams on one extra axis have e.f = -1.
    extra = np.eye(6)[4]
    vertex = [slash(extra), slash(extra), identity]
    incoming = [p1, p2, -higgs]
    v = -slash(p1 - p2) / (2 * dot(p1, p2))
    current = propagator(top + higgs) @ v + v @ propagator(-anti - higgs)
    born = [current, -current]
    for a, b, c in itertools.permutations(range(3)):
        ordering = (a, b, c)
        i = int(ordering.index(1) < ordering.index(0))
        born[i] = (
            born[i]
            + vertex[a]
            @ propagator(top - incoming[a])
            @ vertex[b]
            @ propagator(top - incoming[a] - incoming[b])
            @ vertex[c]
        )
    trace = np.trace(
        (slash(top) + identity)
        @ current
        @ (slash(anti) - identity)
        @ gamma[0]
        @ (born[0] - born[1]).conj().T
        @ gamma[0]
    )
    # 2<B|loop> cancels the two spectator copies in this representation.
    # The SU(3) commutator gives 6, the extra-axis multiplicity is -2ε,
    # and the finite massless triangle plus self energy gives -2 T_F/3.
    return 6 * (-2) * (-1 / 3) * trace


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("polynomials", type=Path)
    p.add_argument("collier", type=Path)
    p.add_argument("--bits", type=int, default=13)
    p.add_argument("--replicates", type=int, default=4)
    p.add_argument(
        "--flavours",
        type=Path,
        help="JSON map of graph names to the PDG code on a closed fermion cycle or null",
    )
    args = p.parse_args()
    if not 1 <= args.bits <= 32 or args.replicates < 2:
        p.error(
            "the 32-bit Sobol net requires 1–32 bits and at least two independent shifts"
        )
    flavours = json.loads(args.flavours.read_text()) if args.flavours else None
    header, groups = read_polynomials(args.polynomials, flavours)
    dd = run_collier(args.collier, groups, header, mode=2, allow_partial=True)
    coli = run_collier(args.collier, groups, header, mode=1, allow_partial=True)
    table = {**coli, **dd}
    if len(table) != len(groups):
        missing = {
            i: g["graphs"] for i, g in enumerate(groups.values()) if i not in table
        }
        raise ValueError(f"both tensor algorithms failed for families {missing}")
    agreement = max(
        (
            abs(a - b) / max(1.0, abs(a), abs(b))
            for i in dd.keys() & coli.keys()
            for index in dd[i]
            for a, b in zip(dd[i][index], coli[i][index])
        ),
        default=0.0,
    )
    total = np.zeros(4, complex)
    algorithm_difference = np.zeros(4, complex)
    closed = {pdg: np.zeros(4, complex) for pdg in range(1, 7)}
    samples = np.zeros(args.replicates, complex)
    vanished = 0.0
    per_family = []
    for idx, (key, g) in enumerate(groups.items()):
        m, q, dist = group_kinematics(key, header)
        lower, discarded = collier_sector(g["terms"], q, table[idx])
        for pdg, terms in g["closed"].items():
            # The closed loop can attach to both gluons, the Higgs and
            # the exchanged gluon joining the open top line (at most four).
            if len(key) > 4:
                raise ValueError(
                    "a closed fermion pentagon is incompatible with this external state"
                )
            fermion, _ = collier_sector(terms, q, table[idx])
            closed[pdg] -= fermion
        if idx in dd and idx in coli:
            other, _ = collier_sector(g["terms"], q, coli[idx])
            algorithm_difference += lower - other
        total += lower
        vanished = max(vanished, discarded)
        shifts = np.zeros(args.replicates, complex)
        if len(key) == 5:
            pol = moment_polynomial(g["terms"])
            matrix = m[:, None] + m[None, :] - dist
            for k in range(args.replicates):
                shifts[k] = pentagon_sector(matrix, q, pol, sobol(args.bits, 7893 + k))
            samples += shifts
        pair = lambda v: [float(v.real), float(v.imag)]
        per_family.append(
            {
                "denominators": len(key),
                "graphs": g["graphs"],
                "rank": g["rank"],
                "cartesian_and_lower_metric": [pair(-z) for z in lower],
                "five_point_metric_epsilon": pair(-np.mean(shifts)),
            }
        )
    # Native HEPKit graph phase relative to the analytic tree reference.
    scalar_norm = -1.0
    total[3] += np.mean(samples)
    total *= scalar_norm
    spread = (
        np.array([np.std(samples.real, ddof=1), np.std(samples.imag, ddof=1)])
        / args.replicates**0.5
    )
    flavour_projection = None
    if flavours is not None:
        single_light = sum(closed[pdg] for pdg in range(1, 6)) / 5
        analytic_light = analytic_light_epsilon_one(header)
        flavour_projection = {
            "graph_counts_by_closed_pdg": {
                (str(pdg) if pdg is not None else "no_closed_fermion"): list(
                    flavours.values()
                ).count(pdg)
                for pdg in (None, 1, 2, 3, 4, 5, 6)
            },
            "one_massless_closed_flavour": [pair(z) for z in single_light],
            "analytic_one_light_epsilon_one": pair(analytic_light),
            "tensor_minus_analytic_one_light_epsilon_one": pair(
                single_light[-1] - analytic_light
            ),
            "maximum_deviation_between_a_light_species_and_the_mean": max(
                float(np.max(abs(closed[pdg] - single_light))) for pdg in range(1, 6)
            ),
            "one_closed_top": [pair(z) for z in closed[6]],
            "no_closed_fermion": [
                pair(z) for z in total - 5 * single_light - closed[6]
            ],
            "constant_in_light_flavours_at_one_top": [
                pair(z) for z in total - 5 * single_light
            ],
            "quadratic_light_flavours": [[0.0, 0.0]] * 4,
        }
    print(
        json.dumps(
            {
                "point": header["event"],
                "graphs": sum(len(g["graphs"]) for g in groups.values()),
                "families": len(groups),
                "COLLIER_DD_families": len(dd),
                "COLLIER_COLI_families": len(coli),
                "maximum_two_algorithm_tensor_difference_over_max_one_or_tensor": agreement,
                "measure": "exp(gamma_E epsilon), m_t=mu=1, a stripped",
                **observable_metadata(header, groups),
                "shared_inputs": "The pre-IBP HEPKit graph polynomials and external spin density are shared with the native contraction. COLLIER integrates the ordinary tensors. The metric terms of every five-point family use direct Feynman-parameter integration.",
                "powers": [-2, -1, 0, 1],
                "total": [pair(z) for z in total],
                "largest_evanescent_4D_numerator_at_mu_zero": vanished,
                "signed_DD_minus_COLI_where_both_succeeded": [
                    pair(-z) for z in algorithm_difference
                ],
                "flavour_coefficients": flavour_projection,
                "five_point_metric_positive_shifted_samples": [
                    pair(-z) for z in samples
                ],
                "five_point_metric_positive_qmc_spread": list(spread),
                "points_per_primary_sector": 2**args.bits,
                "independent_digital_shifts": args.replicates,
                "by_family": per_family,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
