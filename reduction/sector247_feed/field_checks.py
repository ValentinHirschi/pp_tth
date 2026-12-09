"""Replay the archived triangular reductions from the signed native numerator packets."""

from collections import Counter
from fractions import Fraction as Q

import support as upstream
from project_light_box_pair import IDS
from shared_triangle_chain import load_sources
from three_line_sunsets import EDGES
from triangle import derivatives, equation, mask, order

COUNTS = {215: 550, 245: 549, 231: 440, 246: 394, 183: 125, 119: 91, 243: 430}


def reduce_scalar(value, prime):
    return value if prime is None else value % prime


def polynomial(p, e, prime):
    a = 0
    for x in reversed(p):
        a = reduce_scalar(a * e + upstream.residue(x, prime), prime)
    return a


def value(pair, e, prime):
    n, d = pair
    a, b = polynomial(n, e, prime), polynomial(d, e, prime)
    return a / b if prime is None else a * pow(b, -1, prime) % prime


def check_projectors(tree, packet):
    """Rebuild the three ordered colour contractions from both complex Born trees."""
    gram = [[Q(16, 3), Q(-2, 3), 4], [Q(-2, 3), Q(16, 3), 4], [4, 4, 24]]
    if (
        tree["point"] != packet["point"]
        or [list(map(Q, r)) for r in packet["colour_Gram"]] != gram
    ):
        raise ValueError("Different Born chart or colour Gram matrix")
    helicities = []
    for i, (t, raw) in enumerate(
        zip(tree["helicities"], packet["component_projectors_conj_B_G"], strict=True)
    ):
        signs = [2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)]
        if t["helicities"] != signs:
            raise ValueError("Different native spin ordering")
        parts = [(Q(b["re"]), -Q(b["im"])) for b in t["ordered"]]
        factors = [
            [sum(z[k] * gram[j][col] for j, z in enumerate(parts)) for k in (0, 1)]
            for col in range(3)
        ]
        if factors != [list(map(Q, row)) for row in raw]:
            raise ValueError(
                f"Complex Born phase or ordered colour differs for helicity {i}"
            )
        helicities.append(signs)
    if len(helicities) != 16:
        raise ValueError("Incomplete Born spin coverage")
    return helicities


def projectors(packet, light):
    scale = (-6, -6, 1) if light else (0, 0, 1)
    return [
        tuple(
            sum(k * Q(component[j]) for k, component in zip(scale, spin, strict=True))
            for j in (0, 1)
        )
        for spin in packet["component_projectors_conj_B_G"]
    ]


def born(cells, factors, prime):
    x = y = 0
    for i, (a, b) in enumerate(factors):
        u, v = cells[2 * i : 2 * i + 2]
        x += u * a - v * b
        y += u * b + v * a
    return [reduce_scalar(x, prime), reduce_scalar(y, prime)]


class Plan:
    def __init__(self, packet, name):
        deriv = derivatives(packet["event"])
        rows = [
            (equation(tuple(seed), v, deriv), tuple(lead))
            for seed, v, lead in packet["plans"][name]
        ]
        words = set.union(*(set(row) for row, _ in rows))
        self.words = sorted(words, key=lambda w: order(w, name == "kalt"))
        self.ids = {w: i for i, w in enumerate(self.words)}
        self.parent = {i for i, w in enumerate(self.words) if mask(w) == 247}
        self.rows = [
            ({self.ids[w]: c for w, c in row.items()}, self.ids[lead])
            for row, lead in rows
        ]
        self.name = name
        if (len(rows), len(self.parent)) != {"k": (823, 919), "kalt": (305, 305)}[name]:
            raise ValueError("Changed parent rank certificate dimensions")
        requested = set(map(tuple, packet["targets"]))
        if len(requested) != 297 or not requested <= self.ids.keys():
            raise ValueError("Wrong native parent targets")
        self.targets = {self.ids[w] for w in requested}
        if self.targets - self.parent:
            raise ValueError("Targets outside native mask 247")

    def echelon(self, e, prime):
        pivots = {}
        for row, expected in self.rows:
            work = {
                k: x
                for k, (a, b) in row.items()
                if (x := reduce_scalar(upstream.residue(a, prime) + e * b, prime))
            }
            while work:
                lead = max(work)
                if lead not in pivots:
                    break
                factor = work.pop(lead)
                for k, v in pivots[lead].items():
                    a = reduce_scalar(work.get(k, 0) - factor * v, prime)
                    if a:
                        work[k] = a
                    else:
                        work.pop(k, None)
            if not work or max(work) != expected or expected not in self.parent:
                raise ValueError(f"Changed signed {self.name} pivot")
            pivot = work.pop(expected)
            inv = 1 / pivot if prime is None else pow(pivot, -1, prime)
            pivots[expected] = {
                k: reduce_scalar(v * inv, prime) for k, v in work.items()
            }
        if self.name == "kalt" and set(pivots) != self.parent:
            raise ValueError("The alternate parent minor is singular")
        # Propagate each unresolved parent symbol independently. The triangular
        # solution for every one of the 297 targets must annihilate all of them.
        residual = {k: {k: 1} for k in self.parent - pivots.keys()}
        for lead in sorted(pivots):
            row = {}
            for k, c in pivots[lead].items():
                for j, s in residual.get(k, {}).items():
                    row[j] = reduce_scalar(row.get(j, 0) - c * s, prime)
            residual[lead] = {j: s for j, s in row.items() if s}
        if any(residual[k] for k in self.targets):
            raise ValueError("An individual target retained a parent master")
        return pivots

    def daughters(self, pivots, weights, prime):
        """Apply triangular substitution to four signed Born components per word."""
        rhs = {self.ids[w]: v.copy() for w, v in weights.items()}
        for lead in sorted(pivots, reverse=True):
            src = rhs.pop(lead, None)
            if src is None:
                continue
            for k, c in pivots[lead].items():
                dest = rhs.setdefault(k, [0] * len(src))
                for j, val in enumerate(src):
                    dest[j] = reduce_scalar(dest[j] - c * val, prime)
        out = {self.words[k]: v for k, v in rhs.items() if any(v)}
        if any(mask(w) == 247 for w in out):
            raise ValueError("Surviving weighted parent")
        return out

    def pullback(self, pivots, kernels, e, prime):
        """Transpose the same reduction onto the two cut masters, for all spins."""
        vals = {
            self.ids[w]: [value(q, e, prime) for q in pair]
            for w, pair in kernels.items()
            if w in self.ids
        }
        for lead in sorted(pivots):
            v = [0, 0]
            for k, c in pivots[lead].items():
                if k in vals:
                    for j in (0, 1):
                        v[j] -= c * vals[k][j]
            vals[lead] = [reduce_scalar(a, prime) for a in v]
        return {self.words[k]: vals[k] for k in self.targets}


def native_inputs(s95, packet, targets):
    for key in upstream.CHAIN_FILES:
        s95.data(key, checksum_only=True)
    _, chart, upper, _ = load_sources()
    if chart != packet["event"]:
        raise ValueError("Native and canonical charts differ")
    data = {
        f: s95.data("light_packet" if f == "n_l1" else "zero_packet")
        for f in ("n_l1", "n_l0")
    }
    if any(p["chart"] != chart or p["regulator_degree"] != 1 for p in data.values()):
        raise ValueError("Different native numerator chart or regulator degree")
    light, zero = data["n_l1"], data["n_l0"]
    routing = s95.data("native_routing")
    if (
        tuple(light["native_graphs"]) != IDS
        or light["colour_multipliers"] != [-6, -6, 1]
        or zero["native_graph"] != routing["native_id"]
        or tuple(routing["physical_edge_order"]) != EDGES
        or list(map(Q, zero["colour_multipliers_of_reference"])) != [0, 0, 1]
        or zero["reference_colour_index"] != 2
    ):
        raise ValueError("Mismatched native graph, edge or ordered colour assignment")
    if len(targets) != 297:
        raise ValueError("Wrong source size")
    return data, upper


def native(packet, light, upper, factors, targets, e, prime):
    words, spin = upstream.packet_columns(packet, light, epsilon=e, prime=prime)
    _, receipt = upstream.upper_support(words, spin, upper, epsilon=e, prime=prime)
    spin = {w: v for w, v in spin.items() if mask(w) == 247 and any(v)}
    if set(spin) != targets or any(
        any(not (x or y) for x, y in zip(v[::2], v[1::2], strict=True))
        for v in spin.values()
    ):
        raise ValueError("Native spin support differs from the 297 physical targets")
    weights = {}
    for w, cell in spin.items():
        projected = born(cell, factors, prime)
        weights[w] = [*projected, *([0, 0] if w in words else projected)]
    return spin, weights, receipt


def check_spin_cut(spins, weights, pulled, top, flavour, e, prime):
    for i in range(17):
        for suffix in ("total", "induced") if i == 16 else ("total",):
            col = f"{flavour}-{suffix}-{i}"
            for j, row in enumerate(("78", "79")):
                got = [0, 0]
                for w, ker in pulled.items():
                    xy = (
                        spins[w][2 * i : 2 * i + 2]
                        if i < 16
                        else weights[w][0:2]
                        if suffix == "total"
                        else weights[w][2:4]
                    )
                    for k in (0, 1):
                        got[k] += ker[j] * xy[k]
                ref = [value(v, e, prime) for v in top[col][0][row][1]]
                if [reduce_scalar(x, prime) for x in got] != ref:
                    raise ValueError(f"Native signed cut differs at {col}/T1[{row}]")


def check_fixture(fixture, flavour, rows, point):
    if Counter(map(mask, rows)) != COUNTS:
        raise ValueError("Changed daughter support")
    for i, kind in enumerate(("total", "induced")):
        cert = fixture["rows"][flavour.replace("n_l", "n_l^") + ":" + kind]
        if {tuple(w) for w, _, _ in cert["terms"]} != set(rows):
            raise ValueError("Wrong archived daughter labels")
        for w, _, cells in cert["terms"]:
            if rows[tuple(w)][2 * i : 2 * i + 2] != cells[point]:
                raise ValueError(
                    f"Signed daughter certificate differs at {flavour}/{kind}/{w}"
                )


def run(s95, packet, cuts, top, fixture, exact=None):
    targets = set(map(tuple, packet["targets"]))
    packets, upper = native_inputs(s95, packet, targets)
    plans = {n: Plan(packet, n) for n in ("k", "kalt")}
    kernels = {tuple(w): k for w, k in cuts["kernels"]} if exact is None else {}
    if exact is None:
        prime = fixture["cert_prime"]
        if prime != 2**61 - 1 or fixture["cert_eps"] != [1234567, 7654321, 2470215]:
            raise ValueError("Wrong independent field probes")
        points = fixture["cert_eps"]
    else:
        prime = None
        points = [Q(exact)]
    report = {}
    for index, e in enumerate(points):
        pivots = {
            name: p.echelon(e, prime)
            for name, p in plans.items()
            if exact is None or name == "k"
        }
        pulled = (
            {
                name: plans[name].pullback(pivots[name], kernels, e, prime)
                for name in pivots
            }
            if exact is None
            else {}
        )
        for f, raw in packets.items():
            factors = [
                tuple(upstream.residue(t, prime) for t in xy)
                for xy in projectors(packets["n_l0"], f == "n_l1")
            ]
            spins, weights, receipt = native(
                raw, f == "n_l1", upper, factors, targets, e, prime
            )
            out = plans["k"].daughters(pivots["k"], weights, prime)
            if exact is None:
                check_fixture(fixture, f, out, index)
                for v in pulled.values():
                    check_spin_cut(spins, weights, v, top, f, e, prime)
                report[f] = receipt
            else:
                report[f] = [
                    [list(w), [str(x) for x in v]] for w, v in sorted(out.items())
                ]
    if exact is not None:
        return {
            "event": packet["event"],
            "epsilon": str(exact),
            "classes": [
                "Born total Re",
                "Born total Im",
                "Born induced Re",
                "Born induced Im",
            ],
            "daughter_words": report,
        }
    return {
        "native_support": report,
        "individual_parent_targets": 297,
        "alternate_full_rank_parent_minor": 305,
        "signed_daughter_residues": len(points) * 4 * 2 * sum(COUNTS.values()),
        "signed_cut_probes": len(points) * 2 * 2 * 18 * 2 * 2,
        "prime": prime,
        "epsilon_values": points,
    }
