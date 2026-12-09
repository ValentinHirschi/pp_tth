"""Signed maximal cut of native 245 in the unit and μ11·ρ5² basis."""

import gzip
import json
import sys
from collections import Counter, namedtuple
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [
    str(HERE.parent / "sector247_feed"),
    str(HERE.parent / "sector254_feed"),
]
import feed as parent
from family import EXT, SPI, Family, invert
from triangle import mask, order

if parent.HERE != HERE.parent / "sector247_feed":
    raise ImportError("The native-247 source resolved outside this checkout")

VECTORS = ("k", "l", "p1", "p2", "pt", "pb")
GENERATORS = tuple(product(("k", "l"), VECTORS))
UNIT = (1, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0)
D2 = (1, -1, 1, 0, 1, 1, 1, 1, 0, 0, 0)
Z = (1, 0, 1, 0, 1, 1, 1, 1, 0, 0, -1)
PLAN_SIZES = {"default": (5359, D2), "alternate": (5486, Z)}
NATIVE = 245
Cut = namedtuple("Cut", "native physical mu")


def read(path):
    body = path.read_bytes()
    return json.loads(gzip.decompress(body) if path.suffix == ".gz" else body)


def load(name):
    return read(HERE / name)


def value(x, prime):
    if prime is None:
        return Q(x)
    q = Q(x)
    return q.numerator * pow(q.denominator, -1, prime) % prime


def reduce(x, prime):
    return x if prime is None else x % prime


def mu(family, *, dot=2, projection_sign=-1):
    """Expand l² − (l·e)ᵀ G⁻¹ (l·e) for the squared native D3 line."""
    scalar = family.sp_in_X

    def affine(name):
        terms, constant = scalar[SPI[name]]
        return {**terms, -1: constant}

    gram = invert([[family.g[a, b] for b in EXT] for a in EXT])
    linear = [affine(q) for q in ("l1", "l2", "lt", "lb")]
    base = list(UNIT)
    base[dot] += 1
    out = Counter()

    def add(indices, coeff):
        w = base.copy()
        for i in indices:
            if i >= 0:
                w[i] -= 1
        out[tuple(w)] += coeff

    for i, c in affine("ll").items():
        add((i,), c)
    for a in range(4):
        for b in range(4):
            for i, x in linear[a].items():
                for j, y in linear[b].items():
                    add((i, j), projection_sign * gram[a][b] * x * y)
    return {w: c for w, c in out.items() if c}


class Plan:
    def __init__(self, packet, name):
        family = Family(packet["chart"])
        self.name = name
        self.mu = mu(family)
        if self.mu != {tuple(w): Q(c) for w, c in packet["mu"]}:
            raise ValueError("The native Gram or doubled line changes μ11·ρ5²")
        self.targets = set(map(tuple, packet["sources"]))
        if (
            len(packet["sources"]) != len(self.targets)
            or len(self.targets) != 549
            or any(mask(w) != NATIVE for w in self.targets)
        ):
            raise ValueError("Incomplete 549-word native-245 source")
        n, second = PLAN_SIZES[name]
        expected_masters = [UNIT, second]
        rec = packet["plans"][name]
        if (
            list(map(tuple, rec["masters"])) != expected_masters
            or len(rec["generators"]) != n
        ):
            raise ValueError(f"Invalid {name} generator count or native master basis")
        self.masters = expected_masters
        data = []
        self.lower_rows = []
        for seed, gen, lead in rec["generators"]:
            rel = family.ibp(tuple(seed), *GENERATORS[gen])
            self.lower_rows.append(
                [(w, a, b) for w, (a, b) in rel.items() if mask(w) != NATIVE]
            )
            data.append(
                ({w: v for w, v in rel.items() if mask(w) == NATIVE}, tuple(lead))
            )
        words = set().union(*(r.keys() for r, _ in data))
        self.words = sorted(words, key=lambda w: order(w, name == "alternate"))
        self.index = {w: i for i, w in enumerate(self.words)}
        self.rows = [
            ([(self.index[w], a, b) for w, (a, b) in r.items()], self.index[lead])
            for r, lead in data
        ]
        if not (
            self.targets | {w for w in self.mu if mask(w) == NATIVE} | set(self.masters)
        ).issubset(words):
            raise ValueError("A cut equation target is missing")

    def echelon(self, epsilon, prime=None, *, track=False):
        """Eliminate on the cut and retain every free direction until the source projection."""
        e = value(epsilon, prime)
        cache = {}

        def scalar(x):
            if x not in cache:
                cache[x] = value(x, prime)
            return cache[x]

        pivots = {}
        history = []
        for row, expected in self.rows:
            used = []
            work = {
                k: v
                for k, a, b in row
                if (v := reduce(scalar(a) + e * scalar(b), prime))
            }
            while work and (lead := max(work)) != expected:
                if lead not in pivots:
                    raise ValueError(f"Changed {self.name} IBP rank at ε={epsilon}")
                factor = work.pop(lead)
                if track:
                    used.append((lead, factor))
                for k, c in pivots[lead]:
                    v = reduce(work.get(k, 0) - factor * c, prime)
                    if v:
                        work[k] = v
                    else:
                        work.pop(k, None)
            if not work or expected in pivots:
                raise ValueError(f"Singular {self.name} pivot at ε={epsilon}")
            v = work.pop(expected)
            inv = 1 / v if prime is None else pow(v, -1, prime)
            if track:
                history.append((expected, inv, used))
            pivots[expected] = [(k, reduce(x * inv, prime)) for k, x in work.items()]
        return pivots, history

    def kernels(self, epsilon, prime=None, *, mu_definition=None, pivots=None):
        if pivots is None:
            pivots, _ = self.echelon(epsilon, prime)
        free = set(self.index.values()) - pivots.keys()
        values = {i: {i: 1} for i in free}
        for lead, row in sorted(pivots.items()):
            dst = {}
            for k, x in row:
                for j, y in values[k].items():
                    dst[j] = reduce(dst.get(j, 0) - x * y, prime)
            values[lead] = {j: y for j, y in dst.items() if y}
        masters = [self.index[w] for w in self.masters]
        mu_weights = self.mu if mu_definition is None else mu_definition
        mu_cut = {
            w: value(c, prime) for w, c in mu_weights.items() if mask(w) == NATIVE
        }
        needed = self.targets | set(mu_cut) | {UNIT}
        if any(set(values[self.index[w]]) - set(masters) for w in needed):
            raise ValueError("A requested scalar retains an extra master on the cut")
        c0, c1 = (
            reduce(
                sum(c * values[self.index[w]].get(i, 0) for w, c in mu_cut.items()),
                prime,
            )
            for i in masters
        )
        if not c1 or values[self.index[UNIT]] != {masters[0]: 1}:
            raise ValueError("Singular physical UNIT/μ11·ρ5² rotation")
        inv = 1 / c1 if prime is None else pow(c1, -1, prime)
        native = {}
        out = {}
        for w in self.targets:
            coeff = values[self.index[w]]
            native[w] = tuple(coeff.get(i, 0) for i in masters)
            beta = reduce(coeff.get(masters[1], 0) * inv, prime)
            out[w] = (reduce(coeff.get(masters[0], 0) - beta * c0, prime), beta)
        return Cut(native, out, (c0, c1))
