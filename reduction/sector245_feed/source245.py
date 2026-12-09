"""Carry each signed numerator through the 255→247→245 cut and keep the Born projection."""

import hashlib
from fractions import Fraction as Q

from cut245 import ROOT, parent, read, reduce, value
from field_checks import Plan as ParentPlan
from field_checks import check_projectors, native, native_inputs, projectors
from triangle import mask

FLAVOURS = ("n_l1", "n_l0")
CLASSES = ("total", "induced", "direct")


def weighted(cells, factors):
    re = im = 0
    for (x, y), (a, b) in zip(cells, factors, strict=True):
        re += a * x - b * y
        im += b * x + a * y
    return re, im


def affine(records):
    cols = []
    for entry in records:
        scale, *vals = entry
        if scale < 0 or len(vals) != 4:
            raise ValueError("Malformed signed native spin column")
        cols.append(tuple(Q(x, 1 << scale) for x in vals))
    return cols


def spin_columns(packet, diff, factors, light, vertices):
    all_rows = {tuple(w[0]): w for w in packet["words"]}
    if len(all_rows) != len(packet["words"]):
        raise ValueError("Duplicate native source word")
    direct = {w for w in all_rows if mask(w) == 247}
    seeds = {w for w in vertices if mask(w) == 255}
    active = seeds & all_rows.keys()
    if len(direct) != 75 or len(active) != 62 or len(seeds) != 81:
        raise ValueError("Wrong native-direct/eight-line source counts")
    cols = {}
    for w in sorted(direct | active):
        record = all_rows[w]
        if light:

            def decode(r):
                if len(r[2]) != 64:
                    raise ValueError("Missing light helicity")
                return affine([[r[1], *r[2][i : i + 4]] for i in range(0, 64, 4)])

            h = decode(record)
            delta = decode(diff[w])
        else:
            if len(record[1]) != 95:
                raise ValueError("Missing D0496 auxiliary column")
            n = affine([record[1][i : i + 5] for i in range(0, 95, 5)])
            h = n[:16]
        if any(not any(v) for v in h):
            raise ValueError("Missing native helicity witness")

        def born(a):
            return tuple(
                x for i in (0, 2) for x in weighted([v[i : i + 2] for v in a], factors)
            )

        if light:
            left = tuple((a - b) / 2 for a, b in zip(h[11], delta[11], strict=True))
            right = tuple((a + b) / 2 for a, b in zip(h[11], delta[11], strict=True))
            controls = [left, right, born(delta)]
        else:
            packed = n[18]
            controls = [*n[16:], (packed[0] / 2, packed[1] / 2, Q(0), Q(0))]
        cols[w] = [*h, born(h), *controls]
    return cols, direct


class Source:
    def __init__(self):
        self.packet = parent.load("triangle-plans")
        self.plan = ParentPlan(self.packet, "k")
        self.parents = set(map(tuple, self.packet["targets"]))
        packets, self.upper = native_inputs(parent.s95, self.packet, self.parents)
        self.packets = packets
        self.hel = check_projectors(parent.load("born_tree"), packets["n_l0"])
        self.projectors = {
            f: projectors(packets["n_l0"], f == "n_l1") for f in FLAVOURS
        }
        name = "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz"
        path = ROOT / name
        if (
            hashlib.sha256(path.read_bytes()).hexdigest()
            != parent.load("campaign")["campaign"]["provenance"]["inputs"][name]
        ):
            raise ValueError("Wrong D0939−D0937 orientation source")
        difference = read(path)
        if (
            difference["native_graphs"] != packets["n_l1"]["native_graphs"]
            or difference["point"] != packets["n_l1"]["point"]
            or difference["chart"] != self.packet["event"]
        ):
            raise ValueError("Orientation and central graph identities or event differ")
        delta = {tuple(w[0]): w for w in difference["words"]}
        if len(delta) != len(difference["words"]):
            raise ValueError("Duplicate orientation source word")
        self.columns = {}
        self.direct = {}
        seeds = {w for w, _ in self.upper}
        tails = {k for _, row in self.upper for k in row if mask(k) == 247}
        for f in FLAVOURS:
            c, d = spin_columns(
                packets[f], delta, self.projectors[f], f == "n_l1", seeds
            )
            if (
                not d.issubset(self.parents)
                or d & tails
                or len(self.parents - d) != 222
            ):
                raise ValueError(
                    "The direct and induced mask-247 support overlaps or differs"
                )
            self.columns[f], self.direct[f] = c, d

    def daughters(self, epsilon, prime, parent_plan=None):
        """Forward 255→247 substitution and signed 247 normal forms before the six-line cut."""
        e = value(epsilon, prime)
        p = self.plan if parent_plan is None else parent_plan
        piv = p.echelon(e, prime)
        result = {}
        for f in FLAVOURS:
            factors = [tuple(value(a, prime) for a in z) for z in self.projectors[f]]
            _, weights, _ = native(
                self.packets[f],
                f == "n_l1",
                self.upper,
                factors,
                self.parents,
                e,
                prime,
            )
            rows = p.daughters(piv, weights, prime)
            result[f] = {w: v for w, v in rows.items() if mask(w) == 245}
            if len(result[f]) != {"k": 549, "kalt": 154}[p.name]:
                raise ValueError(
                    f"The signed daughter support differs for 247 plan {p.name}"
                )
        return result

    def pull(self, child, e, prime, pivots=None):
        p = self.plan
        piv = p.echelon(e, prime) if pivots is None else pivots
        val = {p.ids[w]: v for w, v in child.items()}
        for lead, row in sorted(piv.items()):
            u = v = 0
            for k, a in row.items():
                if k in val:
                    x, y = val[k]
                    u -= a * x
                    v -= a * y
            val[lead] = (reduce(u, prime), reduce(v, prime))
        out = {w: val[p.ids[w]] for w in self.parents}
        # Transpose the 81 original elimination rows in reverse order. Unreduced
        # mask-255 masters and other first-generation daughters have no 245 source.
        for seed, row in reversed(self.upper):
            u = v = 0
            for w, (a, b) in row.items():
                if w in out:
                    coeff = value(a, prime) + e * value(b, prime)
                    x, y = out[w]
                    u -= coeff * x
                    v -= coeff * y
            a, b = row[seed]
            coeff = reduce(value(a, prime) + e * value(b, prime), prime)
            inv = 1 / coeff if prime is None else pow(coeff, -1, prime)
            out[seed] = reduce(u * inv, prime), reduce(v * inv, prime)
        return out

    def evaluate(self, child, eps, prime=None, pivots=None):
        e = value(eps, prime)
        kernel = self.pull(child, e, prime, pivots)
        rows = {}
        for f, cols in self.columns.items():
            nf = 20 if f == "n_l1" else 21
            sums = {k: [[0] * 4 for _ in range(nf)] for k in ("direct", "induced")}
            for w, columns in cols.items():
                k = sums["direct" if w in self.direct[f] else "induced"]
                u, v = kernel[w]
                for i, (r0, i0, r1, i1) in enumerate(columns):
                    x = value(r0, prime) + e * value(r1, prime)
                    y = value(i0, prime) + e * value(i1, prime)
                    for j, z in enumerate((u * x, u * y, v * x, v * y)):
                        k[i][j] += z
            for i in range(nf):
                d, a = sums["direct"][i], sums["induced"][i]
                rows[f, i, "total"] = [
                    reduce(x + y, prime) for x, y in zip(d, a, strict=True)
                ]
                rows[f, i, "induced"] = [reduce(x, prime) for x in a]
            factors = [tuple(value(v, prime) for v in z) for z in self.projectors[f]]
            for c in ("total", "induced"):
                for j in (0, 2):
                    b = weighted([rows[f, h, c][j : j + 2] for h in range(16)], factors)
                    if [reduce(v, prime) for v in b] != rows[f, 16, c][j : j + 2]:
                        raise ValueError(f"Born spin/colour identity failed on {f}/{c}")
        return rows
