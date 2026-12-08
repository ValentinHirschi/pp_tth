"""Propagate the two scalar transports through the signed D0409 edge-12 weights."""

from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import gzip
import json
import sys


ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "reduction" / "fixtures"
BENCH = ROOT / "benchmarks"
MAP = "linear_map_from_raw_directions_to_published_T1"
COMPONENTS = ("real", "imaginary")


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as source:
        return json.load(source)


def fixture(name):
    return read(FIXTURES / ("two-loop-gg-d0409-" + name))


def polynomial_product(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(map(Q, a)):
        for j, y in enumerate(b):
            out[i + j] += x * Q(y)
    return out


def laurent(numerator, denominator, extra_poles):
    pivot = next(i for i, c in enumerate(denominator) if c)
    order = pivot + extra_poles
    coeff = []
    for j in range(order + 1):
        value = numerator[j] if j < len(numerator) else Q(0)
        for i in range(1, min(j + 1, len(denominator) - pivot)):
            value -= denominator[pivot + i] * coeff[j - i]
        coeff.append(value / denominator[pivot])
    return ((j - order, c) for j, c in enumerate(coeff) if c)


class CanonicalWeights:
    def __init__(self):
        self.cells = defaultdict(lambda: [Q(0), Q(0)])

    def add(self, row, lane, term, root, link=None, factor=1, extra_poles=0):
        n = list(map(Q, term["numerator"]))
        d = list(map(Q, term["denominator"]))
        if link is not None:
            n = polynomial_product(n, link["numerator"])
            d = polynomial_product(d, link["denominator"])
        real, imag = root
        norm = real * real + imag * imag
        direction = (real, -imag) if lane == 0 else (imag, real)
        for power, value in laurent(n, d, extra_poles):
            cell = self.cells[row, power]
            for i in (0, 1):
                cell[i] += value * factor * direction[i] / norm

    def add_fit(self, terms, links, roots):
        by_raw = defaultdict(list)
        for link in links:
            by_raw[link["raw"]].append(link)
        for term in terms:
            raw = term["raw_master"]
            if raw not in by_raw:
                raise ValueError(f"missing canonical map for {raw}")
            for link in by_raw[raw]:
                self.add(link["canonical"], COMPONENTS.index(term["component"]), term,
                         roots[link["also_divide_by_root"]], link=link)

    def add_upper(self, s95, s215, target_roots):
        for item in s95:
            row = item["T1_row"]
            for lane, term in enumerate(item["coefficient"]):
                self.add(row, lane, term, target_roots[row])
        shifted = {"undotted_215": (85, 4), "paper_mu11_over_D7_215": (86, 3)}
        for term in s215:
            row, poles = shifted[term["raw_basis"]]
            self.add(row, COMPONENTS.index(term["component"]), term, target_roots[row],
                     extra_poles=poles)


def daughter_weights(matched, difference_dir):
    target_roots = {t["master"]: (Q(t["root_re"]), Q(t["root_im"]))
                    for t in matched["six_line_targets"]}
    roots = {r["root"]: (Q(r["re"]), Q(r["im"]))
             for r in read(BENCH / "two-loop-D0409-subsector-roots.json")["roots"]}
    roots.update(one=(Q(1), Q(0)), sqrtC2=target_roots[78])
    s95 = fixture("complete-95-ordinary.json.gz")
    s215 = fixture("complete-215-ordinary.json.gz")
    links215 = fixture("complete-215-physical.json")[MAP]
    pinned = CanonicalWeights()
    pinned.add_fit(s95["fit"]["terms"], s95["physical"][MAP], roots)
    pinned.add_fit(s215["fit"]["terms"], links215, roots)
    for fit in fixture("below215-master-coefficients.json.gz")["fits"]:
        sector = fit["paper_sector"]
        raw = {f"undotted_{sector}": f"S{sector}_unit", f"rho5_dot_{sector}": f"S{sector}_5"}
        terms = [dict(t, raw_master=raw[t["raw_basis"]]) for t in fit["terms"]]
        pinned.add_fit(terms, links215, roots)
    sunset = fixture("descendant-209-sunset.json")["canonical_source_coefficients"]
    branches = fixture("one-scale-components.json")["branches"]
    one_scale = next(b for b in branches if b["branch"] == "D8-e12-215")
    for lane in (0, 1):
        pinned.add(4, lane, sunset[lane], roots["one"])
        # The gamma factor multiplying this word equals -2 T1[4].
        pinned.add(4, lane, one_scale["rational_weights"][lane], roots["one"], factor=-2)
    pinned.add_upper(fixture("e12-95-canonical.json.gz")["canonical_terms"],
                     fixture("e12-215-physical-weights.json.gz")["terms"], target_roots)

    affine = CanonicalWeights()
    affine.cells.update({key: value.copy() for key, value in pinned.cells.items()})
    affine.add_fit(s95["difference_fit"]["terms"], s95["difference_physical"][MAP], roots)
    delta215 = fixture("complete-215-affine-ordinary.json.gz")
    affine.add_fit(delta215["fit"]["terms"], delta215["difference_physical"][MAP], roots)
    upper = fixture("e12-affine-upper-weights.json")
    if difference_dir is not None:
        d95 = read(difference_dir / "two-loop-gg-d0409-e12-95-canonical.json")
        d215 = read(difference_dir / "215-weights.json")
        if (d95["canonical_terms"], d215["terms"]) != (upper["S95"], upper["S215"]):
            raise ValueError("regenerated affine upper coefficients differ")
    affine.add_upper(upper["S95"], upper["S215"], target_roots)
    return {"pinned": pinned.cells, "affine": affine.cells}


def report(difference_dir=None):
    matched = read(BENCH / "two-loop-D0409-matched-masters.json")
    alternate = read(BENCH / "two-loop-D0409-independent-sources.json")
    primary = {(r["published_row"], c["weight"]): c for r in matched["canonical"]
               for c in r["coefficients"]}
    other = {(r["published_row"], c["weight"]): c for r in alternate["canonical"]
             for c in r["coefficients"]}
    reference = fixture("complete-e12.json")["laurent"]
    out = {}
    for fit, weights in daughter_weights(matched, difference_dir).items():
        out[fit] = []
        for entry in reference:
            power = entry["epsilon"]
            values = [[Q(0), Q(0)] for _ in range(2)]
            bounds = [Q(0), Q(0), Q(0)]
            for (row, exponent), (a, b) in weights.items():
                weight = power - exponent
                if weight < 0 or (a == 0 and b == 0):
                    continue
                s4, s0 = primary[row, weight], other[row, weight]
                errors = Q(s4["absolute_error"]), Q(s0["alternate_error"])
                for i, error in enumerate((*errors, max(errors))):
                    bounds[i] += (abs(a) + abs(b)) * error
                for result, re, im in ((values[0], s4["re"], s4["im"]),
                                       (values[1], s0["alternate_re"], s0["alternate_im"])):
                    x, y = Q(re), Q(im)
                    result[0] += a * x - b * y
                    result[1] += b * x + a * y
            for value, key in zip(values, (fit, fit + "_independent_transport")):
                for got, saved in zip(value, entry[key]):
                    # The archived sum consumes 40-digit subgroup totals, some of which cancel.
                    if abs(got - Q(saved)) > Q("1e-35") * max(abs(got), 1):
                        raise ValueError(f"{fit} {key} epsilon^{power} disagrees with the archive")
            out[fit].append({"epsilon": power, "s4": float(bounds[0]), "s0": float(bounds[1]),
                             "per_cell_max": float(bounds[2]),
                             "previous_piecewise": entry[fit + "_conservative_master_error"]})
    return {"scope": "D0409 edge 12, 500 GeV, helicity 5, ordered colour 0; conditional scalar transport bounds per real or imaginary component.",
            "method": "Sum signed weights for each T1 row and Laurent order before applying (abs(real)+abs(imag))*reported_cell_error. Each path uses its own error. per_cell_max uses the larger error for each cell.",
            "weights": out}


if __name__ == "__main__":
    if len(sys.argv) > 2:
        sys.exit("usage: d0409_shared_master_errors.py [regenerated-difference-directory]")
    print(json.dumps(report(Path(sys.argv[1]) if len(sys.argv) == 2 else None), indent=2))
