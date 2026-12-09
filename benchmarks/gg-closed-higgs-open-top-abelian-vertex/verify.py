"""Verifier and table builder of the Class-B release (standard library only, Python >= 3.10).

    python -B verify.py               # all gates + byte-for-byte rebuild of results.json, TABLES.md, OLD_VS_NEW.md,
                                      #   graph_helicities.json.gz (fails if any differs)
    python -B verify.py --mutations   # additionally: every mutation in mutations.json must be rejected
    python -B verify.py --write       # maintainer: rewrite the generated files and runs/pins.json

Reads only this package (runs/, fixtures/, calc/census.py) and pinned public files of this repository.
Every gate prints PASS/FAIL; a gate that encodes a review numeric target G1..G10 carries the target in its name.
Gates whose target is not met by this release are listed under 'unmet_targets' and are NOT counted as failures of
the verifier only if they are declared in KNOWN_UNMET (with the measured value); the README states each one.
"""
import argparse
import copy
import csv
import io
import gzip
import hashlib
import json
import math
import re
import sys
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import classb as CB  # noqa: E402

sum = CB.sum  # noqa: A001 -- exactly rounded float/complex sums (stack independent)

REPO = CB.REPO
FIX = HERE / "fixtures"
RUNS = HERE / "runs"
GEN = ["results.json", "TABLES.md", "OLD_VS_NEW.md", "graph_helicities.json.gz"]

MILESTONES = {
    "producer/milestone.json": "b49a822feee3c1184ec62adbc08e19311257187456e706553e03fd42d1f85619",
    "review/milestone.json": "a6df04c6cb0d40c00ec95005ca711aa81d9b2117e59904d7d0ba9e19c3414bfc",
    "review/coordinator-review-readback.json": "dbcfdaaf175f3a88eff6cd0778aa440bbf33292ef31e2b5d617f6ba3fa4dd86f",
    "review/coordinator-six-box-2d-default-receipt.json": "866681c8f36de5cac4f015925eb5897795083ec66a495a5389209c9be574a8a1",
    "review/coordinator-six-box-2d-primary-receipt.json": "ec5007b949420ef2c9210074a4f2ce449e2c4b86d9caf230146535fce71d3a48",
}
PUBLIC = {
    "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
    "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json": None,
    "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv": "85c2ea0c926f7cec5d7e958d6314bae0329b6317d99e9439d4a82e94f12218f3",
    "benchmarks/renormalization/gg-heavy-six-boxes-check/results.json": "137fb961465415833a153c7154e26f17fac5ed49e0ef0356618a2ed2be172382",
    "benchmarks/gg-single-heavy-closed-higgs-vp/selection.py": None,
    "benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py": None,
    "benchmarks/gg-closed-higgs-open-top-self-energy/results.json": None,
    "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex/results.json": None,
    "benchmarks/gg-closed-higgs-open-top-boxes/results.json": None,
    "benchmarks/gg-single-heavy-closed-higgs-vp/results.json": None,
    "benchmarks/gg-single-heavy-closed-higgs-triangle-vertex/results.json": None,
    "benchmarks/gg-closed-higgs-four-gluon-contacts/results.json": None,
    "benchmarks/gg-closed-higgs-open-top-self-energy/colour_exact.py": None,
    "benchmarks/gg-single-heavy-open-current/fixtures/membership.json.gz": None,
    "benchmarks/gg-single-heavy-gluon-ghost/results.json": None,
}
PUBLIC_PINS_FILE = HERE / "fixtures" / "public-pins.json"
# Forbidden content, by category.  Literal fragments are stored reversed so that this file does not itself contain
# them; the scan covers every package file (gzip members decompressed), this one included.
_REV = {"absolute private path": ["ihcsrihv/derahs/", "ihcsrihv/emoh/", "ehcac-dliub/nommoc/"],
        "account name": ["ihcsrihv"], "build host name": ["seilhpti"], "private campaign root": ["ngiapmac-evitan"]}
PRIVATE = {k: re.compile(b"|".join(re.escape(x[::-1].encode()) for x in v)) for k, v in _REV.items()}
PRIVATE["interpreter store path"] = re.compile(rb"/" + rb"nix/store/[a-z0-9]{32}")
PRIVATE["dated campaign directory name"] = re.compile(rb"[a-z0-9]-20[0-9]{6}(?:T[0-9]{4}Z)?-[A-Za-z0-9]{8}\b|"
                                                      rb"post-" + rb"maintenance-20[0-9]{6}")
PRIVATE["orchestrator thread id"] = re.compile(rb"thread [0-9a-f]{8}\b")
SETS_ORDER = ["all28", "V1", "V2", "V3", "direct16", "not_direct12", "Box", "TriangleS", "TriangleR1", "TriangleR2",
              "ComptonR1", "ComptonR2"]
HEL_SETS = ["all28", "V1", "V2", "V3"]
# review targets that this release does not meet (measured values are recomputed and printed by the gate)
KNOWN_UNMET = {
    "G8(strict)": "direct mu^2 = 1 float64 recomputation differs from the exact transport by more than 1e-14 of the "
                  "cell value in the boxes, by up to 2.2e-14 (500 GeV) and 5.3e-13 (1 TeV), and, at 1 TeV, in the "
                  "ComptonR1 graphs, by up to 4.4e-14; all other classes stay <= 1.8e-15.  No cause is established "
                  "from the shipped files (no box tensor is shipped).  The transport is exact (G8 bookkeeping line, "
                  "1e-47) and every difference is inside the allowance (max ratio 0.028 at 500 GeV, 0.109 at 1 TeV)",
    "G1(c)(review wording)": "the review's G1(c) asks 2 |prod - var| <= u for every variation; the release's u is "
                             "the 1x sum over sources of max(L0, chart) |var - prod| plus rho, so a variation that "
                             "dominates its cell gives up to 2.  Replaced by the refined-rule (L2) coverage test "
                             "without the factor 2 (G1(c) gates)",
    "G5(Route 2)": "the review's Route 2 asks an independent second algorithm at <= 1e-22; only the single "
                   "multiprecision route is shipped (it reaches the level, see the G5 Route 1 gate)",
    "G7(two stacks)": "the review asks all outputs on at least two stacks; the second stack replays the nominal cells "
                      "and parents only (variations, ref_top, direct mu^2 = 1, controls and anchors exist on one "
                      "stack)",
    "G9(published allowance)": "the timed G9 subset carries nominal + L0 variations; the published allowance is "
                               "max(L0, chart), and adding the chart variations of the full run gives more than 300 s "
                               "at 500 GeV (sum of self-reported timings of two runs, not a single timed run)",
}


class Gates:
    """Rows (name, ok, detail, kind).  kind "test": a gate that tests a non-trivial quantity.  kind "book": a
    bookkeeping / consistency line (holds by construction, compares exact zeros or literals, or restates another
    gate); it must hold, a failure is a failure, but it is not counted as a gate."""
    def __init__(self):
        self.rows = []

    def __call__(self, name, ok, detail="", kind="test"):
        detail = str(detail)
        if kind == "test":
            for key, why in BOOKKEEPING.items():
                if key in name:
                    kind, detail = "book", (detail + "; " if detail else "") + "bookkeeping: " + why
        if any(key in name for key in STORED_SCALAR):
            name += " [scalar stored by the calculator in the run file; not recomputed by verify.py]"
        self.rows.append((name, bool(ok), detail, kind))
        return ok


# lines that cannot fail for a correct implementation or carry no numerical information: kept as consistency checks
# (a failure is still a failure, and some catch mutations), but not counted as gates
BOOKKEEPING = {
    "zeros:Z1 no factorised cell": "structural; no cell has o+k = -2, so every eps^-2 sum is empty",
    "G1(d):mu^2 = 1 and exp allowances": "by construction; the allowance is built by this transport",
    "G1:every L0/chart difference": "by construction; u is the sum over sources of the maximum of these differences "
                                    "plus rho",
    "G1/OBJ-2:set allowances add": "by construction of the aggregation",
    "controls:vertex sign flip": "exact by IEEE negation and multiplication; linearity of the cells, no numerical test",
    "G8:transport is exact series algebra": "algebraic identity of the transport in 50-digit decimals",
}
# gates that compare a scalar the calculator stored in the run file (verify.py does not recompute it)
STORED_SCALAR = ["G4:Schwinger", "G4:timelike F2", "G4:wrong-sheet", "G5:all 8 off-shell", "anchors:closed-triangle",
                 "G9:production subset"]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def rel(a, b):
    d = abs(a - b)
    s = abs(b)
    return d / s if s else (0.0 if d == 0 else float("inf"))


# ---------------------------------------------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------------------------------------------
class Inputs:
    def __init__(self, G):
        self.pins = json.loads((FIX / "pins.json").read_text())
        self.fx = {}
        bad = []
        for name, rec in self.pins.items():
            b = gzip.decompress((FIX / (name + ".gz")).read_bytes())
            if sha(b) != rec["sha256"] or len(b) != rec["bytes"]:
                bad.append(name)
            self.fx[name] = b
        G("provenance:every fixture matches its pinned sha256 and size (gzip content)", not bad and len(self.pins) >= 50,
          f"{len(self.pins)} fixtures, bad={bad}")
        for name, h in MILESTONES.items():
            rec = self.pins[name]
            if "original_sha256" in rec:  # scrubbed copy: the original hash is a recorded string, not checkable here
                G(f"provenance:{name} (scrubbed copy) records the original milestone hash {h[:12]}...",
                  rec["original_sha256"] == h, "bookkeeping: compares two recorded strings; the shipped copy hashes to "
                  f"{rec['sha256'][:12]}... and the original cannot be checked from the public tree", kind="book")
            else:
                G(f"provenance:{name} is the pinned milestone {h[:12]}... (content hash)", rec["sha256"] == h,
                  rec["sha256"])
        self.pub = {}
        pp = json.loads(PUBLIC_PINS_FILE.read_text())
        badp = []
        for rel_, fixed in PUBLIC.items():
            b = (REPO / rel_).read_bytes()
            want = fixed or pp[rel_]
            if sha(b) != want:
                badp.append(rel_)
            self.pub[rel_] = b
        G("provenance:public inputs match their pins (native census, points, MadLoop classes, six-box, selection and "
          "released class packages, and the three files the coverage code imports or reads)", not badp, f"bad={badp}")
        self.runpins = json.loads((RUNS / "pins.json").read_text())
        self.runs_raw = {}
        for pt in CB.POINTS:
            b = (RUNS / f"{pt}.json.gz").read_bytes()
            raw = gzip.decompress(b)
            G(f"provenance:run {pt} matches runs/pins.json", sha(raw) == self.runpins[f"{pt}.json.gz"], sha(raw)[:16])
            self.runs_raw[pt] = json.loads(raw)
        self.alt = {}
        for pt in CB.POINTS:
            p = RUNS / f"{pt}.altstack.json.gz"
            if p.exists():
                raw = gzip.decompress(p.read_bytes())
                G(f"provenance:alternate-stack run {pt} matches runs/pins.json",
                  sha(raw) == self.runpins.get(f"{pt}.altstack.json.gz"), sha(raw)[:16])
                self.alt[pt] = json.loads(raw)

    def fj(self, name):
        return json.loads(self.fx[name])


# ---------------------------------------------------------------------------------------------------------------
# census, colour, coverage of the 92 / 180
# ---------------------------------------------------------------------------------------------------------------
def census_gates(G, I):
    sys.path.insert(0, str(HERE / "calc"))
    import census as C  # stdlib-only module (exact Fraction Fierz algebra)
    src = (HERE / "calc" / "census.py").read_text()
    colour_src = src[src.index("# ---- Exact SU(3) Fierz algebra"):src.index("def route_colour_factors")]
    G("G6:colour algebra (Fierz reduction, Gram, coordinates) contains no floating-point call or literal",
      not re.search(r"float\(|\d\.\d|math\.|numpy|np\.", colour_src))
    d = C.derive()
    routes = d["routes"]
    G("census:28 Class-B routes re-derived from the pinned public native census", len(routes) == 28)
    # explicit re-check of the exact coordinates (independent of the assert statements in calc/census.py, which
    # python -O would remove): C_route = (-1/6) C_parent componentwise, parent nonzero
    col_bad = []
    for r in routes:
        cr = [[Fraction(x) for x in c] for c in r["colour_coords"]]
        cp = [[Fraction(x) for x in c] for c in r["parent_colour_coords"]]
        if any(cr[i][j] != Fraction(-1, 6) * cp[i][j] for i in range(3) for j in (0, 1)) or \
                not any(cp[i][j] for i in range(3) for j in (0, 1)):
            col_bad.append(r["id"])
    G("G6:every route's exact colour coordinates = -1/6 x parent (exact Gaussian rationals, zero residual; re-checked "
      "here from the coordinates, not from the census asserts)", not col_bad and len(routes) == 28, f"bad={col_bad}")
    G("G6:exact SU(3) Gram matrix of (T^aT^b, T^bT^a, delta) is [[16/3,-2/3,4],[-2/3,16/3,4],[4,4,24]]",
      C.GRAM == [[Fraction(16, 3), Fraction(-2, 3), Fraction(4)], [Fraction(-2, 3), Fraction(16, 3), Fraction(4)],
                 [Fraction(4), Fraction(4), Fraction(24)]])
    # public partition (A/B/C/D of the 92) and other closed-Higgs sets
    sys.path.insert(0, str(REPO / "benchmarks/gg-single-heavy-closed-higgs-vp"))
    sys.path.insert(0, str(REPO / "benchmarks/gg-closed-higgs-open-top-self-energy"))
    import census_classA as CA
    sel = CA.select()
    part, sets = sel["partition"], sel["sets"]
    ids = {r["id"] for r in routes}
    G("census:the 28 IDs equal the public A/B/C/D partition's B set (directed IDs)",
      ids == set(part["B_abelian_top_vertex_triangle"]))
    prod = I.fj("producer/results/census28.json")
    prod_ids = set()

    def walk(x):
        if isinstance(x, dict):
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
        elif isinstance(x, str) and re.fullmatch(r"[0-9a-f]{32}", x):
            prod_ids.add(x)
    walk(prod)
    G("census:the 28 IDs equal the producer's census and the review's census", ids == prod_ids and
      ids == {r["id"] for r in I.fj("review/results/indep_census28.json")["routes"]}, len(prod_ids))
    kinds = {}
    for r in routes:
        kinds[r["name"]] = "V1" if r["is_onshell_K"] else ("V3" if r["direct_from_closed"] else "V2")
    cnt = {k: sum(v == k for v in kinds.values()) for k in ("V1", "V2", "V3")}
    G("census:V1/V2/V3 = 12/8/8, direct/not direct = 16/12, six parent classes 6/2/2/2/8/8",
      cnt == {"V1": 12, "V2": 8, "V3": 8} and sum(r["direct_from_closed"] for r in routes) == 16 and
      sorted(len(v) for v in d["partitions"]["by_parent_class"].values()) == [2, 2, 2, 6, 8, 8], cnt)
    G("census:14 Furry (closed-loop orientation) pairs", len(d["partitions"]["furry_orientation_pairs_14"]) == 14)
    # 92 / 180 directed-ID coverage of the released packages
    released = {}
    for key, rel_ in (("A8", "benchmarks/gg-closed-higgs-open-top-self-energy/results.json"),
                      ("C32", "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex/results.json"),
                      ("D24", "benchmarks/gg-closed-higgs-open-top-boxes/results.json"),
                      ("tri18", "benchmarks/gg-single-heavy-closed-higgs-triangle-vertex/results.json"),
                      ("contacts18", "benchmarks/gg-closed-higgs-four-gluon-contacts/results.json")):
        released[key] = set(re.findall(rb'"([0-9a-f]{32})"', I.pub[rel_]))
        released[key] = {x.decode() for x in released[key]}
    vp = json.loads(I.pub["benchmarks/gg-single-heavy-closed-higgs-vp/results.json"])
    released["vp52"] = {g["id"] for g in vp["inventory"]["graphs"]}
    released["B28"] = ids
    want = {"A8": set(part["A_open_top_self_energy_internal"]), "B28": set(part["B_abelian_top_vertex_triangle"]),
            "C32": set(part["C_nonabelian_top_vertex_triangle"]),
            "D24": set(part["D_box_1t3g"]) | set(part["D_box_2t2g"]) | set(part["D_box_3t1g"]),
            "vp52": set(sets["vp52"]), "tri18": set(sets["gauge_ghost_triangles_18"]),
            "contacts18": set(sets["four_gluon_contacts_18"])}
    ok = all(released[k] == want[k] for k in want)
    u92 = released["A8"] | released["B28"] | released["C32"] | released["D24"]
    u180 = released["vp52"] | released["tri18"] | released["contacts18"] | u92
    allsets = [released[k] for k in want]
    disjoint = sum(len(s) for s in allsets) == len(set().union(*allsets))
    G("coverage:released directed IDs A8+B28+C32+D24 = the public 92 and 52+18+18+92 = the public 180 "
      "(directed-ID coverage only; pairwise disjoint)",
      ok and disjoint and u92 == set(sets["second_loop_open_top_92"]) and u180 == set(sets["closed_H_180"]),
      f"|92|={len(u92)}, |180|={len(u180)}")
    G("coverage:the 28 are disjoint from the open-H 61, the released 33/28/61 and the 778 non-factorised routes",
      not (ids & (set(sets["open_H_61_census"]) | set(sets["released_33"]) | set(sets["released_28"])
                  | set(sets["released_61"]) | set(sets["nonfactorised_778"]))))
    coverage = {"second_loop_open_top_92": {"A8": 8, "B28": 28, "C32": 32, "D24": 24, "total": len(u92),
                                            "note": "directed-ID coverage of released packages; D24 is released "
                                                    "through eps^0 only (finite), A8/B28/C32 through eps^+1"},
                "closed_H_180": {"vp52": 52, "tri18": 18, "contacts18": 18, "open_top_92": len(u92), "total": len(u180)},
                "statement": "coverage counts only; no subtotal over these classes is formed or implied, and the "
                             "gauge-complete amplitude does not follow from adding the 92 or the 180 graphs"}
    return routes, kinds, d, coverage


# ---------------------------------------------------------------------------------------------------------------
# the model at one point
# ---------------------------------------------------------------------------------------------------------------
REV_BOX_KEYS = {("H", "K", "g2", "g1"), ("H", "K", "g1", "g2"), ("H", "g2", "K", "g1")}


def reversed_box(route):
    if route["vertex_class"] != "K_onshell_box":
        return False
    return tuple("K" if x[0].startswith("q") else x[0] for x in route["closed_cycle"]) in REV_BOX_KEYS


class Model:
    def __init__(self, pt, raw, routes, kinds, rho=CB.RHO, mut=None):
        self.pt = pt
        self.R = CB.Run(raw)
        self.mut = mut or {}
        self.routes = {r["name"]: r for r in routes}
        self.kinds = kinds
        self.graphs = self.R.graphs
        self.nh = self.R.nh
        al = CB.alphas(pt)
        if "wrong_scale" in self.mut:
            mt = CB.mt_fraction(pt)
            al[("mu1", "raw")] = -(Decimal(mt.numerator) / Decimal(mt.denominator)).ln() * 2
            al[("mu1", "exp")] = al[("mu1", "raw")] + 2 * CB.EULER
        self.al = al
        self.cf = {t: [float(c) for c in CB.coeffs(a)] for t, a in al.items()}
        self.cfa = {t: [abs(c) for c in self.cf[t]] for t in al}
        if "signed_u_transport" in self.mut:
            self.cfa = {t: list(self.cf[t]) for t in al}
        if "exp_u_not_transported" in self.mut:
            self.cfa[("mt", "exp")] = [1.0, 0.0, 0.0, 0.0]
            self.cfa[("mu1", "exp")] = list(self.cfa[("mu1", "raw")])
        self.rho = rho
        self.sets = self._sets()
        self.compton = {g for g in self.graphs if self.kinds[g] in ("V2", "V3")}
        self.trS = {g for g in self.graphs if self.routes[g]["parent_class"] == "TriangleS"}
        hs = self.R.d["helicities"]
        self.ref_zero_hels = [i for i, h in enumerate(hs) if h[0] != h[1]]
        levels = () if "no_variations" in self.mut else CB.U_LEVELS
        self.base_u, self.U = CB.per_cell_u(self.R, self.cfa, rho=self.rho, levels=levels,
                                            drop=self.mut.get("drop_source"))
        if "order_shift_u" in self.mut:
            for g in self.graphs:
                for h in range(self.nh):
                    b = self.base_u[g][h]
                    self.base_u[g][h] = {n: b[n - 1] if n - 1 in b else [0.0, 0.0] for n in CB.ORDERS}
            self.U = self._retransport()
        if "swap_component_u" in self.mut:
            for g in self.graphs:
                for h in range(self.nh):
                    self.base_u[g][h] = {n: [v[1], v[0]] for n, v in self.base_u[g][h].items()}
            self.U = self._retransport()
        self._value_mutations()
        self._values()

    def _value_mutations(self):
        """Mutations of the central values (applied after the allowances, which stay honest)."""
        R, m = self.R, self.mut
        if "use_control" in m:
            ctl = R.block("controls", m["use_control"])
            for g in self.graphs:
                R.V[g] = ctl[g]
        if "drop_parent_eps2" in m:
            for g in self.graphs:
                R.V[g] = [{n: sum((v for (o, k, _, v) in cl if o + k == n and k != 2), 0j) for n in CB.ORDERS}
                          for cl in R.cells[g]]
        if "furry_flip" in m:
            for g in self.graphs:
                if reversed_box(self.routes[g]):
                    R.V[g] = [{n: -v for n, v in s.items()} for s in R.V[g]]
        if "halve_observable" in m:
            for g in self.graphs:
                R.V[g] = [{n: 0.5 * v for n, v in s.items()} for s in R.V[g]]

    def _retransport(self):
        out = {}
        for tag, cfa in self.cfa.items():
            out[tag] = {g: [{n: (CB.transport_abs({m: self.base_u[g][h][m][0] for m in CB.ORDERS}, cfa)[n],
                                 CB.transport_abs({m: self.base_u[g][h][m][1] for m in CB.ORDERS}, cfa)[n])
                             for n in CB.ORDERS} for h in range(self.nh)] for g in self.graphs}
        return out

    def _sets(self):
        r = self.routes
        S = {"all28": list(self.graphs)}
        for k in ("V1", "V2", "V3"):
            S[k] = [g for g in self.graphs if self.kinds[g] == k]
        S["direct16"] = [g for g in self.graphs if r[g]["direct_from_closed"]]
        S["not_direct12"] = [g for g in self.graphs if not r[g]["direct_from_closed"]]
        for pc in ("Box", "TriangleS", "TriangleR1", "TriangleR2", "ComptonR1", "ComptonR2"):
            S[pc] = [g for g in self.graphs if r[g]["parent_class"] == pc]
        for g in self.graphs:
            S[g] = [g]
        return S

    # -- zero rules ---------------------------------------------------------------------------------------------
    def zero(self, members, h, n, c, ref_top=False):
        """Return the rule name if the cell is an exact zero in this basis and aggregation, else None."""
        if n == -2:
            return "Z1"
        if h is None and c == 1 and all(g in self.compton for g in members):
            return "Z2"
        if (h is not None and (not ref_top or "ref_zero_at_ref_top" in self.mut) and h in self.ref_zero_hels
                and all(g in self.trS for g in members)):
            return "Z3"
        if "zero_misuse_helicity" in self.mut and h is not None and c == 1 and all(g in self.compton for g in members):
            return "Z2"
        return None

    def _values(self):
        """Transported values per graph x helicity (Decimal) and spin sums."""
        self.TV = {}
        for tag in CB.TAGS:
            a = self.al[tag]
            self.TV[tag] = {g: [CB.transport_dec(self.R.V[g][h], a) for h in range(self.nh)] for g in self.graphs}

    def value(self, members, tag, n, c, h=None):
        hs = range(self.nh) if h is None else [h]
        v = sum((self.TV[tag][g][hh][n][c] for g in members for hh in hs), Decimal(0))
        return v

    def u_cons(self, members, tag, n, c, h=None):
        hs = range(self.nh) if h is None else [h]
        tot = 0.0
        for g in members:
            if h is None and c == 1 and g in self.compton and "zero_misuse_helicity" not in self.mut:
                continue  # each Compton graph's spin-summed 2Im is an exact zero (proved): no allowance
            for hh in hs:
                tot += self.U[tag][g][hh][n][c]
        return tot

    def cellsum(self, members, n, h=None):
        hs = range(self.nh) if h is None else [h]
        return sum(self.R.A[g][hh][n] for g in members for hh in hs)


# ---------------------------------------------------------------------------------------------------------------
# OBJ-1 / OBJ-2: reproduce the review's numbers from the pinned producer + review fixtures, and reconcile the
# audit (post_unblind_audit.py) and milestone (build_final_milestone.py) allowance formulas from their source
# ---------------------------------------------------------------------------------------------------------------
def _tl(u, a):
    """review's componentwise transport u'_k = sum_j |a|^(k-j)/(k-j)! u_j (both scripts use this form)."""
    return {k: sum(abs(a) ** (k - j) / math.factorial(k - j) * u[j] for j in CB.ORDERS if j <= k) for k in CB.ORDERS}


def reconcile_review(G, I, kinds):
    blind = I.fj("review/results/blinded_predictions.json")
    summ = I.fj("producer/results/summary.json")
    audit = I.fj("review/results/post_unblind_audit.json")
    refin = I.fj("review/results/post_unblind_refinements.json")
    revm = I.fj("review/milestone.json")
    pt = "archived"
    P = {(sc, kind): I.fj(f"producer/results/{kind}/{pt}-{sc}{'' if kind == 'production' else '-quad_m48_m4_64'}.json")
         for sc in ("mt", "mu1") for kind in ("production", "variations")}
    p_mt, v_mt = P["mt", "production"], P["mt", "variations"]
    ev = blind["events"][pt]
    a_mu1, b_exp = ev["a_mu1_transport"], ev["b_exp_transport"]
    out = {}
    # (1) D4810, archived, mu^2 = 1 GeV^2, raw, eps^1
    gp, gv = P["mu1", "production"]["graphs"]["D4810"]["raw"], P["mu1", "variations"]["graphs"]["D4810"]["raw"]
    d = math.hypot(gp["two_re"]["1"] - gv["two_re"]["1"], gp["two_im"]["1"] - gv["two_im"]["1"])
    u_prod = summ["runs"][f"{pt}|mu1"]["graphs"]["D4810"]["u_abs"]["1"]
    rv = revm["quantified_objections"][0]["quantified_impact"]["archived_mu1_worst_graph_undercover_ratio"]
    out["D4810_mu1_raw_eps1"] = {
        "observed_change_in_2BM2_complex_modulus": d, "producer_u_abs": u_prod, "ratio_observed_change_over_u": d / u_prod,
        "review_ratio_2x_observed_change_over_u": rv["undercover_ratio"],
        "note": "the observable 2<B|M2> is already doubled; the review's 703.06 applies an extra 2x safety factor to "
                "the observed change (351.53 x 2), it is not a second doubling of the observable"}
    G("OBJ-1:D4810 archived mu1 raw eps^1 observed change |Delta 2<B|M2>| = 1.9139595456e-12, producer u = "
      "5.4446483531e-15, ratio 351.5304243; the review's 703.0608486 = 2 x that ratio",
      abs(d - 1.9139595456e-12) < 1e-21 and abs(u_prod - 5.4446483531e-15) < 1e-24
      and abs(d / u_prod - 351.5304243) < 1e-6 and abs(2 * d / u_prod - rv["undercover_ratio"]) < 1e-9 * rv["undercover_ratio"],
      f"{d:.10e} / {u_prod:.10e} = {d / u_prod:.7f}; x2 = {2 * d / u_prod:.7f}")
    # producer drops the mu1 quadrature variation (make_summary.py: `sc == 'mt'` guard)
    src = I.fx["producer/scripts/make_summary.py"].decode()
    G("OBJ-1:producer make_summary.py loads the quadrature variation only for sc == 'mt' (mu1 variation silently "
      "dropped; its mu1 u is flat across orders)", "qv = VD / f\"{pt}-mt-quad_m48_m4_64.json\"" in src and 'sc == "mt"' in src and
      len({summ["runs"][f"{pt}|mu1"]["graphs"]["D4810"]["u_abs"][k] for k in ("-2", "-1", "0", "1")}) == 1)

    # (2) audit formula
    box_names = ["D4790", "D4791", "D4810", "D4811", "D4833", "D4834"]
    r2 = p_mt["route2_abs_diff_per_graph"]
    terms_a = {}
    for g in p_mt["graphs"]:
        v23 = p_mt["graphs"][g]["kind"] in ("V2", "V3")
        fpar = summ["parent_floor_from_madloop"][f"{pt}|{g}"]
        t = {"dq": [{-2: 0.0}, {-2: 0.0}], "r2": [{-2: 0.0}, {-2: 0.0}], "par": [{-2: 0.0}, {-2: 0.0}],
             "rnd": [{-2: 0.0}, {-2: 0.0}]}
        for k in (-1, 0, 1):
            pr = p_mt["graphs"][g]["raw"]
            vr = v_mt["graphs"][g]["raw"]
            for c, key in ((0, "two_re"), (1, "two_im")):
                z = v23 and c == 1
                t["dq"][c][k] = 0.0 if z else abs(pr[key][str(k)] - vr[key][str(k)])
                t["r2"][c][k] = 0.0 if z else 32.0 * r2.get(g, 0.0)
                t["par"][c][k] = 0.0 if z else fpar * abs(pr[key][str(k)])
                t["rnd"][c][k] = 0.0 if z else 64.0 * 2.22e-16 * abs(pr[key][str(k)])
        terms_a[g] = t
    # (3) milestone formula
    box759 = audit["events"][pt]["producer_box_parent_vs_759b99e"]
    terms_m = {}
    for g in p_mt["graphs"]:
        comp_ = kinds[g] in ("V2", "V3")
        f_ml = summ["parent_floor_from_madloop"][f"{pt}|{g}"]
        u_r2 = 32.0 * float(p_mt["graphs"][g].get("route2_abs_diff_per_graph", 0.0))   # per-graph key: absent -> 0
        t = {"max_2dq_indep": [{-2: 0.0}, {-2: 0.0}], "dq2": [{-2: 0.0}, {-2: 0.0}], "indep": [{-2: 0.0}, {-2: 0.0}],
             "par": [{-2: 0.0}, {-2: 0.0}], "r2": [{-2: 0.0}, {-2: 0.0}]}
        for k in (-1, 0, 1):
            pr = p_mt["graphs"][g]["raw"]
            vr = v_mt["graphs"][g]["raw"]
            br = ev["graphs"][g]["primary"]["mt_raw"][f"eps{k}"]
            if g in box_names:
                keys = {-1: ("eps0",), 0: ("eps0", "eps1"), 1: ("eps1", "eps2")}[k]
                f_ord = max([f_ml] + [box759[x]["prod_m4_96_vs_759b99e_rev_rel"] for x in keys])
            else:
                f_ord = max(f_ml, 1e-14)
            for c, key in ((0, "two_re"), (1, "two_im")):
                z = comp_ and c == 1
                dq2 = 2.0 * abs(pr[key][str(k)] - vr[key][str(k)])
                ind = abs(pr[key][str(k)] - br[c])
                t["dq2"][c][k] = 0.0 if z else dq2
                t["indep"][c][k] = 0.0 if z else ind
                t["max_2dq_indep"][c][k] = 0.0 if z else max(dq2, ind)
                t["par"][c][k] = 0.0 if z else f_ord * abs(pr[key][str(k)])
                t["r2"][c][k] = 0.0 if z else u_r2
        terms_m[g] = t

    def total(terms, names, which):
        res = [0.0, 0.0]
        for g in p_mt["graphs"]:
            for c in (0, 1):
                base = {k: sum(terms[g][nm][c].get(k, 0.0) for nm in names) for k in CB.ORDERS}
                res[c] += _tl(_tl(base, a_mu1), b_exp)[1] if which == "mu1_exp" else base[1]
        return res
    ua = total(terms_a, ("dq", "r2", "par", "rnd"), "mu1_exp")
    um = total(terms_m, ("max_2dq_indep", "par", "r2"), "mu1_exp")
    u_lin = summ["runs"][f"{pt}|mu1"]["subsets"]["all28"]["u_abs_linear"]["1"]
    ref_a = audit["events"][pt]["subsets"]["all28"]["mu1_exp"]["eps1"]["recomp_u_lin_transported"]
    ref_m = revm["post_unblinding_comparison_and_audits"]["recomputed_componentwise_uncertainties_and_cancellations"][
        "events"][pt]["subsets"]["all28"]["mu1_exp"]["eps1"]
    G("OBJ-2:audit allowance (all28, archived, mu1 exp, eps^1) re-derived from source = (1.0732011e-11, 2.6718898e-11), "
      "641.0799754 x producer u_lin",
      all(abs(ua[c] - ref_a[c]) <= 1e-9 * ref_a[c] for c in (0, 1)) and abs(max(ua) / u_lin - 641.0799754) < 1e-5,
      f"({ua[0]:.8e}, {ua[1]:.8e}), {max(ua) / u_lin:.7f} x")
    G("OBJ-2:milestone allowance (same cell) re-derived from source = (2.1471085e-11, 5.3423074e-11), 1281.806718 x",
      abs(um[0] - ref_m["u_recomp_two_re"]) <= 1e-9 * um[0] and abs(um[1] - ref_m["u_recomp_two_im"]) <= 1e-9 * um[1]
      and abs(max(um) / u_lin - 1281.806718) < 1e-5, f"({um[0]:.8e}, {um[1]:.8e}), {max(um) / u_lin:.6f} x")
    # decomposition of the 2x
    dec = {}
    for nm, terms, names in (("audit", terms_a, ("dq", "r2", "par", "rnd")),
                             ("milestone", terms_m, ("max_2dq_indep", "par", "r2"))):
        dec[nm] = {x: total(terms, (x,), "mu1_exp") for x in names}
    dec["milestone"]["of_which_2x_quadrature_difference"] = total(terms_m, ("dq2",), "mu1_exp")
    dec["milestone"]["of_which_indep_difference"] = total(terms_m, ("indep",), "mu1_exp")
    m1 = {g: {"x": [{k: (0.5 * terms_m[g]["dq2"][c][k] if terms_m[g]["dq2"][c][k] >= terms_m[g]["indep"][c][k]
                         else terms_m[g]["indep"][c][k]) for k in CB.ORDERS} for c in (0, 1)],
              "par": terms_m[g]["par"], "r2": terms_m[g]["r2"]} for g in terms_m}
    um_1x = total(m1, ("x", "par", "r2"), "mu1_exp")
    ratio = [um[c] / ua[c] for c in (0, 1)]
    dq_share = [dec["audit"]["dq"][c] / ua[c] for c in (0, 1)]
    G("OBJ-2:the milestone/audit ratio (~2) is the 2x safety factor on the already doubled quadrature difference: "
      "the quadrature term carries >= 99.5% of the audit allowance, and the milestone formula with a 1x factor "
      "reproduces the audit within 0.5%",
      all(1.99 < r < 2.01 for r in ratio) and min(dq_share) > 0.995 and all(abs(um_1x[c] / ua[c] - 1) < 0.005 for c in (0, 1)),
      f"ratio=({ratio[0]:.6f},{ratio[1]:.6f}) dq share=({dq_share[0]:.6f},{dq_share[1]:.6f}) "
      f"1x-milestone/audit=({um_1x[0] / ua[0]:.6f},{um_1x[1] / ua[1]:.6f})")
    out["all28_archived_mu1_exp_eps1"] = {
        "producer_u_abs_linear": u_lin, "audit_u_re_im": ua, "audit_over_producer": max(ua) / u_lin,
        "milestone_u_re_im": um, "milestone_over_producer": max(um) / u_lin, "milestone_over_audit_re_im": ratio,
        "milestone_with_1x_quadrature_factor_u_re_im": um_1x, "term_decomposition_u_re_im": dec,
        "formulas": {
            "audit": "u = |prod - var| + 32 r2_maxhel + f_MadLoop |val| + 64*2.22e-16 |val| (per component, mt raw), "
                     "componentwise |a| transport, linear sum over graphs (post_unblind_audit.py)",
            "milestone": "u = max(2 |prod - var|, |prod - indep|) + max(f_MadLoop, 759b99e producer deviation of the "
                         "orders feeding this order) |val| + 32 r2 (per-graph key, absent -> 0); same transport and "
                         "sum (build_final_milestone.py)"},
        "statement": "both are model allowances (not a measured central discrepancy); they differ by the 2x safety "
                     "factor applied to the already doubled observable's quadrature difference"}
    return out


# ---------------------------------------------------------------------------------------------------------------
# per-event analysis: zeros, released values and allowances, coverage, anchors G2..G5, G8, G10
# ---------------------------------------------------------------------------------------------------------------
EPS64 = 64 * 2.0 ** -53          # zero-proof tolerance per unit of transported sum|cells| (Z2)
Z3_TOL = 1e-30                   # reference-selected zeros are ~1e-45 of the graph scale


def fnum(x):
    return float(x)


class Point:
    """Released numbers of one event, built from a Model."""

    def __init__(self, M):
        self.M = M
        R = M.R
        self.cfa_true = {t: [abs(float(c)) for c in CB.coeffs(a)] for t, a in CB.alphas(M.pt).items()}
        self.Atr = {t: {g: [CB.transport_abs(R.A[g][h], self.cfa_true[t]) for h in range(M.nh)] for g in M.graphs}
                    for t in CB.TAGS}
        self.dl = {k: R.var(k) for k in R.d["variations"]}
        self.with_signed = True

    def scale(self, members, tag, n, h=None):
        hs = range(self.M.nh) if h is None else [h]
        return sum(self.Atr[tag][g][hh][n] for g in members for hh in hs)

    def zero_ok(self, rule, val, members, tag, n, h):
        if rule == "Z1":
            return val == 0
        if rule == "Z2":
            return abs(val) <= EPS64 * self.scale(members, tag, n)
        return abs(val) <= Z3_TOL * max(self.scale(members, tag, n), 1e-300) if h is None else \
            abs(val) <= Z3_TOL * max(self.scale(members, tag, n, None), 1e-300)

    def cell(self, members, tag, n, h=None):
        """(re, im, u_re, u_im, u_signed_re, u_signed_im, zero rules) of the released number."""
        M = self.M
        res = []
        for c in (0, 1):
            z = M.zero(members, h, n, c)
            v = M.value(members, tag, n, c, h)
            if z:
                res.append((Decimal(0), 0.0, 0.0, z))
            else:
                us = self.u_signed(members, tag, n, c, h) if self.with_signed else None
                res.append((v, self.u_set(members, tag, n, c, h), us, None))
        return res

    def u_set(self, members, tag, n, c, h=None):
        M = self.M
        if "cancelling_aggregation" in M.mut and len(members) > 1:
            return self.u_signed(members, tag, n, c, h)
        return M.u_cons(members, tag, n, c, h)

    def u_signed(self, members, tag, n, c, h=None):
        """Correlated alternative: each source's variation is transported and summed with signs before |.|."""
        M = self.M
        hs = range(M.nh) if h is None else [h]
        tot = 0.0
        for s in CB.SOURCES:
            m = 0.0
            for lev in CB.U_LEVELS:
                key = f"{s}_{lev}"
                if key not in self.dl:
                    continue
                acc = 0j
                for g in members:
                    for hh in hs:
                        diff = {k: self.dl[key][g][hh][k] - M.R.V[g][hh][k] for k in CB.ORDERS}
                        acc += CB.transport_f(diff, M.cf[tag])[n]
                m = max(m, abs(CB.comp(acc, c)))
            tot += m
        return tot + M.rho * self.scale(members, tag, n, h)


def point_analysis(G, I, pt, routes, kinds, mut=None, full=True):
    raw = I.runs_raw[pt]
    M = Model(pt, raw, routes, kinds, mut=mut)
    Pt = Point(M)
    Pt.with_signed = full
    R, d = M.R, M.R.d
    pre = f"{pt}:"
    out = {"event": pt, "mt_GeV": d["mt"], "mu2_nominal_GeV2": d["mu2_GeV2"], "K2_GeV2": d["K2"], "s_GeV2": d["s"],
           "born_sum_GeV_minus2": d["born_sum_GeV_minus2"], "helicities": d["helicities"], "rules": d["rules"]}

    # ---- exact zeros: every declared zero has a numerical proof ----
    minord = min(o + k for g in M.graphs for cl in R.cells[g] for (o, k, _, _) in cl)
    G(pre + "zeros:Z1 no factorised cell has o+k = -2 (vertex from eps^-1, parent from eps^0): eps^-2 = 0 exactly",
      minord >= -1 and all(R.V[g][h][-2] == 0 for g in M.graphs for h in range(M.nh)), f"min o+k = {minord}")
    bad, nz = [], {"Z1": 0, "Z2": 0, "Z3": 0}
    for g in M.graphs:
        for h in [None] + list(range(M.nh)):
            for tag in CB.TAGS:
                for n in CB.ORDERS:
                    for c in (0, 1):
                        z = M.zero([g], h, n, c)
                        if z:
                            nz[z] += 1
                            v = M.value([g], tag, n, c, h)
                            if not Pt.zero_ok(z, v, [g], tag, n, h):
                                bad.append((g, h, tag, n, c, z, float(v)))
    G(pre + "zeros:every declared exact zero (Z1 eps^-2; Z2 spin-summed 2Im of each Compton graph; Z3 TriangleS "
            "h1 != h2 in the opposite-beam reference) is numerically zero at every scale and measure",
      not bad, f"declared {nz}, unproven {len(bad)} {bad[:2]}")
    rt = R.block("ref_top")
    trs = sorted(M.trS)
    rt_min = min(abs(rt[g][h][n]) / max(abs(rt[g][hh][n]) for hh in range(M.nh))
                 for g in trs for h in M.ref_zero_hels for n in (-1, 0, 1))
    bad_rt = [(g, h) for g in trs for h in range(M.nh) for n in (-1, 0, 1) for c in (0, 1)
              if M.zero([g], h, n, c, ref_top=True) == "Z3"
              and abs(CB.comp(rt[g][h][n], c)) > Z3_TOL * sum(abs(rt[g][hh][n]) for hh in range(M.nh))]
    G(pre + "zeros:Z3 is reference-selected, not structural: with the top-momentum reference the same TriangleS "
            "helicities are nonzero (min |value|/max over helicities >= 1e-6; the zeros are ~1e-45), and no zero is declared there",
      rt_min > 1e-6 and not bad_rt, f"min ratio {rt_min:.3e}")

    # ---- allowances: transport of the per-cell u is the exact abs map of the mt-raw u (G1d) ----
    worst = 0.0
    for tag in CB.TAGS:
        a = abs(CB.alphas(pt)[tag])
        cf = [Decimal(1), a, a * a / 2, a * a * a / 6]
        for g in M.graphs:
            for h in range(M.nh):
                for c in (0, 1):
                    b = {n: Decimal(M.base_u[g][h][n][c]) for n in CB.ORDERS}
                    for n in CB.ORDERS:
                        ref = sum(cf[j] * b[n - j] for j in range(0, n + 3))
                        u = Decimal(M.U[tag][g][h][n][c])
                        if ref == 0 and u == 0:
                            continue
                        if ref == 0 or u < 0:
                            worst = float("inf")
                            continue
                        worst = max(worst, float(abs(u / ref - 1)))
    G(pre + "G1(d):mu^2 = 1 and exp allowances equal the exact non-cancelling transport of the mt-raw allowance "
            "(per graph x helicity x component, before aggregation; max |ratio - 1| <= 1e-12)", worst <= 1e-12,
      f"max |ratio-1| = {worst:.2e}")
    # components: each source/level difference is covered by its own component's allowance (1x, no extra factor)
    worst, cnt = 0.0, 0
    for key, var in Pt.dl.items():
        s, lev = key.rsplit("_", 1)
        if lev not in CB.U_LEVELS:
            continue
        for g in M.graphs:
            for h in range(M.nh):
                for n in CB.ORDERS:
                    for c in (0, 1):
                        dd = abs(CB.comp(var[g][h][n] - R.V[g][h][n], c))
                        if dd == 0:
                            continue
                        cnt += 1
                        worst = max(worst, dd / M.base_u[g][h][n][c] if M.base_u[g][h][n][c] > 0 else float("inf"))
    G(pre + "G1:every L0/chart difference of every source is covered by the allowance of its own order and "
            "component (per graph x helicity; ratio <= 1)", worst <= 1.0, f"{cnt} nonzero cells, max ratio {worst:.4f}")

    # ---- aggregation is non-cancelling: a set's allowance is the sum of its graphs' (and helicities') ----
    worst = 0.0
    for sname in SETS_ORDER:
        mem = M.sets[sname]
        for tag in CB.TAGS:
            for n in CB.ORDERS:
                for c in (0, 1):
                    if M.zero(mem, None, n, c):
                        continue
                    us = Pt.u_set(mem, tag, n, c)
                    ug = sum(Pt.u_set([g], tag, n, c) for g in mem)
                    uh = sum(M.U[tag][g][h][n][c] for g in mem for h in range(M.nh)
                             if not (c == 1 and g in M.compton))
                    if ug > 0:
                        worst = max(worst, abs(us / ug - 1), abs(ug / uh - 1) if uh > 0 else 0.0)
    G(pre + "G1/OBJ-2:set allowances add the graphs' allowances, and graph allowances add the helicities' "
            "(no cancellation across graphs, helicities or sources; spin-summed Compton 2Im excluded as exact zero)",
      worst <= 1e-12, f"max |ratio - 1| = {worst:.1e}")

    # ---- independent coverage: L2 (refined) differences, direct mu^2 = 1, alternate stack ----
    def cover(name, series, tags, members_list=None):
        worst, nfail, ncell = 0.0, 0, 0
        for g in M.graphs:
            for h in range(M.nh):
                diff = {k: series[g][h][k] - R.V[g][h][k] for k in CB.ORDERS}
                for tag in tags:
                    tdf = CB.transport_f(diff, M.cf[tag])
                    for n in CB.ORDERS:
                        for c in (0, 1):
                            if M.zero([g], h, n, c):
                                continue
                            dd = abs(CB.comp(tdf[n], c))
                            u = M.U[tag][g][h][n][c]
                            ncell += 1
                            r = dd / u if u > 0 else (0.0 if dd == 0 else float("inf"))
                            worst = max(worst, r)
                            nfail += r > 1
        # spin sums and sets (non-cancelling u)
        sworst = 0.0
        for sname in SETS_ORDER + list(M.graphs):
            mem = M.sets[sname]
            for tag in tags:
                for n in CB.ORDERS:
                    acc = sum((CB.transport_f({k: series[g][h][k] - R.V[g][h][k] for k in CB.ORDERS}, M.cf[tag])[n]
                               for g in mem for h in range(M.nh)), 0j)
                    for c in (0, 1):
                        if M.zero(mem, None, n, c):
                            continue
                        u = Pt.u_set(mem, tag, n, c)
                        dd = abs(CB.comp(acc, c))
                        sworst = max(sworst, dd / u if u > 0 else (0.0 if dd == 0 else float("inf")))
        return worst, nfail, ncell, sworst

    cov = {}
    l2 = {}
    for s in CB.SOURCES:
        key = f"{s}_{CB.CONV_LEVEL}"
        if key in Pt.dl:
            l2[s] = Pt.dl[key]
    comb = {g: [{k: R.V[g][h][k] + sum(l2[s][g][h][k] - R.V[g][h][k] for s in l2) for k in CB.ORDERS}
                for h in range(M.nh)] for g in M.graphs}
    w, nf, nc, sw = cover("L2", comb, CB.TAGS)
    cov["refined_L2_all_sources"] = {"cells": nc, "max_ratio_cell": w, "max_ratio_sets": sw}
    G(pre + "G1(c):refined-rule (L2) shift of every source, combined, is inside the allowance on 100% of graph x "
            "helicity x scale x measure x order x component cells and on every set",
      nf == 0 and sw <= 1, f"{nc} cells, max ratio {w:.3e}, sets {sw:.3e}")
    if full:
        # ---- what the allowance is made of (mt raw, every cell that is not an exact zero): reported ----
        n_all = n_rho_supplies = n_rho90 = 0
        ratios_informative = []
        for g in M.graphs:
            for h in range(M.nh):
                for n in CB.ORDERS:
                    dl2 = comb[g][h][n] - R.V[g][h][n]
                    for c in (0, 1):
                        if M.zero([g], h, n, c):
                            continue
                        n_all += 1
                        u = M.base_u[g][h][n][c]
                        ur = M.rho * R.A[g][h][n]
                        n_rho90 += ur >= 0.9 * u
                        dd = abs(CB.comp(dl2, c))
                        n_rho_supplies += dd > u - ur
                        if dd > 0 and u - ur > 0:
                            ratios_informative.append(dd / u)
        cov["allowance_composition_mt_raw"] = {
            "cells": n_all, "cells_where_rho_supplies_the_L2_coverage": n_rho_supplies,
            "cells_where_rho_is_at_least_90pct_of_u": n_rho90,
            "statement": "L0 and chart differences are inside u by construction (u is their maximum plus rho); the "
                         "informative test is the refined rule L2"}
        # ---- the review's own wording of G1(c): 2 |prod - var| <= u for every L0/chart variation (UNMET line) ----
        keys_u = [k for k in Pt.dl if k.rsplit("_", 1)[1] in CB.U_LEVELS]
        n2, v2, w2 = 0, 0, 0.0
        for g in M.graphs:
            for h in range(M.nh):
                for n in (-1, 0, 1):
                    for c in (0, 1):
                        if M.zero([g], h, n, c):
                            continue
                        n2 += 1
                        u = M.base_u[g][h][n][c]
                        r = max(2 * abs(CB.comp(Pt.dl[k][g][h][n] - R.V[g][h][n], c)) for k in keys_u) / u
                        w2 = max(w2, r)
                        v2 += r > 1
        # graph level (helicity-summed), every scale and measure, every nonzero comparison
        ng, vg, wg = 0, 0, 0.0
        for g in M.graphs:
            for tag in CB.TAGS:
                for k in keys_u:
                    acc = {n: sum((CB.transport_f({m: Pt.dl[k][g][h][m] - R.V[g][h][m] for m in CB.ORDERS},
                                                  M.cf[tag])[n] for h in range(M.nh)), 0j) for n in (-1, 0, 1)}
                    for n in (-1, 0, 1):
                        cell = Pt.cell([g], tag, n)
                        for c in (0, 1):
                            dd = abs(CB.comp(acc[n], c))
                            if cell[c][3] or dd == 0:
                                continue
                            ng += 1
                            r = 2 * dd / cell[c][1]
                            wg = max(wg, r)
                            vg += r > 1
        cov["review_wording_2x_criterion_mt_raw"] = {"cells": n2, "violations": v2, "max_ratio": w2}
        cov["review_wording_2x_criterion_graph_level"] = {"comparisons": ng, "violations": vg, "max_ratio": wg}
        G(pre + "G1(c)(review wording):2 |prod - var| <= u for every L0/chart variation (the release substitutes the "
                "refined-rule L2 test without the factor 2)", v2 == 0 and vg == 0,
          f"mt-raw graph x helicity x order x component cells: {v2} of {n2} violate it (max {w2:.3f}); graph level, "
          f"all scales and measures, nonzero comparisons: {vg} of {ng} (max {wg:.3f}); 2 is the largest possible "
          f"ratio by construction")
        an_ = d["anchors"]["rule_level_spread_mp"]
        mp_spread = {"onshell": max(v for lv in an_["onshell_F1_F2_rel_to_L1"].values() for v in lv.values()),
                     "compton": max(w[f"eps{k}"] for lv in an_["compton_wti_rel"].values() for w in lv.values()
                                    for k in (-1, 0, 1))}
        for s in l2:
            keys = [k for k in Pt.dl if k.startswith(s + "_")]
            nz = sum(1 for k in keys for g in M.graphs for h in range(M.nh) for n in CB.ORDERS
                     for c in (0, 1) if CB.comp(Pt.dl[k][g][h][n] - R.V[g][h][n], c) != 0)
            ntot = len(keys) * len(M.graphs) * M.nh * len(CB.ORDERS) * 2
            if nz == 0 and s in mp_spread:
                # the binary64 shift is identically zero, so a coverage ratio would compare 0 with u (a zero
                # comparison); test instead the multiprecision rule-level spread that makes it zero
                cov[f"refined_L2_{s}"] = {"binary64_nonzero_component_cells": 0, "component_cells": ntot,
                                          "mp_rule_level_spread_max": mp_spread[s]}
                what = ("on-shell F1/F2 change between rules L0/L2/chart and L1, relative" if s == "onshell" else
                        "off-shell Compton WTI residual at rules L0 and L2, relative")
                G(pre + f"G1(c):source '{s}' contributes 0 to the allowance: its rule variations ({', '.join(keys)}) "
                        f"change 0 of {ntot} binary64 component cells, because the multiprecision {what} is "
                        f"<= 1e-18, far below binary64 resolution",
                  mp_spread[s] <= 1e-18, f"max mp spread {mp_spread[s]:.1e}; 0 of {ntot} cells differ")
                continue
            w, nf, nc, sw = cover(s, l2[s], CB.TAGS)
            cov[f"refined_L2_{s}"] = {"max_ratio_cell": w, "max_ratio_sets": sw,
                                      "binary64_nonzero_component_cells": nz, "component_cells": ntot}
            G(pre + f"G1(c):refined-rule (L2) shift of source '{s}' alone is inside the allowance on every cell and set",
              nf == 0 and sw <= 1 and nz > 0, f"max ratio {w:.3e}, sets {sw:.3e}; {nz} of {ntot} cells differ")
    dm = R.cells_series("direct_mu1_cells")
    # direct mu^2 = 1 recomputation: express it at mt to compare on the mt grid? No -- compare at mu1 directly:
    worst, nfail, ncell = 0.0, 0, 0
    vrel, srel = {}, {}
    for g in M.graphs:
        pc = M.routes[g]["parent_class"]
        for h in range(M.nh):
            t = {n: complex(fnum(M.TV[("mu1", "raw")][g][h][n][0]), fnum(M.TV[("mu1", "raw")][g][h][n][1]))
                 for n in CB.ORDERS}
            for n in CB.ORDERS:
                dd = dm[g][h][n] - t[n]
                if abs(t[n]) > 0:
                    vrel[pc] = max(vrel.get(pc, 0.0), abs(dd) / abs(t[n]))
                if Pt.Atr[("mu1", "raw")][g][h][n] > 0:
                    srel[pc] = max(srel.get(pc, 0.0), abs(dd) / Pt.Atr[("mu1", "raw")][g][h][n])
                for c in (0, 1):
                    if M.zero([g], h, n, c):
                        continue
                    u = M.U[("mu1", "raw")][g][h][n][c]
                    r = abs(CB.comp(dd, c)) / u if u > 0 else (0.0 if CB.comp(dd, c) == 0 else float("inf"))
                    worst = max(worst, r)
                    nfail += r > 1
                    ncell += 1
    cov["direct_mu1_vs_transport"] = {"max_ratio_to_u": worst, "value_rel_by_parent_class": vrel,
                                      "scale_rel_by_parent_class": srel}
    G(pre + "controls:direct mu^2 = 1 recomputation of every component agrees with the exact transport inside the "
            "allowance on every cell", nfail == 0, f"{ncell} cells, max ratio {worst:.3e}")
    out["coverage"] = cov
    out["G8_direct_mu1"] = {"value_rel_max": max(vrel.values()), "scale_rel_max": max(srel.values()),
                            "value_rel_by_parent_class": vrel, "scale_rel_by_parent_class": srel}
    if pt in I.alt:
        A = CB.Run(I.alt[pt])
        w, wv = 0.0, 0.0
        nfail = 0
        for g in M.graphs:
            for h in range(M.nh):
                for n in CB.ORDERS:
                    dd = A.V[g][h][n] - R.V[g][h][n]
                    if R.A[g][h][n] > 0:
                        w = max(w, abs(dd) / R.A[g][h][n])
                    if abs(R.V[g][h][n]) > 0:
                        wv = max(wv, abs(dd) / abs(R.V[g][h][n]))
                    for c in (0, 1):
                        if not M.zero([g], h, n, c):
                            nfail += abs(CB.comp(dd, c)) > M.U[("mt", "raw")][g][h][n][c]
        pv = A.d["process"]
        out["G7_alternate_stack"] = {"stack": {k: pv[k] for k in ("python", "numpy", "mpmath")},
                                     "max_abs_diff_over_sum_abs_cells": w, "max_value_rel": wv}
        G(pre + "G7:second Python/NumPy/mpmath stack reproduces every nominal cell inside the allowance",
          nfail == 0, f"{pv['python']}/{pv['numpy']}/{pv['mpmath']}: scale-rel {w:.2e}, value-rel {wv:.2e}")
        blocks = ["variations", "parent_variations", "ref_top", "direct_mu1_cells", "controls", "anchors"]
        missing = [b for b in blocks if d.get(b) and not A.d.get(b)]
        G(pre + "G7(two stacks):every output block of the run (nominal cells, parents, variations, ref_top, direct "
                "mu^2 = 1, controls, anchors) exists on the second stack",
          not missing, f"second stack has nominal cells and parents only; missing: {', '.join(missing)}")
    M.Pt = Pt
    return M, Pt, out


SIX_PT = {"archived": "archived_500gev", "authors1TeV": "authors_1tev"}
ML_PT = {"archived": "archived", "authors1TeV": "authors"}
PCLASSES = ("Box", "TriangleS", "TriangleR1", "TriangleR2", "ComptonR1", "ComptonR2")


def ser_exp1(raw, sign=1):
    """single-loop exp measure e^{sign gamma_E eps} on a parent series k = 0..2"""
    gE = float(CB.EULER) * sign
    e1 = [1.0, gE, gE * gE / 2]
    return [sum(e1[a] * raw[k - a] for a in range(k + 1)) for k in range(3)]


def anchor_gates(G, I, M, Pt, out):
    pt, R, d = M.pt, M.R, M.R.d
    pre = f"{pt}:"
    an = d["anchors"]
    born2 = 2 * d["born_sum_GeV_minus2"]
    # ---------------- G2: six-box parent class vs public 759b99e ----------------
    six = json.loads(I.pub["benchmarks/renormalization/gg-heavy-six-boxes-check/results.json"])
    box = M.sets["Box"]
    lev = {"L1": R.parents()}
    for k in ("box_L0", "box_L2", "box_chart"):
        lev[k] = R.parents(k)
    g2 = {}
    for name, par in lev.items():
        raw = [sum(par[g][h][k] for g in box for h in range(M.nh)) for k in range(3)]
        ex = [v / born2 for v in ser_exp1(raw)]
        row = {}
        for k in range(3):
            c = six["class_sums"][SIX_PT[pt]]["orders"][f"eps{k}"]["central"]
            ref = complex(*c["reviewer"])
            refn = complex(*c["native"])
            refraw = ser_exp1([complex(*six["class_sums"][SIX_PT[pt]]["orders"][f"eps{j}"]["central"]["reviewer"])
                               for j in range(3)], sign=-1)[k]
            rr = raw[k] / born2
            row[f"eps{k}"] = {"exp_R": [ex[k].real, ex[k].imag], "ref_759b99e_reviewer": [ref.real, ref.imag],
                              "rel_exp_complex": abs(ex[k] - ref) / abs(ref),
                              "rel_exp_vs_native": abs(ex[k] - refn) / abs(refn),
                              "raw_R": [rr.real, rr.imag], "ref_raw": [refraw.real, refraw.imag],
                              "raw_signed_rel_re": (rr.real - refraw.real) / abs(refraw),
                              "raw_signed_rel_im": (rr.imag - refraw.imag) / abs(refraw)}
        g2[name] = row
    worst = max(g2["L1"][f"eps{k}"]["rel_exp_complex"] for k in range(3))
    G(pre + "G2:six-box parent class sum (all six directed boxes integrated) matches public 759b99e at eps^0, eps^1, "
            "eps^2 to <= 1e-11 (single-loop exp measure, complex modulus)", worst <= 1e-11,
      " / ".join(f"{g2['L1'][f'eps{k}']['rel_exp_complex']:.2e}" for k in range(3)))
    wr = max(max(abs(g2["L1"][f"eps{k}"]["raw_signed_rel_re"]), abs(g2["L1"][f"eps{k}"]["raw_signed_rel_im"]))
             for k in range(3))
    G(pre + "G2:the same comparison in the raw measure, signed 2Re and 2Im separately, <= 1e-11", wr <= 1e-11,
      f"max signed component rel {wr:.2e}")
    conv = max(abs(complex(*g2["box_L2"][f"eps{k}"]["exp_R"]) - complex(*g2["L1"][f"eps{k}"]["exp_R"]))
               / abs(complex(*g2["L1"][f"eps{k}"]["exp_R"])) for k in range(3))
    G(pre + "G2/G9:independent convergence of the clustered 2D route: refined rule (32 nodes/panel) moves the class "
            "sum by <= 1e-11 at eps^0..eps^2, and the alternative edges / contour rules stay within 1e-9",
      conv <= 1e-11 and all(g2[x][f"eps{k}"]["rel_exp_complex"] <= 1e-9 for x in ("box_L0", "box_chart") for k in range(3)),
      f"L2-L1 {conv:.2e}; L0 " + "/".join(f"{g2['box_L0'][f'eps{k}']['rel_exp_complex']:.1e}" for k in range(3)))
    rc = I.fj("review/coordinator-six-box-2d-primary-receipt.json")["results"][pt]["orders"]
    fur = an["boxes"]["furry_max_rel"]
    rdev = max(abs(complex(*g2["L1"][f"eps{k}"]["exp_R"]) - complex(*rc[f"eps{k}"]["independent"]))
               / abs(complex(*rc[f"eps{k}"]["independent"])) for k in range(3))
    G(pre + "G2:reproduces the coordinator's primary 2D receipt (ec5007b9) within twice the measured directed-vs-Furry "
            "spread of the boxes (the receipt takes the reversed boxes from Furry, the release integrates them)",
      rdev <= 2 * fur + 1e-14, f"{rdev:.2e} vs Furry spread {fur:.2e}")
    out["G2_six_box_vs_759b99e"] = g2
    out["G2_receipt_reproduction_rel"] = rdev
    # per directed box graph convergence (G9 box precision)
    bl2 = R.parents("box_L2")
    pbl = lev["L1"]
    gw = max(abs(sum(bl2[g][h][k] for h in range(M.nh)) - sum(pbl[g][h][k] for h in range(M.nh)))
             / abs(sum(pbl[g][h][k] for h in range(M.nh))) for g in box for k in range(3))
    out["G9_box_quadrature_rel_L2_minus_L1_per_box"] = gw
    G(pre + "G9:every one of the 6 directed boxes (spin-summed parent, eps^0..eps^2) changes by <= 1e-11 under the "
            "refined rule", gw <= 1e-11, f"{gw:.2e}")

    # ---------------- G3: MadLoop ----------------
    ml = {}
    for row in csv.DictReader(io.StringIO(I.pub["benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv"].decode())):
        if row["point"] == ML_PT[pt]:
            ml[(row["helicity"], row["class"])] = complex(float(row["full_re"]), float(row["full_im"]))
    par = lev["L1"]
    F1m1 = complex(*an["vertex"]["onshell_K"]["F1_eps_m1_analytic"])
    cuv = 1 / (16 * math.pi ** 2)
    g3 = {}
    for pc in PCLASSES:
        mem = M.sets[pc]
        f = 0.5 if pc.startswith("Compton") else 1.0
        s0 = f * sum(par[g][h][0] for g in mem for h in range(M.nh))
        m0 = ml[("sum", pc)]
        hw = 0.0
        for h, hs in enumerate(d["helicities"]):
            sh = f * sum(par[g][h][0] for g in mem)
            mh = ml[(hs, pc)]
            if max(abs(sh), abs(mh)) > 1e-12 * abs(m0):
                hw = max(hw, abs(sh - mh) / abs(mh))
        fac = (-1 / 6) * (F1m1 if not pc.startswith("Compton") else 2 * cuv)
        two = complex(float(sum(M.TV[("mt", "raw")][g][h][-1][0] for g in mem for h in range(M.nh))),
                      float(sum(M.TV[("mt", "raw")][g][h][-1][1] for g in mem for h in range(M.nh))))
        g3[pc] = {"parent_eps0_rel": abs(s0 - m0) / abs(m0), "parent_eps0_worst_helicity_rel": hw,
                  "two_loop_eps_m1_rel": abs(two - fac * m0) / abs(fac * m0)}
    lim = {pc: (1e-10 if pc == "Box" else (1.2e-11 if (pc == "ComptonR1" and pt == "authors1TeV") else 1e-12))
           for pc in PCLASSES}
    G(pre + "G3:two-loop eps^-1 of every parent class = (-1/6) x vertex pole x MadLoop parent eps^0 to <= 1e-10 "
            "(Box), <= 1e-12 (other classes; 1.2e-11 for the MadLoop-limited 1 TeV ComptonR1)",
      all(g3[pc]["two_loop_eps_m1_rel"] <= lim[pc] for pc in PCLASSES),
      ", ".join(f"{pc} {g3[pc]['two_loop_eps_m1_rel']:.1e}" for pc in PCLASSES))
    G(pre + "G3:parent eps^0 class sums match MadLoop to <= 1e-10 and every helicity (both-zero reference-selected "
            "TriangleS helicities excepted) to <= 1e-9",
      all(g3[pc]["parent_eps0_rel"] <= 1e-10 and g3[pc]["parent_eps0_worst_helicity_rel"] <= 1e-9 for pc in PCLASSES),
      ", ".join(f"{pc} {g3[pc]['parent_eps0_rel']:.1e}/{g3[pc]['parent_eps0_worst_helicity_rel']:.1e}" for pc in PCLASSES))
    # reach of MadLoop: where it deviates from the release by more than the release allowance, an independent
    # engine (producer: PV Compton, 3D boxes; for the Box class the public 759b99e) deviates from MadLoop alike
    P_ = I.fj(f"producer/results/production/{pt}-mt.json")
    reach = {}
    ok3 = True
    for pc in PCLASSES:
        mem = M.sets[pc]
        f = 0.5 if pc.startswith("Compton") else 1.0
        ours = f * sum(par[g][h][0] for g in mem for h in range(M.nh))
        m0 = ml[("sum", pc)]
        cl = Pt.cell(mem, ("mt", "raw"), -1)
        fac = (-1 / 6) * (F1m1 if not pc.startswith("Compton") else 2 * cuv)
        dev = complex(fnum(cl[0][0]), fnum(cl[1][0])) - fac * m0
        within = abs(dev.real) <= cl[0][1] and (cl[1][3] or abs(dev.imag) <= cl[1][1])
        if pc == "Box":
            other = g2["L1"]["eps0"]["rel_exp_complex"]
            ind = {"independent": "public 759b99e (class sum, eps^0)", "release_vs_independent_rel": other,
                   "independent_vs_madloop_rel": None}
            ml_limited = other <= 0.2 * g3[pc]["parent_eps0_rel"]
        else:
            prod = f * sum(complex(*P_["graphs"][g]["parent_2B_M1_raw"]["0"]) for g in mem)
            ro, rp = abs(ours - prod) / abs(ours), abs(prod - m0) / abs(m0)
            ind = {"independent": "producer engine (parent_2B_M1_raw, eps^0)", "release_vs_independent_rel": ro,
                   "independent_vs_madloop_rel": rp}
            ml_limited = ro <= 0.2 * g3[pc]["parent_eps0_rel"] and 0.5 <= rp / g3[pc]["parent_eps0_rel"] <= 2.0
        reach[pc] = dict(ind, release_vs_madloop_rel=g3[pc]["parent_eps0_rel"],
                         eps_m1_deviation_within_release_u=within, madloop_limited=ml_limited)
        ok3 = ok3 and (within or ml_limited)
    G(pre + "G3:where the MadLoop eps^-1 anchor deviates by more than the release allowance, it is MadLoop-limited: an "
            "independent engine agrees with the release to <= 0.2 x that deviation and (non-box) itself deviates from "
            "MadLoop by the same amount (within 2x)", ok3,
      ", ".join(f"{pc} {'in-u' if v['eps_m1_deviation_within_release_u'] else ('ML-limited' if v['madloop_limited'] else 'UNEXPLAINED')}"
                for pc, v in reach.items()))
    out["G3_madloop"] = g3
    out["G3_madloop_reach"] = reach

    # ---------------- G4 / G5 ----------------
    ok_ = an["vertex"]["onshell_K"]
    sch = an["vertex"]["schwinger"]
    G(pre + "G4:Schwinger F2(0) = 1/(8 pi^2) to <= 1e-30", sch["F2_q0_vs_1_over_8pi2_rel"] <= 1e-30,
      f"{sch['F2_q0_vs_1_over_8pi2_rel']:.1e}")
    G(pre + "G4:timelike F2(eps^0) at this K^2 matches the analytic formula and the unsubtracted dispersion integral to "
            "<= 1e-25; F1 pole analytic", max(ok_["F2_eps0_vs_analytic_rel"], ok_["F2_eps0_vs_dispersion_rel"],
                                               ok_["F1_pole_vs_analytic_rel"]) <= 1e-25,
      f"{ok_['F2_eps0_vs_analytic_rel']:.1e} / {ok_['F2_eps0_vs_dispersion_rel']:.1e} / {ok_['F1_pole_vs_analytic_rel']:.1e}")
    G(pre + "G4:wrong-sheet (+i0) control shifts F2(eps^0) by >= 100% (it gives the complex conjugate)",
      ok_["wrong_sheet_F2_eps0_rel_shift"] >= 1.0 and ok_["wrong_sheet_F2_is_conjugate_rel"] <= 1e-25,
      f"{ok_['wrong_sheet_F2_eps0_rel_shift']:.3f}")
    wti = an["vertex"]["offshell_8_wti_rel"]
    ww = max(v[f"eps{k}"] for v in wti.values() for k in (-1, 0, 1))
    wf = min(v[f"sign_flip_eps{k}"] for v in wti.values() for k in (-1, 0, 1))
    G(pre + "G5:all 8 off-shell Compton vertices satisfy q.Gamma = -(Sigma_out - Sigma_in) to <= 1e-13 through eps^1 "
            "(colour stripped; longitudinal only), and a sign-flipped vertex violates it by ~2",
      ww <= 1e-13 and wf >= 1.9, f"max {ww:.1e}, sign flip min {wf:.3f}")
    G(pre + "G5(Route 2):an independent second algorithm satisfies the WTI to <= 1e-22",
      False, f"no second algorithm is shipped; the single mp route of the line above reaches {ww:.1e}")
    wl = {lv: max(v[f"eps{k}"] for v in w.values() for k in (-1, 0, 1))
          for lv, w in an["rule_level_spread_mp"]["compton_wti_rel"].items()}
    out["G5_wti_max_by_level"] = dict(wl, L1=ww)
    nb = an["vertex"]["offshell_8_nonborn_frobenius_fraction"]
    ctl = R.block("controls", "offshell_vertex_born_projection_only")
    sh = {}
    for n in (0, 1):
        a_ = sum(ctl[g][h][n] for g in M.compton for h in range(M.nh))
        b_ = sum(R.V[g][h][n] for g in M.compton for h in range(M.nh))
        sh[n] = abs(a_ - b_) / abs(b_)
    gsh = max(abs(sum(ctl[g][h][n] - R.V[g][h][n] for h in range(M.nh))) / abs(sum(R.V[g][h][n] for h in range(M.nh)))
              for g in M.compton for n in (0, 1))
    G(pre + "G5:dropping the non-Born (not proportional to gamma^mu) part of the off-shell vertex shifts the Compton "
            "graphs by >= 25% at eps^0 / eps^1 (largest single graph); the non-Born part is zero at eps^-1",
      gsh >= 0.25 and max(v["eps-1"] for v in nb.values()) <= 1e-30,
      f"16-graph set {sh[0]:.3f}/{sh[1]:.3f}, max graph {gsh:.3f}")
    out["G5_nonborn_control_shift"] = {"compton16_eps0": sh[0], "compton16_eps1": sh[1], "max_graph": gsh}

    # ---------------- controls (each must move the result) ----------------
    cs = {}
    for name in d["controls"]:
        c_ = R.block("controls", name)
        row = {}
        for sname in ("all28", "V1", "V2", "V3", "Box"):  # Box: the F2 share the 759b99e anchor does not fix
            mem = M.sets[sname]
            row[sname] = {}
            for n in (-1, 0, 1):
                a_ = sum(c_[g][h][n] for g in mem for h in range(M.nh))
                b_ = sum(R.V[g][h][n] for g in mem for h in range(M.nh))
                row[sname][f"eps{n}"] = abs(a_ - b_) / abs(b_) if abs(b_) else 0.0
        cs[name] = row
    sf = R.block("controls", "vertex_sign_flip")
    cf8 = R.block("controls", "colour_CF_instead_of_CF_minus_CA_half")
    lin = max(abs(sf[g][h][n] + R.V[g][h][n]) / max(R.A[g][h][n], 1e-300) for g in M.graphs for h in range(M.nh)
              for n in (-1, 0, 1))
    col = max(abs(cf8[g][h][n] + 8 * R.V[g][h][n]) / max(R.A[g][h][n], 1e-300) for g in M.graphs
              for h in range(M.nh) for n in (-1, 0, 1))
    G(pre + "controls:vertex sign flip gives exactly -1 x and C_F colour gives exactly -8 x the release (linearity of "
            "the factorised cells; -1/6 = C_F - C_A/2 is what the release uses)", lin <= 1e-15 and col <= 1e-15,
      f"{lin:.1e}, {col:.1e}")
    ev_ = cs["vertex_without_hv_evanescent"]["all28"]
    G(pre + "controls:wrong causal sheet moves all28 by >= 25%, dropping F2 moves V1 at eps^0, and dropping the HV "
            "evanescent vertex terms (O(eps) of the vertex) moves exactly eps^1 of the product: eps^-1, eps^0 "
            "unchanged, eps^1 by >= 1e-4",
      cs["wrong_sheet_plus_i0"]["all28"]["eps0"] >= 0.25 and cs["drop_pauli_F2"]["V1"]["eps0"] >= 1e-3
      and ev_["eps-1"] == 0 and ev_["eps0"] == 0 and ev_["eps1"] >= 1e-4,
      f"wrong sheet {cs['wrong_sheet_plus_i0']['all28']['eps0']:.3f}, drop F2 {cs['drop_pauli_F2']['V1']['eps0']:.3f}, "
      f"evanescent eps-1/eps0/eps1 {ev_['eps-1']:.1e}/{ev_['eps0']:.1e}/{ev_['eps1']:.2e}")
    out["controls_relative_shift"] = cs
    G(pre + "anchors:closed-triangle transversality <= 1e-12 on both legs; Furry reversal of the boxes <= 1e-11",
      max(v for t in an["closed_triangle_transversality"].values() for v in t.values()) <= 1e-12 and fur <= 1e-11,
      f"Furry {fur:.1e}")

    # ---------------- G10: alternate gauge reference ----------------
    rt = R.block("ref_top")
    g10 = {}
    for sname in SETS_ORDER:
        mem = M.sets[sname]
        g10[sname] = {}
        for n in (-1, 0, 1):
            a_ = sum(rt[g][h][n] for g in mem for h in range(M.nh))
            b_ = sum(R.V[g][h][n] for g in mem for h in range(M.nh))
            g10[sname][f"eps{n}"] = abs(a_ - b_) / abs(b_) if abs(b_) else None
    out["G10_reference_dependence"] = g10
    G(pre + "G10:Class B alone is gauge-reference dependent: the top-momentum reference moves all28 and the Box class "
            "by >= 1% at every order (review: all28 2-4% at 500 GeV, 6-9% at 1 TeV; Box up to 481%); stated in the "
            "release, no gauge-invariant meaning is claimed",
      min(g10["all28"].values()) >= 0.01 and min(g10["Box"].values()) >= 0.01,
      "all28 " + "/".join(f"{v:.3f}" for v in g10["all28"].values()) + ", Box " +
      "/".join(f"{v:.3f}" for v in g10["Box"].values()))
    out["anchors"] = {"vertex": {k: v for k, v in an["vertex"].items()}, "boxes": an["boxes"],
                      "closed_triangle_transversality": an["closed_triangle_transversality"],
                      "rule_level_spread_mp": an["rule_level_spread_mp"],
                      "external_top_offshellness_rel_binary64": an["external_top_offshellness_rel_binary64"]}


# ---------------------------------------------------------------------------------------------------------------
# old (producer) vs new (release)
# ---------------------------------------------------------------------------------------------------------------
TAGKEY = {("mt", "raw"): "mt_raw", ("mt", "exp"): "mt_exp", ("mu1", "raw"): "mu1_raw", ("mu1", "exp"): "mu1_exp"}


def milestone_u(I, pt, kinds):
    """The review milestone's recomputed per-graph producer allowance (build_final_milestone.py), all four tags."""
    blind = I.fj("review/results/blinded_predictions.json")
    summ = I.fj("producer/results/summary.json")
    audit = I.fj("review/results/post_unblind_audit.json")
    refin = I.fj("review/results/post_unblind_refinements.json")
    p_mt = I.fj(f"producer/results/production/{pt}-mt.json")
    v_mt = I.fj(f"producer/results/variations/{pt}-mt-quad_m48_m4_64.json")
    ev = blind["events"][pt]
    a_mu1, b_exp = blind["events"]["archived"]["a_mu1_transport"], blind["events"]["archived"]["b_exp_transport"]
    box759 = audit["events"][pt]["producer_box_parent_vs_759b99e"]
    box_names = {"D4790", "D4791", "D4810", "D4811", "D4833", "D4834"}
    out = {}
    for g in p_mt["graphs"]:
        comp_ = kinds[g] in ("V2", "V3")
        f_ml = summ["parent_floor_from_madloop"][f"{pt}|{g}"]
        u_r2 = 32.0 * float(p_mt["graphs"][g].get("route2_abs_diff_per_graph", 0.0))
        base = [{-2: 0.0}, {-2: 0.0}]
        for k in (-1, 0, 1):
            pr, vr = p_mt["graphs"][g]["raw"], v_mt["graphs"][g]["raw"]
            if pt == "authors1TeV" and g in ("D2690", "D2692"):
                br = refin["post_unblinding_1TeV_D2690_refinement"][f"eps{k}"]["refined_10x32"]
            else:
                br = ev["graphs"][g]["primary"]["mt_raw"][f"eps{k}"]
            if g in box_names:
                keys = {-1: ("eps0",), 0: ("eps0", "eps1"), 1: ("eps1", "eps2")}[k]
                f_ord = max([f_ml] + [box759[x]["prod_m4_96_vs_759b99e_rev_rel"] for x in keys])
            else:
                f_ord = max(f_ml, 1e-14)
            for c, key in ((0, "two_re"), (1, "two_im")):
                if comp_ and c == 1:
                    base[c][k] = 0.0
                    continue
                v = pr[key][str(k)]
                base[c][k] = (max(2.0 * abs(v - vr[key][str(k)]), abs(v - float(br[c]))) + f_ord * abs(v) + u_r2)
        u = {"mt_raw": base, "mt_exp": [_tl(b, b_exp) for b in base]}
        u["mu1_raw"] = [_tl(b, a_mu1) for b in base]
        u["mu1_exp"] = [_tl(b, b_exp) for b in u["mu1_raw"]]
        out[g] = u
    return out


def old_vs_new(G, I, M, Pt, kinds):
    pt = M.pt
    pre = f"{pt}:"
    prod = {sc: I.fj(f"producer/results/production/{pt}-{sc}.json") for sc in ("mt", "mu1")}
    summ = I.fj("producer/results/summary.json")
    msu = milestone_u(I, pt, kinds)
    rows = []
    worst_nb, worst_b, nfail, zmax = 0.0, 0.0, 0, 0.0
    for g in M.graphs:
        for tag in CB.TAGS:
            sc, meas = tag
            pg = prod[sc]["graphs"][g][meas]
            for n in CB.ORDERS:
                cell = Pt.cell([g], tag, n)
                for c, key in ((0, "two_re"), (1, "two_im")):
                    new, u_new, _, z = cell[c]
                    old = pg[key][str(n)]
                    u_old = summ["runs"][f"{pt}|{sc}"]["graphs"][g]["u_abs"][str(n)]
                    u_ms = msu[g][TAGKEY[tag]][c][n]
                    diff = abs(float(new) - old)
                    allow = u_new + u_ms
                    if z:  # exact zero of the release: the producer's value is its own rounding noise
                        allow += EPS64 * Pt.scale([g], tag, n)
                        zmax = max(zmax, abs(old))
                    r = diff / allow if allow > 0 else (0.0 if diff == 0 else float("inf"))
                    if g in M.sets["Box"]:
                        worst_b = max(worst_b, r)
                    else:
                        worst_nb = max(worst_nb, r)
                    nfail += r > 1
                    ra = None if z else (diff / u_new if u_new > 0 else (0.0 if diff == 0 else float("inf")))
                    rows.append({"graph": g, "tag": TAGKEY[tag], "order": n, "component": key,
                                 "old_producer": old, "old_producer_u_abs": u_old, "old_review_recomputed_u": u_ms,
                                 "new": float(new), "new_u": u_new, "new_zero_rule": z, "abs_new_minus_old": diff,
                                 "ratio_diff_over_u_new_plus_u_review": r, "ratio_diff_over_u_new_alone": ra,
                                 "ratio_u_new_over_u_old": (u_new / u_old) if u_old > 0 else None})
    G(pre + "old-vs-new:the release agrees with every producer graph x scale x measure x order x component inside "
            "(release u + the review's recomputed producer u) -- an independent second engine (3D boxes, PV Compton)",
      nfail == 0, f"{len(rows)} cells; max ratio non-box {worst_nb:.3f}, box {worst_b:.3f}")
    # the same comparison against the release allowance ALONE (an internal-convergence allowance): reported, not gated
    nz = [x for x in rows if x["ratio_diff_over_u_new_alone"] is not None]
    over = [x for x in nz if x["ratio_diff_over_u_new_alone"] > 1]
    wa = max(nz, key=lambda x: x["ratio_diff_over_u_new_alone"])
    alone = {"nonzero_cells": len(nz), "cells_above_release_u": len(over),
             "graphs_above": sorted({x["graph"] for x in over}),
             "all_above_are_box": all(x["graph"] in M.sets["Box"] for x in over),
             "max_ratio": wa["ratio_diff_over_u_new_alone"],
             "max_at": f"{wa['graph']} {wa['tag']} eps^{wa['order']} {wa['component']}",
             "max_ratio_non_box": max((x["ratio_diff_over_u_new_alone"] for x in nz if x["graph"] not in M.sets["Box"]),
                                      default=0.0)}
    sets_alone = []
    for sname in ("all28", "V1", "V2", "V3", "direct16", "not_direct12"):
        for tag in CB.TAGS:
            sc, meas = tag
            ps = summ["runs"][f"{pt}|{sc}"]["subsets"].get(sname)
            if ps is None:
                continue
            for n in CB.ORDERS:
                cell = Pt.cell(M.sets[sname], tag, n)
                for c, key in ((0, "two_re"), (1, "two_im")):
                    new, u_new, _, z = cell[c]
                    if z:
                        continue
                    old = ps[meas][str(n)][key]
                    diff = abs(float(new) - old)
                    sets_alone.append({"set": sname, "tag": TAGKEY[tag], "order": n, "component": key,
                                       "old_producer": old, "new": float(new), "new_u": u_new, "abs_new_minus_old": diff,
                                       "rel_new_minus_old": diff / abs(float(new)), "ratio_diff_over_u_new_alone":
                                       diff / u_new if u_new > 0 else (0.0 if diff == 0 else float("inf"))})
    alone["sets"] = sets_alone
    return {"rows": rows, "max_ratio_non_box": worst_nb, "max_ratio_box": worst_b, "n_outside": nfail,
            "against_release_u_alone": alone, "max_abs_producer_value_in_release_exact_zero_cells": zmax}


# ---------------------------------------------------------------------------------------------------------------
# release tables
# ---------------------------------------------------------------------------------------------------------------
def cell_json(cell):
    (re_, ure, usre, zre), (im_, uim, usim, zim) = cell
    return {"two_re": fnum(re_), "two_im": fnum(im_), "u_two_re": ure, "u_two_im": uim,
            "u_signed_two_re": usre, "u_signed_two_im": usim, "exact_zero": [zre, zim]}


def released(M, Pt):
    sets, graphs, hel = {}, {}, {}
    for name in SETS_ORDER:
        sets[name] = {"members": M.sets[name] if name not in ("all28",) else "all 28",
                      **{TAGKEY[t]: {f"eps{n}": cell_json(Pt.cell(M.sets[name], t, n)) for n in CB.ORDERS}
                         for t in CB.TAGS}}
    for g in M.graphs:
        r = M.routes[g]
        graphs[g] = {"id": r["id"], "vertex_kind": M.kinds[g], "parent_class": r["parent_class"],
                     "vertex_class": r["vertex_class"], "direct_from_closed": r["direct_from_closed"],
                     **{TAGKEY[t]: {f"eps{n}": cell_json(Pt.cell([g], t, n)) for n in CB.ORDERS} for t in CB.TAGS}}
    for name in HEL_SETS + list(M.graphs):
        hel[name] = [{TAGKEY[t]: {f"eps{n}": cell_json(Pt.cell(M.sets[name], t, n, h)) for n in CB.ORDERS}
                      for t in CB.TAGS} for h in range(M.nh)]
    return sets, graphs, hel


def md_table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(out)


def e(x, d=10):
    return CB.fmt(x, d)


def tables_md(res):
    L = ["# Class B (28 Abelian open-top vertices): released numbers", "",
         "Generated by `verify.py --write`; do not edit.  Observable: 2<B|M2> in GeV^-2, colour and spin summed, bare "
         "HV, coefficients of eps^n.  `u` is the quoted non-cancelling allowance per component; `u_signed` the "
         "correlated alternative.  `0*` marks an exact zero (rule in results.json), whose allowance is 0.", ""]
    for pt, ev in res["events"].items():
        for tagk in ("mt_raw", "mt_exp", "mu1_raw", "mu1_exp"):
            L += [f"## {pt}, {tagk}", ""]
            rows = []
            for name in SETS_ORDER:
                for n in CB.ORDERS:
                    c = ev["sets"][name][tagk][f"eps{n}"]
                    zr, zi = c["exact_zero"]
                    rows.append([name, n, "0*" if zr else e(c["two_re"]), e(c["u_two_re"], 2),
                                 "0*" if zi else e(c["two_im"]), e(c["u_two_im"], 2),
                                 e(c["u_signed_two_re"], 2), e(c["u_signed_two_im"], 2)])
            L += [md_table(["set", "eps^n", "2Re", "u(2Re)", "2Im", "u(2Im)", "u_signed(2Re)", "u_signed(2Im)"], rows), ""]
        L += [f"## {pt}, per graph (mt_raw and mu1_exp)", ""]
        rows = []
        for g, gv in ev["graphs"].items():
            for n in (-1, 0, 1):
                a, b = gv["mt_raw"][f"eps{n}"], gv["mu1_exp"][f"eps{n}"]
                rows.append([g, gv["vertex_kind"], gv["parent_class"], n, e(a["two_re"]), e(a["u_two_re"], 2),
                             "0*" if a["exact_zero"][1] else e(a["two_im"]), e(a["u_two_im"], 2),
                             e(b["two_re"]), e(b["u_two_re"], 2), "0*" if b["exact_zero"][1] else e(b["two_im"]),
                             e(b["u_two_im"], 2)])
        L += [md_table(["graph", "V", "parent", "eps^n", "mt_raw 2Re", "u", "mt_raw 2Im", "u", "mu1_exp 2Re", "u",
                        "mu1_exp 2Im", "u"], rows), ""]
    return "\n".join(L) + "\n"


def old_new_md(res):
    L = ["# Old (producer milestone b49a822f) vs new (this release)", "",
         "Generated by `verify.py --write`.  Denominators are stated per column: `u_old` is the producer's published "
         "u_abs (one scalar per graph and order, with the mu^2 = 1 quadrature variation dropped -- OBJ-1); `u_rev` is "
         "the review milestone's recomputed producer allowance; `u_new` is this release's allowance.  "
         "`ratio` = |new - old| / (u_new + u_rev); `ratio_alone` = |new - old| / u_new.  u_new is an internal-"
         "convergence allowance (quadrature-rule variations plus a float floor), not an independently verified "
         "uncertainty, so both comparisons are shown.  The producer central values and variances are in "
         "fixtures/producer/ as scrubbed copies (host, thread id and private directory names replaced by placeholders; "
         "the SHA-256 of each original is recorded in fixtures/pins.json); no number was changed.", ""]
    rr = res["review_reconciliation"]
    dd = rr["D4810_mu1_raw_eps1"]
    a = rr["all28_archived_mu1_exp_eps1"]
    L += ["## Review numbers re-derived from the pinned fixtures", "",
          md_table(["quantity", "value", "denominator"], [
              ["D4810 archived mu1 raw eps^1: observed |Delta 2<B|M2>| (prod - m4=64 variation)",
               e(dd["observed_change_in_2BM2_complex_modulus"]), "-"],
              ["  / producer u_abs", f"{dd['ratio_observed_change_over_u']:.7f}", e(dd["producer_u_abs"])],
              ["  review's 703 (2 x observed / u)", f"{dd['review_ratio_2x_observed_change_over_u']:.7f}", e(dd["producer_u_abs"])],
              ["all28 archived mu1 exp eps^1: audit allowance (2Re, 2Im)", f"{e(a['audit_u_re_im'][0])}, {e(a['audit_u_re_im'][1])}", "-"],
              ["  max / producer u_abs_linear", f"{a['audit_over_producer']:.7f}", e(a["producer_u_abs_linear"])],
              ["  milestone allowance (2Re, 2Im)", f"{e(a['milestone_u_re_im'][0])}, {e(a['milestone_u_re_im'][1])}", "-"],
              ["  max / producer u_abs_linear", f"{a['milestone_over_producer']:.6f}", e(a["producer_u_abs_linear"])],
              ["  milestone / audit (2Re, 2Im)", f"{a['milestone_over_audit_re_im'][0]:.6f}, {a['milestone_over_audit_re_im'][1]:.6f}", "audit"],
              ["  milestone formula with 1x quadrature factor (2Re, 2Im)",
               f"{e(a['milestone_with_1x_quadrature_factor_u_re_im'][0])}, {e(a['milestone_with_1x_quadrature_factor_u_re_im'][1])}", "-"],
          ]), "", a["statement"] + ".", ""]
    L += ["## Against the release allowance alone", "",
          "Reported, not gated.  Cells with an exact-zero rule are excluded.", ""]
    rows = []
    for pt, ev in res["events"].items():
        a = ev["old_vs_new"]["against_release_u_alone"]
        st = a["sets"]
        so = [x for x in st if x["ratio_diff_over_u_new_alone"] > 1]
        a0 = {x["component"]: x for x in st if x["set"] == "all28" and x["tag"] == "mt_raw" and x["order"] == 0}
        rows.append([pt, f"{a['cells_above_release_u']} of {a['nonzero_cells']}"
                     + (" (all in the six Box graphs)" if a["cells_above_release_u"] and a["all_above_are_box"] else ""),
                     f"{a['max_ratio']:.4g} ({a['max_at']})", f"{a['max_ratio_non_box']:.3g}",
                     f"{len(so)} of {len(st)}", f"{max(x['ratio_diff_over_u_new_alone'] for x in st):.4g}",
                     ", ".join(f"{e(a0[c]['abs_new_minus_old'], 3)} = {a0[c]['ratio_diff_over_u_new_alone']:.3g} u = "
                               f"{e(a0[c]['rel_new_minus_old'], 2)} rel" for c in ("two_re", "two_im"))])
    L += [md_table(["event", "per-graph cells above u_new", "max ratio_alone (cell)", "max non-box",
                    "producer set cells (all28, V1, direct16) above u_new", "max set ratio_alone",
                    "all28 mt_raw eps^0 |new-old| (2Re, 2Im)"], rows), ""]
    for pt, ev in res["events"].items():
        ov = ev["old_vs_new"]
        L += [f"## {pt}: per graph, scale, measure, order, component", "",
              f"max ratio non-box {ov['max_ratio_non_box']:.4f}, box {ov['max_ratio_box']:.4f}; "
              f"cells outside: {ov['n_outside']} of {len(ov['rows'])}; against u_new alone: "
              f"{ov['against_release_u_alone']['cells_above_release_u']} cells above, max "
              f"{ov['against_release_u_alone']['max_ratio']:.4g}", ""]
        rows = []
        for r in ov["rows"]:
            if r["order"] == -2:
                continue
            rows.append([r["graph"], r["tag"], r["order"], r["component"][4:], e(r["old_producer"]),
                         e(r["old_producer_u_abs"], 2), e(r["old_review_recomputed_u"], 2), e(r["new"]),
                         e(r["new_u"], 2), e(r["abs_new_minus_old"], 2), f"{r['ratio_diff_over_u_new_plus_u_review']:.3f}",
                         "-" if r["ratio_diff_over_u_new_alone"] is None else f"{r['ratio_diff_over_u_new_alone']:.3g}",
                         "-" if r["ratio_u_new_over_u_old"] is None else f"{r['ratio_u_new_over_u_old']:.3g}"])
        L += [md_table(["graph", "tag", "eps^n", "c", "old", "u_old", "u_rev", "new", "u_new", "|new-old|", "ratio",
                        "ratio_alone", "u_new/u_old"], rows), ""]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------------------------
# G7 (portability, single revision), G8 (transport exactness), G9 (cost)
# ---------------------------------------------------------------------------------------------------------------
RELEASE_SCRIPTS = ["verify.py", "classb.py"] + [f"calc/{f}" for f in ("__init__.py", "box2d.py", "census.py", "cli.py",
                                                                      "engine.py", "parents.py", "vertex.py")]


def private_scan():
    """Counts of forbidden content per category over every package file (gzip members decompressed)."""
    hits = {k: {} for k in PRIVATE}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and "logs_tmp" not in p.parts:
            b = p.read_bytes()
            if p.suffix == ".gz":
                b = gzip.decompress(b)
            for k, r in PRIVATE.items():
                n = len(r.findall(b))
                if n:
                    hits[k][str(p.relative_to(HERE))] = n
    return hits


def portability_gates(G, I):
    hits = private_scan()
    for k, h in hits.items():
        G(f"G7:no {k} in any package file (fixtures, maintainer tool and this verifier included)", not h,
          f"{sum(h.values())} in {len(h)} files {sorted(h)[:3]}")
    calc = {f: sha((HERE / "calc" / f).read_bytes()) for f in sorted(x.name for x in (HERE / "calc").glob("*.py"))}
    runs = {pt: I.runs_raw[pt] for pt in CB.POINTS}
    g9 = {pt: json.loads(gzip.decompress((RUNS / f"{pt}.g9.json.gz").read_bytes())) for pt in CB.POINTS}
    same = all(r["calc_sources_sha256"] == calc for r in list(runs.values()) + list(g9.values()) + list(I.alt.values()))
    G("G7:every run file (production, variations, ref_top, direct mu^2 = 1, controls, anchors, G9 subset, second "
      "stack) was produced by exactly the calc/ sources in this package (one pinned revision)", same and len(I.alt) == 2,
      f"calc sha256 {sha(json.dumps(calc, sort_keys=True).encode())[:16]}")
    G("G7:the G9-subset runs reproduce the production nominal cells bit for bit",
      all(g9[pt]["nominal_cells"] == runs[pt]["nominal_cells"] for pt in CB.POINTS))
    cost = {}
    for pt in CB.POINTS:
        pr, pf = g9[pt]["process"], runs[pt]["process"]
        cost[pt] = {"g9_subset": {"wall_s": pr["wall_s"], "cpu_s": pr["cpu_s"], "max_rss_MiB": pr["max_rss_MiB"],
                                  "components": g9[pt]["timing"]},
                    "full_run": {"wall_s": pf["wall_s"], "cpu_s": pf["cpu_s"], "max_rss_MiB": pf["max_rss_MiB"]},
                    "threads": pr["threads_env"], "stack": {k: pr[k] for k in ("python", "numpy", "mpmath")}}
        G(f"{pt}:G9:production subset (all 28 graphs, nominal + L0 variations + ref_top + controls + anchors; both "
          f"scales and measures by exact transport) <= 300 s wall on one single-threaded worker, <= 2 GB RSS",
          pr["wall_s"] <= 300 and pr["max_rss_MiB"] <= 2048 and pr["threads_env"]["OMP_NUM_THREADS"] == "1",
          f"wall {pr['wall_s']} s, cpu {pr['cpu_s']} s, rss {pr['max_rss_MiB']} MiB")
        chart = sum(v["wall_s"] for k, v in runs[pt]["timing"].items() if k.endswith("_chart"))
        cost[pt]["published_allowance_estimate_wall_s"] = {"g9_subset": pr["wall_s"], "chart_variations_full_run": chart,
                                                           "sum": pr["wall_s"] + chart}
        G(f"{pt}:G9(published allowance):nominal + all variations the published allowance needs (L0 and chart) "
          f"<= 300 s wall [sum of self-reported timings: G9 subset + chart variations of the full run]",
          pr["wall_s"] + chart <= 300, f"{pr['wall_s']:.1f} + {chart:.1f} = {pr['wall_s'] + chart:.1f} s")
    return cost


def g8_gates(G, M, Pt, out):
    pt = M.pt
    al = CB.alphas(pt)
    worst = Decimal(0)

    def tpairs(pairs, a):
        c = CB.coeffs(a)
        return {n: tuple(sum(c[j] * pairs[n - j][x] for j in range(0, n + 3)) for x in (0, 1)) for n in CB.ORDERS}
    for g in M.graphs:
        for h in range(M.nh):
            s = M.R.V[g][h]
            comp_ = tpairs(CB.transport_dec(s, al[("mu1", "raw")]), al[("mt", "exp")])
            one = CB.transport_dec(s, al[("mu1", "exp")])
            rt = tpairs(one, -al[("mu1", "exp")])
            sc = max(max(abs(one[m][c]) for m in CB.ORDERS for c in (0, 1)), Decimal("1e-300"))
            sc0 = max(max(abs(Decimal(s[m].real)) + abs(Decimal(s[m].imag)) for m in CB.ORDERS), Decimal("1e-300"))
            for n in CB.ORDERS:
                for c in (0, 1):
                    worst = max(worst, abs(comp_[n][c] - one[n][c]) / sc,
                                abs(rt[n][c] - Decimal(CB.comp(s[n], c))) / sc0)
    G(f"{pt}:G8:transport is exact series algebra in 50-digit decimals: (mu1 raw) then (exp) equals (mu1 exp), and "
      f"(mu1 exp) back to (mt raw) is the identity, per graph x helicity x order, to <= 1e-40 -- raw vs exp is this "
      f"identity, not a recomputation", worst <= Decimal("1e-40"), f"{float(worst):.1e}")
    dm = out["G8_direct_mu1"]
    G(f"{pt}:G8(strict):direct mu^2 = 1 recomputation vs exact transport <= 1e-14 relative on every graph, helicity "
      f"and order eps^-1..eps^1", dm["value_rel_max"] <= 1e-14,
      f"max value-rel {dm['value_rel_max']:.2e} (" + ", ".join(f"{k} {v:.1e}" for k, v in
                                                            dm["value_rel_by_parent_class"].items()) + ")")


# ---------------------------------------------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------------------------------------------
def build(G, I, mut=None, full=True):
    routes, kinds, cen, coverage = census_gates(G, I)
    res = {"events": {}}
    for pt in CB.POINTS:
        M, Pt, out = point_analysis(G, I, pt, routes, kinds, mut, full)
        anchor_gates(G, I, M, Pt, out)
        g8_gates(G, M, Pt, out)
        out["old_vs_new"] = old_vs_new(G, I, M, Pt, kinds)
        if full:
            out["sets"], out["graphs"], out["helicity_resolved"] = released(M, Pt)
        res["events"][pt] = out
    res["review_reconciliation"] = reconcile_review(G, I, kinds)
    res["costs"] = portability_gates(G, I)
    res["coverage_92_180"] = coverage
    res["census"] = {"ledger": cen["ledger"], "partitions": cen["partitions"],
                     "colour_verification": cen["colour_verification"]}
    return res


GATE_RE = re.compile(r"(?:^|:)(G\d+)(?:\(([a-z]+)\))?(?:\([A-Za-z0-9 ,.-]+\))?[:/]")


def is_unmet(name):
    return any(f":{k}:" in f":{name}" for k in KNOWN_UNMET)


def tally(G):
    t = {"tests_pass": sum(1 for n, ok, _, k in G.rows if ok and k == "test"),
         "book_hold": sum(1 for n, ok, _, k in G.rows if ok and k == "book"),
         "unmet_lines": sum(1 for n, ok, _, k in G.rows if not ok and k == "test" and is_unmet(n)),
         "fail": sum(1 for n, ok, _, k in G.rows if not ok and (k == "book" or not is_unmet(n)))}
    t["unmet_targets"] = sorted({k for n, ok, _, kk in G.rows if not ok and kk == "test" for k in KNOWN_UNMET
                                 if f":{k}:" in f":{n}"})
    return t


def target_summary(G):
    tg = {}
    for name, ok, det, kind in G.rows:
        m = GATE_RE.search(name)
        if not m:
            continue
        t = m.group(1)
        tg.setdefault(t, {"gates": 0, "passed": 0, "bookkeeping_lines": 0, "failed": []})
        if kind == "book":
            tg[t]["bookkeeping_lines"] += 1
        else:
            tg[t]["gates"] += 1
            tg[t]["passed"] += bool(ok)
        if not ok:
            tg[t]["failed"].append({"gate": name, "measured": det})
    return {k: tg[k] for k in sorted(tg, key=lambda x: int(x[1:]))}


SCOPE = {
    "class": "B: 28 directed two-loop graphs = closed one-loop top parent (Higgs on the closed loop) x one-loop Abelian "
             "(photon-like gluon exchange) correction of the open top line, in g g -> t tbar H",
    "observable": "2<B|M2>, GeV^-2, colour summed, per helicity and summed over the 16 helicities, bare "
                  "('t Hooft-Veltman), coefficients of eps^-2..eps^+1",
    "events": ["archived (500 GeV)", "authors1TeV (1 TeV)"],
    "scales_and_measures": {"mt_raw": "mu = m_t, raw measure (computed)",
                            "mt_exp": "mu = m_t, exp measure: x e^{2 gamma_E eps} (exact transport)",
                            "mu1_raw": "mu^2 = 1 GeV^2: x (mu^2/m_t^2)^{2 eps} = exp(2 ln(1/m_t^2) eps) (exact)",
                            "mu1_exp": "both"},
    "maximum_supported_depth": "eps^+1 (vertices through eps^1 off-shell / eps^2 on-shell F1, parents through eps^2)",
    "colour": "-1/6 = C_F - C_A/2 relative to the parent, exact rational Fierz algebra",
    "gauge": "Class B alone is gauge-reference dependent (see G10 numbers); helicity amplitudes use the opposite-beam "
             "gluon reference; TriangleS (D2690, D2692) helicities with h1 != h2 (indices 4..11) are exact zeros "
             "selected by that reference, not structural zeros; spin sums are not helicity amplitudes",
    "not_claimed": ["no subtotal with Classes A, C, D or any other closed-Higgs class is formed",
                    "the gauge-complete amplitude does not follow from adding the 92 or the 180 graphs",
                    "no combined eps^1 across classes", "no renormalised or physical quantity"],
}
CONVENTIONS = {
    "allowance_meaning": "an internal-convergence allowance (quadrature-rule variations of this calculator plus a "
                         "float floor rho fixed after the controls were measured), not an independently verified "
                         "uncertainty; the independent producer engine differs from the release by up to 105 x this "
                         "allowance in the six 500 GeV Box graphs (all28 eps^0: 23-40 x, ~1.3e-9 relative) and stays "
                         "inside it at 1 TeV (see OLD_VS_NEW.md)",
    "allowance": "per graph g, helicity h, order n, component c at mt raw: u = sum over sources (on-shell vertex, "
                 "Compton vertex, real closed triangles, TriangleS, boxes) of max over levels (L0 alternative rule, "
                 "chart change) of |c(variation - nominal)| + rho x sum|cells|, rho = %g (the on-shell and Compton "
                 "vertex variations change no binary64 cell and contribute 0); transported to mu1 / exp "
                 "by u'_n = sum_j |a|^j/j! u_{n-j} per cell before aggregation; sets add u over graphs, helicities "
                 "(and sources) without cancellation (u_cons, quoted); u_signed (correlated, signed sum of each "
                 "source's transported variation before |.|) is published alongside" % CB.RHO,
    "observable_doubling": "the observable 2<B|M2> is already doubled; no additional safety multiplier is applied to "
                           "variation differences (the refined L2 rule tests coverage independently)",
    "exact_zeros": {"Z1": "eps^-2 of every graph (no cell with o + k = -2)",
                    "Z2": "spin-summed 2Im of each Compton (V2/V3) graph, every order (all invariants below threshold)",
                    "Z3": "TriangleS h1 != h2 in the opposite-beam reference (reference-selected)"},
    "rules": "calc/engine.py RULES; L1 production, L0 alternative, L2 refined (coverage test), chart = contour change",
}


def run_all(mut=None, full=True, quiet=True):
    G = Gates()
    I = Inputs(G)
    res = build(G, I, mut=mut, full=full)
    return G, I, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--mutations", action="store_true")
    a = ap.parse_args()
    t0 = time.perf_counter()
    if a.write:
        pp = {k: sha((REPO / k).read_bytes()) for k, v in PUBLIC.items() if v is None}
        CB.write_json(PUBLIC_PINS_FILE, pp)
        rp = {}
        for p in sorted(RUNS.glob("*.json.gz")):
            rp[p.name] = sha(gzip.decompress(p.read_bytes()))
        CB.write_json(RUNS / "pins.json", rp)
    G, I, res = run_all()
    tsum = target_summary(G)
    unmet = {t: v["failed"] for t, v in tsum.items() if v["failed"]}
    res = {"schema": "classB28-release-v1", "scope": SCOPE, "conventions": CONVENTIONS,
           "pins": {"fixtures": {k: v.get("original_sha256", v["sha256"]) for k, v in I.pins.items()
                                 if k in MILESTONES}, "runs": I.runpins,
                    "public_inputs": {k: sha(v) for k, v in I.pub.items()}},
           "targets": tsum, "unmet_review_targets": unmet, "unmet_explanations": KNOWN_UNMET, **res}
    helres = {pt: res["events"][pt].pop("helicity_resolved") for pt in CB.POINTS}
    files = {"results.json": (json.dumps(res, indent=1, sort_keys=True) + "\n").encode(),
             "TABLES.md": tables_md(res).encode(), "OLD_VS_NEW.md": old_new_md(res).encode(),
             "graph_helicities.json.gz": gzip.compress(json.dumps(helres, sort_keys=True).encode(), 9, mtime=0)}
    for name, b in files.items():
        if a.write:
            (HERE / name).write_bytes(b)
        else:
            cur = (HERE / name).read_bytes() if (HERE / name).exists() else b""
            if name.endswith(".gz"):  # compressed bytes depend on the zlib build; the content must be identical
                cur, b = (gzip.decompress(cur) if cur else b""), gzip.decompress(b)
            G(f"rebuild:{name} is reproduced byte for byte" + (" (decompressed content)" if name.endswith(".gz") else ""),
              cur == b)
    # gates on the gates
    fails = [(n, d) for n, ok, d, kind in G.rows if not ok and (kind == "book" or not is_unmet(n))]
    for n, ok, d, kind in G.rows:
        tag = ("PASS " if kind == "test" else "BOOK ") if ok else ("UNMET" if (n, d) not in fails else "FAIL ")
        print(tag + " " + n + (f"  [{d}]" if d else ""))
    t = tally(G)
    print(f"\n{t['tests_pass']} gates that test a non-trivial quantity pass; {t['book_hold']} bookkeeping lines hold; "
          f"{t['unmet_lines']} lines show {len(t['unmet_targets'])} unmet review targets "
          f"({', '.join(t['unmet_targets'])}); {len(fails)} failures; {time.perf_counter() - t0:.1f} s")
    rc = 1 if fails else 0
    if a.mutations:
        base_fail = {n for n, ok, _, _ in G.rows if not ok}
        reached = set()
        muts = json.loads((HERE / "mutations.json").read_text())
        survived = []
        for name, spec in muts.items():
            Gm, _, _ = run_all(mut=spec["mutation"], full=False)
            new = sorted(n for n, ok, _, _ in Gm.rows if not ok and n not in base_fail)
            reached |= set(new)
            print(("REJECTED " if new else "SURVIVED ") + name + f": {len(new)} gates fail, e.g. "
                  + "; ".join(x[:80] for x in new[:2]))
            if not new:
                survived.append(name)
        print(f"\n{len(muts) - len(survived)} / {len(muts)} mutations rejected")
        tests = [n for n, ok, _, kind in G.rows if kind == "test" and ok]
        books = [n for n, ok, _, kind in G.rows if kind == "book"]
        rt, rb = [n for n in tests if n in reached], [n for n in books if n in reached]
        print(f"mutation reach: {len(rt)} of {len(tests)} passing test gates and {len(rb)} of {len(books)} bookkeeping "
              f"lines fail under at least one mutation; never reached ({len(tests) - len(rt)} test gates):")
        fam = {}
        for n in tests:
            if n not in reached:
                k = re.sub(r"^(archived|authors1TeV):", "", n).split(":")[0]
                fam[k] = fam.get(k, 0) + 1
        print("  " + ", ".join(f"{k} x{v}" for k, v in sorted(fam.items())))
        print("reached: " + "; ".join(x[:70] for x in rt))
        rc = rc or (1 if survived else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
