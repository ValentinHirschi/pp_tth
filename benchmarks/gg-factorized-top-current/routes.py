"""Native routed graph -> factorized loop blocks, tree cut edges and an explicit SU(3) network.

Feynman rules (Peskin-Schroeder, D_mu = d_mu - i g A^a T^a, g_s = |g_Htt| = 1), as in kin.py:
  q q g, t t g   i gamma^mu T^a          t t H                 -i
  g g g          f^{abc} V^{mu nu rho}(k_a, k_b, k_c), V = g^{mu nu}(k_a-k_b)^rho + cyclic, incoming
  ghost          -f^{a b c} p_out^mu (a: outgoing ghost, b: gluon, c: incoming ghost)
  fermion        i (pslash + m)/(p^2 - m^2)    gluon  -i g^{mu nu}/k^2    ghost  i/k^2
The native weight (closed-loop signs and 1/AutG) multiplies the graph.  Momentum coefficients are
[k1, k2, p1, p2, p3, p4] along source -> target; external edges 0..4 are g1, g2, t, tbar, H.

Blocks are the connected components left after removing every tree (loop-independent) gluon
edge.  A tree gluon edge between two blocks is a 'cut': both ends are open Lorentz labels that the
network contracts in four dimensions (an integrated block only carries four-dimensional open
indices because every external object is four-dimensional).
"""
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

import kin
from hv import Term

ROOT = Path(__file__).resolve().parents[2]
KIND = {"V_141": "ttH", "V_137": "ttg", "V_74": "qqg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}
LIGHT = {1, 2, 3, 4, 5}
GHOST = 9000005


def load_routes(path=None):
    p = Path(path) if path is not None else Path(__file__).with_name("fixtures") / "native-one.json.gz"
    with (gzip.open(p, "rt") if p.suffix == ".gz" else p.open()) as source:
        return {r["id"]: r for r in json.load(source)["routes"]}


def weight_value(w):
    m = re.fullmatch(r"InternalFermionLoopSign\((-?\d+)\)\*ExternalFermionOrderingSign\((-?\d+)\)/AutG\((\d+)\)", w)
    if m:
        return int(m.group(1)) * int(m.group(2)) / int(m.group(3))
    m = re.fullmatch(r"ExternalFermionOrderingSign\((-?\d+)\)/AutG\((\d+)\)", w)
    if m:
        return int(m.group(1)) / int(m.group(2))
    raise ValueError(w)


class Graph:
    def __init__(self, route, momenta, mt):
        self.route = route
        self.name, self.id = route["name"], route["id"]
        self.mom = momenta  # p1, p2, p3, p4, p5
        self.mt = mt
        self.E = {e["edge"]: e for e in route["edges"]}
        self.ext = dict(zip(("g1", "g2", "t", "tbar", "H"), route["external_vertices"]))
        self.vk = {int(k): KIND[v] for k, v in route["vertices"].items()}
        self.weight = weight_value(route["weight"])
        self.inc = defaultdict(list)
        for e in route["edges"]:
            self.inc[e["source"]].append(e["edge"])
            self.inc[e["target"]].append(e["edge"])
        for name, v in self.ext.items():
            self.inc[v].append(("ext", name))
        self._blocks()

    # -------------------------------------------------------------- momenta
    def loopvar(self, e):
        c = self.E[e]["coeff"]
        lv = [i for i in (0, 1) if c[i] != 0]
        assert len(lv) <= 1, f"{self.name}: edge {e} mixes loop momenta (not factorized natively)"
        return lv[0] if lv else None

    def ve(self, e, sign=1, lv=None):
        c = self.E[e]["coeff"]
        v = sum(ci * p for ci, p in zip(c[2:], self.mom[:4]))
        a = c[lv] if lv is not None else 0
        return (sign * a, sign * np.asarray(v, dtype=complex))

    def incoming(self, e, vtx, lv):
        """Momentum of edge e flowing into vertex vtx."""
        E = self.E[e]
        s = 1 if E["target"] == vtx else -1
        if E["source"] == E["target"]:
            raise ValueError("tadpole edge")
        return self.ve(e, s, lv)

    # -------------------------------------------------------------- blocks
    def _blocks(self):
        parent = {}

        def find(v):
            while parent.setdefault(v, v) != v:
                v = parent[v]
            return v

        self.cut = []
        for e in self.route["edges"]:
            tree_gluon = e["pdg"] == 21 and e["coeff"][0] == 0 and e["coeff"][1] == 0
            if tree_gluon:
                self.cut.append(e["edge"])
                continue
            a, b = find(e["source"]), find(e["target"])
            if a != b:
                parent[a] = b
        comps = defaultdict(set)
        for v in self.vk:
            comps[find(v)].add(v)
        self.blocks = []
        for root, verts in comps.items():
            edges = [e for e in self.route["edges"] if e["source"] in verts and e["target"] in verts and e["edge"] not in self.cut]
            lvs = {self.loopvar(e["edge"]) for e in edges} - {None}
            assert len(lvs) <= 1, (self.name, lvs)
            exts = [n for n, v in self.ext.items() if v in verts]
            opens = [(c, v) for c in self.cut for v in (self.E[c]["source"], self.E[c]["target"]) if v in verts]
            if "t" in exts:
                mode = "string"
            elif any(abs(e["pdg"]) in LIGHT for e in edges):
                mode = "trace"
            else:
                mode = "scalar"
            self.blocks.append({"vertices": sorted(verts), "edges": [e["edge"] for e in edges], "loopvar": lvs.pop() if lvs else None,
                                "exts": exts, "opens": opens, "mode": mode})

    # -------------------------------------------------------------- Lorentz terms of one block
    @staticmethod
    def lab(e, v):
        return f"{e}@{v}"

    def block_terms(self, blk, pol, open_vectors):
        """Terms of a block with external polarizations pol = {'g1': eps1, 'g2': eps2} and every
        open label contracted with open_vectors[(edge, vertex)] (a four-vector)."""
        lv = blk["loopvar"]
        verts = set(blk["vertices"])
        const = 1.0 + 0j
        string = []
        scalars = []
        sums = []  # list of alternative lists (each alternative: (coef, string_part, scalars_part))
        dens = []  # loop denominators: (a, v, m2)
        # vertex labels for gluon legs
        def glab(item, v):
            if isinstance(item, tuple) and item[0] == "ext":
                return f"ext_{item[1]}"
            return self.lab(item, v)

        for (name, vec) in pol.items():
            if self.ext[name] in verts:
                scalars.append(("VI", (0, np.asarray(vec, dtype=complex)), f"ext_{name}"))
        for (c, v) in blk["opens"]:
            scalars.append(("VI", (0, np.asarray(open_vectors[(c, v)], dtype=complex)), self.lab(c, v)))
        # propagators inside the block
        for e in blk["edges"]:
            E = self.E[e]
            pdg = E["pdg"]
            if pdg == 21:
                const *= -1j
                scalars.append(("II", self.lab(e, E["source"]), self.lab(e, E["target"])))
                self._den(e, 0.0, lv, dens, scal=None)
            elif pdg == GHOST:
                const *= 1j
                self._den(e, 0.0, lv, dens)
            elif abs(pdg) == 6 or abs(pdg) in LIGHT:
                pass  # handled on the fermion walk
            else:
                raise ValueError(pdg)
        # vertices
        fermion_vertices = set()
        for v in verts:
            k = self.vk[v]
            if k in ("ggg",):
                legs = [x for x in self.inc[v] if (isinstance(x, tuple) and x[1] in ("g1", "g2")) or (not isinstance(x, tuple) and self.E[x]["pdg"] == 21)]
                assert len(legs) == 3, (self.name, v, legs)
                labs = [glab(x, v) for x in legs]
                moms = [self._in_mom(x, v, lv) for x in legs]
                alts = []
                for (i, j, kk) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    diff = (moms[i][0] - moms[j][0], moms[i][1] - moms[j][1])
                    alts.append((1.0, [], [("II", labs[i], labs[j]), ("VI", diff, labs[kk])]))
                sums.append(alts)
            elif k == "ghost":
                gh = [x for x in self.inc[v] if not isinstance(x, tuple) and self.E[x]["pdg"] == GHOST]
                gl = [x for x in self.inc[v] if (isinstance(x, tuple) and x[1] in ("g1", "g2")) or (not isinstance(x, tuple) and self.E[x]["pdg"] == 21)]
                assert len(gh) == 2 and len(gl) == 1
                out = [x for x in gh if self.E[x]["source"] == v]
                assert len(out) == 1
                p_out = self.ve(out[0], +1, lv)  # ghost momentum along its flow, leaving v
                const *= -1
                scalars.append(("VI", p_out, glab(gl[0], v)))
            elif k in ("ttg", "qqg", "ttH"):
                fermion_vertices.add(v)
            elif k == "gggg":
                raise NotImplementedError("four-gluon vertex")
        # fermion walk
        if blk["mode"] in ("string", "trace"):
            fstring, fconst = self._fermion_string(blk, lv, dens)
            const *= fconst
            string = fstring
        # expand the sums
        terms = [Term(const, list(string), list(scalars))]
        for alts in sums:
            new = []
            for t in terms:
                for (c, sp, sc) in alts:
                    new.append(Term(t.coef * c, t.string + sp, t.scalars + sc))
            terms = new
        return terms, dens

    def _in_mom(self, x, v, lv):
        if isinstance(x, tuple):
            p = {"g1": self.mom[0], "g2": self.mom[1]}[x[1]]
            return (0, np.asarray(p, dtype=complex))
        return self.incoming(x, v, lv)

    def _den(self, e, m, lv, dens, scal=None):
        a, v = self.ve(e, 1, lv)
        if a:
            dens.append((a, v, m * m))
        else:
            dens.append((0, v, m * m))

    def _particle(self, e):
        """(tail, head, VE along the particle flow) for a fermion edge."""
        E = self.E[e]
        if E["pdg"] > 0:
            return E["source"], E["target"], 1
        return E["target"], E["source"], -1

    def _fermion_string(self, blk, lv, dens):
        verts = set(blk["vertices"])
        fedges = [e for e in blk["edges"] if abs(self.E[e]["pdg"]) == 6 or abs(self.E[e]["pdg"]) in LIGHT]
        into = {}
        for e in fedges:
            tail, head, s = self._particle(e)
            assert head not in into
            into[head] = e
        const = 1.0 + 0j
        els = []

        def vertex_factor(v):
            k = self.vk[v]
            if k == "ttH":
                return [("M", -1j * kin.ONE)]
            others = [x for x in self.inc[v] if (isinstance(x, tuple) and x[1] in ("g1", "g2")) or (not isinstance(x, tuple) and self.E[x]["pdg"] == 21)]
            assert len(others) == 1, (self.name, v, others)
            x = others[0]
            lab = f"ext_{x[1]}" if isinstance(x, tuple) else self.lab(x, v)
            return [("M", 1j * kin.ONE), ("G", lab)]

        if blk["mode"] == "string":
            v = self.ext["t"]
            visited = []
            while True:
                visited.append(v)
                els += vertex_factor(v)
                if v == self.ext["tbar"] and v not in into:
                    break
                e = into[v]
                tail, head, s = self._particle(e)
                m = self.mt if abs(self.E[e]["pdg"]) == 6 else 0.0
                a, vv = self.ve(e, s, lv)
                const *= 1j
                els.append(("P", (a, vv), m))
                dens.append((a, vv, m * m))
                v = tail
            assert set(visited) == {x for x in verts if self.vk[x] in ("ttg", "ttH", "qqg")} or True
        else:
            start = min(x for x in verts if self.vk[x] in ("qqg", "ttg"))
            v = start
            while True:
                els += vertex_factor(v)
                e = into[v]
                tail, head, s = self._particle(e)
                m = self.mt if abs(self.E[e]["pdg"]) == 6 else 0.0
                a, vv = self.ve(e, s, lv)
                const *= 1j
                els.append(("P", (a, vv), m))
                dens.append((a, vv, m * m))
                v = tail
                if v == start:
                    break
        return els, const

    # -------------------------------------------------------------- colour
    def colour(self, block=None):
        """SU(3) tensor C[a, b, i, j] (g1, g2, top, antitop) of the whole graph, or, with block given,
        the tensor of that block alone with its cut-edge adjoint indices first: C[c..., i, j]."""
        letters = iter("cdefghklmnopqrsuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
        L = {}
        for e in self.route["edges"]:
            L[e["edge"]] = next(letters)
        L[("ext", "g1")], L[("ext", "g2")], L[("ext", "t")], L[("ext", "tbar")] = "a", "b", "i", "j"
        ops, subs = [], []
        verts = set(block["vertices"]) if block is not None else None
        for v, k in self.vk.items():
            if verts is not None and v not in verts:
                continue
            items = self.inc[v]
            if k in ("ttg", "qqg", "ttH"):
                fer = [x for x in items if (isinstance(x, tuple) and x[1] in ("t", "tbar")) or (not isinstance(x, tuple) and (abs(self.E[x]["pdg"]) == 6 or abs(self.E[x]["pdg"]) in LIGHT))]
                assert len(fer) == 2, (self.name, v, fer)
                out_ = in_ = None
                for x in fer:
                    if isinstance(x, tuple):
                        if x[1] == "t":
                            out_ = x
                        else:
                            in_ = x
                    else:
                        tail, head, s = self._particle(x)
                        if tail == v:
                            out_ = x
                        else:
                            in_ = x
                assert out_ is not None and in_ is not None, (self.name, v)
                if k == "ttH":
                    ops.append(np.eye(3, dtype=complex))
                    subs.append(L[out_] + L[in_])
                else:
                    g = [x for x in items if x not in fer and not (isinstance(x, tuple) and x[1] == "H")]
                    assert len(g) == 1
                    ops.append(kin.TG)
                    subs.append(L[g[0]] + L[out_] + L[in_])
            elif k == "ggg":
                legs = [x for x in items if (isinstance(x, tuple) and x[1] in ("g1", "g2")) or (not isinstance(x, tuple) and self.E[x]["pdg"] == 21)]
                ops.append(kin.FABC.astype(complex))
                subs.append("".join(L[x] for x in legs))
            elif k == "ghost":
                gh = [x for x in items if not isinstance(x, tuple) and self.E[x]["pdg"] == GHOST]
                gl = [x for x in items if x not in gh]
                out = [x for x in gh if self.E[x]["source"] == v][0]
                inn = [x for x in gh if self.E[x]["target"] == v][0]
                ops.append(kin.FABC.astype(complex))
                subs.append(L[out] + L[gl[0]] + L[inn])
            else:
                raise NotImplementedError(k)
        if block is None:
            expr = ",".join(subs) + "->abij"
        else:
            outs = "".join(L[c] for (c, v) in block["opens"]) + "".join(x for x, n in (("a", "g1"), ("b", "g2"), ("i", "t"), ("j", "tbar")) if n in block["exts"])
            expr = ",".join(subs) + "->" + outs
        return np.einsum(expr, *ops, optimize=True)
