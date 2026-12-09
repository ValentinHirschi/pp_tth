"""Independent derivation of the native mask-214 <-> published T1 sector-94 map.

Release port of the independent review script.  Reads ONLY primary definitions and
kinematic charts (zero T1 numerical values), all from this repository:
  - benchmarks/two-loop-D0496-D0937-family-scalar-requests.json
      (native_loop_edge_momenta, canonical_D0937_family, exact_kinematic_chart)
  - benchmarks/oracle/native_planar/events.json
      (kinematic coordinates for archived 500 GeV, paper1, fresh; no master values)
  - upstream-paper-lines.json (literal T1 propagator lines of arXiv:2312.08131v2
      integral_families.tex, eq. T1props, plus the pinned SHA-256 of the three upstream files)
  - reduction/sector247_common_five_line/paper-tables.json (literal anc/T1/basis.m rows and
      anc/roots.m radicands; its pinned basis/roots SHA-256 must equal the upstream pins)

If PP_TTH_ARXIV_2312_08131 points at the unpacked v2 source, the three upstream files are
re-read and checked against the pins and the copied text (as in the original review).

Does NOT import witness247, any reduction code, or any T1 transport/benchmark file.
Usage: python3 -B derive_map.py [--out PATH]   (default: receipts/derived_map.json)
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import re
import sys
from fractions import Fraction as Q
from pathlib import Path

PKG = Path(__file__).resolve().parent
ROOT = PKG.parents[1]
OUT_DIR = PKG / "receipts"

REQ_PATH = ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json"
EVENTS_PATH = ROOT / "benchmarks/oracle/native_planar/events.json"
UPSTREAM_PATH = PKG / "upstream-paper-lines.json"
PAPER_TABLES_PATH = ROOT / "reduction/sector247_common_five_line/paper-tables.json"
ARXIV_DIR = os.environ.get("PP_TTH_ARXIV_2312_08131")


def _upstream():
    up = json.loads(UPSTREAM_PATH.read_bytes())
    tables = json.loads(PAPER_TABLES_PATH.read_bytes())
    assert tables["basis_sha256"] == up["T1_basis_m_sha256"], "paper-tables basis.m pin mismatch"
    assert tables["roots_sha256"] == up["roots_m_sha256"], "paper-tables roots.m pin mismatch"
    if ARXIV_DIR:
        base = Path(ARXIV_DIR)
        for rel, key in (
            ("integral_families.tex", "integral_families_tex_sha256"),
            ("anc/T1/basis.m", "T1_basis_m_sha256"),
            ("anc/roots.m", "roots_m_sha256"),
        ):
            assert sha256_file(base / rel) == up[key], f"upstream {rel} SHA-256 mismatch"
        tex_lines = (base / "integral_families.tex").read_text().splitlines()
        assert tex_lines[81:84] == up["T1_propagator_lines_82_84"], "copied tex lines differ"
        basis_lines = [
            line.strip().rstrip(",").strip()
            for line in (base / "anc/T1/basis.m").read_text().splitlines()
            if "Topology[" in line
        ]
        assert len(basis_lines) == 111
        for row, txt in tables["definitions"].items():
            assert basis_lines[int(row) - 1] == txt, f"paper-tables row {row} differs from basis.m"
        roots_txt = (base / "anc/roots.m").read_text()
        for name, rad in tables["radicands"].items():
            assert f"{name} -> root[{rad}]" in roots_txt, f"paper-tables radicand {name} differs"
    return up, tables


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_native_propagators():
    """Rebuild canonical native propagators D1..D8 directly from native_loop_edge_momenta.

    Basis of 6 vectors: (k_can, l_can, p1, p2, pt, ptbar).
    From canonical_D0937_family:
      k_can = l_native,  l_can = k_native + p1 + p2
      => k_native = l_can - p1 - p2,  l_native = k_can.
    """
    req = json.loads(REQ_PATH.read_bytes())
    edge_order = req["physical_edge_order"]
    assert edge_order == req["canonical_D0937_family"]["ordered_inverse_propagator_native_edges"]
    assert req["canonical_D0937_family"]["basis"] == [
        "k_can = l_native",
        "l_can = k_native+p1+p2",
    ]
    by_edge = {e["edge"]: e for e in req["native_loop_edge_momenta"]}

    props = []
    for slot, edge_id in enumerate(edge_order):
        e = by_edge[edge_id]
        ck_nat, cl_nat = e["loops"]
        s1, s2, st, stb = e["shift"]
        # Substitute k_nat = l_can - p1 - p2, l_nat = k_can
        ck = Q(cl_nat)
        cl = Q(ck_nat)
        c1 = Q(s1 - ck_nat)
        c2 = Q(s2 - ck_nat)
        ct = Q(st)
        ctb = Q(stb)
        vec = (ck, cl, c1, c2, ct, ctb)
        # Canonicalize overall sign (q^2 = (-q)^2): make first nonzero entry positive
        for x in vec:
            if x != 0:
                if x < 0:
                    vec = tuple(-y for y in vec)
                break
        mass_sq = Q(0) if e["massless"] else Q(1)
        props.append(
            {
                "slot": slot,
                "name": f"D{slot + 1}",
                "edge": edge_id,
                "vec": vec,  # (k, l, p1, p2, pt, ptbar)
                "mass_sq": mass_sq,
            }
        )
    return props, req["exact_kinematic_chart"]


def verify_tex_t1_propagators():
    """Confirm eq. (3.2) T1 propagator definitions verbatim in integral_families.tex."""
    tex = "\n".join(_upstream()[0]["T1_propagator_lines_82_84"])
    expected_snippets = [
        r"\rho_1 = \ell_1^2",
        r"\rho_2 = (\ell_1+p_1)^2 - \mTsq",
        r"\rho_3 = (\ell_1+p_{12})^2 - \mTsq",
        r"\rho_4 = (\ell_1+p_{123})^2",
        r"\rho_5 = (\ell_1+\ell_2)^2",
        r"\rho_6 =\ell_2^2",
        r"\rho_7 = (\ell_2+p_5)^2",
        r"\rho_8 = (\ell_2+p_{45})^2",
    ]
    for s in expected_snippets:
        if s not in tex:
            raise ValueError(f"Missing expected T1 propagator snippet in tex: {s}")
    # Return T1 propagators in basis (l1, l2, P1, P2, P3, P4, P5) with sum P_i = 0.
    # Expressing P2 = -(P1 + P3 + P4 + P5) is unnecessary; keep 5-momentum form
    # and eliminate P2 = -(P1+P3+P4+P5) when comparing after external map.
    return [
        # (index 1..8, (l1, l2), (P1, P2, P3, P4, P5), mass_sq)
        (1, (1, 0), (0, 0, 0, 0, 0), Q(0)),
        (2, (1, 0), (1, 0, 0, 0, 0), Q(1)),
        (3, (1, 0), (1, 1, 0, 0, 0), Q(1)),
        (4, (1, 0), (1, 1, 1, 0, 0), Q(0)),
        (5, (1, 1), (0, 0, 0, 0, 0), Q(0)),
        (6, (0, 1), (0, 0, 0, 0, 0), Q(0)),
        (7, (0, 1), (0, 0, 0, 0, 1), Q(0)),
        (8, (0, 1), (0, 0, 0, 1, 1), Q(0)),
    ]


def parse_basis_and_roots():
    """Literally parse rows 45, 46 (and Z-partners 39, 40) of anc/T1/basis.m and sqrtG1/2 of roots.m
    (literal text carried by paper-tables.json, pinned to the upstream SHA-256)."""
    _, tables = _upstream()
    parsed = {}
    for row in (39, 40, 45, 46):
        txt = tables["definitions"][str(row)]
        m = re.match(r"^Topology\[\{([^}]*)\},\s*Insertion\[(.*)\]\]$", txt)
        if not m:
            raise ValueError(f"Could not parse row {row}: {txt}")
        topo = [int(x.strip()) for x in m.group(1).split(",")]
        ins = m.group(2).strip()
        mask = sum((1 << i) for i, a in enumerate(topo[:8]) if a > 0)
        parsed[row] = {"row": row, "topology": topo, "sector_mask": mask, "insertion": ins, "literal": txt}

    roots_txt = "\n".join(f"{k} -> root[{v}]," for k, v in tables["radicands"].items())
    roots_parsed = {}
    for name in ("sqrtG1", "sqrtG2"):
        m = re.search(rf"{name}\s*->\s*root\[([^\]]+)\]", roots_txt)
        if not m:
            raise ValueError(f"Missing {name} in roots.m")
        roots_parsed[name] = m.group(1).strip()
    return parsed, roots_parsed


def native_gram_4(chart):
    """Build exact 4x4 Gram matrix of (p1, p2, pt, ptbar) from native (h, s, t13, t14, t23, t24)."""
    h, s, t13, t14, t23, t24 = map(Q, chart)
    g = [[Q(0)] * 4 for _ in range(4)]
    g[0][1] = g[1][0] = s / 2
    g[0][2] = g[2][0] = (1 - t13) / 2
    g[0][3] = g[3][0] = (1 - t14) / 2
    g[1][2] = g[2][1] = (1 - t23) / 2
    g[1][3] = g[3][1] = (1 - t24) / 2
    g[2][2] = g[3][3] = Q(1)
    # h = (p1 + p2 - pt - ptbar)^2
    vec = (1, 1, -1, -1)
    without_ttb = sum(vec[i] * vec[j] * g[i][j] for i in range(4) for j in range(4))
    g[2][3] = g[3][2] = (h - without_ttb) / 2
    assert sum(vec[i] * vec[j] * g[i][j] for i in range(4) for j in range(4)) == h
    return g


def paper_gram_5(v):
    """Build exact 5x5 Gram matrix of all-incoming (P1..P5) from paper invariants."""
    m = Q(v["mTsq"])
    q = Q(v["qsq"])
    v12, v23, v34, v45, v15 = Q(v["v12"]), Q(v["v23"]), Q(v["v34"]), Q(v["v45"]), Q(v["v15"])
    vij = {
        (1, 2): v12,
        (2, 3): v23,
        (3, 4): v34,
        (4, 5): v45,
        (1, 5): v15,
        (1, 3): v45 - v12 - v23 - 2 * m - q,
        (1, 4): v23 - v45 - v15 + q,
        (2, 4): v15 - v23 - v34 - q,
        (2, 5): v34 - v12 - v15 - q,
        (3, 5): v12 - v34 - v45 + q,
    }
    p2 = {1: m, 2: q, 3: m, 4: Q(0), 5: Q(0)}
    g = {}
    for i in range(1, 6):
        for j in range(1, 6):
            g[i, j] = p2[i] if i == j else vij[(min(i, j), max(i, j))] / 2
    for i in range(1, 6):
        assert sum(g[i, j] for j in range(1, 6)) == 0
    return g


def dot_vec(u, w, g):
    return sum(u[i] * w[j] * g[i][j] for i in range(4) for j in range(4))


def derive_affine_maps(native_props, t1_props):
    """Exhaustively search all 4 physical external crossings and unimodular loop maps
    (l1, l2) = A (k, l) + b matching native mask 214 = {D2, D3, D5, D7, D8} to T1 propagators.
    """
    # External crossings: P_i expressed in native basis (p1, p2, pt, ptbar), with P2 = -pH = (-1,-1,1,1)
    pH_in = (-1, -1, 1, 1)  # -pH = -(p1 + p2 - pt - ptbar)
    crossings = {
        "top_crossed": {
            "P1": (0, 0, 0, -1),   # -ptbar
            "P2": pH_in,           # -pH
            "P3": (0, 0, -1, 0),   # -pt
            "P4": (1, 0, 0, 0),    # p1
            "P5": (0, 1, 0, 0),    # p2
        },
        "uncrossed": {
            "P1": (0, 0, -1, 0),   # -pt
            "P2": pH_in,
            "P3": (0, 0, 0, -1),   # -ptbar
            "P4": (1, 0, 0, 0),    # p1
            "P5": (0, 1, 0, 0),    # p2
        },
        "beam_only": {
            "P1": (0, 0, 0, -1),   # -ptbar
            "P2": pH_in,
            "P3": (0, 0, -1, 0),   # -pt
            "P4": (0, 1, 0, 0),    # p2
            "P5": (1, 0, 0, 0),    # p1
        },
        "Z_paired": {
            "P1": (0, 0, -1, 0),   # -pt
            "P2": pH_in,
            "P3": (0, 0, 0, -1),   # -ptbar
            "P4": (0, 1, 0, 0),    # p2
            "P5": (1, 0, 0, 0),    # p1
        },
    }

    # Verify sum(P_i) == 0 for every crossing
    for cname, cmap in crossings.items():
        tot = [sum(cmap[f"P{i}"][j] for i in range(1, 6)) for j in range(4)]
        assert tot == [0, 0, 0, 0], (cname, tot)

    # Native mask 214 = slots {1, 2, 4, 6, 7} (D2, D3, D5, D7, D8)
    mask214_slots = {1, 2, 4, 6, 7}
    mask247_slots = {0, 1, 2, 4, 5, 6, 7}

    def canon_vec(v):
        v = tuple(Q(x) for x in v)
        for x in v:
            if x != 0:
                return tuple(-y for y in v) if x < 0 else v
        return v

    # Candidate 2x2 matrices A with entries in {-1, 0, 1} and |det A| == 1
    # Mapping (l1, l2) = A (k, l) + (b1, b2)
    # Since native D7, D8 have loop part (0, 1) (pure l) and T1 rho2, rho3 have loop part (1, 0) (pure l1),
    # l1 must be +-l + b1; and D3=(k-l)^2 vs rho5=(l1+l2)^2 => l2 = +-k + b2 (or l2 = -l1 +- (k-l) + ...).
    # Search all 2x2 unimodular matrices with entries in {-1,0,1} and integer shifts b1,b2 in {-1,0,1}^4.
    unimodular = []
    for a11, a12, a21, a22 in itertools.product((-1, 0, 1), repeat=4):
        if abs(a11 * a22 - a12 * a21) == 1:
            unimodular.append((a11, a12, a21, a22))

    # Deduce shifts algebraically rather than brute-forcing 3^8:
    # For each crossing and each A, express T1 propagators in native (k, l, p1, p2, pt, ptbar) + b1, b2:
    # Massive lines rho2, rho3 must map to {D7, D8} (up to sign).
    # That immediately fixes b1 uniquely!
    # Then rho5 = (l1 + l2)^2 must map to D3 = (k - l)^2 (the unique mixed line in mask 214),
    # which immediately fixes b1 + b2 = 0 (up to sign)!
    matches = []
    nat_by_key = {(p["vec"], p["mass_sq"]): p for p in native_props}

    for cname, cmap in crossings.items():
        # Convert each T1 propagator's external shift into native (p1, p2, pt, ptbar)
        t1_ext = {}
        for idx, lcoef, pcoef, msq in t1_props:
            sh = tuple(sum(pcoef[i] * cmap[f"P{i+1}"][j] for i in range(5)) for j in range(4))
            t1_ext[idx] = (lcoef, sh, msq)

        for a11, a12, a21, a22 in unimodular:
            # l1 = a11*k + a12*l + b1; l2 = a21*k + a22*l + b2
            # rho2 has loop part l1 and mass 1; must match D7 or D8 (loop part (0, 1))
            if (a11, a12) not in ((0, 1), (0, -1)):
                continue
            sgn1 = a12  # +1 if l1 = +l + b1, -1 if l1 = -l + b1
            # Try mapping rho2 -> D7 or D8
            for target_slot_rho2 in (6, 7):
                nat_rho2 = native_props[target_slot_rho2]
                # We need sgn1 * (l1 + sh_rho2) == nat_rho2["vec"] (since nat_rho2 has l coef +1)
                # l1 + sh_rho2 = (0, sgn1) + b1 + sh_rho2
                # sgn1 * (l1 + sh_rho2) = (0, 1) + sgn1 * (b1 + sh_rho2) == (0, 1) + nat_rho2_ext
                sh2 = t1_ext[2][1]
                nat_ext2 = nat_rho2["vec"][2:]
                b1 = tuple(sgn1 * nat_ext2[j] - sh2[j] for j in range(4))

                # Check rho3 = l1 + sh3 (mass 1) matches the other massive line
                sh3 = t1_ext[3][1]
                v_rho3 = canon_vec((0, sgn1) + tuple(b1[j] + sh3[j] for j in range(4)))
                other_slot = 7 if target_slot_rho2 == 6 else 6
                if v_rho3 != native_props[other_slot]["vec"]:
                    continue

                # Check rho5 = (l1 + l2)^2 matches D3 = (k - l)^2 (vec = (1, -1, 0, 0, 0, 0))
                l5k, l5l = a11 + a21, a12 + a22
                if (l5k, l5l) not in ((1, -1), (-1, 1)):
                    continue
                # l1 + l2 = (l5k, l5l) + b1 + b2 must have zero external shift
                b2 = tuple(-b1[j] for j in range(4))

                # Now evaluate ALL 8 T1 propagators under this affine map!
                line_map = {}
                for idx, (l1c, l2c), sh, msq in [(i, *t1_ext[i]) for i in range(1, 9)]:
                    vk = l1c * a11 + l2c * a21
                    vl = l1c * a12 + l2c * a22
                    vext = tuple(l1c * b1[j] + l2c * b2[j] + sh[j] for j in range(4))
                    key = (canon_vec((vk, vl) + vext), msq)
                    if key in nat_by_key:
                        line_map[idx] = nat_by_key[key]["slot"]

                mapped_slots = set(line_map.values())
                if mask214_slots.issubset(mapped_slots):
                    # Which T1 sector does mask 214 map to?
                    inv_map = {slot: idx for idx, slot in line_map.items()}
                    t1_214_indices = sorted(inv_map[s] for s in mask214_slots)
                    t1_214_sector = sum(1 << (idx - 1) for idx in t1_214_indices)
                    maps_full_247 = mask247_slots.issubset(mapped_slots)
                    t1_247_sector = (
                        sum(1 << (inv_map[s] - 1) for s in mask247_slots)
                        if maps_full_247
                        else None
                    )
                    matches.append(
                        {
                            "crossing": cname,
                            "A_k_l_to_l1_l2": [[a11, a12], [a21, a22]],
                            "det_A": a11 * a22 - a12 * a21,
                            "b1_over_p1_p2_pt_ptb": [int(x) for x in b1],
                            "b2_over_p1_p2_pt_ptb": [int(x) for x in b2],
                            "t1_idx_to_native_slot": {str(k): v for k, v in sorted(line_map.items())},
                            "native_slot_to_t1_idx": {str(v): k for k, v in sorted(line_map.items())},
                            "mask214_t1_indices": t1_214_indices,
                            "mask214_t1_sector": t1_214_sector,
                            "maps_full_mask247": maps_full_247,
                            "mask247_t1_sector": t1_247_sector,
                            "bubble_dot_rho5_native_slot": line_map[5],
                            "bubble_other_rho7_native_slot": line_map.get(7),
                        }
                    )
    return crossings, matches


def paper_chart_from_crossing(native_chart, cmap):
    """Derive paper invariants (v12, v23, v34, v45, v15, mTsq, qsq) directly from native Gram + external map."""
    g = native_gram_4(native_chart)
    P = {i: cmap[f"P{i}"] for i in range(1, 6)}
    return {
        "v12": 2 * dot_vec(P[1], P[2], g),
        "v23": 2 * dot_vec(P[2], P[3], g),
        "v34": 2 * dot_vec(P[3], P[4], g),
        "v45": 2 * dot_vec(P[4], P[5], g),
        "v15": 2 * dot_vec(P[1], P[5], g),
        "mTsq": dot_vec(P[1], P[1], g),
        "qsq": dot_vec(P[2], P[2], g),
    }


def native_mask214_symanzik(native_chart):
    """Exact Symanzik coefficients of outer box {N=D2, A=D7, B=D8, F=-(l-p1)^2} from native Gram ONLY."""
    g = native_gram_4(native_chart)
    shifts = {
        "N": (0, 0, 0, 0),       # D2 = l^2
        "A": (-1, -1, 0, 1),     # D7 = (l - p1 - p2 + ptbar)^2 - 1
        "B": (0, 0, -1, 0),      # D8 = (l - pt)^2 - 1
        "F": (-1, 0, 0, 0),      # F_b = -(l - p1)^2 (from k-bubble D3=(k-l)^2, D5=(k-p1)^2)
    }
    masses = {"N": Q(0), "A": Q(1), "B": Q(1), "F": Q(0)}

    def dist(a, b):
        d = [shifts[a][i] - shifts[b][i] for i in range(4)]
        return dot_vec(d, d, g)

    c = {}
    for a, b in itertools.combinations(("N", "A", "B", "F"), 2):
        c[f"{a}{b}"] = masses[a] + masses[b] - dist(a, b)
    return {"masses": masses, "c": c}


def paper_sector94_symanzik(v):
    """Exact Symanzik coefficients of T1 sector 94 outer box {N=rho4, A=rho2, B=rho3, F=-(l1-P5)^2} from paper Gram ONLY."""
    g = paper_gram_5(v)
    # Shifts r_i for (l1 + r_i)^2 - m_i^2 over (P1..P5)
    shifts = {
        "N": (1, 1, 1, 0, 0),    # rho4 = (l1 + P1 + P2 + P3)^2
        "A": (1, 0, 0, 0, 0),    # rho2 = (l1 + P1)^2 - mT^2
        "B": (1, 1, 0, 0, 0),    # rho3 = (l1 + P1 + P2)^2 - mT^2
        "F": (0, 0, 0, 0, -1),   # F_b = -(l1 - P5)^2 (from l2-bubble rho5=(l1+l2)^2, rho7=(l2+P5)^2)
    }
    m = Q(v["mTsq"])
    masses = {"N": Q(0), "A": m, "B": m, "F": Q(0)}

    def dist(a, b):
        d = [shifts[a][i] - shifts[b][i] for i in range(5)]
        return sum(d[i] * d[j] * g[i + 1, j + 1] for i in range(5) for j in range(5))

    c = {}
    for a, b in itertools.combinations(("N", "A", "B", "F"), 2):
        c[f"{a}{b}"] = masses[a] + masses[b] - dist(a, b)
    return {"masses": masses, "c": c}


def main():
    native_props, req_chart = load_native_propagators()
    t1_props = verify_tex_t1_propagators()
    basis_parsed, roots_parsed = parse_basis_and_roots()
    events = json.loads(EVENTS_PATH.read_bytes())

    assert req_chart == events["archived"]["native"], "Archived chart mismatch between requests and events.json"

    crossings, matches = derive_affine_maps(native_props, t1_props)

    # Identify the unique top_crossed -> T1 sector 94 map and the Z_paired -> T1 sector 87 map
    s94_maps = [m for m in matches if m["mask214_t1_sector"] == 94]
    s87_maps = [m for m in matches if m["mask214_t1_sector"] == 87]
    assert len(s94_maps) == 1, f"Expected unique sector-94 map, got {len(s94_maps)}"
    assert len(s87_maps) == 1, f"Expected unique sector-87 (Z-partner) map, got {len(s87_maps)}"
    assert len(matches) == 2, f"Expected exactly 2 affine maps total, got {len(matches)}"
    assert s94_maps[0]["crossing"] == "top_crossed"
    assert s87_maps[0]["crossing"] == "Z_paired"

    # Verify exact Symanzik identity across all three charts (archived 500 GeV, paper1, fresh)
    chart_checks = {}
    for ev_name in ("archived", "paper1", "fresh"):
        nat_chart = events[ev_name]["native"]
        v_top = paper_chart_from_crossing(nat_chart, crossings["top_crossed"])
        v_list = [v_top[k] for k in ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")]
        assert v_list == [Q(x) for x in events[ev_name]["chart"]], f"Derived chart mismatch on {ev_name}"

        sym_nat = native_mask214_symanzik(nat_chart)
        sym_pap = paper_sector94_symanzik(v_top)
        assert sym_nat == sym_pap, f"Symanzik mismatch on {ev_name}: {sym_nat} vs {sym_pap}"

        # Also check exact algebraic expressions of the Symanzik coefficients
        h = v_top["qsq"]
        assert sym_nat["c"]["NF"] == 0
        assert sym_nat["c"]["NB"] == 0
        assert sym_nat["c"]["NA"] == -(h + v_top["v23"])
        assert sym_nat["c"]["AF"] == -v_top["v15"]
        assert sym_nat["c"]["BF"] == -v_top["v34"]
        assert sym_nat["c"]["AB"] == 2 - h

        # Check all crossing charts and G2 radicands
        crossing_variants = {}
        for cname, cmap in crossings.items():
            vc = paper_chart_from_crossing(nat_chart, cmap)
            g2_rad = vc["v23"] ** 2 - 4 * vc["mTsq"] * vc["qsq"]
            g1_rad = vc["v12"] ** 2 - 4 * vc["mTsq"] * vc["qsq"]
            r46_fac = (vc["qsq"] + vc["v23"]) * vc["v34"]
            crossing_variants[cname] = {
                "paper_chart": {k: str(val) for k, val in vc.items()},
                "G2_radicand": str(g2_rad),
                "G2_radicand_float": float(g2_rad),
                "G1_radicand": str(g1_rad),
                "row46_factor_qsq_plus_v23_times_v34": str(r46_fac),
                "row46_factor_float": float(r46_fac),
            }

        chart_checks[ev_name] = {
            "native_chart": nat_chart,
            "derived_top_crossed_paper_chart": {k: str(val) for k, val in v_top.items()},
            "matches_events_json_chart": True,
            "symanzik_exact_equal_native_vs_paper": True,
            "symanzik_c": {k: str(val) for k, val in sym_nat["c"].items()},
            "symanzik_c_float": {k: float(val) for k, val in sym_nat["c"].items()},
            "signs_physical": {
                "c_NA_negative": sym_nat["c"]["NA"] < 0,
                "c_AF_positive": sym_nat["c"]["AF"] > 0,
                "c_BF_positive": sym_nat["c"]["BF"] > 0,
                "c_AB_positive": sym_nat["c"]["AB"] > 0,
                "c_NF_zero": sym_nat["c"]["NF"] == 0,
                "c_NB_zero": sym_nat["c"]["NB"] == 0,
                "h_below_4mt2": 0 < h < 4,
            },
            "crossings": crossing_variants,
        }

    # Verify literal basis.m definitions for rows 45, 46
    assert basis_parsed[45]["sector_mask"] == 94
    assert basis_parsed[46]["sector_mask"] == 94
    assert basis_parsed[45]["insertion"] == "(1 - 2*ep)*ep^3*sqrtG2"
    assert basis_parsed[46]["insertion"] == "(ep^3*(qsq + v23)*v34)/z5"
    assert roots_parsed["sqrtG2"] == "v23^2 - 4*mTsq*qsq"

    out = {
        "schema": "t1-45-46-momentum-map-derivation-v1",
        "independent_of_witness247": True,
        "inputs_sha256": {
            "scalar_requests": sha256_file(REQ_PATH),
            "events_json": sha256_file(EVENTS_PATH),
            "integral_families_tex": _upstream()[0]["integral_families_tex_sha256"],
            "T1_basis_m": _upstream()[0]["T1_basis_m_sha256"],
            "roots_m": _upstream()[0]["roots_m_sha256"],
        },
        "native_propagators": [
            {
                "slot": p["slot"],
                "name": p["name"],
                "edge": p["edge"],
                "vec_k_l_p1_p2_pt_ptb": [int(x) for x in p["vec"]],
                "mass_sq": int(p["mass_sq"]),
            }
            for p in native_props
        ],
        "basis_m_rows": basis_parsed,
        "roots_m_expressions": roots_parsed,
        "all_affine_matches_for_mask214": matches,
        "unique_sector94_map": s94_maps[0],
        "unique_Z_partner_sector87_map": s87_maps[0],
        "native_projections": {
            "W_unit": [0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0],
            "W_dot3": [0, 1, 2, 0, 1, 0, 1, 1, 0, 0, 0],
            "W_dot5_bubble_symmetry_partner": [0, 1, 1, 0, 2, 0, 1, 1, 0, 0, 0],
            "binding": {
                "T1[45]": "(1 - 2*eps) * eps^3 * sqrtG2 * W_unit",
                "T1[46]": "eps^3 * (qsq + v23) * v34 * W_dot3",
                "Z_identity": "T1[45,46](E) == T1[39,40](E_Z) under v12<->v23, v34<->v15",
            },
        },
        "charts": chart_checks,
    }
    out_path = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else OUT_DIR / "derived_map.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path}")
    print("Unique sector-94 map:", json.dumps(s94_maps[0]))
    print("Unique Z-partner sector-87 map:", json.dumps(s87_maps[0]))
    for ev_name, chk in chart_checks.items():
        print(f"\nChart {ev_name}: symanzik_c = {chk['symanzik_c_float']}, signs = {chk['signs_physical']}")


if __name__ == "__main__":
    main()
