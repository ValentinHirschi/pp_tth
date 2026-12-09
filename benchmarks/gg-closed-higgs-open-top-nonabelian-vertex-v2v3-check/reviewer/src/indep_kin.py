"""Independent high-precision kinematics, external states, Born amplitude, colour, and transport.

Built strictly from first principles and pinned public event/census fixtures,
with zero imports from producer or prior reviewer Class-C scripts.
"""
import gzip
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp

REPO_ROOT = Path(__import__("os").environ.get("PP_TTH_ROOT") or Path(__file__).resolve().parents[4])
POINTS_PATH = REPO_ROOT / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json"
CENSUS_PATH = REPO_ROOT / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz"
CENSUS_RAW_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"

# Exact SU(3) constants (N_c = 3, T_F = 1/2)
NC = 3
CF_FRAC = Fraction(NC * NC - 1, 2 * NC)  # 4/3
CA_FRAC = Fraction(NC, 1)                # 3
TF_FRAC = Fraction(1, 2)                 # 1/2

# Ordered basis: (T^a T^b, T^b T^a, delta_{ab} delta_{ij})
GRAM_EXACT = [
    [Fraction(16, 3), Fraction(-2, 3), Fraction(4, 1)],
    [Fraction(-2, 3), Fraction(16, 3), Fraction(4, 1)],
    [Fraction(4, 1), Fraction(4, 1), Fraction(24, 1)],
]


def frac_to_mpf(f: Fraction) -> mp.mpf:
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def gram_mpf():
    return [[frac_to_mpf(x) for x in row] for row in GRAM_EXACT]


def get_gamma():
    I = mp.mpc(0, 1)
    g = [
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]],
        [[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]],
        [[0, 0, 0, -I], [0, 0, I, 0], [0, I, 0, 0], [-I, 0, 0, 0]],
        [[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]],
    ]
    return [[[mp.mpc(x) for x in row] for row in mat] for mat in g]


def get_eye():
    return [[mp.mpc(1 if i == j else 0) for j in range(4)] for i in range(4)]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vneg(a):
    return [-x for x in a]


def vscale(c, a):
    return [c * x for x in a]


def mm(a, b):
    return [
        [a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] + a[i][3] * b[3][j] for j in range(4)]
        for i in range(4)
    ]


def madd(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(4)] for i in range(4)]


def mscale(c, a):
    return [[c * x for x in row] for row in a]


def slash(p, gamma=None):
    G = get_gamma() if gamma is None else gamma
    return [
        [G[0][i][j] * p[0] - G[1][i][j] * p[1] - G[2][i][j] * p[2] - G[3][i][j] * p[3] for j in range(4)]
        for i in range(4)
    ]


def rmc(row, mat, col):
    return sum(row[i] * mat[i][j] * col[j] for i in range(4) for j in range(4))


def _angles(p):
    px, py, pz = p[1], p[2], p[3]
    pt = mp.hypot(px, py)
    n = mp.sqrt(px * px + py * py + pz * pz)
    ct, st = pz / n, pt / n
    eph = mp.mpc(px / pt, py / pt) if pt != 0 else mp.mpc(1, 0)
    return n, ct, st, eph


def _chi(p, lam):
    _, ct, _, eph = _angles(p)
    c2 = mp.sqrt((1 + ct) / 2)
    s2 = mp.sqrt(max(mp.mpf(0), (1 - ct) / 2))
    if lam > 0:
        return [c2, eph * s2]
    return [-mp.conj(eph) * s2, c2]


def u_spinor(p, m, lam):
    n = _angles(p)[0]
    c = _chi(p, lam)
    a = mp.sqrt(p[0] + m)
    b = lam * n / a
    return [a * c[0], a * c[1], b * c[0], b * c[1]]


def v_spinor(p, m, lam):
    n = _angles(p)[0]
    c = _chi(p, -lam)
    b = mp.sqrt(p[0] + m)
    a = -lam * n / b
    return [a * c[0], a * c[1], b * c[0], b * c[1]]


def bar(u):
    return [mp.conj(u[0]), mp.conj(u[1]), -mp.conj(u[2]), -mp.conj(u[3])]


def eps_in(p, lam):
    """HELAS opposite-beam polarization vector for an incoming massless gluon."""
    I = mp.mpc(0, 1)
    _, ct, st, eph = _angles(p)
    cp, sp = eph.real, eph.imag
    r = 1 / mp.sqrt(2)
    return [mp.mpc(0), r * (-lam * ct * cp + I * sp), r * (-lam * ct * sp - I * cp), r * lam * st]


def helicity_list():
    return [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def helicity_label(h):
    return "".join("+" if x > 0 else "-" for x in h)


def load_event(event_name, use_p5_closure=True):
    """Load binary64 momenta from pinned points.json into current mpmath precision."""
    pts = json.loads(POINTS_PATH.read_text())
    ev = pts[event_name]
    p_raw = [[mp.mpf(x) for x in v] for v in ev["momenta_GeV"]]
    p1, p2, p3, p4, p5_json = p_raw
    p5 = [p1[i] + p2[i] - p3[i] - p4[i] for i in range(4)] if use_p5_closure else p5_json
    mt = frac_to_mpf(Fraction(ev["mt"]))
    mh_pin = frac_to_mpf(Fraction(ev["mh"]))
    mh2_kin = mdot(p5, p5)
    return {
        "event": event_name,
        "p": [p1, p2, p3, p4, p5],
        "p5_json": p5_json,
        "mt": mt,
        "mt2": mt * mt,
        "mh_pin": mh_pin,
        "mh2_pin": mh_pin * mh_pin,
        "mh2": mh2_kin,
        "use_p5_closure": use_p5_closure,
    }


def external_states(ev, hel):
    p1, p2, p3, p4, _ = ev["p"]
    mt = ev["mt"]
    h1, h2, h3, h4 = hel
    return {
        "e1": eps_in(p1, h1),
        "e2": eps_in(p2, h2),
        "ubar": bar(u_spinor(p3, mt, h3)),
        "v": v_spinor(p4, mt, h4),
    }


def top_prop(q, mt, gamma=None, eye=None):
    I = mp.mpc(0, 1)
    E = get_eye() if eye is None else eye
    return mscale(I / (mdot(q, q) - mt * mt), madd(slash(q, gamma), mscale(mt, E)))


def born_ordered(ev, st, gamma=None, eye=None):
    """Tree amplitude B = -i (i B) in ordered basis (T^aT^b, T^bT^a, delta)."""
    I = mp.mpc(0, 1)
    G = get_gamma() if gamma is None else gamma
    E = get_eye() if eye is None else eye
    p1, p2, p3, p4, p5 = ev["p"]
    mt = ev["mt"]
    e1, e2 = st["e1"], st["e2"]
    q = vadd(p1, p2)
    s = mdot(q, q)
    mq = vneg(q)

    def tc(at_top):
        out = []
        for sg in range(4):
            if at_top:
                m = mscale(-I, mm(mscale(I, G[sg]), top_prop(vneg(vadd(p4, p5)), mt, G, E)))
            else:
                m = mm(mscale(-I, top_prop(vadd(p3, p5), mt, G, E)), mscale(I, G[sg]))
            out.append(rmc(st["ubar"], m, st["v"]))
        return out

    J = vadd(tc(True), tc(False))
    kmp = vsub(p1, p2)
    pmq = vsub(p2, mq)
    qmk = vsub(mq, p1)
    VJ = mdot(e1, e2) * mdot(kmp, J) + mdot(e2, J) * mdot(pmq, e1) + mdot(e1, J) * mdot(qmk, e2)
    amp = -I * (VJ * (-I / s))
    b = [-I * amp, I * amp, mp.mpc(0)]

    vert = {"g1": mscale(I, slash(e1, G)), "g2": mscale(I, slash(e2, G)), "H": mscale(-I, E)}
    mom_out = {"g1": vneg(p1), "g2": vneg(p2), "H": p5}
    for order in itertools.permutations(["g1", "g2", "H"]):
        m1 = vadd(p3, mom_out[order[0]])
        m2 = vadd(m1, mom_out[order[1]])
        mat = mm(mm(mm(mm(vert[order[0]], top_prop(m1, mt, G, E)), vert[order[1]]), top_prop(m2, mt, G, E)), vert[order[2]])
        amp = -I * rmc(st["ubar"], mat, st["v"])
        b[0 if order.index("g1") < order.index("g2") else 1] += amp
    return b


def colour_project(bra, ket, G=None):
    gram = gram_mpf() if G is None else G
    return sum(mp.conj(bra[i]) * gram[i][j] * ket[j] for i in range(3) for j in range(3))


def gamma1p_series(max_ord):
    """Taylor series of Gamma(1 + eps) through eps^max_ord."""
    c = [mp.mpf(0)] * (max_ord + 1)
    if max_ord >= 1:
        c[1] = -mp.euler
    for k in range(2, max_ord + 1):
        c[k] = ((-1) ** k) * mp.zeta(k) / k
    res = [mp.mpf(0)] * (max_ord + 1)
    res[0] = mp.mpf(1)
    for n in range(1, max_ord + 1):
        res[n] = sum(k * c[k] * res[n - k] for k in range(1, n + 1)) / n
    return res


def exp_linear_series(alpha, max_ord):
    """Taylor series of exp(alpha * eps) through eps^max_ord."""
    res = [mp.mpf(0)] * (max_ord + 1)
    res[0] = mp.mpf(1)
    for k in range(1, max_ord + 1):
        res[k] = res[k - 1] * alpha / k
    return res


def series_mul(a, b, max_ord):
    out = [mp.mpc(0)] * (max_ord + 1)
    for i in range(min(len(a), max_ord + 1)):
        for j in range(min(len(b), max_ord + 1 - i)):
            out[i + j] += a[i] * b[j]
    return out


def transport_series(series_raw_mt, min_ord, mt2, mu2, measure="raw"):
    """Transport a Laurent series (indexed from min_ord) from (mu=mt, raw) to (mu, measure).

    Two-loop transport factor:
      t(eps) = (mu^2 / mt^2)^(2 eps) * [exp(2 gamma_E eps) if measure == 'exp' else 1]
    """
    n_terms = len(series_raw_mt)
    alpha = 2 * mp.log(mu2 / mt2)
    if measure == "exp":
        alpha += 2 * mp.euler
    elif measure != "raw":
        raise ValueError(f"unknown measure: {measure}")
    t = exp_linear_series(alpha, n_terms - 1)
    return series_mul(series_raw_mt, t, n_terms - 1)


def transport_error(err_raw_mt, mt2, mu2, measure="raw"):
    """Linear non-negative error propagation through t(eps): u_k = sum_j |t_j| u_{k-j}."""
    n_terms = len(err_raw_mt)
    alpha = 2 * mp.log(mu2 / mt2)
    if measure == "exp":
        alpha += 2 * mp.euler
    elif measure != "raw":
        raise ValueError(f"unknown measure: {measure}")
    t = exp_linear_series(alpha, n_terms - 1)
    out = [mp.mpf(0)] * n_terms
    for k in range(n_terms):
        out[k] = sum(abs(t[j]) * err_raw_mt[k - j] for j in range(k + 1))
    return out


def load_v2_v3_routes():
    """Independently verify and classify all 16 V2 and V3 routes from the pinned native census."""
    raw = gzip.decompress(CENSUS_PATH.read_bytes())
    sha = hashlib.sha256(raw).hexdigest()
    if sha != CENSUS_RAW_SHA256:
        raise ValueError(f"census sha256 mismatch: {sha}")
    cen = json.loads(raw)
    target_names = {
        "D2835", "D2845", "D2870", "D2878", "D3099", "D3109", "D3134", "D3142",
        "D3387", "D3403", "D3417", "D3422", "D3441", "D3444", "D3464", "D3468",
    }
    routes = {}
    for r in cen["routes"]:
        if r["name"] not in target_names:
            continue
        ext_v = dict(zip(("g1", "g2", "t", "tbar", "H"), r["external_vertices"]))
        closed_ferm = [f for f in r["fermions"] if not f["external"]]
        assert len(closed_ferm) == 1
        top_eids = set(closed_ferm[0]["edges"])
        top_verts = {e[k] for e in r["edges"] if e["edge"] in top_eids for k in ("source", "target")}
        closed_beam = "g1" if ext_v["g1"] in top_verts else "g2"
        open_beam = "g2" if closed_beam == "g1" else "g1"
        assert ext_v["H"] in top_verts
        gv = [int(v) for v, vt in r["vertices"].items() if vt == "V_36"][0]
        # Determine whether gv is attached to open_beam (V2) or closed_gluon (V3)
        if ext_v[open_beam] == gv:
            vtype = "V2"
        else:
            vtype = "V3"
        # Determine which external top (t or tbar) is inside the non-Abelian vertex loop!
        # Vertex loop edges are the 2 gluons incident to gv (with loop2 != 0) + 1 open top propagator (with loop2 != 0)
        # Check which of ext_v['t'], ext_v['tbar'] has an incident edge with loop2 (coeff[1]) != 0
        t_in_vloop = any(e["coeff"][1] != 0 and ext_v["t"] in (e["source"], e["target"]) for e in r["edges"])
        tbar_in_vloop = any(e["coeff"][1] != 0 and ext_v["tbar"] in (e["source"], e["target"]) for e in r["edges"])
        assert t_in_vloop ^ tbar_in_vloop
        vertex_on = "t" if t_in_vloop else "tbar"
        # Orientation of closed top loop: does edge from H go to closed_beam or to tree_gluon?
        h_v = ext_v["H"]
        gb_v = ext_v[closed_beam]
        h_out = [e for e in r["edges"] if e["edge"] in top_eids and e["source"] == h_v][0]
        closed_orient = "H_to_g" if h_out["target"] == gb_v else "H_to_R"
        routes[r["name"]] = {
            "name": r["name"],
            "id": r["id"],
            "vertex_type": vtype,
            "closed_beam": closed_beam,
            "open_beam": open_beam,
            "vertex_on": vertex_on,
            "closed_orient": closed_orient,
            "weight": r["weight"],
            "AutG": int(r["weight"].split("AutG(")[1].rstrip(")")),
            "closed_top_fermion_loop_sign": -1 if "InternalFermionLoopSign(-1)" in r["weight"] else 1,
        }
    assert len(routes) == 16
    return routes
