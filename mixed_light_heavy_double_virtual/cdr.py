"""External-spin sums for the mixed coefficient, in D=4-2 epsilon."""

from arithmetic import ordered_sum

from itertools import product
from errors import copy_roundoff
from math import log


def dot(p, q):
    return p[0] * q[0] - ordered_sum(a * b for a, b in zip(p[1:], q[1:], strict=True))


def trace(word):
    """Tr(slash(a) ... slash(b)), with Tr(1)=4 and Minkowski metric."""
    if not word:
        return 4.0
    if len(word) % 2:
        return 0.0
    return ordered_sum(
        (-1) ** (j - 1) * dot(word[0], word[j]) * trace(word[1:j] + word[j + 1 :])
        for j in range(1, len(word))
    )


def dot_currents(top, antitop, left, right):
    return ordered_sum(
        t * r * a * l * trace(tw + rw + aw + lw[::-1])
        for (t, tw), (r, rw), (a, aw), (l, lw) in product(top, right, antitop, left)
    )


def quark_overlaps(momenta, mass):
    """Direct extra-direction traces for 2<B|Born, metric, momentum>.

    Each exchanged transverse direction beyond four contributes equally. The
    CDR coefficient is -2 times its trace. All physical momenta have a zero
    component along this direction. The momentum triangle current therefore
    vanishes in it.
    """
    p1, p2, t, tb, k = [tuple(p) + (0.0,) for p in momenta]
    extra = (0.0, 0.0, 0.0, 0.0, 1.0)
    s = 2 * dot(p1, p2)
    pair = 2 * (mass * mass + dot(t, tb))
    # The triangle current uses s/m_t^2 and (t+tbar)^2/m_t^2.
    metric = [(mass / (s * pair), (extra,))]
    dt = 2 * dot(t, k) + dot(k, k)
    db = 2 * dot(tb, k) + dot(k, k)
    a = tuple(x + y for x, y in zip(t, k))
    b = tuple(-x - y for x, y in zip(tb, k))
    born = [
        (1 / (s * dt), (a, extra)),
        (mass / (s * dt), (extra,)),
        (1 / (s * db), (extra, b)),
        (mass / (s * db), (extra,)),
    ]
    top, antitop = [(1.0, (t,)), (mass, ())], [(1.0, (tb,)), (-mass, ())]
    # -2 directions per epsilon, factor 2 for the interference, octet norm 2.
    prefactor = -2 * 2 * 2 * (4 * dot(p1, p2))
    return [prefactor * dot_currents(top, antitop, born, r) for r in (born, metric)] + [0.0]


def gluon_rows(docs, results, event, c_light):
    """CDR through eps^0 from finite one-loop currents and the Born-heavy overlap."""
    native = next(p for p in docs["two_loop_gg"]["points"] if p["point"] == event)
    measure = next(p for p in docs["gg_cdr_commutator"]["events"] if p["event"] == event)

    def z(v):
        return complex(v["re"], v["im"])

    ingredients = native["one_loop_CDR_minus_HV_external_spin_ingredients"]
    terms = {
        "open_H": z(ingredients["open_higgs_heavy"]),
        "symmetric_closed_H": z(ingredients["symmetric_closed_higgs_heavy"]),
        "commutator_closed_H": z(measure["cdr_minus_hv_one_loop_epsilon_one_unit_gs"]),
    }
    extra = ordered_sum(terms.values())
    native_cdr = native["CDR_per_light"]
    xhv = native["per_light"]
    xcdr = native_cdr["spin_sum"]
    event_mu2 = docs["light_500" if event == "archived" else "light_1tev"]["kinematics"]["mu_squared"]
    ell = log(event_mu2 / native["mu_squared_GeV2"])
    ref = results["results"][event + "/gg"]["schemes"]
    checks = {
        "three spin classes reproduce the complete Born-heavy extra overlap": abs(
            extra - z(native_cdr["total_one_loop_heavy_extra_spin"])
        ),
        "Born-heavy eps^1 CDR minus HV equals the three-class overlap": abs(
            z(xcdr["heavy_one_loop_epsilon_one"]) - z(xhv["heavy_one_loop_epsilon_one"]) - extra
        ),
        "commutator at both scales": abs(z(measure["difference_between_mu_mt_and_mu_one_unit_gs"])),
        "uv Born interference finite shift equals c times the Born-heavy extra overlap": abs(
            (z(xcdr["uv_renormalized_finite"]) - z(xhv["uv_renormalized_finite"])) / c_light - extra
        ),
        "hard Born interference has a common finite limit": abs(
            z(xcdr["hard_finite"]) - z(xhv["hard_finite"])
        ),
    }
    # Earlier class releases expose the external-spin shifts separately.
    # The simple bare open-H residue is -c(H_open+L) and the UV symmetric
    # residue is +c H_sym. These routes share native spin tensors with the
    # complete two-loop source and use independently archived projections.
    q = docs["two_loop_qq"]
    symmetric = docs["gg_symmetric_class"]
    k = q["epsilon_powers"].index(0)
    j = symmetric["epsilon_powers"].index(0)
    if event == "archived":
        op = next(p for p in q["points"] if p["point"] == event)
        sy = next(p for p in symmetric["points"] if p["point"] == event)
        open_shift = z(op["gg_open_H_cdr_bare_per_pair"][k]) - z(op["gg_open_H_bare_per_pair"][k])
        sym_shift = z(sy["uv_ren_cdr_per_light"][j]) - z(sy["uv_ren_hv_five"][j]) / 5
    else:
        op = q["independent_published_scalar_bank"]
        sy = symmetric["independent_published_scalar_bank"]
        open_shift = z(op["gg_cdr_bare"][k]) - z(op["gg_open_H_bare"][k])
        sym_shift = z(sy["uv_ren_cdr"][j]) - z(sy["uv_ren_hv"][j])
    checks["open-H extra from its historical bare CDR-HV two-loop projection"] = abs(
        -open_shift / c_light - z(ingredients["light"]) - terms["open_H"]
    )
    checks["symmetric extra from its historical UV CDR-HV two-loop projection"] = abs(
        sym_shift / c_light - terms["symmetric_closed_H"]
    )

    def pair(x):
        return [x.real, x.imag]

    rows = {}
    for scheme, src in (("bare", "bare"), ("renormalized", "uv_renormalized"), ("hard", "hard")):
        t = {p: 0j for p in range(-4, 1)}
        # At the fixed kinematics T_bare is a two-loop bare amplitude. Its
        # finite coefficient contains 2 ell T[-1]. T_UV[0] is scale invariant
        # in this monomial; T_hard[0] has slope -c (2<B|H>)[0].
        t[0] = z(xcdr[src + "_finite"])
        if scheme != "hard":
            t[-1] = z(xcdr[src + "_single"])
        if scheme == "bare":
            t[0] += 2 * ell * t[-1]
        elif scheme == "hard":
            t[0] -= ell * c_light * z(xcdr["heavy_one_loop_finite"])
        x = {int(p): complex(*v) for p, v in ref[scheme]["one_loop_cross_2L_H"].items()}
        if scheme == "renormalized":
            x[0] += c_light * extra
        # Independent use of the physical-helicity result plus the native
        # CDR−HV finite spin shift. The latter is scale independent for T_bare
        # and T_UV since their simple poles are common, and vanishes for T_hard.
        shift = z(xcdr[src + "_finite"]) - z(xhv[src + "_finite"])
        ht = complex(*ref[scheme]["two_loop_2B_M2lh"]["0"])
        checks[scheme + " transported CDR two-loop finite vs native HV plus CDR correction"] = abs(
            t[0] - ht - shift
        )
        rows[scheme] = {
            key: {str(p): pair(vals[p]) for p in t}
            for key, vals in (
                ("two_loop_2B_M2lh", t),
                ("one_loop_cross_2L_H", x),
                ("total", {p: t[p] + x[p] for p in t}),
            )
        }
        source = native_cdr["scalar_absolute_errors"]
        tt = {p: 0.0 for p in t}
        tt[0] = source[src + "_finite"]
        if scheme != "hard":
            tt[-1] = source[src + "_single"]
        if scheme == "bare":
            tt[0] += 2 * abs(ell) * tt[-1]
        if scheme == "hard":
            tt[0] += abs(ell) * source["uv_renormalized_single"]
        # Allow for input conversion, transport arithmetic and the final sum.
        tt[0] += copy_roundoff(z(xcdr[src + "_finite"])) + copy_roundoff(t[0])
        if scheme != "hard":
            tt[-1] += copy_roundoff(t[-1])
        xx = {int(p): v for p, v in ref[scheme]["cross_error"]["conditional_absolute_sum"].items()}
        if scheme == "renormalized":
            # The shift c*extra is also T_CDR,UV[0]-T_HV,UV[0]. Taking the
            # sum of their native scalar envelopes allows arbitrary covariance.
            xx[0] += (
                source["uv_renormalized_finite"]
                + native["per_light_scalar_bounds"]["uv_renormalized_finite"]
                + c_light * measure["cdr_minus_hv_one_loop_epsilon_one_unit_gs_numerator_sensitivity"]
            )
        rows[scheme]["conditional_abs_error"] = {
            "cross": xx,
            "two_loop": tt,
            "sum": {p: xx[p] + tt[p] + copy_roundoff(t[p] + x[p]) for p in xx},
        }
    return {
        "event_mu_squared_GeV2": event_mu2,
        "native_cdr_mu_squared_GeV2": native["mu_squared_GeV2"],
        "heavy_extra_born_times_one_loop": {k: pair(v) for k, v in terms.items()},
        "full_extra": pair(extra),
        "uv_cross_finite_shift": pair(c_light * extra),
        "schemes": rows,
    }, checks
