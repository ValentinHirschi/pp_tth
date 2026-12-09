"""Symbolic row and factor checks, modular pole witnesses and a simultaneous seven-variable line."""

import random
from itertools import combinations

import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import (
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

import cert
import factors
import vfield
from evalobj import eps_factor
from shared import CORNERS, ROOT_ROW, ROWS, VARS, read_json, structure_path

# isort: split
from sector126_pinned import load as pinned_basis


def literal_rows(mask):
    pinned = pinned_basis()
    h, *x = sp.symbols("h s t13 t14 t23 t24")
    symbols = dict(zip(VARS, x))
    chart = vfield.apply_chart(vfield.PAPER_CHART_AFFINE, [h, *x], scalar=sp.Rational)
    env = dict(chart, ep=sp.Symbol("eps"))
    env.update({str(z): z for z in sp.symbols("z1:12")})
    env.update({n: sp.Symbol(n) for n in pinned["roots"]})

    def expand(raw):
        return sp.expand(
            parse_expr(
                raw.replace("^", "**"),
                local_dict=env,
                transformations=standard_transformations + (implicit_multiplication_application,),
            )
        )

    env["Mu11"] = expand(pinned["mu11"])
    spectator = {h, *(symbols[n] for n in factors.POLY_VARS[mask])}
    rows = {}
    for row in ROWS[mask]:
        free = expand(pinned["rows"][str(row)]["insertion"]).free_symbols
        if free & spectator:
            raise ValueError(f"spectator kinematics in T1 row {row}")
        rows[str(row)] = sorted(map(str, free.intersection({h, *x, env["ep"]})))
    root = ROOT_ROW[mask][1]
    lam = next(poly for name, (poly, _) in factors.KIN[mask].items() if name.startswith("lam="))
    rad = expand(pinned["roots"][root])
    if sp.expand(rad - factors.ev(lam, x)) != 0:
        raise ValueError(f"symbolic T1 radicand differs from the denominator polynomial for {mask}")
    return {"rows_kinematic_and_epsilon_symbols": rows, "root": root, "radicand": str(rad)}


def corner_coefficients(obj):
    a, b = ("t14", "t24") if obj.mask == 94 else ("t13", "t23")
    row = 49 if obj.mask == 94 else 51
    first, second = CORNERS[obj.mask]
    expected = {
        (first, row): (1, {"eps:0+1e": 4, "s+t24-1" if obj.mask == 94 else "1-t23": 1}),
        (second, row + 1): (-1, {"eps:0+1e": 3, "s": 1, "1-" + (b if obj.mask == 94 else a): 1}),
    }
    found = {e.key: e for e in obj.entries if e.key[0] in (first, second)}
    if found.keys() != expected.keys():
        raise ValueError("a previous corner maps onto a different T1 row")
    for key, (sign, den) in expected.items():
        e = found[key]
        if e.factors != den or e.scale != 1 or list(e.coefficients) != [sign] or np.any(e.powers):
            raise ValueError("symbolic corner differs from the pinned literal T1 normalization")
    return sorted(key[1] for key in found)


def pole_witnesses(obj):
    """One nonzero numerator residue on f=0 proves f does not divide that integer polynomial."""
    p = 2147483353
    xs = sp.symbols("s t13 t14 t23 t24")
    kin = {name: {tuple(m): c for m, c in terms} for name, terms in obj.kin.items()}
    exprs = {name: sp.Poly(factors.ev(poly, xs), *xs, domain=sp.ZZ) for name, poly in kin.items()}
    if any(not f.is_irreducible or f.content() != 1 for f in exprs.values()):
        raise ValueError("kinematic denominator factor is reducible or not primitive")
    if any(a.gcd(b).total_degree() for a, b in combinations(exprs.values(), 2)):
        raise ValueError("kinematic factors share a divisor")
    rng = random.Random(33123 + obj.mask)
    result = {}
    for name in sorted({f for e in obj.entries for f in e.factors}):
        needed = {e.key for e in obj.entries if e.factors.get(name, 0)}
        count = len(needed)
        for attempt in range(1, 6):
            x = [rng.randrange(2, p) for _ in xs]
            h, eps = rng.randrange(2, p), rng.randrange(2, p)
            if name.startswith("eps:"):
                a, b = eps_factor(name)
                eps = -a * pow(b, -1, p) % p
            else:
                axis = next(i for i, s in enumerate(xs) if exprs[name].degree(s) == 1)
                x[axis] = 0
                const = factors.ev(kin[name], x, p)
                x[axis] = 1
                slope = (factors.ev(kin[name], x, p) - const) % p
                if not slope:
                    continue
                x[axis] = -const * pow(slope, -1, p) % p
                if factors.ev(kin[name], x, p) or any(
                    not factors.ev(f, x, p) for n, f in kin.items() if n != name
                ):
                    continue
            num, _, _ = obj.numerators_mod(eps, x, p, h)
            needed = {key for key in needed if not num[key]}
            if not needed:
                result[name] = {"entries": count, "attempts": attempt}
                break
        if needed:
            raise ValueError(f"missing exact nondivisibility witness for {len(needed)} numerators on {name}")
    return {
        "prime": p,
        "witnesses_by_factor": result,
        "primitive_pairwise_coprime_kinematic_factors": len(kin),
    }


def seven_variable_line(mask, fixed):
    p, n, nfit = 2147483353, 200, 192
    rng = random.Random(90909 + mask)
    draw = lambda: rng.randrange(2, p - 1)
    x0 = [draw() for _ in VARS]
    e0, h0 = draw(), draw()
    dx = [draw() for _ in VARS]
    de, dh = draw(), draw()
    t = np.array([draw() for _ in range(n)], dtype=np.int64)
    X = (np.array(x0) + t[:, None] * np.array(dx)) % p
    E, H = (e0 + t * de) % p, (h0 + t * dh) % p
    rows, words, vals, good, _, _ = vfield.batch(mask, X, E, p, fixed=fixed, Hs=H)
    if not good.all():
        raise ValueError("singular seven-variable line")
    structure = read_json(structure_path(mask))
    max_powers = dict(structure["kin_lcm"])
    max_powers.update({f"eps:{a}+{b}e": power for (a, b), power in structure["eps_lcm"]})
    degree, D = {}, np.ones(n, dtype=np.int64)
    for name, power in max_powers.items():
        if name.startswith("eps:"):
            a, b = eps_factor(name)
            fvals = (a + b * E) % p
        else:
            fvals = factors.ev_np(factors.KIN[mask][name][0], X, p)
        # Interpolate each factor on this line to account for its actual degree.
        fco = cert.newton_np(t[:5], fvals[:5].reshape(1, 5), p)[0]
        degree[name] = int(np.flatnonzero(fco)[-1])
        for _ in range(power):
            D = (D * fvals) % p
    full = (vals.reshape(len(words) * len(rows), n) * D) % p
    co = cert.newton_np(t[:nfit], full[:, :nfit], p)
    if any(not np.array_equal(cert.horner_np(co, int(t[i]), p), full[:, i]) for i in range(nfit, n)):
        raise ValueError("seven-variable LCM failed a holdout point")
    deg_lcm = sum(max_powers[f] * d for f, d in degree.items())
    observed = {(tuple(w), r): (ex, d) for w, r, ex, d in structure["entries"]}
    used = set()
    excess = []
    max_num = 0
    for i, (w, r) in enumerate((w, r) for w in words for r in rows):
        nz = np.flatnonzero(co[i])
        if not len(nz):
            continue
        used.add((w, r))
        ex, d = observed[(w, r)]
        ndeg = int(nz[-1]) - deg_lcm + sum(k * degree[f] for f, k in ex.items())
        max_num = max(max_num, ndeg)
        if ndeg > d["joint1"] + d["h"]:
            raise ValueError("seven-variable numerator exceeds measured joint and h bounds")
        if ndeg > d["joint1"]:
            excess.append(
                {"word": list(w), "row": r, "fixed_h_degree": d["joint1"], "seven_variable_degree": ndeg}
            )
    if used != set(observed):
        raise ValueError("seven-variable line changed observed support")
    return {
        "prime": p,
        "seed": 90909 + mask,
        "points": n,
        "fit": nfit,
        "holdouts": n - nfit,
        "cleared": len(used),
        "lcm_degree": deg_lcm,
        "max_entry_numerator_degree": max_num,
        "exceeds_fixed_h_degree": excess,
    }
