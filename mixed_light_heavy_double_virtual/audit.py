"""Check the complex cross term and published quadratic table with orthogonal colour norms.

The heavy coefficients for both channels come directly from the double-heavy
export. Gluon production uses the separate mixed-fermion export. Quark
Born-projected and MadLoop controls are evaluated by check.py.
"""

import argparse
import json
import math
from pathlib import Path

import mixed


def components(channel, colours):
    if channel == "qqbar":
        octet, singlet = colours
        return (math.sqrt(2) * octet, 3 * singlet)
    ab, ba, singlet = colours
    sym, anti = (ab + ba) / 2, (ab - ba) / 2
    return (math.sqrt(20 / 3) * sym, math.sqrt(12) * anti, math.sqrt(24) * (singlet + sym / 3))


def product_at(left, right, n):
    """Coefficient of |A|² or its Hermitian polarization at real epsilon."""
    return math.fsum(
        (a.conjugate() * b).real
        for i, ls in left.items()
        for a, b in zip(ls, right.get(n - i, (0j,) * len(ls)), strict=True)
    )


def norm_at(left, right, u, v, n):
    nc = len(next(iter(left.values())))
    zero = (0j,) * nc
    vec = {
        p: tuple(u * x + v * y for x, y in zip(left.get(p, zero), right.get(p, zero), strict=True))
        for p in set(left) | set(right)
    }
    return product_at(vec, vec, n)


def native_heavy(row, channel, scheme):
    if channel == "qqbar":
        return {
            r["power"]: components(channel, (complex(r["re"], r["im"]), 0j))
            for r in row["M1_bare" if scheme == "bare" else "M1_uv"]
        }
    by_col = [{r["power"]: complex(r["re"], r["im"]) for r in v} for v in row["M1_ordered"]]
    return {n: components(channel, [col[n] for col in by_col]) for n in (0, 1)}


def sums(table, key, power):
    return next((complex(v["re"], v["im"]) for v in table[key] if v["power"] == power), 0j)


def signed_mixed_two_loop(docs, event, channel, scheme):
    """Separate input path: 500 GeV gluons are transported from the native mu=m result."""
    if channel == "qqbar":
        data = docs["two_loop_qq"]
        if event == "archived":
            src = next(p for p in data["points"] if p["point"] == event)
            vals = src["qq_bare_per_pair" if scheme == "bare" else "qq_uv_ren_per_pair"]
        else:
            vals = data["independent_published_scalar_bank"]["qq_bare" if scheme == "bare" else "qq_ren"]
        return {n: complex(v["re"], v["im"]) for n, v in zip(data["epsilon_powers"], vals, strict=True)}
    native = next(p for p in docs["two_loop_gg"]["points"] if p["point"] == event)
    src = native["per_light"]
    ell = math.log(
        docs[mixed.EVENTS[event]["light"]]["kinematics"]["mu_squared"] / native["mu_squared_GeV2"]
    )
    prefix = {"renormalized": "uv_renormalized", "bare": "bare", "hard": "hard"}[scheme]

    def value(key):
        return complex(src[key]["re"], src[key]["im"])

    pole = 0j if scheme == "hard" else value(prefix + "_single")
    finite = value(prefix + "_finite")
    if scheme == "bare":
        finite += 2 * ell * pole
    if scheme == "hard":
        finite -= ell * mixed.C_LIGHT * value("heavy_one_loop_finite")
    return {-1: pole, 0: finite}


def evaluate(results, weighted):
    docs = {k: mixed.load(k) for k in mixed.INPUTS}
    keys = {(r["event"], r["channel"], r["scheme"]): r for r in weighted["rows"]}
    if len(keys) != len(weighted["rows"]) or len(keys) != 12:
        raise ValueError("incomplete or duplicate quadratic rows")
    out = {}
    counts = {
        "per_helicity_complex": 0,
        "three_unit_monomials": 0,
        "physical_25_5_1": 0,
        "alternative_flavour_points": 0,
    }
    for event in mixed.EVENTS:
        light = docs[mixed.EVENTS[event]["light"]]
        fixed = mixed.fixed_event(docs, event)
        lsname = "archived_500gev" if event == "archived" else "authors_1tev"
        ls = next(v for v in docs["light_squared"]["events"] if v["event"] == lsname)
        for ch in ("qqbar", "gg"):
            export = light["channels"][ch]
            native = fixed[ch]
            spinrows = {tuple(h["helicity"]): h for h in native["helicities"]}
            for scheme in ("bare", "renormalized", "hard"):
                outkey = "/".join((event, ch, scheme))
                xs = results["results"][event + "/" + ch]["schemes"][scheme]
                xh = {tuple(h): x for h, x in xs["cross_per_helicity_complex_2LH"]}
                if set(xh) != set(spinrows) or len(xh) != 16:
                    raise ValueError("incomplete per-helicity rows")
                row = keys[event, ch, scheme]
                if row["powers"] != list(mixed.POWERS) or row["physical_multipliers"] != {
                    "nl2": 25,
                    "nlnh": 5,
                    "nh2": 1,
                }:
                    raise ValueError("incorrect flavour weights or Laurent order")
                if scheme == "bare" or ch == "gg" and scheme == "hard":
                    lightfield = "light_bare"
                else:
                    lightfield = "light_renormalized"
                hscheme = "bare" if scheme == "bare" else "uv_renormalized"
                hh2 = native["spin_colour_sum"][hscheme]
                ll2 = ls[ch][scheme]["born_two_loop_complex"]["hv"]
                lh2 = signed_mixed_two_loop(docs, event, ch, scheme)
                radii = {
                    "per_helicity_complex": 0.0,
                    "three_unit_monomials": 0.0,
                    "physical_25_5_1": 0.0,
                    "alternative_flavour_points": 0.0,
                }
                for j, n in enumerate(mixed.POWERS):
                    t = [ll2[j]["re"], lh2.get(n, 0j).real, sums(hh2, "interference_2M0M2", n).real]
                    pieces = t.copy()
                    points = {(5, 1): 0.0, (2, 3): 0.0, (-1, 2): 0.0}
                    deltas = []
                    for h in export["helicities"]:
                        spin = tuple(h["helicities"])
                        L = {
                            p: components(ch, [complex(*a) for a in col])
                            for p, col in zip(export["light"]["epsilon_powers"], h[lightfield], strict=True)
                        }
                        H = native_heavy(spinrows[spin], ch, scheme)
                        # Real and imaginary parts from four *real* norms.
                        real = (norm_at(L, H, 1, 1, n) - norm_at(L, H, 1, -1, n)) / 2
                        imag = (norm_at(L, H, 1, -1j, n) - norm_at(L, H, 1, 1j, n)) / 2
                        deltas.append(abs(complex(real, imag) - complex(*xh[spin][str(n)])))
                        counts["per_helicity_complex"] += 1
                        pieces[0] += product_at(L, L, n)
                        pieces[1] += real
                        pieces[2] += product_at(H, H, n)
                        for a, b in points:
                            points[a, b] += norm_at(L, H, a, b, n)
                    radii["per_helicity_complex"] = max(radii["per_helicity_complex"], *deltas)
                    published = [row["per_unit"][k][j] for k in ("nl2", "nlnh", "nh2")]
                    radii["three_unit_monomials"] = max(
                        radii["three_unit_monomials"],
                        *(abs(a - b) for a, b in zip(pieces, published, strict=True)),
                    )
                    counts["three_unit_monomials"] += 3
                    for (a, b), square in points.items():
                        direct = a * a * t[0] + a * b * t[1] + b * b * t[2] + square
                        if (a, b) == (5, 1):
                            target = row["closed_flavour_quadratic_part_nl5_nh1"][j]
                            key = "physical_25_5_1"
                        else:
                            target = a * a * published[0] + a * b * published[1] + b * b * published[2]
                            key = "alternative_flavour_points"
                        radii[key] = max(radii[key], abs(direct - target))
                        counts[key] += 1
                scale = mixed.C_LIGHT**2 * export["born_spin_colour_sum"]
                out[outkey] = {
                    "max_absolute_GeV_minus2": radii,
                    "max_over_c2_sumB": {k: v / scale for k, v in radii.items()},
                }
    passed = all(max(r["max_over_c2_sumB"].values()) < 2e-8 for r in out.values())
    return {
        "schema": "mixed-light-heavy.polarization-check/1",
        "counts": counts,
        "all_pass": passed,
        "tolerance_over_c2_sumB": 2e-8,
        "schemes": out,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    fixtures = Path(__file__).resolve().parent / "fixtures"
    parser.add_argument("--results", type=Path, default=fixtures / "results.json")
    parser.add_argument("--monomials", type=Path, default=fixtures / "monomials.json")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    report = evaluate(json.loads(args.results.read_text()), json.loads(args.monomials.read_text()))
    if args.out:
        args.out.write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    print(
        "Orthogonal-colour polarization and quadratic checks",
        report["counts"],
        "PASS" if report["all_pass"] else "FAIL",
    )
    return 0 if report["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
