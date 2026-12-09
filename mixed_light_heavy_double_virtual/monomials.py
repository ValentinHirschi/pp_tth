#!/usr/bin/env python3
"""Side-by-side table of the three quadratic-in-closed-flavour monomials (HV).

    D = n_l^2 D[ll] + n_l n_h D[lh] + n_h^2 D[hh] + (terms with fewer closed loops)

D[ll]: light_squared_double_virtual release; D[lh]: this directory;
D[hh]: double_heavy_double_virtual release.  The weighted sum with physical
multipliers 25, 5, 1 is printed as "closed-flavour quadratic part".  It is NOT
the full n_l term and NOT the full n_l = 5 double virtual: n_l^0 n_h^0, n_l^1
(single closed loop) and n_h^1 contributions are excluded.

    python -B mixed_light_heavy_double_virtual/monomials.py [--out FILE]
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mixed  # noqa: E402

POW = (-4, -3, -2, -1, 0)
EV = {"archived": "archived_500gev", "authors": "authors_1tev"}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "fixtures", "monomials.json"))
    ap.add_argument("--results", default=os.path.join(HERE, "fixtures", "results.json"))
    a = ap.parse_args(argv)
    ls = {(r["event"], r["channel"], r["scheme"]): r for r in mixed.load("light_squared_summary")["rows"]}
    dh = mixed.load("heavy_totals")["events"]
    with open(a.results) as fh:
        lh = json.load(fh)["results"]
    rows = []
    for ev in ("archived", "authors"):
        for ch in ("qqbar", "gg"):
            for scheme in ("bare", "renormalized", "hard"):
                ll = ls[(EV[ev], ch, scheme)]["double_virtual_hv"][:5]  # powers -4..0
                # n_h^2: minimal IR subtraction is zero for this monomial (release statement), hard = UV
                hsch = "bare" if scheme == "bare" else "uv_renormalized"
                s = dh[ev][ch]["spin_colour_sum"][hsch]["sum"]
                hh = [s[str(p)][0] if str(p) in s else 0.0 for p in POW]
                mx = [lh[f"{ev}/{ch}"]["schemes"][scheme]["total"][str(p)][0] for p in POW]
                quad = [25 * x + 5 * y + z for x, y, z in zip(ll, mx, hh)]
                # The three coefficients share scalar inputs. Sum weighted absolute
                # envelopes; a covariance matrix is unavailable. Heavy input
                # envelopes cover the finite coefficient only.
                ll_error = ls[(EV[ev], ch, scheme)]["double_virtual_hv_abs_error"][4]
                mx_error = lh[f"{ev}/{ch}"]["schemes"][scheme]["total_conditional_abs_error"]["0"]
                heavy_model = "scalar_quadrature" if ch == "qqbar" else "combined_model"
                hh_error = dh[ev][ch]["conditional_finite_errors"][heavy_model][hsch]["sum"]
                rounding = (
                    mixed.errors.copy_roundoff(25 * ll[4])
                    + mixed.errors.copy_roundoff(5 * mx[4])
                    + mixed.errors.copy_roundoff(25 * ll[4] + 5 * mx[4])
                    + mixed.errors.copy_roundoff(quad[4])
                )
                rows.append(
                    {
                        "event": ev,
                        "channel": ch,
                        "scheme": scheme,
                        "powers": list(POW),
                        "per_unit": {"nl2": ll, "nlnh": mx, "nh2": hh},
                        "physical_multipliers": {"nl2": 25, "nlnh": 5, "nh2": 1},
                        "closed_flavour_quadratic_part_nl5_nh1": quad,
                        "finite_conditional_abs_error": {
                            "nl2": ll_error,
                            "nlnh": mx_error,
                            "nh2": hh_error,
                            "weighted_arithmetic_ulp": rounding,
                            "weighted_sum": 25 * ll_error + 5 * mx_error + hh_error + rounding,
                        },
                    }
                )
    out = {
        "schema": "pp_tth.closed_flavour_quadratic_monomials/1",
        "units": "native GeV^-2, HV, unit couplings, unaveraged; x (16 pi^2)^2 for (alpha_s/4pi)^2",
        "caveat": "quadratic-in-closed-flavour monomials only; not the full n_l term and not the full n_l=5 double virtual",
        "sources": {
            "nl2": mixed.INPUTS["light_squared_summary"],
            "nlnh": "mixed_light_heavy_double_virtual/fixtures/results.json",
            "nh2": mixed.INPUTS["heavy_totals"],
        },
        "rows": rows,
    }
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    for r in rows:
        if r["scheme"] == "bare":
            continue
        u = r["per_unit"]
        print(
            f"{r['event']:8s} {r['channel']:5s} {r['scheme']:12s} eps^0: nl2 {u['nl2'][4]:+.9e}  nlnh {u['nlnh'][4]:+.9e}  nh2 {u['nh2'][4]:+.9e}  "
            f"25/5/1 sum {r['closed_flavour_quadratic_part_nl5_nh1'][4]:+.9e}"
        )


if __name__ == "__main__":
    main()
