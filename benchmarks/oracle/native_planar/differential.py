"""Evaluate the first higher-order T1 differential for the three zero jets on the physical sheet."""

import argparse
import functools
import gzip
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "compiled_tth"))
from comparison import gz, mp, paper, real, require

VARS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
TOK = re.compile(r"[A-Za-z][A-Za-z0-9]*|[0-9]+|[-+*/^()\[\]]")


@functools.cache
def argument_code(expr):
    """Translate only the arithmetic, physical invariants and square roots in this pinned ancillary."""
    terms = TOK.findall(expr)
    require("".join(terms) == "".join(expr.split()), "Unexpected auxiliary syntax")
    out = []
    ended = False
    for t in terms:
        is_factor = t in VARS or t.isdecimal() or t in ("(", "Sqrt")
        if ended and is_factor:
            out.append("*")
        if t in VARS:
            out.append(t)
        elif t.isdecimal():
            out.append(f"n({t})")
        elif t == "Sqrt":
            out.append("sqrt")
        elif t in ("[", "]", "^"):
            out.append({"[": "(", "]": ")", "^": "**"}[t])
        else:
            require(t in "-+*/()", "Unexpected term in log argument")
            out.append(t)
        ended = t in VARS or t.isdecimal() or t in (")", "]")
    return compile("".join(out), "<published-log-argument>", "eval")


def derivative(letters, coordinate, chart):
    env = dict(zip(VARS, map(real, chart), strict=True))
    env.update({"sqrt": mp.sqrt, "n": mp.mpf})
    x = env[coordinate]
    dlog = {}
    check = {}
    for name, expr in letters.items():
        code = argument_code(expr)

        def along(t):
            return eval(code, {"__builtins__": {}}, env | {coordinate: x + t})

        base = along(0)
        require(abs(base) > mp.mpf("1e-35"), "Singular logarithmic letter")
        dlog[name] = mp.diff(along, 0) / base
        # Independent centered approximation directly on the letter avoids branch jumps in Log.
        h = mp.mpf("1e-16")
        check[name] = (along(h) - along(-h)) / (2 * h * base)
    return dlog, check


def pair(x):
    return [mp.nstr(x.real, 15), mp.nstr(x.imag, 15)]


def evaluate(equations, runs, event="archived"):
    primary = runs[f"{event}/T1_E_s0via1.json"]
    secondary = runs[f"{event}/T1_E_s4.json"]
    chart = primary["chart_v12_v23_v34_v45_v15_mt2_q2"]
    require(all(s == "Principal" for _, s in primary["destination_root_sheets"]), "Wrong auxiliary root sheet")
    output = {}
    for coordinate in ("v12", "v23"):
        analytic, centered = derivative(equations["auxiliary_log_arguments"], coordinate, chart)
        deltas = []
        components = {}
        for row, entries in equations["auxiliary_log_matrix_rows"].items():
            require(not (set(entries) & {"64", "65"}), "A rotated auxiliary value would be required")
            coefs = {int(j): paper.expression(expr, analytic) for j, expr in entries.items()}
            coarse = {int(j): paper.expression(expr, centered) for j, expr in entries.items()}

            def contract(run, c, weight):
                return sum(z * mp.mpc(run["masters"][j-1]["coefficients"][weight]["re"],
                                      run["masters"][j-1]["coefficients"][weight]["im"]) for j, z in c.items())

            fifth = contract(primary, coefs, 4)
            alt = contract(secondary, coefs, 4)
            fd = contract(primary, coarse, 4)
            lower = max(abs(contract(primary, coefs, k)) for k in range(4))
            model = sum(abs(c) * mp.mpf(primary["masters"][j-1]["coefficients"][4]["abs_error"]) for j, c in coefs.items())
            require(lower < mp.mpf("1e-23") and abs(fifth - fd) < mp.mpf("1e-22") and abs(fifth - alt) < mp.mpf("1e-22"),
                    "The derivative fails a lower-weight, step-size or alternative-route control")
            require(abs(fifth) > mp.mpf("1e-5") and all(abs(fifth - v) > mp.mpf("1e-5") for v in deltas),
                    "The tested derivatives do not distinguish all three T1 rows")
            deltas.append(fifth)
            components[row] = {
                "d_weight5": pair(fifth), "abs_centered_step_difference": mp.nstr(abs(fifth-fd), 4),
                "abs_alt_s4_difference": mp.nstr(abs(fifth-alt), 4),
                "max_abs_d_weights_1_to_4": mp.nstr(lower, 4),
                "sum_abs_coefficient_times_native_input_estimate": mp.nstr(model, 4),
                "auxiliary_nonzero_columns": len(coefs),
                "canonical_nonzero_one_form_column_pairs": len(equations["canonical_M_alpha_one_form_column_coefficient"][row]),
            }
        output[coordinate] = components
    return output


def main():
    import tarfile

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--event", default="archived", choices=["archived", "fresh", "paper1"])
    args = p.parse_args()
    with tarfile.open(HERE / "native-routes.tar.gz") as tar:
        runs = {m.name: json.load(tar.extractfile(m)) for m in tar if m.name.startswith(args.event + "/T1_E_s")}
    print(json.dumps(evaluate(gz(HERE / "weight-five-equations.json.gz"), runs, args.event), indent=2))


if __name__ == "__main__":
    main()
