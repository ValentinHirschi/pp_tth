"""Independent per-diagram eps^-1 / eps^0 check of the eleven open-top currents projected on the
q qbar octet current: COLLIER 1.2.9 tensor reduction with the independently reviewed D-dimensional
numerator algebra and HV rational terms (benchmarks/gg-factorized-top-current/collier_currents.py,
unchanged), Dirac-representation spinors and the independent q qbar Born of review_dirac.py.
  python -B collier_qq.py LIBWRAP.so RUN_ARCHIVED.json.gz [RUN_AUTHORS.json.gz] OUT.json
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "benchmarks" / "gg-factorized-top-current"))
import collier_currents as cll  # noqa: E402
import review_dirac as d  # noqa: E402
from inventory import read  # noqa: E402


def project(point, mu2):
    p1, p2, p3, p4, p5 = map(np.asarray, point["momenta_GeV"])
    mt = point["mt_GeV"]
    q = p1 + p2
    s = float(d.mdot(q, q))
    J = cll.build_all11_collier(p3, p4, p5, mt, mu2)
    out = {w: {-1: 0j, 0: 0j} for w in J}
    born = 0.0
    for h1, h2, h3, h4 in itertools.product((-1, 1), repeat=4):
        A0, Q = d.born_qq_scalar(p1, p2, p3, p4, p5, mt, h1, h2, h3, h4)
        born += 2 * abs(A0) ** 2
        ub, v = d.dbar(d.u_dirac(p3, mt, h3)), d.v_dirac(p4, mt, h4)
        for w, Jw in J.items():
            for k in (-1, 0):
                jl = np.einsum("i,mij,j->m", ub, Jw[k], v)
                A1 = -1j * (-1j / s) * np.dot(Q, jl)
                out[w][k] += 2 * np.conj(A0) * A1
    return born, out


def compare(run, mu2_key, born, coll):
    sc = read(run)["scales"][mu2_key]
    rows, worst = {}, {"-1": 0.0, "0": 0.0}
    tot_n, tot_c = {-1: 0j, 0: 0j}, {-1: 0j, 0: 0j}
    for w, v in coll.items():
        cr = sc["one_loop_current_per_word"][w]["complex_raw"]
        row = {}
        for k in (-1, 0):
            n = complex(*cr[k + 4])
            # collier_currents.contract_k_poly_with_collier already applies the loop factor i/(16 pi^2)
            c = v[k]
            tot_n[k] += n; tot_c[k] += c
            row[str(k)] = {"native": [n.real, n.imag], "collier": [c.real, c.imag], "abs_diff": abs(n - c),
                           "rel_diff": abs(n - c) / max(abs(c), 1e-300)}
            worst[str(k)] = max(worst[str(k)], abs(n - c) / max(abs(c), 1e-300))
        rows[w] = row
    tot = {str(k): {"native": [tot_n[k].real, tot_n[k].imag], "collier": [tot_c[k].real, tot_c[k].imag],
                    "rel_diff": abs(tot_n[k] - tot_c[k]) / abs(tot_c[k])} for k in (-1, 0)}
    return {"born_dirac": born, "born_native": sc["born_colour_summed"], "per_word": rows, "sum11": tot,
            "max_rel_per_word": worst}


def main(lib, *args):
    *runs, out = args
    cll.initialize(Path(lib).resolve())
    cll.verify_collier_conventions()
    res = {}
    for run in runs:
        doc = read(run)
        pt = doc["event"]
        key = next(k for k in doc["scales"] if abs(float(k) - pt["mt_GeV"] ** 2) < 1e-6 * pt["mt_GeV"] ** 2)
        born, coll = project(pt, pt["mt_GeV"] ** 2)
        res[pt["name"]] = compare(run, key, born, coll)
        print(pt["name"], json.dumps(res[pt["name"]]["max_rel_per_word"]), json.dumps({k: v["rel_diff"] for k, v in res[pt["name"]]["sum11"].items()}),
              res[pt["name"]]["born_dirac"], res[pt["name"]]["born_native"])
    Path(out).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
