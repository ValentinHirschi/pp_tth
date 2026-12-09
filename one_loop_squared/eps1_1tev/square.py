"""|M1|^2 through eps^1 at the authors 1 TeV point from native weights (depth 5) and supplied masters.

Inputs (all pinned in results/inputs.json):
  results/weights/weights_{ch}_L5.json  native IBP master weights c_j^(p)[h][colour] (private exporter, da81c79)
  snapshot-da81c79/one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz   released AMFlow conditioned fit
  snapshot-da81c79/benchmarks/oracle/ordered_elementary_positive.csv   exact tadpole/bubble eps^1..3 ('authors' rows)
  results/elementary.json     tadpole/bubble eps^4 (this campaign, mpmath 40 digits)
  results/masters_eps3.json   independent 3-5-line eps^1..eps^3 (this campaign)
Conventions identical to the released 1 TeV event (raw measure, weights on the binary64 chart of the PhaseSpacePoint,
masters on the exact ancillary chart, baseline mu^2 = m_t^2 = 30625 GeV^2,
physical scale -1/(16 pi^2 m_t) exp(eps(gamma_E + ln mu^2 - 2 ln m_t)), HV helicities, unaveraged sums,
UV counterterms of pp_tth::renormalization at 806e96a with the top decoupled, n_l = 5).
"""
import csv
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
SNAP = paths.ROOT
sys.path.insert(0, str(SNAP / "one_loop_squared"))
import replay_squared as rs  # noqa: E402

EULER = 0.57721566490153286061
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263}
CF, CA, TF = 4 / 3, 3.0, 0.5
LOOP = 1 / (16 * math.pi ** 2)
N_LIGHT = 5
FIRST = -2
LAST = 3
NC = {"qqbar": 2, "gg": 3}


# ------------------------------------------------------------------------------------------- inputs
def load_weights(ch, path=None):
    p = path or CAMP / f"results/weights/weights_{ch}_L5.json"
    d = json.loads(Path(p).read_text())
    W = {}
    for r in d["rows"]:
        v = np.array([[complex(*z) for z in h] for h in r["value"]])
        assert np.all(v[:, NC[ch]:] == 0), "weight outside the channel colour basis"
        W[(r["power"], r["column"])] = v[:, :NC[ch]]
    born = np.array([[complex(*z) for z in h["amplitudes"]] + [0j] * (NC[ch] - len(h["amplitudes"])) for h in d["born"]])
    mins = np.array([[complex(*z) for z in h["internal_mass_insertion"]] + [0j] * (NC[ch] - len(h["amplitudes"]))
                     for h in d["born"]])
    hels = [h["helicities"] for h in d["born"]]
    return d, W, born, mins, hels


def released_masters(ch):
    """Scalar series exactly as the released 1 TeV amplitudes: AMFlow conditioned eps^-2..eps^2 for every master,
    with tadpole/bubble eps^1..eps^3 replaced by the exact elementary table ('authors' rows).
    Returns ({column: {power: (value, abs_error)}}, keys)."""
    fx = json.loads(gzip.decompress((SNAP / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz").read_bytes()))
    elem = {int(r["column"]): r for r in csv.DictReader(open(SNAP / "benchmarks/oracle/ordered_elementary_positive.csv"))
            if r["point"] == "authors" and r["channel"] == ch}
    out, keys = {}, []
    for j, row in enumerate(fx["master_rows"]):
        keys.append(row["key"])
        c = {x["power"]: (complex(float(x["re"]), float(x["im"])), float(x["absolute_error"])) for x in row["coefficients"]}
        out[j] = {p: c[p] for p in range(-2, 3)}
        if len(row["key"]["masses"]) <= 2:
            for p in (1, 2, 3):
                out[j][p] = (complex(float(elem[j][f"raw_p{p}_re"]), float(elem[j][f"raw_p{p}_im"])), float(elem[j][f"err_p{p}"]))
    return out, keys


def amflow_cubic(ch):
    """Released AMFlow eps^3 (gate control only): {column: (value, abs_error)} for 3-5-line masters."""
    fx = json.loads(gzip.decompress((SNAP / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz").read_bytes()))
    out = {}
    for j, row in enumerate(fx["master_rows"]):
        if len(row["key"]["masses"]) >= 3:
            c = next(x for x in row["coefficients"] if x["power"] == 3)
            out[j] = (complex(float(c["re"]), float(c["im"])), float(c["absolute_error"]))
    return out


def add_positive(ch, masters, eps3=None, elementary=None):
    """Add eps^4 tadpole/bubble (exact) and eps^3 3-5-line (independent) cells."""
    el = elementary or json.loads((CAMP / "results/elementary.json").read_text())
    for j, s in el["channels"][ch].items():
        z = s["4"]
        v = complex(*z)
        masters[int(j)][4] = (v, 1e-10 * max(1, abs(v)))   # mpmath-exact; allowance kept at the 500 GeV value
    if eps3 is not None:
        for j, (v, e) in eps3.items():
            masters[int(j)][3] = (v, e)
    return masters


# ------------------------------------------------------------------------------------------- algebra
def scale_series(mt, mu2, K):
    s = [-1 / (16 * math.pi ** 2 * mt)]
    ls = EULER + math.log(mu2) - 2 * math.log(mt)
    for n in range(1, K + 1):
        s.append(s[-1] * ls / n)
    return s


def bare_amplitude(W, masters, mt, mu2=1.0, last=LAST, missing="error"):
    """M[n] (16, NC) for n = FIRST-1 .. last (index n - FIRST + 1)."""
    pmin = min(p for p, _ in W)
    first_out = FIRST + min(pmin, 0)
    sc = scale_series(mt, mu2, last - first_out + 2)
    shape = next(iter(W.values())).shape
    # 1 TeV: accumulate in extended precision (gg cancels by ~1e6 across columns); inputs stay binary64
    M = {n: np.zeros(shape, np.clongdouble) for n in range(first_out, last + 1)}
    for (p, j), w in W.items():
        for k, s in enumerate(sc):
            for n in range(first_out, last + 1):
                q = n - k - p
                if q < FIRST:
                    continue
                if q not in masters[j]:
                    if missing == "error":
                        raise KeyError(f"column {j} eps^{q} needed for M^({n})")
                    continue
                M[n] = M[n] + np.clongdouble(s) * w.astype(np.clongdouble) * np.clongdouble(masters[j][q][0])
    return {n: v.astype(complex) for n, v in M.items()}


def term_sums(W, masters, mt, mu2=1.0, last=LAST):
    """T_n[h, c] = sum |scale_k| |w| |I| (the binary64 weights carry ~u relative error each, abs_term_sum = |w|):
    amplitude roundoff floor 4 u T_n, propagated to S by roundoff_S()."""
    sc = scale_series(mt, mu2, last + 8)
    shape = next(iter(W.values())).shape
    T = {n: np.zeros(shape) for n in range(FIRST, last + 1)}
    for (p, j), w in W.items():
        for k, s in enumerate(sc):
            for n in range(FIRST, last + 1):
                q = n - k - p
                if q >= FIRST and q in masters[j]:
                    T[n] += abs(s) * np.abs(w) * abs(masters[j][q][0])
    return T


def roundoff_S(ch, M, T, n=1, u=2.0 ** -53, safety=4.0):
    """linear bound on S[n] from amplitude roundoff safety*u*T (both factors of each pair)."""
    G = np.abs(rs.gram(ch))
    tot = 0.0
    for i in M:
        if n - i in M and i in T:
            tot += 2 * float(np.einsum("hc,cd,hd->", np.abs(M[n - i]), G, safety * u * T[i]))
    return tot


def on_shell_factor(mt, mu2, K=4):
    l = math.log(mu2) - 2 * math.log(mt)
    c = [0.0, l] + [(-1) ** k * ZETA[k] / k for k in range(2, K + 1)]
    out = [0.0] * (K + 1)
    out[0] = 1.0
    for n in range(1, K + 1):
        out[n] = sum(k * c[k] * out[n - k] for k in range(1, n + 1)) / n
    return out


def uv_counterterms(ch, mt, mu2, n_light=N_LIGHT, K=4):
    """pp_tth::renormalization::UvCounterterms (TopCoupling::Decoupled), extended to eps^(K-1).
    Index i <-> eps^(i-2)."""
    a = on_shell_factor(mt, mu2, K)
    heavy = [(4 / 3) * TF * (a[k] - (a[k] if ch == "gg" else 0.0)) for k in range(K + 1)]
    beta0 = (11 * CA - 4 * TF * n_light) / 3
    coeff = [3.0, 4.0, 8.0, 16.0, 32.0, 64.0]     # (3 - 2 eps)/(1 - 2 eps)
    born = [0.0] * (K + 2)
    mass_ins = [0.0] * (K + 2)
    for k in range(K + 1):
        mass = -CF * sum(coeff[j] * a[k - j] for j in range(k + 1))
        light = -beta0 if k == 0 else 0.0
        born[k + 1] = LOOP * (2 * mass + heavy[k] + light)
        mass_ins[k + 1] = LOOP * mass
    return born, mass_ins


def renormalize(ch, M, born, mins, mt, mu2):
    cb, cm = uv_counterterms(ch, mt, mu2)
    R = {}
    for n, v in M.items():
        i = n - FIRST
        R[n] = v + (born * cb[i] + mins * cm[i] if 0 <= i < len(cb) else 0)
    return R


def square(ch, X, Y=None, n=0):
    """sum_h sum_{i+j=n} X_i^dag G Y_j (complex), X/Y dict power -> (16, NC)."""
    G = rs.gram(ch)
    Y = X if Y is None else Y
    tot = 0j
    for i in X:
        j = n - i
        if j in Y:
            tot += np.einsum("hc,cd,hd->", np.conj(X[i]), G, Y[j])
    return tot


def fixture(ch):
    d = json.loads((SNAP / "one_loop_squared/fixtures/squared_amplitudes_1tev.json").read_text())
    c = d["channels"][ch]
    out = {}
    for s in ("bare", "renormalized"):
        out[s] = {p: np.array([[complex(*z) for z in h[s][k]] for h in c["helicities"]])
                  for k, p in enumerate(c["epsilon_powers"])}
    for s in ("light_bare", "light_renormalized"):
        out[s] = {p: np.array([[complex(*z) for z in h[s][k]] for h in c["helicities"]])
                  for k, p in enumerate(c["light"]["epsilon_powers"])}
    out["born"] = np.array([[complex(*z) for z in h["born"]] for h in c["helicities"]])
    out["hel"] = [h["helicities"] for h in c["helicities"]]
    out["doc"] = d
    return out
