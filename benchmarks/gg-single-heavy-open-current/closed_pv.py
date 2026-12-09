"""Equal-mass closed vertex on its timelike cut using one-dimensional scalar masters."""

import argparse
import gzip
import json
import time
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent


def series_product(a, b):
    return {k: sum(v * b.get(k - i, 0) for i, v in a.items()) for k in range(-1, 3)}


def evaluate(s, m, mu2, sign=1):
    """Bare P,T,W in units containing T_F/(16π²), including the physical −i0."""
    with mp.workdps(35):
        x = mp.mpf(s) / mp.mpf(m) ** 2
        if x <= 4:
            raise ValueError("this chart uses s > 4 m_t²")
        beta = mp.sqrt(1 - 4 / x)
        tm, tp = (1 - beta) / 2, (1 + beta) / 2

        def minus_log(t):
            # Use log1p at zero, and the factored quadratic at the cut.
            if t == 0:
                return mp.mpf(0)
            if t < tm / 2:
                return -mp.log1p(-x * t * (1 - t))
            return -mp.log(x * abs((tm - t) * (tp - t))) + (
                mp.j * sign * mp.pi if t > tm else 0
            )

        limits = [0, tm, mp.mpf(".5")]
        regular = [1] + [
            2 * mp.quad(lambda t, k=k: minus_log(t) ** k, limits) / mp.factorial(k)
            for k in range(1, 4)
        ]
        radial = [
            2
            * mp.quad(
                lambda t, k=k: (
                    minus_log(t) ** k / (x * t * (1 - t)) if t else int(k == 1)
                ),
                limits,
            )
            / mp.factorial(k)
            for k in range(1, 4)
        ]
        gamma_scale = mp.taylor(
            lambda e: mp.gamma(1 + e) * (mp.mpf(mu2) / mp.mpf(m) ** 2) ** e, 0, 3
        )
        A = {k: sum(gamma_scale[: k + 2]) for k in range(-1, 3)}
        B = {
            k: sum(gamma_scale[j] * regular[k + 1 - j] for j in range(k + 2))
            for k in range(-1, 3)
        }
        C = {
            k: -sum(gamma_scale[j] * radial[k - j] for j in range(k + 1)) / 2
            for k in range(3)
        }
        argument = mp.log((1 - beta) / (1 + beta)) + mp.j * sign * mp.pi
        if abs(C[0] - argument**2 / (2 * x)) > mp.mpf("1e-23"):
            raise ValueError("triangle cut or threshold split")

        def coefficients(key, D):
            if key == "B":
                return (
                    4 * (D - 2) / (x * (D - 1)),
                    -2 * ((D - 2) * x + 4) / (x * (D - 1)),
                    0,
                )
            if key == "T":
                return (
                    8 * (D - 2) / (x * (D - 1)),
                    2 * (D**2 * x - 3 * D * x - 8 * D + 16) / (x * (D - 2) * (D - 1)),
                    -8 / (D - 2),
                )
            return (
                12 * (D - 2) / (x * (D - 1)),
                2 * ((D - 4) * x - 12 * (D - 2)) / (x * (D - 2) * (D - 1)),
                -8 / (D - 2),
            )

        result = {}
        for key in ("B", "T", "sum"):
            pieces = [
                series_product(
                    dict(
                        enumerate(
                            mp.taylor(
                                lambda e, j=j, key=key: coefficients(key, 4 - 2 * e)[j],
                                0,
                                3,
                            )
                        )
                    ),
                    master,
                )
                for j, master in enumerate((A, B, C))
            ]
            result[key] = {
                k: complex(sum(v[k] for v in pieces) / (32 * mp.pi**2))
                for k in range(-1, 3)
            }
        if abs(result["sum"][-1]) > 1e-30 or any(
            abs(result["sum"][k] - result["B"][k] - result["T"][k]) > 1e-15
            for k in range(-1, 3)
        ):
            raise ValueError("closed UV cancellation or P+T identity")
        return result


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--out", type=Path, required=True)
    a = args.parse_args()
    with gzip.open(HERE / "fixtures/closed-analytic.json.gz", "rt") as source:
        direct = json.load(source)
    out = {}
    wall, cpu = time.perf_counter(), time.process_time()
    for key, event in direct.items():
        s, m, mu2 = (event[n] for n in ("s_GeV2", "mt_GeV", "mu2_GeV2"))
        val = evaluate(s, m, mu2)
        out[key] = {
            k: {str(n): [z.real, z.imag] for n, z in ser.items()}
            for k, ser in val.items()
        }
        for name, cmp in (
            ("B", "B"),
            ("T", "T(g1 G g2)"),
            ("T", "T(g1 g2 G)"),
            ("sum", "sum"),
        ):
            for n, z in val[name].items():
                if abs(z - complex(*event["factors"][cmp][str(n)])) > 3e-13:
                    raise ValueError(
                        f"{key} {name} epsilon^{n} direct Dirac/parameter comparison"
                    )
    if a.out.exists():
        raise ValueError("fresh output path required")
    text = (json.dumps(out, separators=(",", ":"), allow_nan=False) + "\n").encode()
    a.out.write_bytes(gzip.compress(text, mtime=0) if a.out.suffix == ".gz" else text)
    print(
        f"Five PV forms on the physical cut through order 2. {time.perf_counter() - wall:.3f} s wall, {time.process_time() - cpu:.3f} s process CPU."
    )
