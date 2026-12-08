"""Closed-form test of ordinary T2 reductions of one-scale e9-cancelled D0409 words.

After the massless light bubble e10,e11 is integrated, a scalar word in the two one-scale
T2 sectors is a single one-loop integral with a non-integer power of X=k^2:

  S50: e7=(k+p1+p2)^2, Q^2=s, massless   G(nu, a) = G(D/2-nu)G(D/2-a)G(nu+a-D/2)
                                                    / [G(nu)G(a)G(D-nu-a)] (-s)^(D/2-nu-a)
  S56: e6=(k+pt)^2-1, pt^2=1, on-shell   V(nu, b) = G(nu+b-D/2)G(D-2nu-b)/[G(b)G(D-nu-b)]

with nu = eps + c - n for c inner dots and X^n in the numerator, and
B_{1+c,1}(X) = X^(-c) B_{11}(X) prod_{j<c} (2eps+j-1)/(j+1). The ordinary reduction
coefficient on the undotted corner must equal the exact ratio of the formulas. A control
lane uses a wrong inner-bubble exponent nu = 2 eps + c - n in both sectors and, in addition,
the massless formula in the on-shell sector.

Usage: python -B verify_d0409_next_one_scale.py union-source.json d0409_deep work-dir
       [--plan existing-plan.json]
"""

import argparse
import json
import subprocess
import time
from fractions import Fraction
from pathlib import Path

PRIMES = [(1400000023, "7/29"), (1600000009, "-5/19")]
ZERO = {"numerator": [], "denominator": ["1"]}


def pochhammer(x, k):
    """Gamma(x+k)/Gamma(x) for integer k."""
    out = Fraction(1)
    if k >= 0:
        for j in range(k):
            out *= x + j
    else:
        for j in range(1, -k + 1):
            out /= x - j
    return out


def gamma_ratio(top, bottom):
    """prod Gamma(top_i)/Gamma(bottom_i), each pair differing by an integer."""
    out = Fraction(1)
    for x, y in zip(top, bottom, strict=True):
        k = x - y
        if k.denominator != 1:
            raise ValueError("arguments are not integer-shifted")
        out *= pochhammer(y, int(k))
    return out


def massless(nu, a, eps):
    h = 2 - eps
    return [h - nu, h - a, nu + a - h], [nu, Fraction(a), 2 * h - nu - a]


def onshell(nu, b, eps):
    h = 2 - eps
    return [nu + b - h, 2 * h - 2 * nu - b], [Fraction(b), 2 * h - nu - b]


def dot_ratio(c, eps):
    out = Fraction(1)
    for j in range(c):
        out *= Fraction(2 * eps + j - 1, j + 1)
    return out


def predicted(word, eps, s, control=False):
    a_e6, a_e7, n4, c = word[1], word[2], -word[3], word[5] - 1
    # Control: wrong inner-bubble exponent (as if (-X)^(-2 eps)).
    nu, nu0 = (2 * eps + c - n4, 2 * eps) if control else (eps + c - n4, eps)
    if a_e7:
        top, bottom = massless(nu, a_e7, eps)
        t0, b0 = massless(nu0, 1, eps)
        power, line = -(c - n4) - (a_e7 - 1), a_e7
        scale = (-s) ** power
    else:
        f = massless if control else onshell
        top, bottom = f(nu, a_e6, eps)
        t0, b0 = f(nu0, 1, eps)
        line = a_e6
        scale = (-s) ** (-(c - n4) - (a_e6 - 1)) if control else Fraction(1)
    # Numerator: Gamma(top)/Gamma(bottom); master: Gamma(t0)/Gamma(b0).
    value = gamma_ratio(top + b0, t0 + bottom) * scale
    sign = (-1) ** (n4 + line + 1 + c)
    return sign * value * dot_ratio(c, eps)


def words():
    out = []
    for line in (1, 2):  # e6 then e7
        for a in (1, 2, 3):
            for c, n in [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (2, 0)]:
                if (a, c, n) == (1, 0, 0):
                    continue
                p = [0] * 11
                p[line] = a
                p[3] = -n
                p[5], p[6] = 1 + c, 1
                out.append(tuple(p))
    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source")
    cli.add_argument("executable")
    cli.add_argument("work")
    cli.add_argument("--plan")
    a = cli.parse_args()
    begin = time.time()
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    src = json.loads(Path(a.source).read_text())
    have = {tuple(t["powers"]) for t in src["terms"]}
    for t in src["terms"]:
        t["coefficient"] = [ZERO, ZERO]
    for w in words():
        if w not in have:
            src["terms"].append({"powers": list(w), "coefficient": [ZERO, ZERO]})
    src["terms"].sort(key=lambda t: t["powers"])
    base = work / "union-with-scalar-words.json"
    base.write_text(json.dumps(src, separators=(",", ":")) + "\n")
    plan = Path(a.plan) if a.plan else work / "plan.json"
    plan_seconds = 0.0
    if not a.plan:
        t = time.time()
        subprocess.run(
            [a.executable, "t2-plan", str(base), "1000000007", "3/17", "2200000", str(plan)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        plan_seconds = time.time() - t
    rows = {tuple(t["powers"]): t for t in src["terms"]}
    s = Fraction(src["event"][1])
    records, control_failures, nontrivial = [], 0, 0
    for p, ep in PRIMES:
        eps = Fraction(ep)
        for w in words():
            rows[w]["coefficient"] = [{"numerator": ["1"], "denominator": ["1"]}, ZERO]
            f = work / "single.json"
            f.write_text(json.dumps(src, separators=(",", ":")) + "\n")
            out = work / "single-result.json"
            subprocess.run(
                [a.executable, "at", str(f), str(plan), str(p), ep, str(out)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            z = json.loads(out.read_text())
            rows[w]["coefficient"] = [ZERO, ZERO]
            key = "S50_unit" if w[2] else "S56_unit"
            value = predicted(w, eps, s)
            residue = value.numerator * pow(value.denominator, -1, p) % p
            got = dict(zip(z["names"], z["weights_real_imaginary"][0::2]))
            if any(z["weights_real_imaginary"][1::2]) or any(
                v != (residue if k == key else 0) for k, v in got.items()
            ):
                raise ValueError(f"closed form disagrees for {w} at {p}, eps={ep}")
            wrong = predicted(w, eps, s, control=True)
            wrong_residue = wrong.numerator * pow(wrong.denominator, -1, p) % p
            nontrivial += 1
            control_failures += wrong_residue != got[key]
            records.append(
                {"native_word": w, "raw_master": key, "prime": p, "epsilon": ep,
                 "exact_ratio": str(value), "residue": residue,
                 "control_residue": wrong_residue}
            )
    print(json.dumps({
        "schema": "pp-tth.d0409.next-one-scale-closed-form.v1",
        "event": src["event"],
        "checked_words": len(words()),
        "word_field_checks": len(records),
        "other_raw_slots_checked_zero": 37 * len(records),
        "control": "inner bubble exponent 2*eps instead of eps in both sectors, plus the massless formula in the on-shell sector",
        "control_rejections": control_failures,
        "control_checks": nontrivial,
        "plan_seconds": plan_seconds,
        "seconds": time.time() - begin,
        "records": records,
    }, indent=1))


if __name__ == "__main__":
    main()
