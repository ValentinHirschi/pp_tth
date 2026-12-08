"""Closed-form test of ordinary T1 sector-95-family reductions of one-scale e10-cancelled words.

After the massless light bubble D5=l^2, D7=(l+K)^2 with K=k+p1 is integrated, a scalar word in
paper T1 sector 89 (native e7=(K+p2)^2, e8=(K-p1)^2, both massless, p1^2=p2^2=0) is a massless
one-loop triangle whose line between the two light-like legs is K, with a non-integer power:

  T(a1, a2, a3) = G(S-D/2) G(D/2-a1-a3) G(D/2-a2-a3) / [G(a1) G(a2) G(D-S)] (-s)^(D/2-S)

with S=a1+a2+a3, a1 on e8, a2 on e7, a3 = 2-D/2+c-n = eps+c-n for c inner dots on e9 and
Y^n=D8^n in the numerator. The inner bubble is (-1)^c G2(1+c,1) (-Y)^(D/2-2-c) with
G2(a,b)=G(a+b-D/2)G(D/2-a)G(D/2-b)/[G(a)G(b)G(D-a-b)]. Integer Wick signs are (-1)^(a1+a2+n+c).
The ordinary reduction coefficient on the undotted corner S89_unit must equal the exact ratio of
the formula values. The scaleless sectors 81 (e7 only) and 88 (e8 only) must reduce to zero.

Controls: (i) the precursor's two-point formula G(nu,a) (bubble on one line only, as if the
triangle had collapsed), (ii) the correct triangle with the exchanged roles of the legs
(the line between the light-like legs taken as e8 instead of K). Both must disagree.

Usage: python -B verify_d0409_e10_one_scale.py union-source.json d0409_deep work-dir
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


def triangle(a1, a2, a3, eps):
    """Gamma arguments (top, bottom) of the massless two-light-leg triangle; a3 between the legs."""
    h = 2 - eps
    s = a1 + a2 + a3
    return [s - h, h - a1 - a3, h - a2 - a3], [Fraction(a1), Fraction(a2), 2 * h - s]


def bubble(c, eps):
    h = 2 - eps
    a, b = 1 + c, 1
    return [a + b - h, h - a, h - b], [Fraction(a), Fraction(b), 2 * h - a - b]


def two_point(nu, a, eps):
    h = 2 - eps
    return [h - nu, h - a, nu + a - h], [nu, Fraction(a), 2 * h - nu - a]


def value_args(word, eps, mode):
    a2, a1, n, c = word[2], word[3], -word[7], word[4] - 1
    a3 = eps + c - n
    bt, bb = bubble(c, eps)
    if mode == "exact":
        tt, tb = triangle(a1, a2, a3, eps)
        s_power = (2 - eps) - (a1 + a2 + a3)
    elif mode == "two_point":
        tt, tb = two_point(a3, a2 + a1 - 1, eps)
        s_power = (2 - eps) - (a1 + a2 - 1 + a3)
    else:  # exchanged: e8 between the light-like legs
        tt, tb = triangle(a3, a2, a1, eps)
        s_power = (2 - eps) - (a1 + a2 + a3)
    sign = (-1) ** (a1 + a2 + n + c)
    return tt + bt, tb + bb, s_power, sign


def predicted(word, eps, s, mode="exact"):
    unit = (0, 0, 1, 1, 1, 0, 1, 0, 0, 0, 0)
    t, b, sp, sign = value_args(word, eps, mode)
    t0, b0, sp0, sign0 = value_args(unit, eps, mode)
    ratio = gamma_ratio(t + b0, t0 + b)
    k = sp - sp0
    if k.denominator != 1:
        raise ValueError("non-integer s power")
    return sign * sign0 * ratio * (-s) ** int(k)


def words():
    out = []
    for a1 in (1, 2, 3):
        for a2 in (1, 2, 3):
            for c, n in [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (2, 0), (1, 1)]:
                if (a1, a2, c, n) == (1, 1, 0, 0) or a1 + a2 > 5:
                    continue
                p = [0] * 11
                p[2], p[3] = a2, a1
                p[7] = -n
                p[4], p[6] = 1 + c, 1
                out.append(tuple(p))
    zero = []
    for line in (2, 3):
        for a in (1, 2):
            for c, n in [(0, 0), (1, 0), (0, 1)]:
                p = [0] * 11
                p[line] = a
                p[7] = -n
                p[4], p[6] = 1 + c, 1
                zero.append(tuple(p))
    return out, zero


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
    tests, zeros = words()
    for w in tests + zeros:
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
            [a.executable, "s95-plan", str(base), "1000000007", "3/17", "2200000", str(plan)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        plan_seconds = time.time() - t
    rows = {tuple(t["powers"]): t for t in src["terms"]}
    s = Fraction(src["event"][1])
    records, rejections, controls, zero_checks, other_zero = [], {"two_point": 0, "exchanged": 0}, 0, 0, 0
    for p, ep in PRIMES:
        eps = Fraction(ep)
        for w in tests + zeros:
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
            got = dict(zip(z["names"], z["weights_real_imaginary"][0::2]))
            if any(z["weights_real_imaginary"][1::2]):
                raise ValueError("imaginary part from a real unit source")
            if w in zeros:
                if any(got.values()):
                    raise ValueError(f"scaleless word {w} has a nonzero reduction at {p}")
                zero_checks += 1
                continue
            key = "S89_unit"
            value = predicted(w, eps, s)
            residue = value.numerator * pow(value.denominator, -1, p) % p
            if any(v != (residue if k == key else 0) for k, v in got.items()):
                raise ValueError(f"closed form disagrees for {w} at {p}, eps={ep}: {got.get(key)} vs {residue}")
            other_zero += len(got) - 1
            rec = {"native_word": w, "raw_master": key, "prime": p, "epsilon": ep,
                   "exact_ratio": str(value), "residue": residue}
            for mode in rejections:
                wrong = predicted(w, eps, s, mode)
                r = wrong.numerator * pow(wrong.denominator, -1, p) % p
                rejections[mode] += r != got[key]
                rec[f"control_{mode}_residue"] = r
            controls += 1
            records.append(rec)
    print(json.dumps({
        "schema": "pp-tth.d0409.e10-one-scale-closed-form.v1",
        "event": src["event"],
        "checked_words": len(tests),
        "word_field_checks": len(records),
        "scaleless_word_field_checks": zero_checks,
        "other_raw_slots_checked_zero": other_zero,
        "controls": {"two_point": "bubble-on-one-line two-point formula with the two spectator powers merged",
                     "exchanged": "triangle with e8 (not K) as the line between the light-like legs"},
        "control_rejections": rejections,
        "control_checks": controls,
        "plan_seconds": plan_seconds,
        "seconds": time.time() - begin,
        "records": records,
    }, indent=1))


if __name__ == "__main__":
    main()
