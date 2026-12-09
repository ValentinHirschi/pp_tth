"""Hardened CRT/Wang lift and an audit of the released rank-3 objects against their prime residues.

The producer lift (producer/src/lift3.py) stopped at the smallest number n of fit primes whose
Wang reconstruction agreed with the single next prime.  `lift_all_primes` below instead requires
agreement with EVERY remaining prime and an invertible denominator modulo each of them.

`audit` needs the producer's per-prime residue files (`out*/res-grp`, about 0.9 GB, regenerable and
not part of this release).  It
  1. re-lifts every word with `lift_all_primes` and requires exact equality with the shipped object;
  2. checks every shipped coefficient c/scale against the residues of every stored prime, fit or unused,
     including scale mod p != 0;
  3. runs failing mutations: one corrupted residue on the last unused prime of the tightest words
     (accepted by the single-prime check, rejected here) and a synthetic non-invertible denominator.
The result is stored as data/crt-audit.json.

usage: python -B crt.py PRODUCER_DIR OUT.json [--workers W]
"""

import argparse
import json
import sys
import time
from fractions import Fraction
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ff import crt, ratnum  # noqa: E402

import shared3 as rank3  # noqa: E402


class LiftError(ValueError):
    pass


def check_prime(q, p, r):
    """q = n/d must be defined mod p and agree with residue r."""
    if q.denominator % p == 0:
        raise LiftError(f"denominator {q.denominator} not invertible mod {p}")
    return (q.numerator - q.denominator * r) % p == 0


def lift_all_primes(per):
    """per: {prime: {key: residue}} -> ({key: Fraction}, fit primes, verification primes)."""
    primes = sorted(per)
    keys = set(per[primes[0]])
    if any(set(per[p]) != keys for p in primes[1:]):
        raise LiftError("support differs between primes")
    for n in range(1, len(primes)):
        fit, rest = primes[:n], primes[n:]
        cand = {}
        for key in keys:
            x, m = crt([per[p][key] for p in fit], fit)
            q = ratnum(x, m)
            if q is None or not all(check_prime(q, p, per[p][key]) for p in rest):
                break
            cand[key] = q
        else:
            return cand, fit, rest
    raise LiftError("no prefix of the primes lifts consistently with all remaining primes")


def lift_single_check(per):
    """The producer's rule: agreement with primes[n] only (kept for the mutation comparison)."""
    primes = sorted(per)
    keys = set(per[primes[0]])
    for n in range(1, len(primes)):
        cand = {}
        for key in keys:
            x, m = crt([per[p][key] for p in primes[:n]], primes[:n])
            q = ratnum(x, m)
            pn = primes[n]
            if q is None or (q.numerator - q.denominator * per[pn][key]) % pn:
                break
            cand[key] = q
        else:
            return cand, primes[:n]
    raise LiftError("no lift")


def load_residues(resdir, wid):
    per = {}
    for meta_file in sorted(Path(resdir).glob(f"{wid}-*.json")):
        meta = json.loads(meta_file.read_text())
        if meta.get("drop_control"):
            continue
        if meta["outside_entry_set_nonzero"] or meta["holdout_mismatches"] or meta["degrees_not_attained"]:
            raise LiftError(f"{meta_file.name} failed its own checks")
        z = np.load(meta_file.with_suffix(".npz"), allow_pickle=False)
        rows = meta["rows"]
        per[meta["prime"]] = {
            (rows[int(e)], tuple(int(v) for v in k)): int(r) for e, k, r in zip(z["ent"], z["exp"], z["res"])
        }
    return per


def object_coefficients(doc):
    out = {}
    for row in doc["rows"]:
        scale = int(row["scale"])
        for k, c in row["terms"]:
            out[(row["row"], tuple(k))] = Fraction(int(c), scale)
    return out


def audit_word(job):
    mask, wid, resdir = job
    t = time.perf_counter()
    doc = rank3.read_object(rank3.object_path(mask, wid))
    per = load_residues(resdir, wid)
    coeffs = object_coefficients(doc)
    primes = sorted(per)
    report = {"mask": mask, "wid": wid, "stored_primes": primes, "producer_fit_primes": doc["fit_primes"]}
    if set(per[primes[0]]) != set(coeffs):
        raise LiftError(f"{wid}: residue support differs from the object")
    # every shipped coefficient against every stored prime (fit and unused), denominators invertible
    checks = 0
    for p in primes:
        for key, q in coeffs.items():
            if not check_prime(q, p, per[p][key]):
                raise LiftError(f"{wid}: coefficient {key} disagrees mod {p}")
            checks += 1
    lifted, fit, rest = lift_all_primes(per)
    if lifted != coeffs:
        raise LiftError(f"{wid}: hardened lift differs from the shipped object")
    unused = [p for p in primes if p not in doc["fit_primes"]]
    bound = max(abs(q.numerator) for q in coeffs.values()), max(q.denominator for q in coeffs.values())
    m = 1
    for p in doc["fit_primes"]:
        m *= p
    wang = int(np.floor(np.sqrt(float(m // 2))))
    report.update(
        {
            "coefficient_prime_checks": checks,
            "hardened_fit_primes": fit,
            "hardened_verification_primes": rest,
            "unused_primes_after_producer_fit": unused,
            "max_abs_numerator_bits": bound[0].bit_length(),
            "max_denominator_bits": bound[1].bit_length(),
            "wang_ratio": max(bound) / wang,
            "seconds": time.perf_counter() - t,
        }
    )
    return report


def mutation_controls(mask, wid, resdir):
    """Corrupt the last unused prime of one word: the single-check rule still accepts, the hardened one fails."""
    per = load_residues(resdir, wid)
    primes = sorted(per)
    doc = rank3.read_object(rank3.object_path(mask, wid))
    n = len(doc["fit_primes"])
    out = {"mask": mask, "wid": wid, "primes": primes, "producer_fit_primes": n}
    last = primes[-1]
    if last in primes[: n + 1]:
        out["corrupted_last_unused_prime"] = "no prime beyond the single verification prime"
        return out
    key = sorted(per[last])[0]
    per[last][key] = (per[last][key] + 1) % last
    single, _ = lift_single_check(per)
    out["corrupted_last_unused_prime"] = {
        "prime": last,
        "key": [key[0], list(key[1])],
        "single_check_rule_accepts": single == object_coefficients(doc),
    }
    try:
        lift_all_primes(per)
        out["corrupted_last_unused_prime"]["hardened_rule_rejects"] = False
    except LiftError as ex:
        out["corrupted_last_unused_prime"]["hardened_rule_rejects"] = True
        out["corrupted_last_unused_prime"]["reason"] = str(ex)
    return out


def denominator_guard_control():
    """A synthetic coefficient 1/p with residue data at p: rejected as non-invertible, not silently skipped."""
    fit = [2147482921, 2147482937, 2147482943]
    p = 2147482951  # largest, so it is a verification prime once the three fit primes reconstruct 1/p
    q = Fraction(1, p)
    per = {f: {("x",): q.numerator * pow(q.denominator, -1, f) % f} for f in fit}
    per[p] = {("x",): 0}
    try:
        lift_all_primes(per)
        return {"rejected": False}
    except LiftError as ex:
        return {"rejected": True, "reason": str(ex)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("producer", type=Path, help="rank3-five-invariant-158-tPV2f0IF directory")
    ap.add_argument("out", type=Path)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    t0 = time.perf_counter()
    inv = rank3.inventory()
    resdir = {158: a.producer / "out" / "res-grp", 94: a.producer / "out94" / "res-grp"}
    jobs = [(m, w["wid"], resdir[m]) for m in rank3.MASKS for w in inv["masks"][str(m)]["words"]]
    jobs.sort(key=lambda j: -rank3.object_path(j[0], j[1]).stat().st_size)
    with get_context("fork").Pool(a.workers) as pool:
        words = pool.map(audit_word, jobs, chunksize=1)
    summary = {}
    for m in rank3.MASKS:
        mine = [w for w in words if w["mask"] == m]
        tight = max(mine, key=lambda w: w["wang_ratio"])
        summary[str(m)] = {
            "words": len(mine),
            "coefficient_prime_checks": sum(w["coefficient_prime_checks"] for w in mine),
            "coefficient_checks_on_unused_primes": sum(
                w["coefficient_prime_checks"] // len(w["stored_primes"]) * len(w["unused_primes_after_producer_fit"])
                for w in mine
            ),
            "hardened_lift_identical": len(mine),
            "words_needing_more_fit_primes_when_hardened": sorted(
                w["wid"] for w in mine if len(w["hardened_fit_primes"]) != len(w["producer_fit_primes"])
            ),
            "tightest_wang_ratio": {"wid": tight["wid"], "ratio": tight["wang_ratio"]},
        }
    mutations = [mutation_controls(m, summary[str(m)]["tightest_wang_ratio"]["wid"], resdir[m]) for m in rank3.MASKS]
    guard = denominator_guard_control()
    ok = all(
        isinstance(x["corrupted_last_unused_prime"], dict)
        and x["corrupted_last_unused_prime"]["single_check_rule_accepts"]
        and x["corrupted_last_unused_prime"]["hardened_rule_rejects"]
        for x in mutations
    ) and guard["rejected"]
    doc = {
        "schema": "ttH-rank3-crt-audit-v1",
        "passed": ok,
        "rule": "Wang reconstruction from the smallest prefix of stored primes that agrees with every remaining "
        "stored prime; denominators must be invertible modulo each prime",
        "summary": summary,
        "mutation_controls": mutations,
        "denominator_guard_control": guard,
        "per_word": sorted(words, key=lambda w: (w["mask"], w["wid"])),
        "seconds": time.perf_counter() - t0,
    }
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"passed": ok, "summary": summary, "mutations": mutations, "guard": guard}, indent=1))
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
