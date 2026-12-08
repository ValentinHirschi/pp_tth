"""Sector-151 release: signed n_l^1 (D0937+D0939) and n_l^0 (D0496) Born and H11,
with the D0496 fit sensitivity carried through every contribution.

The committed ``sector87_release`` is executed unchanged with sector-151
bindings (``sector151_rebind``): exact 39-column weights (``sector151_weights``)
contracted first with the exact word series by the integer contraction of
``sector213_fast``, on the disjoint sets new daughters (551), direct-only
words (18) and the two known T1 corners (rows 43/44, not added); "new" and
"all" are exact sums, and the direct native part and the induced part
(new - direct) are kept.  Its hard checks run on all 39 columns: per-word route
from the 571 per-word scalar series (both boundaries), regulator contour (here
also on the two fit columns), explicit 16-helicity sums, D0496 helicity 11 =
H11, route C vs route A, the corners vs the published kernels, no new word
among the twelve T1 words, and the pinned campaign run
(two-loop-gg-sector151-first-run.json).

Added here (post-processing of the deterministic release, hard checks):

  * D0496 fit sensitivity, for every word set (new_daughters, direct_only,
    known_two_T1_rows, new, all, new_direct_native_part, new_induced_part)
    and both boundaries, as complex Laurent series eps^-4..0 and as Born
    interferences (raw orders and finite with exp(2 gamma_E eps)):
        full   P - L(6,8)  = c (eps+1)(eps+2) = col37 + eps^2 col38
        linear 2c + 3c eps (as packed)        = col37
        quadratic c eps^2                     = eps^2 col38
        alt    L(6,7) - L(6,8) = c (1+eps)/2,   L(7,8) - L(6,8) = -c (1+eps/2)
    Checks: (2 + 3 eps) col38 reproduces col37 to 1e-9 relative (binary64
    fl(3c') of the packet); every set satisfies new = new_daughters +
    direct_only, new = direct + induced and all = new + corners for the fit
    series too; and the decomposition is algebraically exact (the four fit
    series are recombined from col37/col38 only).
  * schema/scope relabelled for sector 151.

    python -B sector151_release.py OUT.json.gz --tables T500 --scalars S500 --words SIGNED_INPUT.json.gz \
        --workers N --timing T.json
"""

import gzip
import json
import sys

import mpmath as mp

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind
import sector151_tables  # noqa: F401
import sector151_evaluate  # noqa: F401
import sector151_weights

sector151_rebind.adopt("sector87_release", globals())

from project_undotted_daughters import interference  # noqa: E402

from sector151_family import ROOT  # noqa: E402

FIRST_RUN = ROOT / "reduction/fixtures/two-loop-gg-sector151-first-run.json"
FIT_SHIFT, FIT_C = sector151_weights.FIT_SHIFT, sector151_weights.FIT_C
SETS = ("new_daughters", "direct_only", "known_two_T1_rows", "new", "all", "new_direct_native_part", "new_induced_part")
FIT_DEFINITION = (
    "Native D0496 spin fit L(6,8) = (a-2c) + (b-3c) eps through D_s = 6, 8 (eps = -1, -2) of the raw quadratic "
    "P = a + b eps + c eps^2 through D_s = 6, 7, 8. P - L(6,8) = c (eps+1)(eps+2) = 2c + 3c eps + c eps^2. Column 37 "
    "is the packed (2c', fl(3c') eps), Born projected at Cartesian level (packet column 18); column 38 is c' = half "
    "its eps^0 part. Alternatives: L(6,7) - L(6,8) = c (1+eps)/2, L(7,8) - L(6,8) = -c (1+eps/2). Signed shifts of "
    "the central D0496 value; empirical sensitivity of one fit choice, not a bound on a bias common to all fits."
)
SCOPE = (
    "Native sector 151 (paper T1 sector 93) at the archived 500 GeV event: 553 daughters of the six-line triangle "
    "chains (551 new + 2 archived T1 corner words of rows 43/44) and 18 direct-only native words. Bare amplitudes, "
    "unit couplings, ONE massive top, mt^2=mu^2=1, d^Dk/(i pi^(D/2)) per loop, D=4-2eps, no exp(gamma_E eps) in "
    "'laurent'. Born columns are projected (complex conj(B) G m) before the IBP chain. Recombined weights include "
    "direct native terms of the same word. Flavours: n_l^1 = D0937+D0939 per light flavour; n_l^0 = D0496 "
    "(colour-projected packet, graph colour (0,0,1)). Columns 37/38 carry the D0496 spin-fit sensitivity. "
    "Standalone sector-151 values: no other sector is added here (see the sector-151 cumulative)."
)


def _series(entry):
    return [mp.mpc(*z) for z in entry["laurent"]]


def _add(*ss):
    return [mp.fsum(z) for z in zip(*ss, strict=True)]


def fit_sensitivity(results, mt):
    """All four fit series per word set and boundary, as Laurent series and Born interferences."""
    lin_all, cq_all = results[sector151_weights.COLUMNS[FIT_SHIFT]], results[sector151_weights.COLUMNS[FIT_C]]
    out, worst_lin = {}, mp.mpf(0)
    for label in SETS:
        out[label] = {}
        for b in ("s4", "s0"):
            lin, cq = _series(lin_all[label][b]), _series(cq_all[label][b])
            series = sector151_weights.fit_series(lin, cq)
            lin_from_c = series.pop("_linear_from_(2+3eps)c'")
            scale = max(1, max(abs(z) for z in lin))
            worst_lin = max(worst_lin, max(abs(x - y) for x, y in zip(lin, lin_from_c)) / scale)
            out[label][b] = {
                k: {"laurent": [mpc_text(z) for z in v], "Born_interference_GeV_minus2": interference([mpc_text(z) for z in v], mt)}  # noqa: F821
                for k, v in series.items()
            }
    if worst_lin > mp.mpf("1e-9"):
        raise ValueError(f"(2 + 3 eps) c' does not reproduce the packed (2c, 3c) column: {worst_lin}")
    # Set algebra for the fit series (exact sums of contracted series up to the 38-digit text).
    gap = mp.mpf(0)
    for k in out["new"]["s4"]:
        for b in ("s4", "s0"):
            v = {lab: [mp.mpc(*z) for z in out[lab][b][k]["laurent"]] for lab in SETS}
            for x, y in ((v["new"], _add(v["new_daughters"], v["direct_only"])),
                         (v["new"], _add(v["new_direct_native_part"], v["new_induced_part"])),
                         (v["all"], _add(v["new"], v["known_two_T1_rows"]))):
                gap = max(gap, max(abs(p - q) / max(1, abs(q)) for p, q in zip(x, y)))
    if gap > mp.mpf("1e-30"):
        raise ValueError(f"fit-sensitivity series violate the set algebra: {gap}")
    return out, worst_lin, gap


_main_reused = main  # noqa: F821


def main():  # noqa: F811
    if "--first-run" not in sys.argv:
        sys.argv += ["--first-run", str(FIRST_RUN)]
    if "--contour-columns" not in sys.argv:
        sys.argv += ["--contour-columns", ",".join(map(str, (16, 33, 35, 36, FIT_SHIFT, FIT_C)))]
    _main_reused()
    mp.mp.dps = 60
    pos = [a for a in sys.argv[1:] if a.endswith(".gz")]
    out_path, words_path = pos[0], sys.argv[sys.argv.index("--words") + 1]
    doc = json.loads(gzip.decompress(open(out_path, "rb").read()))
    if doc["columns"] != list(sector151_weights.COLUMNS):
        raise ValueError("release columns differ from the 39 sector-151 columns")
    # Same mt as the reused release (W["mt_GeV"]: the D0937 packet point, equal to the D0496 point).
    mt = json.loads(gzip.decompress(sector151_weights.PACKET.read_bytes()))["point"]["top_mass_GeV"]
    fit, lin_gap, alg_gap = fit_sensitivity(doc["results"], mt)
    doc["schema"] = "ttH-sector151-release-v1"
    doc["scope"] = SCOPE
    doc["fit_sensitivity_D0496"] = {"definition": FIT_DEFINITION, "columns": {"shift_as_packed": FIT_SHIFT, "c_prime": FIT_C},
                                    "by_set": fit}
    doc["checks"]["fit_sensitivity"] = {
        "linear_column_from_(2+3eps)c'_max_scaled": mp.nstr(lin_gap, 6),
        "set_algebra_max_scaled": mp.nstr(alg_gap, 6),
        "contour_includes_fit_columns": True,
    }
    doc["reused_code"] = "sector87_release.py (sha256 pinned in sector151_rebind.PINNED)"
    open(out_path, "wb").write(gzip.compress((json.dumps(doc, indent=1) + "\n").encode(), mtime=0))
    raw = json.loads(gzip.decompress(open(words_path, "rb").read()))
    raw["schema"] = "ttH-sector151-signed-input-v1"
    raw["scope"] = raw["scope"].replace("sector-87", "sector-151").replace("all 37 columns", "all 39 columns")
    open(words_path, "wb").write(gzip.compress(json.dumps(raw, separators=(",", ":")).encode(), mtime=0))
    s = {lab: fit[lab]["s4"]["full_c(eps+1)(eps+2)"]["Born_interference_GeV_minus2"]["twice_real_raw_measure_GeV_minus2"][-1] for lab in SETS}
    print(json.dumps({"fit_full_raw_finite_s4": s, "checks": doc["checks"]["fit_sensitivity"]}, indent=1))


if __name__ == "__main__":
    main()
