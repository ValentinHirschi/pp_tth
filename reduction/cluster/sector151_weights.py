"""Exact signed weights of the native sector-151 words in 39 columns.

The committed ``sector87_weights`` is executed unchanged with sector-151
bindings (``sector151_rebind``), so columns 0-36 are exactly the sector-87
layout:

  0-15  the 16 helicities of the D0937+D0939 singlet packet (n_l^1)
  16    their Born projection taken before any IBP (route A)
  17-32 the 16 helicities of the D0496 colour-projected packet (n_l^0)
  33    the D0496 Born projection before IBP (route A, graph colour (0,0,1))
  34    D0496 Cartesian-level control (route C)
  35/36 the archived H11 singlets of D0496 (n_l^0) and D0937 (n_l^1)

Two columns are added here and carried through the *same* exact chain pass
(they are appended to the sources the reused code reduces, so they see the
same equations, pivots, packing and direct/induced split):

  37    D0496 fit shift as packed: sum_{h,c} conj(B)G (2c', fl(3c') eps), the
        raw quadratic order removed by the native affine spin-bound fit
        L(6,8) (packet column 18, Born projected at Cartesian level like
        route C).  eps^0 part = 2c' exactly, eps^1 part = fl(3c').
  38    c' alone: exactly half of the eps^0 part of column 37 (eps^1 part 0).

From 37 and 38 every contribution carries (``sector151_release``)
  full  P - L(6,8) = c (eps+1)(eps+2) = col37 + eps^2 col38,
  L(6,7) - L(6,8)  = c (1+eps)/2      = col38 (1+eps)/2,
  L(7,8) - L(6,8)  = -c (1+eps/2)     = -col38 (1+eps/2),
the same definitions as project_d0496_helicities / sector126_allspin.
"""

import sector151_family  # noqa: F401  (aliases sector87_family)
import sector151_rebind

sector151_rebind.adopt("sector87_weights", globals())

from fractions import Fraction as _Q  # noqa: E402

SHIFT_PACKET_COLUMN = 18
FIT_SHIFT = 37
FIT_C = 38
COLUMNS = (*COLUMNS, "D0496_fit_shift_2c+3c_eps_as_packed", "D0496_fit_c_prime")  # noqa: F821
_captured = {}
_decode_reused = decode_d0496  # noqa: F821
_sources_reused = _sources  # noqa: F821


def decode_d0496(packet):  # noqa: F811  (seen by the reused _sources)
    out = _decode_reused(packet)
    if len(out) != 19 or not packet["columns"][SHIFT_PACKET_COLUMN].endswith("removed by the affine spin bound"):
        raise ValueError("unexpected D0496 packet columns")
    _captured["shift"] = out[SHIFT_PACKET_COLUMN]
    return out


def fit_sources(shift):
    """(2c', fl(3c')) as packed, and c' = exactly half of its eps^0 part."""
    half = {w: [(re0 / 2, im0 / 2), (_Q(0), _Q(0))] for w, ((re0, im0), _) in shift.items()}
    if any(not any(v[0]) for v in half.values()):
        raise ValueError("a shift word with vanishing eps^0 part")
    return shift, half


def _sources():  # noqa: F811  (seen by the reused build/support)
    S = _sources_reused()
    shift, half = fit_sources(_captured.pop("shift"))
    # Appended after the two H11 sources: the reused build() reduces
    # [..., route C, *individual] -> columns 35, 36, 37, 38.
    S["individual"] = [*S["individual"], shift, half]
    S["fit_shift_words"] = len(shift)
    return S


_build_reused = build  # noqa: F821


def build():  # noqa: F811
    W = _build_reused()
    if W["counts"]["sector87_words"] != 571:
        raise ValueError("sector-151 support changed when the fit columns joined the chain")
    W["counts"] = {k.replace("sector87", "sector151"): v for k, v in W["counts"].items()}
    if any(len(r) != 2 + len(COLUMNS) for r in W["rows"]):
        raise ValueError("column bookkeeping")
    return W


# ---- fit-sensitivity algebra (shared by the release and the cumulative) ----
# Names of the prior D0496 record (two-loop-gg-d0496-all-helicity-born.json) -> names used here.
FIT_SERIES = {
    "linear_part_2c_plus_3c_eps": "linear_part_2c_plus_3c_eps_as_packed",
    "quadratic_part_c_eps^2": "quadratic_part_c_eps^2",
    "full_2c_plus_3c_eps_plus_c_eps^2": "full_c(eps+1)(eps+2)",
    "alternative_linear_fit_L67_minus_L68_c(1+eps)/2": "alternative_L67_minus_L68_c(1+eps)/2",
    "alternative_linear_fit_L78_minus_L68_-c(1+eps/2)": "alternative_L78_minus_L68_-c(1+eps/2)",
}


def fit_series(lin, cq):
    """Laurent series eps^-4..0 (lists of mpc) of the four fit variations from columns 37 and 38."""

    def shift(s, k, f=1):
        return [f * s[i - k] if 0 <= i - k < len(s) else 0 * s[0] for i in range(len(s))]

    def add(*ss):
        return [sum(z) for z in zip(*ss, strict=True)]

    half = type(cq[0].real)(1) / 2
    return {
        "linear_part_2c_plus_3c_eps_as_packed": list(lin),
        "quadratic_part_c_eps^2": shift(cq, 2),
        "full_c(eps+1)(eps+2)": add(lin, shift(cq, 2)),
        "alternative_L67_minus_L68_c(1+eps)/2": add(shift(cq, 0, half), shift(cq, 1, half)),
        "alternative_L78_minus_L68_-c(1+eps/2)": add(shift(cq, 0, -1), shift(cq, 1, -half)),
        "_linear_from_(2+3eps)c'": add(shift(cq, 0, 2), shift(cq, 1, 3)),
    }
