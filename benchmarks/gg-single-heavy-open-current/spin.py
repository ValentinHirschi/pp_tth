"""Resolve the Born–colour and spin contractions before the two-loop Laurent product."""

import sys
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "gg-factorized-top-current")
)

import kin
import numpy as np
from generate import encode_series
from inventory import require


def pair(z):
    return [float(z.real), float(z.imag)]


def spin_packet(ev, physical, tops, lights):
    traces = np.einsum("aij,bjk,cki->abc", kin.TG, kin.TG, kin.TG)
    f = kin.FABC
    d = 2 * (traces + traces.swapaxes(0, 1)).real
    basis = {"f": f, "d": d}
    su3 = {s: np.einsum("abc,cij->abij", b, kin.TG) for s, b in basis.items()}
    closure = {}
    for w, (colour, vectors) in lights.items():
        coeff = {s: np.vdot(b, colour) / np.vdot(b, b) for s, b in basis.items()}
        require(
            np.max(abs(colour - sum(coeff[s] * b for s, b in basis.items()))) < 2e-15,
            "closed-loop trace outside f,d basis",
        )
        closure[w] = {
            "colour_fd": {s: pair(a) for s, a in coeff.items()},
            "vectors": {
                "".join("+" if h > 0 else "-" for h in lab): [
                    encode_series(v) for v in vec
                ]
                for lab, vec in vectors.items()
            },
        }
    states = {}
    for spin in ev.hel:
        lab = "".join("+" if h > 0 else "-" for h in spin["h"])
        J = {}
        for w, (kappa, tensor) in tops.items():
            current = np.einsum(
                "i,knij,j->kn", spin["st"]["ubar"], tensor.c, spin["st"]["v"]
            )
            J[w] = {
                str(k): [pair(v) for v in row]
                for k, row in zip(range(-4, 5), current)
                if np.any(row)
            }
        states[lab] = {
            "born": float(np.vdot(spin["B"], spin["B"]).real),
            "born_colour": {s: pair(kin.cdot(spin["B"], c)) for s, c in su3.items()},
            "current": J,
        }
    return {
        "states": states,
        "closed": closure,
        "open_colour": {w: pair(k) for w, (k, _) in tops.items()},
        "weights": {g.id: g.weight for g in physical.values()},
    }
