"""Recontract the published 247→215 two-row signed weights using the compiled canonical masters."""

import hashlib
import json
import sys

from comparison import ROOT, ROOT_DEGREES, ROOTS, gz, mp, real, require
from points import MT2

sys.path.insert(0, str(ROOT / "reduction/cluster"))
from sector213_rational import rational_laurent


def born(inputs, raw_masters, record, scale, *, digits=32):
    source = ROOT / "reduction/sector247_feed"
    src = source / "coefficients.json.gz"
    manifest = json.loads((source / "inputs.json").read_bytes())
    require(
        hashlib.sha256(src.read_bytes()).hexdigest()
        == manifest["coefficients"]["sha256"],
        "Fixed Born weights differ",
    )
    packet = gz(src)
    require(
        packet["event"] == [str(x) for x in inputs],
        "Born weights belong to another event",
    )
    old = json.loads((source / "feed.json").read_bytes())["fixed_master_feed"]
    phase = 2 / ((16 * mp.pi**2) ** 2 * mp.sqrt(real(MT2)))
    roots = {
        name: mp.mpc(*record["roots"][str(i)]) / real(scale) ** degree
        for i, (name, degree) in enumerate(zip(ROOTS, ROOT_DEGREES, strict=True))
    }
    output = {}
    for flavour in ("n_l0", "n_l1"):
        terms = {}
        for subset in ("total", "induced"):
            rowpairs = packet["ordering_top"][f"{flavour}-{subset}-16"][0]
            entries = {}
            for j in (78, 79):
                root, components = rowpairs[str(j)]
                require(
                    root == {78: "sqrtC2", 79: "sqrtD5"}[j],
                    "Wrong canonical root division",
                )
                jets = [rational_laurent(*value, 1) for value in components]
                require(
                    all(jet.v >= -4 for jet in jets),
                    "The fixed weight needs unavailable canonical orders",
                )
                coeff = [
                    mp.mpc(*(real(a.coeff(w)) for a in jets)) / roots[root]
                    for w in range(-4, 1)
                ]
                entries[j] = [
                    phase
                    * mp.im(
                        mp.fsum(
                            coeff[n - i] * raw_masters["T1", j][i] for i in range(n + 1)
                        )
                    )
                    for n in range(5)
                ]
            terms[subset] = entries
        terms["direct"] = {
            j: [
                x - y
                for x, y in zip(terms["total"][j], terms["induced"][j], strict=True)
            ]
            for j in (78, 79)
        }
        output[flavour] = {}
        for subset, values in terms.items():
            series = [sum(columns) for columns in zip(*values.values(), strict=True)]
            exp = mp.fsum(
                x * (2 * mp.euler) ** (4 - i) / mp.factorial(4 - i)
                for i, x in enumerate(series)
            )
            targets = old[flavour][subset]["T1_78_plus_79"]
            diff = {}
            for b in ("s4", "s0"):
                dz = [
                    abs(z - mp.mpf(t))
                    for z, t in zip(series, targets[b]["raw"], strict=True)
                ]
                diff[b] = {
                    "raw_finite_abs": mp.nstr(dz[-1], 8),
                    "raw_max_abs_eps_minus4_to_zero": mp.nstr(max(dz), 8),
                    "exp_finite_abs": mp.nstr(
                        abs(exp - mp.mpf(targets[b]["finite_with_exp"])), 8
                    ),
                }
            output[flavour][subset] = {
                "raw_eps_minus4_to_zero": [mp.nstr(z, digits) for z in series],
                "exp_finite": mp.nstr(exp, digits),
                "vs_published": diff,
                "conjugate_only_rootD5_finite_shift": mp.nstr(-2 * values[79][-1], 12),
            }
    return output
