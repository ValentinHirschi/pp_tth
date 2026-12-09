"""Rotate the signed maximal-cut weights and contract the two physical T1 transports."""

from fractions import Fraction as Q

import mpmath as mp
from cut245 import parent
from sector213_rational import padd, pmul, ptrim, rational_laurent

ROWS = (85, 86)
POWERS = (4, 3)
ROOTS = ("sqrtR3", "sqrtD5")
ORDERS = tuple(range(-4, 1))
BOUNDARIES = ("s4", "s0")
s95 = parent.s95


def subtract(a, b):
    return padd(a, [-x for x in b])


def rotated(nums, den, mu):
    """The first native master is UNIT; the second may be D2 or z."""
    m0, m1 = mu
    denom = pmul(den, m1)
    if not denom:
        raise ValueError("Singular canonical rotation over Q(ε)")
    re, im, second_re, second_im = nums
    return (
        [
            subtract(pmul(re, m1), pmul(second_re, m0)),
            subtract(pmul(im, m1), pmul(second_im, m0)),
            second_re,
            second_im,
        ],
        denom,
    )


def regulator_order(poly):
    return next((i for i, x in enumerate(poly) if x), None)


def physical_coefficients(pack, fit):
    """Export α, β before the canonical epsilon powers and square roots."""
    _, mu = model(fit)
    raw_den = list(map(Q, pack["denominator"]))
    denominators = []
    rows = {}
    for label, parts in pack["rows"].items():
        nums, den = rotated([list(map(Q, p)) for p in parts], raw_den, mu)
        vals = []
        for i, num in enumerate(nums):
            v, d = regulator_order(num), regulator_order(den)
            if v is None or v - d != (0 if i < 2 else -1):
                raise ValueError(f"Unexpected regulator valuation at {label}/{i}")
            cut = min(d, v)
            norm = den[-1]
            divisor = [str(c / norm) for c in den[cut:]]
            if divisor not in denominators:
                denominators.append(divisor)
            vals.append(
                [[str(c / norm) for c in num[cut:]], denominators.index(divisor)]
            )
        rows[label] = vals
    return {
        "component_order": ["UNIT Re", "UNIT Im", "MU Re", "MU Im"],
        "denominators": denominators,
        "rows": rows,
    }


def model(raw):
    den = [list(map(Q, d)) for d in raw["denominators"]]
    b = raw["basis"]

    def basis(k):
        out = []
        for n, i in b[k]:
            if den[i] != [1]:
                raise ValueError(
                    "Unexpected rational direction in the native master rotation"
                )
            out.append(ptrim(list(map(Q, n))))
        return out

    if basis("UNIT") != [[1], []]:
        raise ValueError("First native direction is not UNIT")
    mu = basis("MU")
    if not mu[1]:
        raise ValueError("The μ11·ρ5² rotation is singular")
    cols = {}
    for key, parts in raw["rows"].items():
        ds = {i for n, i in parts}
        if len(ds) != 1:
            raise ValueError("Native row lost its common denominator")
        cols[key] = rotated([list(map(Q, n)) for n, i in parts], den[ds.pop()], mu)
    return cols, mu


def equal(a, b):
    nums, den = a
    n2, d2 = b
    return all(pmul(x, d2) == pmul(y, den) for x, y in zip(nums, n2, strict=True))


def compare_plans(primary, alt):
    if set(primary) != set(alt) or len(primary) != 16:
        raise ValueError("Incomplete two-plan coverage")
    for k in primary:
        if not equal(primary[k], alt[k]):
            raise ValueError(f"The two plans differ on physical UNIT/MU at {k}")


def jets(form):
    nums, den = form
    out = {}
    for i, (row, shift) in enumerate(zip(ROWS, POWERS, strict=True)):
        parts = [rational_laurent(n, den, shift + 1) for n in nums[2 * i : 2 * i + 2]]
        if any(j.v - shift < -4 for j in parts):
            raise ValueError(f"T1[{row}] requires a canonical weight above four")
        out[row] = [tuple(j.coeff(k + shift) for j in parts) for k in ORDERS]
    return out


def linear(terms):
    out = {r: [[Q(0), Q(0)] for _ in ORDERS] for r in ROWS}
    for (a, b), power, w in terms:
        for r in ROWS:
            for i, (x, y) in enumerate(w[r]):
                if i + power < len(ORDERS):
                    z = out[r][i + power]
                    z[0] += a * x - b * y
                    z[1] += a * y + b * x
    return out


def forms(packed, curvature):
    return {
        "packed_linear": packed,
        "cprime_epsilon2": linear([((1, 0), 2, curvature)]),
        "P_minus_L68": linear([((1, 0), 0, packed), ((1, 0), 2, curvature)]),
        "L67_minus_L68": linear(
            [((Q(1, 2), 0), 0, curvature), ((Q(1, 2), 0), 1, curvature)]
        ),
        "L78_minus_L68": linear(
            [((-1, 0), 0, curvature), ((Q(-1, 2), 0), 1, curvature)]
        ),
    }


def bindings(bank, paper, route):
    m = {t["master"]: t for t in bank["six_line_targets"]}
    edge = route["native_D_to_D0409_and_T1"][3]
    if (edge["D0409_E"], edge["T1_rho"]) != (7, 5) or route["sectors"]["245"] != {
        "D0409_sector": 119,
        "T1_sector": 215,
        "published_rows": [85, 86],
        "words": 549,
    }:
        raise ValueError("D3 does not map to D0409 E7 / T1 ρ5")
    topology = "Topology[{1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0}, "
    if paper["definitions"] != {
        "85": topology + "Insertion[ep^4*sqrtR3]]",
        "86": topology + "Insertion[(ep^3*Mu11*sqrtD5)/z5]]",
    }:
        raise ValueError("Published UNIT or μ11·ρ5² insertion differs")
    roots = {}
    for n, p, root in zip(ROWS, POWERS, ROOTS, strict=True):
        t = m[n]
        if (
            t["canonical_epsilon_power"] != p
            or t["physical_square_root"] != root
            or t["canonical_factor_one_minus_two_epsilon"]
            or t["paper_sector_mask"] != 215
        ):
            raise ValueError(f"Wrong native master binding for T1[{n}]")
        z = mp.sqrt(s95.real(Q(t["independent_native_radicand"])))
        archived = s95.cmpx([t["root_re"], t["root_im"]])
        if abs(z - archived) > mp.mpf("1e-58") * max(1, abs(z)):
            raise ValueError(f"Wrong physical sheet for {root}")
        roots[n] = archived
    return roots


def transports(bank, alt, paper):
    prim = {r["published_row"]: r["coefficients"] for r in bank["canonical"]}
    sec = {r["published_row"]: r["coefficients"] for r in alt["canonical"]}
    rules = paper["master_rules"]
    if rules != {
        **{f"T1[{r},{w}]": "0" for r in ROWS for w in range(3)},
        "T1[85,3]": "F[3,68]",
        "T1[86,3]": "-2 F[3,18]",
    }:
        raise ValueError("The published leading-weight rules differ")
    out = {}
    for r in ROWS:
        cells = []
        for i, (a, b) in enumerate(zip(prim[r], sec[r], strict=True)):
            if (
                i != a["weight"]
                or i != b["weight"]
                or a["absolute_error"] != b["primary_error"]
            ):
                raise ValueError("Mismatched T1 transport indices/bounds")
            x = mp.mpc(a["re"], a["im"])
            y = mp.mpc(b["alternate_re"], b["alternate_im"])
            dx = mp.mpf(a["absolute_error"])
            dy = mp.mpf(b["alternate_error"])
            if i < 3 and (abs(x) > dx or abs(y) > dy):
                raise ValueError("T1 transport violates a published zero")
            cells.append((x, y, dx, dy))
        if len(cells) != 5:
            raise ValueError("Incomplete weight-four T1 transports")
        out[r] = cells
    return out


def contraction(weights, roots, masters, *, selected=ROWS, symbolic=True):
    """Keep both transport values and propagate their separate absolute error bounds."""
    values = [[mp.mpc(0) for _ in ORDERS] for _ in BOUNDARIES]
    bounds = [[mp.mpf(0) for _ in ORDERS] for _ in BOUNDARIES]
    for r in selected:
        c = [mp.mpc(s95.real(x), s95.real(y)) / roots[r] for x, y in weights[r]]
        for j, (s4, s0, b4, b0) in enumerate(masters[r]):
            if symbolic and j < 3:
                continue
            for i, z in enumerate(c[: len(ORDERS) - j]):
                for t, (s, b) in enumerate(((s4, b4), (s0, b0))):
                    values[t][i + j] += z * s
                    bounds[t][i + j] += abs(z) * b
    return values, bounds


def physical(weights, roots, masters, *, selected=ROWS, symbolic=True, mass=parent.MT):
    val, err = contraction(
        weights, roots, masters, selected=selected, symbolic=symbolic
    )
    scale = s95.scale(mass)
    out = {}
    for i, b in enumerate(BOUNDARIES):
        raw = [z.imag * scale for z in val[i]]
        out[b] = s95.encode(raw)
        bounds = [scale * v for v in err[i]]
        out[b]["raw_propagated_bounds"] = [s95.digits(v) for v in bounds]
        out[b]["finite_propagated_bound"] = s95.digits(bounds[-1])
        exponential = sum(
            v * abs((2 * mp.euler) ** (-k)) / mp.factorial(-k)
            for k, v in zip(ORDERS, bounds, strict=True)
        )
        out[b]["finite_with_exp_propagated_bound"] = s95.digits(exponential)
    gaps = [abs((a - b).imag) * scale for a, b in zip(*val, strict=True)]
    out["finite_s4_s0_abs_difference"] = s95.digits(gaps[-1])
    out["finite_s4_minus_s0"] = s95.digits((val[0][-1] - val[1][-1]).imag * scale)
    if any(
        x > scale * (a + b) + mp.mpf("1e-65")
        for x, a, b in zip(gaps, *err, strict=True)
    ):
        raise ValueError(
            "Transport source disagreement exceeds the two propagated bounds"
        )
    return out


def source_classes(cols, f, c):
    a = cols[f"{f}-{c}-total"]
    b = cols[f"{f}-{c}-induced"]
    return {
        "total": a,
        "induced": b,
        "direct": linear([((1, 0), 0, a), ((-1, 0), 0, b)]),
    }


def d0409(roots, masters):
    p = (
        parent.ROOT
        / "reduction/fixtures/two-loop-gg-d0409-e12-215-physical-weights.json.gz"
    )
    from cut245 import read

    d = read(p)
    kinds = {"undotted_215": 85, "paper_mu11_over_D7_215": 86}
    w = {}
    for t in d["terms"]:
        r = kinds[t["raw_basis"]]
        c = ("real", "imaginary").index(t["component"])
        w[r, c] = rational_laurent(t["numerator"], t["denominator"], {85: 5, 86: 4}[r])
    weights = {
        r: [tuple(w[r, i].coeff(k + shift) for i in (0, 1)) for k in ORDERS]
        for r, shift in zip(ROWS, POWERS, strict=True)
    }
    expected = {
        85: ("-7718.5574037154", "8995.0854834272"),
        86: ("-13.6050571772", "-27.0582501861"),
    }
    actual = {}
    for r in ROWS:
        z, _ = contraction(weights, roots, masters, selected=(r,))
        ref = s95.cmpx(expected[r])
        if any(abs(v[-1] - ref) > mp.mpf("6e-11") for v in z):
            raise ValueError(f"Physical D0409 sheet/normalization fails for T1[{r}]")
        actual[r] = {
            b: [s95.digits(v[-1].real), s95.digits(v[-1].imag)]
            for b, v in zip(BOUNDARIES, z, strict=True)
        }
    return actual
