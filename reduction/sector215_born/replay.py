"""Compute the two fixed-event Born interferences from their exact mask-215 coefficients."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "reduction/cluster"), str(HERE)]
from archive import ADDITIONAL, BASIS_FIELD, EPSILON, ORIGINAL, PRIME
from sector213_rational import pmul, rational_laurent

ORDERS = range(-4, 1)
ROWS = {5, 6, 7, 8, 17, 18, 19, 20, 21, 39, 40, 41, 42, 43, 44, 45, 46, 78, 79}
SIX_LINE = {78, 79}
TRANSPORT_ONLY = {18, 19, 21, 45, 46, 78, 79}
BOUNDARIES = ("s4", "s0")
RAW = "twice_real_raw_measure_GeV_minus2"
EXP = "finite_with_exp_2gammaE_epsilon_GeV_minus2"
BINARY = "binary64_173.3"
DECIMAL = "decimal_1733/10"
MASSES = {BINARY: Q.from_float(173.3), DECIMAL: Q(1733, 10)}
FILES = json.loads((HERE / "inputs.json").read_bytes())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def data(key, *, checksum_only=False):
    info = FILES[key]
    path = ROOT / info["path"]
    raw = path.read_bytes()
    require(
        hashlib.sha256(raw).hexdigest() == info["sha256"],
        f"Input digest differs: {path.name}",
    )
    if not checksum_only:
        return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def real(q):
    return mp.mpf(q.numerator) / q.denominator


def cmpx(z):
    return mp.mpc(*map(mp.mpf, z))


def digits(value, n=35):
    return mp.nstr(value, n)


def physics_inputs(packet):
    bank = data("primary")
    alt = data("alternate")
    basis = data("basis")["D0409_all"]
    require(
        bank["native_event"] == alt["native_event"] == basis["event"]
        and packet["event"] == bank["native_event"]["coordinates"],
        "Incompatible reduction and master events",
    )
    h, s, t13, t14, t23, t24 = map(Q, packet["event"])
    require(
        h == Q.from_float(125.0**2 / 173.3**2) and s == 16 * h,
        "Wrong archived mass or energy",
    )
    crossed = [s + t13 + t23 - h - 2, s + t14 + t24 - h - 2, t13 - 1, s, t24 - 1, 1, h]
    require(
        crossed == list(map(Q, bank["top_crossed_paper_chart"])),
        "Wrong outgoing top exchange",
    )
    root_record = data("roots")
    require(
        root_record["top_crossed_paper_chart"] == bank["top_crossed_paper_chart"],
        "Wrong root chart",
    )
    roots = physical_roots(root_record["roots"], bank["six_line_targets"])
    masters = master_tables(bank, alt)
    return roots, masters, basis[BASIS_FIELD]


def physical_roots(lower_roots, six_line_targets):
    """Evaluate the positive principal roots on the top-crossed chart."""
    roots = {"one": mp.mpc(1)}
    root_entries = [(r["root"], r["radicand"], r["re"], r["im"]) for r in lower_roots]
    root_entries += [
        (
            r["physical_square_root"],
            r["independent_native_radicand"],
            r["root_re"],
            r["root_im"],
        )
        for r in six_line_targets
        if r["master"] in SIX_LINE
    ]
    for name, radicand, re, im in root_entries:
        z = mp.sqrt(real(Q(radicand)))
        require(
            abs(z - cmpx([re, im])) < mp.mpf("1e-60") * max(1, abs(z)),
            f"Wrong physical sheet for {name}",
        )
        roots[name] = z
    return roots


def master_tables(bank, alt):
    alt_rows = {r["published_row"]: r for r in alt["canonical"]}
    masters = {}
    for r in bank["canonical"]:
        row = r["published_row"]
        if row not in ROWS:
            continue
        cells = []
        for k, (x, y) in enumerate(
            zip(r["coefficients"], alt_rows[row]["coefficients"], strict=True)
        ):
            require(
                k == x["weight"] == y["weight"]
                and x["absolute_error"] == y["primary_error"],
                f"Inconsistent transported coefficient T1[{row},{k}]",
            )
            cells.append(
                (
                    cmpx([x["re"], x["im"]]),
                    cmpx([y["alternate_re"], y["alternate_im"]]),
                    mp.mpf(x["absolute_error"]),
                )
            )
        require(len(cells) == 5, f"Missing transport weight in T1[{row}]")
        masters[row] = cells
    require(masters.keys() == ROWS, "Incomplete physical master basis")
    return masters


def residue(poly, point, prime):
    value = 0
    for q in reversed(poly):
        value = (point * value + q.numerator * pow(q.denominator, -1, prime)) % prime
    return value


def decoded(value):
    n, d = value
    return list(map(Q, n)), list(map(Q, d))


def canonical_weights(column, names, links, prime, point):
    """Convert the 17 ordinary plus two six-line directions onto the published T1 rows."""
    ordinary = {}
    checks = []
    for name, pair in zip(names, column["ordinary"], strict=True):
        ordinary[name] = [decoded(x) for x in pair]
        for n, d in ordinary[name]:
            checks.append(
                residue(n, point, prime)
                * pow(residue(d, point, prime), -1, prime)
                % prime
            )
    require(
        checks == column["fresh_field"] and len(checks) == 34,
        "Failed the independent modular elimination",
    )
    terms = defaultdict(list)
    for link in links:
        require(link["used_in_this_fit"], "Unexpected unused direction")
        ln, ld = decoded([link["numerator"], link["denominator"]])
        row = link["canonical"]
        for component, (n, d) in enumerate(ordinary[link["raw"]]):
            terms[row].append(
                (component, pmul(ln, n), pmul(ld, d), link["also_divide_by_root"])
            )
    require(
        {k: v[0] for k, v in column["six_line"].items()}
        == {"78": "sqrtC2", "79": "sqrtD5"},
        "Wrong six-line normalization",
    )
    for row, (root, parts) in column["six_line"].items():
        for component, part in enumerate(parts):
            n, d = decoded(part)
            terms[int(row)].append((component, n, d, root))
    require(terms.keys() == ROWS, "Wrong canonical row support")
    weights, roots = {}, {}
    for row, cells in terms.items():
        summed = defaultdict(lambda: [Q(0), Q(0)])
        for component, n, d, root in cells:
            require(roots.setdefault(row, root) == root, "Mixed roots in one T1 row")
            jet = rational_laurent(n, d, 1)
            for k, c in enumerate(jet.c, jet.v):
                summed[k][component] += c
        require(
            all(k >= -4 or not any(c) for k, c in summed.items()),
            f"T1[{row}] needs weight five",
        )
        weights[row] = [tuple(summed[k]) for k in ORDERS]
    return weights, roots


def linear(terms):
    """Combine spin fits or weight classes exactly before any numerical contraction."""
    out = {r: [[Q(0), Q(0)] for _ in ORDERS] for r in ROWS}
    for factor, power, weights in terms:
        for r, jet in weights.items():
            for i, (x, y) in enumerate(jet):
                if i + power < len(jet):
                    dst = out[r][i + power]
                    dst[0] += factor * x
                    dst[1] += factor * y
    return out


def contract(weights, root_names, roots, masters, rows=ROWS):
    """Convolve the signed Laurent weights with canonical T1 orders zero through four."""
    total = {b: [mp.mpc(0) for _ in ORDERS] for b in BOUNDARIES}
    bound = [mp.mpf(0) for _ in ORDERS]
    per_row = {}
    for r in sorted(rows):
        z = [mp.mpc(real(q[0]), real(q[1])) / roots[root_names[r]] for q in weights[r]]
        per_row[r] = mp.fsum(c * masters[r][4 - i][0] for i, c in enumerate(z))
        for i, (s4, s0, uncertainty) in enumerate(masters[r]):
            for j in range(len(z) - i):
                total["s4"][i + j] += z[j] * s4
                total["s0"][i + j] += z[j] * s0
                bound[i + j] += (abs(z[j].real) + abs(z[j].imag)) * uncertainty
    return total, bound, per_row


def scale(mt):
    """2 Re(-i z) = 2 Im(z) in the native two-loop phase convention."""
    return 2 / ((16 * mp.pi**2) ** 2 * real(mt))


def exponential(raw):
    return mp.fsum(
        x * (2 * mp.euler) ** (-k) / mp.factorial(-k)
        for k, x in zip(ORDERS, raw, strict=True)
    )


def encode(raw):
    return {
        "raw": [digits(x) for x in raw],
        "finite_with_exp": digits(exponential(raw)),
    }


def physical(total, mt):
    return {b: encode([z.imag * scale(mt) for z in total[b]]) for b in BOUNDARIES}


def assemble_form(w, roots, masters, names):
    total, errors, per = contract(w, names, roots, masters)
    out = {label: physical(total, mt) for label, mt in MASSES.items()}
    norm = scale(MASSES[BINARY])
    out["s4_minus_s0_binary64"] = encode(
        [norm * (a - b).imag for a, b in zip(total["s4"], total["s0"], strict=True)]
    )
    out["transport_L1_binary64"] = encode([norm * x for x in errors])
    out["s4_finite_by_master_binary64"] = {
        r: digits(v.imag * norm) for r, v in per.items()
    }
    return out


def check_amplitudes(weights, root_names, roots, masters, reference, column):
    """Compare both complex components of the lower and six-line sums on each boundary."""
    require(
        set(map(int, reference)) == set(ORDERS),
        f"Incomplete amplitude check for {column}",
    )
    max_gap = mp.mpf(0)
    for index, rows in enumerate((ROWS - SIX_LINE, SIX_LINE)):
        part = "ordinary" if index == 0 else "six_line"
        amplitudes, _, _ = contract(weights, root_names, roots, masters, rows)
        for boundary, series in amplitudes.items():
            for order, value in zip(ORDERS, series, strict=True):
                expected = reference[str(order)][boundary][index]
                for actual, stored in zip(
                    (value.real, value.imag), expected, strict=True
                ):
                    target = mp.mpf(stored)
                    gap = abs(actual - target) / max(1, abs(target))
                    require(
                        gap < mp.mpf("5e-28"),
                        f"Amplitude replay differs for {column}/{part}/{boundary}/{order}: {gap}",
                    )
                    max_gap = max(max_gap, gap)
    return max_gap


def fit_forms(lin, c):
    return {
        "packed_linear": lin,
        "quadratic_term": linear([(1, 2, c)]),
        "full_quadratic_minus_L68": linear([(1, 0, lin), (1, 2, c)]),
        "L67_minus_L68": linear([(Q(1, 2), 0, c), (Q(1, 2), 1, c)]),
        "L78_minus_L68": linear([(-1, 0, c), (-Q(1, 2), 1, c)]),
    }


def check_full_shift(packed, full, *, mass_label=BINARY):
    """Recover c' recursively from the packed column, up to rounding of 3c'."""
    for boundary in BOUNDARIES:
        lin = list(map(mp.mpf, packed[mass_label][boundary]["raw"]))
        quotient = []
        for value in lin:
            previous = quotient[-1] if quotient else 0
            quotient.append((value - 3 * previous) / 2)
        predicted = [a + b for a, b in zip(lin, [0, 0, *quotient[:-2]], strict=True)]
        observed = full[mass_label][boundary]
        for target, actual in zip(
            [*predicted, exponential(predicted)],
            [*observed["raw"], observed["finite_with_exp"]],
            strict=True,
        ):
            require(
                abs(target - mp.mpf(actual)) < mp.mpf("8e-28"),
                f"Full spin-fit shift fails the packed-column reconstruction at {boundary}",
            )


def weight_classes(total, induced):
    return {
        "native_plus_223": total,
        "from_223": induced,
        "native_direct": linear([(1, 0, total), (-1, 0, induced)]),
    }


def spin_variations(cells, form):
    packed = weight_classes(cells["n_l0-total-19"], cells["col18-induced"])
    curvature = weight_classes(cells["cprime-total"], cells["cprime-induced"])
    fits = {}
    for name, lin in packed.items():
        c = curvature[name]
        fits[name] = {key: form(ws) for key, ws in fit_forms(lin, c).items()}
        check_full_shift(
            fits[name]["packed_linear"], fits[name]["full_quadratic_minus_L68"]
        )
        # Separate Cartesian-to-native conversion makes the packed slope differ slightly from 3*c'.
        roundoff = form(linear([(1, 0, lin), (-2, 0, c), (-3, 1, c)]))[BINARY]
        require(
            max(abs(mp.mpf(z)) for b in BOUNDARIES for z in roundoff[b]["raw"])
            < mp.mpf("8e-28"),
            "Packed linear spin correction disagrees with the directly fitted curvature",
        )
    return fits


def cumulatives(flav, tag, central, priors):
    """Add S95 and S126 to the tracked S151 selection in a single mass convention."""
    s151, s126, s94 = priors
    long_name = "n_l^1_D0937+D0939" if tag == "n_l1" else "n_l^0_D0496"
    base = s151["flavours"][long_name]["boundaries"]
    s126 = s126["flavours"][flav]["born_route_A"]
    tail = s94["increment_94_plus_158_Born_interference_GeV_minus2_s4"][long_name]
    out = {}
    for label, mt in MASSES.items():
        factor = real(MASSES[BINARY] / mt)
        with215 = {}
        for b in BOUNDARIES:
            p = base[b]["cumulative_previous_plus_87_plus_213_plus_151"]
            terms = [factor * mp.mpf(x) for x in p[RAW]]
            u = s126[label][b]
            require(mp.mpf(u[RAW]["-5"]) == 0, "Unexpected fifth pole in mask 222")
            m222 = [mp.mpf(u[RAW][str(i)]) for i in ORDERS]
            m215 = list(map(mp.mpf, central[label][b]["raw"]))
            with215[b] = encode(
                [a + c + d for a, c, d in zip(terms, m222, m215, strict=True)]
            )
            back = (
                factor * mp.mpf(p[EXP])
                + mp.mpf(u[EXP])
                + mp.mpf(central[label][b]["finite_with_exp"])
            )
            require(
                abs(mp.mpf(with215[b]["finite_with_exp"]) - back) < mp.mpf("2e-33"),
                "Cumulative exponential differs from the separate published finite parts",
            )
        info = {
            "raw_finite": digits(
                mp.mpf(with215["s4"]["raw"][-1]) + factor * mp.mpf(tail["raw_finite"]),
                12,
            ),
            "finite_with_exp": digits(
                mp.mpf(with215["s4"]["finite_with_exp"])
                + factor * mp.mpf(tail["exp_2gammaE_finite"]),
                12,
            ),
        }
        out[label] = {
            "prior_87_213_151_plus_222_plus_215": with215,
            "also_94_158_s4_finite_12_digits": info,
        }
    # Only the overall phase depends on the external normalization mass. This
    # identity also catches a column taken from the other mass convention.
    pure = {m: v["prior_87_213_151_plus_222_plus_215"] for m, v in out.items()}
    mass_ratio = real(MASSES[BINARY] / MASSES[DECIMAL])
    for boundary in BOUNDARIES:
        decimal = pure[DECIMAL][boundary]
        binary = pure[BINARY][boundary]
        for x, y in zip(
            [*decimal["raw"], decimal["finite_with_exp"]],
            [*binary["raw"], binary["finite_with_exp"]],
            strict=True,
        ):
            expected = mass_ratio * mp.mpf(y)
            require(
                mp.almosteq(mp.mpf(x), expected, rel_eps=mp.mpf("2e-32"), abs_eps=0),
                f"Mixed mass normalizations in the restricted {flav} cumulative at {boundary}",
            )
    return out


def replay(coefficient_path=None):
    mp.mp.dps = 80
    published = data("coefficients")
    if coefficient_path is None:
        packet = published
    else:
        raw = Path(coefficient_path).read_bytes()
        packet = json.loads(gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw)
        require(packet == published, "Recalculated coefficient packet differs from the published handoff")
    roots, masters, links = physics_inputs(packet)
    cells = {}
    root_names = None
    columns = packet["columns"]
    require(
        set(columns) == set(ORIGINAL + ADDITIONAL),
        "Missing fitted spin or control column",
    )
    prime = packet["fresh_prime"]
    q = Q(packet["fresh_epsilon"])
    require((prime, q) == (PRIME, Q(EPSILON)), "Wrong held-out field")
    point = q.numerator * pow(q.denominator, -1, prime) % prime
    maxgap = mp.mpf(0)
    depth = {}
    for col, v in columns.items():
        w, names = canonical_weights(
            v, packet["ordinary_directions"], links, prime, point
        )
        require(
            root_names is None or root_names == names, "Inconsistent master root labels"
        )
        root_names = names
        cells[col] = w
        depth[col] = max(
            (
                -k
                for values in w.values()
                for k, z in zip(ORDERS, values, strict=True)
                if any(z)
            ),
            default=0,
        )
        maxgap = max(
            maxgap,
            check_amplitudes(w, names, roots, masters, v["amplitude_check"], col),
        )

    def form(w):
        return assemble_form(w, roots, masters, root_names)

    priors = [data(k) for k in ("s151", "s126", "s94_158")]
    require(
        priors[1]["chart"] == priors[2]["chart_h_s_t13_t14_t23_t24"] == packet["event"],
        "Incompatible cumulative events",
    )
    require(
        all(Q(priors[1]["top_mass_GeV"][m][0]) == v for m, v in MASSES.items()),
        "Incompatible S126 mass normalizations",
    )
    out = {
        "schema": "pp-tth-mask215-born-reassembly-v1",
        "event_h_s_t13_t14_t23_t24": packet["event"],
        "orders": list(ORDERS),
        "mass_normalizations": {k: str(v) for k, v in MASSES.items()},
        "checked_modular_coefficients": len(cells) * 34,
        "checked_real_amplitude_components": len(cells)
        * len(ORDERS)
        * len(BOUNDARIES)
        * 2
        * 2,
        "highest_master_weight_by_column": depth,
        "maximum_scaled_archive_difference": digits(maxgap, 7),
        "transport_only_rows": sorted(TRANSPORT_ONLY),
        "scope": "Bare unaveraged Born interference in GeV^-2 at the 500 GeV event, native mask 215 plus its mask-223 feed. Cumulatives cover only the named selections.",
        "flavours": {},
    }
    for tag, flav in (("n_l1", "n_l^1"), ("n_l0", "n_l^0")):
        weights = weight_classes(cells[tag + "-total-16"], cells[tag + "-induced-16"])
        direct = weights["native_direct"]
        for r in ROWS:
            require(
                not any(direct[r][0])
                and (not any(direct[r][1]) or masters[r][0][:2] == (0, 0)),
                "An unexpected native direct term contributes above the double pole",
            )
        cls = {name: form(ws) for name, ws in weights.items()}
        block = {
            "classes": cls,
            "cumulatives": cumulatives(flav, tag, cls["native_plus_223"], priors),
        }
        if tag == "n_l0":
            block["spin_fit_variation"] = spin_variations(cells, form)
            block["route_C_minus_A"] = form(
                linear(
                    [(1, 0, cells["n_l0-total-17"]), (-1, 0, cells["n_l0-total-16"])]
                )
            )
            block["vanishing_colour_fit_noise"] = form(cells["n_l0-total-18"])
        else:
            block["orientation_pair_minus_twice_D0937"] = form(cells["n_l1-total-19"])
        out["flavours"][flav] = block
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--support",
        action="store_true",
        help="also check the native support of both flavours",
    )
    parser.add_argument(
        "--coefficients",
        type=Path,
        help="use a recalculated signed coefficient packet (JSON or gzip) for the archived event",
    )
    args = parser.parse_args()
    result = replay(args.coefficients)
    if args.support:
        import support

        result["support"] = support.run(data)
    print(json.dumps(result, indent=2, sort_keys=True))
