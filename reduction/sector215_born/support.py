"""Check the exact 11-slot support and find which upper-sector words carry weight."""

import hashlib
import json
from fractions import Fraction as Q

from archive import EPSILON, PRIME
from sector213_support import encode_words
from shared_nonplanar_requests import mask
from shared_triangle_chain import FIVE, SIX, chain, load_sources

HELICITIES = 16
FIVE_LINE_MASKS = (87, 151, 213, 94, 158, 220)
CHAIN_FILES = ("native_routing", "h11_light", "h11_zero", "upper_light", "upper_zero")


def residue(x, prime=PRIME):
    q = Q(x)
    return q if prime is None else q.numerator * pow(q.denominator, -1, prime) % prime


EPS = residue(EPSILON)


def affine_residue(coefficients, epsilon=EPS, prime=PRIME):
    constant, slope = coefficients
    value = residue(constant, prime) + epsilon * residue(slope, prime)
    return value if prime is None else value % prime


def packet_columns(packet, light, *, epsilon=EPS, prime=PRIME):
    """Check identical helicity supports and evaluate the mask-247 and 255 weights."""
    native = set()
    parents = {}
    for row in packet["words"]:
        word = tuple(row[0])
        values = row[-1]
        if light:
            shift = row[1]
            cells = [(shift, *values[i : i + 4]) for i in range(0, 4 * HELICITIES, 4)]
        else:
            # The other three D0496 packet columns are auxiliary controls.
            cells = [values[i : i + 5] for i in range(0, 5 * HELICITIES, 5)]
        present = [any(c[1:]) for c in cells]
        if not any(present):
            continue
        if len(word) != 11 or word in native or not all(present):
            raise ValueError("Invalid word or differing physical helicity supports")
        native.add(word)
        if mask(word) not in (247, 255):
            continue
        components = []
        for shift, a, b, c, d in cells:
            inverse = Q(1, 1 << shift) if prime is None else pow(2, -shift, prime)
            x, y = (a + epsilon * c) * inverse, (b + epsilon * d) * inverse
            components.extend((x, y) if prime is None else (x % prime, y % prime))
        parents[word] = components
    return native, parents


def upper_support(native, weights, upper, *, epsilon=EPS, prime=PRIME):
    """Bound support by reachability and witness each surviving label at a fresh field."""
    reachable = set(native)
    active_pivots = set()
    all_tails = set()
    active_tails = set()
    zero = [0] * (2 * HELICITIES)
    for seed, row in upper:
        if mask(seed) != 255 or any(mask(word) == 215 for word in row):
            raise ValueError(
                "Unexpected upper pivot or direct upper-row feed to mask 215"
            )
        tails = {word for word in row if mask(word) == 247}
        all_tails.update(tails)
        if seed not in reachable:
            continue
        reachable.remove(seed)
        reachable.update(word for word in row if word != seed)
        weight = weights.pop(seed, zero)
        if not any(weight):
            raise ValueError("Reachable upper pivot has no independent modular witness")
        active_pivots.add(seed)
        active_tails.update(tails)
        pivot = affine_residue(row[seed], epsilon, prime)
        pivot_inverse = 1 / pivot if prime is None else pow(pivot, -1, prime)
        for word, entry in row.items():
            if word == seed or mask(word) not in (247, 255):
                continue
            factor = affine_residue(entry, epsilon, prime) * pivot_inverse
            values = [
                a - factor * b
                for a, b in zip(weights.get(word, zero), weight, strict=True)
            ]
            weights[word] = values if prime is None else [x % prime for x in values]

    native247 = {w for w in native if mask(w) == 247}
    open247 = {w for w, v in weights.items() if mask(w) == 247 and any(v)}
    open255 = {w for w, v in weights.items() if mask(w) == 255 and any(v)}
    if native247 & active_tails or open247 != native247 | active_tails:
        raise ValueError("Weighted mask-247 support differs from its reachable sources")
    if open255 != {w for w in reachable if mask(w) == 255} or open255 != {
        (1,) * 8 + (0, 0, k) for k in (-2, -1, 0)
    }:
        raise ValueError("Eight-line remainder differs")
    if (
        len(upper),
        len(active_pivots),
        len(native247),
        len(active_tails),
        len(all_tails),
    ) != (81, 62, 75, 222, 318):
        raise ValueError("Upper-row or mask-247 source counts differ")
    return open247 | open255, {
        "loaded_upper_rows": len(upper),
        "upper_rows_nonzero_at_fresh_field": len(active_pivots),
        "open_247_native": len(native247),
        "open_247_active_upper_tails": len(active_tails),
        "all_247_upper_tails_before_weights": len(all_tails),
        "open_247_with_weight": len(open247),
        "open_255_masters": sorted(open255),
    }


def investigate(packet, light, chart, upper, labels, corners, count222):
    if packet["chart"] != chart:
        raise ValueError("Numerator and upper-row charts differ")
    native, parents = packet_columns(packet, light)
    open_parents, report = upper_support(native, parents, upper)
    equations, daughters, counts = chain([native], chart, upper, (223, *SIX, *FIVE))
    if counts[223] != {
        "physical_input_union": 312,
        "triangular_equations": 312,
        "daughters": 1434,
    }:
        raise ValueError("Mask-223 triangle chain differs")
    direct = {w for w in native if mask(w) == 215}
    induced = {w for w in daughters[223] if mask(w) == 215}
    if direct | induced != labels or (
        len(direct - induced),
        len(induced - direct),
        len(direct & induced),
    ) != (16, 387, 35):
        raise ValueError(
            "Native and induced words differ from the mask-215 target selection"
        )

    five_daughters = set.union(*(daughters[m] for m in SIX))
    five = {
        m: {w for w in native | five_daughters if mask(w) == m} for m in FIVE_LINE_MASKS
    }
    mask222 = {w for w in native | daughters[223] if mask(w) == 222}
    if len(mask222) != count222:
        raise ValueError("Native mask-222 support differs from the S126 release")
    prior = (
        {w for w, _ in equations}
        | set.union(*(daughters[m] for m in FIVE))
        | {w for w in native if mask(w).bit_count() in (3, 4)}
        | corners
        | set.union(*five.values())
        | mask222
    )
    if labels & (prior | open_parents):
        raise ValueError(
            "Mask-215 words overlap an earlier selection or an open parent"
        )
    report.update(
        {
            "native_only": len(direct - induced),
            "from_223_only": len(induced - direct),
            "both": len(direct & induced),
            "selected_words": len(labels),
            "earlier_mask_222_words": len(mask222),
            "overlap_with_selected_priors": len(labels & prior),
        }
    )
    return report, five


def run(load):
    # load_sources reads these files internally for the common H11 chain.
    for key in CHAIN_FILES:
        load(key, checksum_only=True)
    _, chart, upper, _ = load_sources()
    words = load("targets")["ordered_targets"]
    labels = {tuple(w) for w in words}
    if (
        len(words) != len(labels)
        or len(labels) != 438
        or any(len(w) != 11 or mask(w) != 215 for w in labels)
    ):
        raise ValueError("Wrong 11-slot native target set")
    corners = {
        tuple(r["word"])
        for r in load("corners")["points"]["500_GeV"]["two_boundary_scalar_integrals"]
    }
    ledger = load("support_ledger")
    s126 = load("mask222_support")
    if len(corners) != 12 or chart != ledger["chart"] or chart != s126["chart"]:
        raise ValueError("Incompatible prior supports")
    combined = {m: set() for m in FIVE_LINE_MASKS}
    result = {}
    for flavour, packet, light in (
        ("n_l^1", "light_packet", True),
        ("n_l^0", "zero_packet", False),
    ):
        report, five = investigate(
            load(packet),
            light,
            chart,
            upper,
            labels,
            corners,
            s126["flavours"][flavour]["mask222_labels"],
        )
        result[flavour] = report
        for m, support in five.items():
            combined[m].update(support)
    # The S151 ledger pins the union across flavours. Three direct words on each
    # of masks 94/158/220 occur in D0496 alone, so compare the union here.
    other = ledger["other_supports_sha256"]
    pinned = {
        87: other["sector87"],
        151: ledger["sector151_labels_sha256"],
        213: other["sector213"],
        94: other["mask94"],
        158: other["mask158"],
        220: other["mask220_open_and_native"],
    }
    for m, support in combined.items():
        digest = hashlib.sha256(json.dumps(encode_words(support)).encode()).hexdigest()
        if digest != pinned[m] or labels & support:
            raise ValueError(f"Mask-{m} labels differ from the tracked prior ledger")
    return result
