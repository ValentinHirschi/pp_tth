"""Check the D061 regulator grids, the accepted native scalar and COLLIER.

The 32-node initial grid predicts every node of the independent 36-node grid.
With all 36 nodes present, the exact rational interpolant of epsilon² I gives
the Laurent coefficients that RustFlow accepted, its leave-one-out and
extrapolation holdouts are checked, and the accepted record can be read
directly from the solver's boundary store.
"""

import argparse
import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parents[1]
GAMMA_E = 0.5772156649015329


def decimal(value):
    q = Fraction(value)
    return Decimal(q.numerator) / Decimal(q.denominator)


def interpolate(rows, component):
    # Multiply by epsilon^2 before Newton interpolation, then convert to powers of epsilon.
    xs = [decimal(row["epsilon"]) for row in rows]
    coefficients = [x * x * Decimal(row["values"][0][component]) for x, row in zip(xs, rows)]
    for order in range(1, len(xs)):
        for i in reversed(range(order, len(xs))):
            coefficients[i] = (coefficients[i] - coefficients[i - 1]) / (xs[i] - xs[i - order])
    powers = [coefficients[-1]]
    for i in reversed(range(len(xs) - 1)):
        powers = [coefficients[i] - xs[i] * powers[0],
                  *(powers[k - 1] - xs[i] * powers[k] for k in range(1, len(powers))), powers[-1]]
    return powers


def polynomial(powers, x):
    value = Decimal(0)
    for a in reversed(powers):
        value = value * x + a
    return value


def norm(values):
    return sum(v * v for v in values).sqrt()


def exact_interpolate(rows, component):
    # Same Newton form in exact rationals, so no rounding enters the reference fit.
    xs = [Fraction(row["epsilon"]) for row in rows]
    coefficients = [x * x * Fraction(row["values"][0][component]) for x, row in zip(xs, rows)]
    for order in range(1, len(xs)):
        for i in reversed(range(order, len(xs))):
            coefficients[i] = (coefficients[i] - coefficients[i - 1]) / (xs[i] - xs[i - order])
    powers = [coefficients[-1]]
    for i in reversed(range(len(xs) - 1)):
        powers = [coefficients[i] - xs[i] * powers[0],
                  *(powers[k - 1] - xs[i] * powers[k] for k in range(1, len(powers))), powers[-1]]
    return powers


def predict(rows, x):
    # Neville evaluation of epsilon² I at x from the given nodes, returned as I(x).
    xs = [decimal(row["epsilon"]) for row in rows]
    out = []
    for component in range(2):
        p = [t * t * Decimal(row["values"][0][component]) for t, row in zip(xs, rows)]
        for order in range(1, len(xs)):
            for i in range(len(xs) - order):
                p[i] = ((x - xs[i + order]) * p[i] + (xs[i] - x) * p[i + 1]) / (xs[i] - xs[i + order])
        out.append(p[0] / (x * x))
    return out


def relative_gap(prediction, row):
    value = [Decimal(v) for v in row["values"][0]]
    return norm([a - b for a, b in zip(prediction, value, strict=True)]) / max(Decimal(1), norm(value))


class Bincode:
    """Minimal reader for bincode's standard configuration (varint lengths)."""

    def __init__(self, data):
        self.data, self.at = data, 0

    def take(self, n):
        chunk = self.data[self.at:self.at + n]
        if len(chunk) != n:
            raise ValueError("truncated boundary store")
        self.at += n
        return chunk

    def u(self):
        tag = self.take(1)[0]
        if tag < 251:
            return tag
        return int.from_bytes(self.take({251: 2, 252: 4, 253: 8, 254: 16}[tag]), "little")

    def i(self):
        z = self.u()
        return (z >> 1) ^ -(z & 1)

    def flag(self):
        value = self.take(1)[0]
        if value > 1:
            raise ValueError("invalid boolean in boundary store")
        return value == 1

    def blob(self):
        return bytes(self.take(self.u()))

    def text(self):
        return self.blob().decode()

    def seq(self, item):
        return [item() for _ in range(self.u())]

    def float(self):
        # Symbolica Float: precision, then tag, zigzag binary exponent, little-endian significand in [1/2, 1).
        precision, data = self.u(), self.blob()
        if data == b"\0":
            return precision, Fraction(0)
        if data[0] not in (1, 2):
            raise ValueError("non-finite stored coefficient")
        zigzag, shift, end = 0, 0, 1
        while True:
            byte = data[end]
            end += 1
            zigzag |= (byte & 0x7F) << shift
            shift += 7
            if not byte & 0x80:
                break
        exponent = (zigzag >> 1) ^ -(zigzag & 1)
        significand = data[end:]
        value = Fraction(int.from_bytes(significand, "little")) * Fraction(2) ** (exponent - 8 * len(significand))
        return precision, -value if data[0] == 2 else value

    def matrix(self):
        return self.seq(lambda: self.seq(self.blob))

    def system(self):
        variant = self.u()
        if variant == 0:
            return self.seq(lambda: (self.blob(), self.matrix()))
        if variant == 1:
            return self.seq(self.blob), self.seq(self.blob), self.seq(self.matrix)
        raise ValueError("unknown stored system")

    def continuation(self):
        if self.u() != 0:
            raise ValueError("unknown stored continuation")
        return self.text(), self.flag(), self.seq(lambda: (self.blob(), self.flag()))

    def identity(self):
        out = {"key": self.text(), "roots": self.seq(lambda: (self.blob(), self.blob())), "epsilon": self.blob()}
        out["system"] = self.system()
        out |= {"basis": self.seq(self.blob), "normalization": self.blob(), "plus_i0": self.flag(),
                "domain": self.text(), "conditions": self.seq(self.blob)}
        out["continuation"] = self.continuation() if self.flag() else None
        return out

    def point(self):
        variant = self.u()
        if variant == 0:
            return "Algebraic", self.point(), self.seq(lambda: (self.blob(), self.u()))
        if variant == 1:
            return "Exact", self.seq(lambda: (self.blob(), self.blob()))
        if variant == 2:
            return "Derived", self.seq(lambda: (self.blob(), self.blob())), self.u(), self.text()
        if variant == 3:
            return "Numerical", self.seq(lambda: (self.blob(), (self.float(), self.float()))), self.u(), self.text()
        raise ValueError("unknown stored point")

    def boundary(self):
        out = {"identity": self.u(), "point": self.point(), "kind": ("Physical", "ContourDetour")[self.u()],
               "range": [self.i(), self.i()],
               "coefficients": self.seq(lambda: self.seq(lambda: (self.float(), self.float())))}
        accuracy = {"verified_digits": self.u(), "working_bits": self.u(), "input_verified_digits": self.u(),
                    "comparison_errors": self.seq(lambda: self.seq(self.float)), "provenance": self.text()}
        evidence = self.u()
        accuracy["evidence"] = ("Recomputed", "Supplied", "KernelEstimate")[evidence]
        if evidence == 2:
            accuracy["kernel_hops_origin"] = (self.u(), self.text())
        out["accuracy"] = accuracy
        return out


def read_boundary_store(path):
    """Decode RustFlow 8e5cb6c `physical-boundaries.bin` (codec 9) without loading the solver."""
    raw = path.read_bytes()
    magic = b"AMFLOW-BOUNDARIES\0\x09"
    if not raw.startswith(magic):
        raise ValueError("unsupported boundary store codec")
    envelope = Bincode(raw[len(magic):])
    header = {"version": envelope.u(), "implementation": envelope.text(), "dependencies": envelope.text(),
              "payload_blake3": envelope.text()}
    payload = envelope.blob()
    if envelope.at != len(envelope.data) or header["version"] != 9:
        raise ValueError("unexpected boundary store envelope")
    body = Bincode(payload)
    identities = body.seq(body.identity)
    boundaries = body.seq(body.boundary)
    if body.u() != 0 or body.at != len(payload):
        raise ValueError("unexpected endpoint records or trailing bytes in boundary store")
    return hashlib.sha256(raw).hexdigest(), header, identities, boundaries


def record_digest(coefficients, errors):
    # Stable over later rewrites of the store: SHA-256 of the exact stored binary values.
    text = json.dumps([[[str(re), str(im)] for (_, re), (_, im) in row] for row in coefficients]
                      + [[str(v) for _, v in row] for row in errors], separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def digits(error, scale):
    # RustFlow's mixed scale: d digits means error <= 10^-d max(1, |c|).
    if error == 0:
        return None
    return math.floor(-math.log10(float(Decimal(error) / max(Decimal(1), scale))))


def symbolic_interval(a, b):
    q = [i - j for i, j in zip(a, b)]
    coefficients = []
    for unit in range(7):
        m, h, s, t, u, v, w = [int(k == unit) for k in range(7)]
        ttbar = 2 * m + h - s - t - u - v - w
        twice_gram = [[0, s, m - t, m - u], [s, 0, m - v, m - w],
                      [m - t, m - v, 2 * m, ttbar], [m - u, m - w, ttbar, 2 * m]]
        numerator = sum(q[i] * q[j] * twice_gram[i][j] for i in range(4) for j in range(4))
        coefficients.append(numerator // 2)
    return coefficients


def physical_family(node):
    inventory = json.loads((BENCH / "one-loop-families.json").read_bytes())
    parent = node["parent"]
    family = next(f for f in inventory["channels"]["gg"]["inventory"]["diagram_families"] if "D061" in f["diagram_names"])
    props = family["family"]["propagators"]
    for order in permutations(props):
        if [p["mass"] for p in order] != parent["masses"]:
            continue
        intervals = [symbolic_interval(a["shift"], b["shift"]) for a, b in combinations(order, 2)]
        if intervals == parent["intervals"]:
            return props
    raise ValueError("the sampled parent differs from D061 as a function of the external invariants")


def collier_coefficients(node, props, executable):
    import numpy as np
    sys.path.insert(0, str(BENCH / "renormalization"))
    from boosted_evanescent_tensors import run_collier

    kin = node["invariants_mt2_mh2_s_t13_t14_t23_t24"]
    events = json.loads((BENCH / "one-loop-probes.json").read_bytes())["ttH_MadLoop"]["runs"]
    event = next(r for r in events if r["id"] == node["event"])
    header = {"h": kin[1], "chart": kin[2:], "momenta": np.array(event["momenta_E_px_py_pz_GeV"], dtype=float) / 173.3}
    key = tuple((p["mass"], tuple(p["shift"])) for p in sorted(props, key=lambda p: (any(p["shift"]), p["mass"], p["shift"])))
    groups = {key: {"rank": 0, "graphs": ["D061"]}}
    out = {}
    for name, mode in (("DD", 2), ("COLI", 1)):
        result = run_collier(executable, groups, header, mode=mode)
        a, b, c = result[0]["C", (0, 0, 0, 0)]
        gamma = float(np.euler_gamma)
        raw = [a, b - gamma * a, c - gamma * b + gamma**2 * a / 2]
        out[name] = [[float(z.real), float(z.imag)] for z in raw]
    return out


def compare_fresh(samples, refined, node):
    # Fresh gg_amf_refinement outputs must reproduce the production nodes exactly.
    matched, seconds = [], []
    for sample in samples:
        n = sample["node"]
        at = Fraction((n - 1) // 2 + 1) * (-1) ** (n - 1) / 180000
        if (not 1 <= n <= len(refined) or Fraction(sample["epsilon"]) != at or sample["target"] != node["target"]
                or sample["parent"] != node["parent"] or sample["grid_size"] != node["grid_size"]
                or sample["max_proposals"] != node["max_proposals"] or sample["prescription"] != "+i0"
                or sample["invariants_mt2_mh2_s_t13_t14_t23_t24"] != node["invariants_mt2_mh2_s_t13_t14_t23_t24"]):
            raise ValueError(f"fresh sample {n} is not a D061 node of the same refinement")
        if [Decimal(v) for v in sample["value"]] != [Decimal(v) for v in refined[n - 1]["values"][0]]:
            raise ValueError(f"fresh sample {n} differs from the production node")
        matched.append(n)
        seconds.append(sample["single_sample_seconds"])
    return {"nodes": sorted(matched), "single_sample_seconds_min_max": [min(seconds), max(seconds)]}


def complete_grid(measurement, base, refined, independent, store):
    node = measurement["refined"]
    # Exact rational interpolants of all 36 refined and all 32 initial nodes.
    exact = [exact_interpolate(refined, j) for j in range(2)]
    base_exact = [exact_interpolate(base, j) for j in range(2)]
    newton = [interpolate(refined, j) for j in range(2)]
    orders = node["scalar_laurent_last"] + 3
    coefficient = [complex(float(exact[0][k]), float(exact[1][k])) for k in range(orders)]
    newton_gap = max(abs(Decimal(newton[j][k]) - decimal(exact[j][k])) for j in range(2) for k in range(orders))
    base_gap = [norm([decimal(exact[j][k] - base_exact[j][k]) for j in range(2)]) for k in range(orders)]
    # Holdouts: the archived 34-node interpolant extrapolates to the two outermost nodes;
    # each degree-34 interpolant predicts the node it omits.
    archived = refined[:-2]
    extrapolation = [relative_gap(predict(archived, decimal(row["epsilon"])), row) for row in refined[-2:]]
    archived_exact = [exact_interpolate(archived, j) for j in range(2)]
    archived_shift = [norm([decimal(exact[j][k] - archived_exact[j][k]) for j in range(2)]) for k in range(orders)]
    leave_one_out = [relative_gap(predict(refined[:k] + refined[k + 1:], decimal(row["epsilon"])), row)
                     for k, row in enumerate(refined)]
    worst = max(range(len(leave_one_out)), key=lambda k: leave_one_out[k])
    tolerance = Decimal(10) ** -node["fit_digits"]
    if max(extrapolation) > tolerance or max(leave_one_out) > tolerance or newton_gap > Decimal(10) ** -120:
        raise ValueError("the 36-node refinement fails its holdouts")
    out = {
        "exact_rational_laurent_minus_two_to_one": [[f"{decimal(exact[0][k]):.40e}", f"{decimal(exact[1][k]):.40e}"]
                                                    for k in range(orders)],
        "max_absolute_newton_145_digit_minus_exact": f"{newton_gap:.3e}",
        "absolute_base_32_minus_refined_36_laurent": [f"{v:.6e}" for v in base_gap],
        "absolute_refined_34_minus_refined_36_laurent": [f"{v:.6e}" for v in archived_shift],
        "extrapolation_34_to_nodes_35_36_relative": [f"{v:.6e}" for v in extrapolation],
        "leave_one_out_max_relative": f"{leave_one_out[worst]:.6e}",
        "leave_one_out_worst_node": worst + 1,
        "internal_consistency_digits": [digits(e, norm([decimal(exact[0][k]), decimal(exact[1][k])]))
                                        for k, e in enumerate(base_gap)],
        "refined_34_to_36_stability_digits": [digits(e, norm([decimal(exact[0][k]), decimal(exact[1][k])]))
                                              for k, e in enumerate(archived_shift)],
    }
    accepted = measurement.get("accepted_scalar")
    if accepted:
        out["accepted"] = check_accepted(accepted, node, exact, base_gap, orders, store)
        values = out["accepted"]["values"]
        laurent = [complex(*values[k]) for k in range(orders)]
    else:
        laurent = coefficient
    out["collier_phase_and_order"] = phase_and_order(laurent, independent)
    return out


def check_accepted(accepted, node, exact, base_gap, orders, store):
    if store:
        sha, header, identities, boundaries = read_boundary_store(store)
        matches = [b for b in boundaries
                   if json.loads(identities[b["identity"]]["domain"]).get("label") == node["parent"]]
        if len(matches) != 1 or matches[0]["kind"] != "Physical" or matches[0]["point"][0] != "Exact":
            raise ValueError("the boundary store does not hold exactly one physical D061 record")
        record, identity = matches[0], identities[matches[0]["identity"]]
        domain = json.loads(identity["domain"])
        found = {"identity_key": identity["key"], "plus_i0": identity["plus_i0"], "range": record["range"],
                 "masses_squared": domain["masses_squared"], "squared_intervals": domain["squared_intervals"],
                 **{k: record["accuracy"][k] for k in ("verified_digits", "working_bits", "input_verified_digits",
                                                        "provenance", "evidence")}}
        for key, value in found.items():
            if accepted[key] != value:
                raise ValueError(f"accepted D061 record differs from the receipt in {key}")
        if record_digest(record["coefficients"], record["accuracy"]["comparison_errors"]) != accepted["record_sha256"]:
            raise ValueError("accepted D061 coefficients differ from the receipt")
        values = [(re, im) for (_, re), (_, im) in (row[0] for row in record["coefficients"])]
        errors = [row[0][1] for row in record["accuracy"]["comparison_errors"]]
        source = {"store_sha256": sha, "store_records": len(boundaries), "codec": header["version"],
                  "stored_payload_blake3": header["payload_blake3"]}
    else:
        values = [tuple(Fraction(v) for v in row) for row in accepted["coefficients"]]
        errors = [Fraction(v) for v in accepted["comparison_errors"]]
        source = {"receipt_only": True}
    for row, text in zip(values, accepted["coefficients"], strict=True):
        if any(abs(Decimal(t) - decimal(v)) > Decimal(10) ** -128 * max(Decimal(1), abs(Decimal(t)))
               for v, t in zip(row, text)):
            raise ValueError("receipt coefficients do not round the stored binary values")
    if accepted["range"] != [-2, node["scalar_laurent_last"]] or not accepted["plus_i0"]:
        raise ValueError("accepted D061 record has the wrong epsilon orders or prescription")
    fit = [norm([decimal(values[k][j] - exact[j][k]) for j in range(2)]) for k in range(orders)]
    scale = [max(Decimal(1), norm([decimal(v) for v in values[k]])) for k in range(orders)]
    if any(f > Decimal(10) ** -100 * s for f, s in zip(fit, scale)):
        raise ValueError("accepted D061 coefficients differ from the 36-node interpolant")
    # RustFlow's comparison error is |initial - refined| per power. Its initial fit runs at the
    # 299-bit precision of the initial samples, so this difference sits near that grid's rounding floor.
    ratio = [decimal(e) / g for e, g in zip(errors, base_gap)]
    if any(abs(r - 1) > Decimal("1e-2") for r in ratio):
        raise ValueError("accepted comparison errors are not the base-refined differences")
    if any(decimal(e) > Decimal(10) ** -accepted["verified_digits"] * s for e, s in zip(errors, scale)):
        raise ValueError("accepted comparison errors exceed the verified digit claim")
    return {**source, "values": [[float(re), float(im)] for re, im in values],
            "max_absolute_accepted_minus_exact_36": f"{max(fit):.3e}",
            "comparison_error_over_recomputed_difference": [f"{r:.6f}" for r in ratio],
            "verified_digits": accepted["verified_digits"]}


def phase_and_order(laurent, independent):
    # The physical sheet, the epsilon power assignment and the raw-measure conversion are each tested
    # by a control that must fail against both COLLIER backends.
    def worst(candidate, target):
        return max(abs(a - b) for name in independent for a, b in zip(candidate, target(name), strict=True))

    def raw(name):
        return [complex(*z) for z in independent[name]]

    def unconverted(name):
        # Undo raw = [a, b - γa, c - γb + γ²a/2], i.e. COLLIER's own normalization.
        a, b, c = raw(name)
        b0 = b + GAMMA_E * a
        return [a, b0, c + GAMMA_E * b0 - GAMMA_E**2 * a / 2]
    result = {
        "accepted": worst(laurent[:3], raw),
        "complex_conjugate_minus_i0": worst([z.conjugate() for z in laurent[:3]], raw),
        "powers_shifted_by_one": worst(laurent[1:4], raw),
        "collier_without_raw_measure_conversion": worst(laurent[:3], unconverted),
    }
    if result["accepted"] > 2e-12 or min(v for k, v in result.items() if k != "accepted") < 1e-6:
        raise ValueError("the D061 phase, power or normalization control failed")
    return result


def timing_summary(timing):
    # Recompute the campaign arithmetic from the runner rows and sample file times.
    stamp = lambda text: datetime.fromisoformat(text).astimezone(timezone.utc)
    slices = timing["slices"]
    windows = [(stamp(s["ended_utc"]).timestamp() - s["runner_seconds"], stamp(s["ended_utc"]).timestamp(), s)
               for s in slices]

    def slot(t):
        hits = [i for i, (a, b, _) in enumerate(windows) if a <= t <= b]
        if len(hits) != 1:
            raise ValueError("a sample time lies outside the recorded slices")
        return hits[0]
    samples = [("base", n + 1, stamp(t).timestamp()) for n, t in enumerate(timing["sample_mtimes_utc"]["base_8192"])]
    samples += [("refined", n + 1, stamp(t).timestamp()) for n, t in enumerate(timing["sample_mtimes_utc"]["refined"])]
    last = samples[-1]
    completion = slot(last[2])
    gaps = {"base": [], "refined": []}
    for (k0, _, t0), (k1, _, t1) in zip(samples, samples[1:]):
        if k0 == k1 and slot(t0) == slot(t1):
            gaps[k1].append(t1 - t0)
    before = slices[:completion]
    if sum(s["new_samples"] for s in before) != len(samples) - 1:
        raise ValueError("runner sample counts do not account for the D061 nodes")
    offset = last[2] - windows[completion][0]
    measured = sum(s["runner_seconds"] for s in before)
    def stats(values):
        return [round(min(values), 1), round(median(values), 1), round(max(values), 1), len(values)]
    out = {"measured_slices": len(before), "measured_runner_seconds": round(measured, 1),
           "completion_offset_seconds": round(offset, 1),
           "measured_plus_completion_offset_seconds": round(measured + offset, 1),
           "base_interval_seconds_min_median_max_count": stats(gaps["base"]),
           "refined_interval_seconds_min_median_max_count": stats(gaps["refined"])}
    return out


def check(measurement, executable, store=None, fresh=None):
    grid = measurement["initial"]
    node = measurement["refined"]
    rows = grid["base_grid"]
    index = node["node"] - 1
    if (not 0 <= index < 36 or node["target"] != [1] * 5 or node["grid_size"] != 36
            or Fraction(node["epsilon"]) != Fraction((index // 2 + 1) * (-1)**index, 180000)):
        raise ValueError("the diagnostic requires a refined D061 unit-pentagon node")
    if len(rows) != 32:
        raise ValueError("missing base samples")
    for i, row in enumerate(rows):
        expected = Fraction((i // 2 + 1) * (-1)**i, 16000)
        if Fraction(row["epsilon"]) != expected or row["n"] != i + 1 or len(row["values"]) != 1:
            raise ValueError("wrong grid, node order or scalar multiplicity")
    seen = set()
    for replay in grid["retry_checked_nodes"]:
        if replay["n"] in seen or not 1 <= replay["n"] <= len(rows):
            raise ValueError("invalid repeated base-grid node")
        seen.add(replay["n"])
        reference = rows[replay["n"] - 1]
        if replay["key"] == reference["key"] or replay["payload_blake3"] != reference["payload_blake3"]:
            raise ValueError("base-grid cache comparison failed")
    props = physical_family(node)
    fitted = [interpolate(rows, j) for j in range(2)]
    epsilon = decimal(node["epsilon"])
    prediction = [polynomial(fit, epsilon) / epsilon**2 for fit in fitted]
    measured = [Decimal(x) for x in node["value"]]
    difference = norm([a - b for a, b in zip(measured, prediction)])
    relative = difference / max(Decimal(1), norm(measured))
    if relative > Decimal(10) ** -node["fit_digits"]:
        raise ValueError("the independent regulator node exceeds the requested fit precision")
    holdouts = measurement.get("refined_checkpoints")
    extra = {}
    if holdouts:
        if holdouts["system_key"] != grid["system_key"] or holdouts["max_steps"] != grid["retry_max_proposals"]:
            raise ValueError("refined checkpoints belong to a different flow")
        residuals_by_node = []
        for k, row in enumerate(holdouts["rows"]):
            at = Fraction((k // 2 + 1) * (-1)**k, 180000)
            if k >= node["grid_size"] or row["n"] != k + 1 or Fraction(row["epsilon"]) != at or len(row["values"]) != 1:
                raise ValueError("invalid production refinement sequence")
            x = decimal(at)
            value = [Decimal(v) for v in row["values"][0]]
            if k == index and value != measured:
                raise ValueError("standalone and production sample values differ")
            gap = norm([polynomial(f, x) / x**2 - a for f, a in zip(fitted, value, strict=True)])
            residuals_by_node.append(gap / max(Decimal(1), norm(value)))
        if max(residuals_by_node) > Decimal(10) ** -node["fit_digits"]:
            raise ValueError("a production refinement exceeds the requested fit precision")
        extra = {"refined_checkpoint_count": len(residuals_by_node),
                 "max_relative_refined_difference": str(max(residuals_by_node))}
        if len(holdouts["rows"]) >= 5:
            # The first four regular coefficients of epsilon² I give poles through epsilon¹.
            fine = [interpolate(holdouts["rows"], j) for j in range(2)]
            extra["refined_laurent_minus_two_to_one"] = [
                [str(fine[0][i]), str(fine[1][i])] for i in range(4)
            ]
            extra["absolute_base_refined_laurent_differences"] = [
                str(norm([fine[j][i] - fitted[j][i] for j in range(2)])) for i in range(4)
            ]
        if fresh:
            extra["fresh_refined_samples"] = compare_fresh(fresh, holdouts["rows"], node)
    independent = collier_coefficients(node, props, executable) if executable else measurement["collier_raw_laurent"]
    if set(independent) != {"DD", "COLI"}:
        raise ValueError("both scalar algorithms are required")
    laurent = [complex(float(fitted[0][k]), float(fitted[1][k])) for k in range(3)]
    residuals = {name: [abs(a - complex(*b)) for a, b in zip(laurent, coeffs, strict=True)] for name, coeffs in independent.items()}
    if max(v for row in residuals.values() for v in row) > 2e-12:
        raise ValueError("the independent scalar poles or finite term differ")
    if holdouts and len(holdouts["rows"]) == node["grid_size"]:
        extra["complete_refinement"] = complete_grid(measurement, rows, holdouts["rows"], independent, store)
    elif store or fresh:
        raise ValueError("the store and fresh-sample checks need all production refinement nodes")
    if "campaign_timing" in measurement:
        extra["campaign_timing"] = timing_summary(measurement["campaign_timing"])
        if extra["campaign_timing"] != measurement["campaign_timing"]["summary"]:
            raise ValueError("campaign timing summary differs from the runner rows and sample times")
    return {
        "base_samples": len(rows), "identical_base_payloads_on_retry": len(grid["retry_checked_nodes"]),
        "independent_node_epsilon": node["epsilon"], "base_grid_prediction": list(map(str, prediction)),
        "absolute_difference": str(difference), "relative_difference": str(relative),
        "raw_initial_grid_laurent_minus_two_to_zero": [[z.real, z.imag] for z in laurent],
        "collier_raw_laurent": independent, "collier_absolute_differences": residuals,
        **extra,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement", type=Path)
    parser.add_argument("--sample", type=Path, help="check fresh gg_amf_refinement output against the archived initial grid")
    parser.add_argument("--collier", type=Path, help="execute the native COLLIER tensor driver in each backend")
    parser.add_argument("--boundaries", type=Path,
                        help="RustFlow physical-boundaries.bin holding the accepted D061 scalar")
    parser.add_argument("--refined-samples", type=Path, nargs="+", default=[],
                        help="fresh gg_amf_refinement outputs to compare node by node")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 145
        measurement = json.loads(args.measurement.read_bytes())
        if args.sample:
            measurement["refined"] = json.loads(args.sample.read_bytes())
        fresh = [json.loads(path.read_bytes()) for path in args.refined_samples]
        result = check(measurement, args.collier, args.boundaries, fresh)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
