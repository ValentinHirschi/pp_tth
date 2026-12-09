#!/usr/bin/env python3
"""Replay the two fixed-event heavy-flavour UV additions with Python's standard library."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import independent_currents

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EVENTS = (("authors_1tev", "authors", "1tev"), ("archived_500gev", "archived", "500gev"))
POWERS = range(-4, 1)
GRAM = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4), (4, 4, 24))
CF, TF = 4 / 3, 0.5
LOOP = 1 / (16 * math.pi**2)
ZETA3 = 1.2020569031595943
EXPECTED_COUNTS = {
    "open_H": 6,
    "box": 6,
    "triangle_S": 2,
    "triangle_R1": 2,
    "triangle_R2": 2,
    "compton_R1": 4,
    "compton_R2": 4,
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return json.load(f)


def digest(path):
    with path.open("rb") as f:
        result = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            result.update(chunk)
        return result.hexdigest()


def z(value):
    if isinstance(value, dict):
        return complex(value["re"], value["im"])
    return complex(*value)


def close(actual, expected, label, atol=3e-11, rtol=3e-13):
    if actual is None or expected is None:
        require(actual == expected, f"{label}: inconsistent missing coefficient")
    else:
        require(abs(actual - expected) <= atol + rtol * abs(expected), f"{label}: {actual} vs {expected}")


def series(values, first=-2):
    return {first + i: z(x) for i, x in enumerate(values)}


def shift(row, ratio):
    """Multiply a Laurent series by ratio**epsilon, through its known depth."""
    log = math.log(ratio)
    return {
        q: sum(x * log ** (q - j) / math.factorial(q - j) for j, x in row.items() if j <= q) for q in row
    }


def product(a, b, q):
    """Return None when a missing coefficient can contribute, even if all known terms vanish."""
    if q > min(max(a) + min(b), max(b) + min(a)):
        return None
    return sum(x * b.get(q - j, 0) for j, x in a.items())


def add_known(*values):
    return None if None in values else sum(values)


def interference(born, loop):
    return 2 * sum(
        b.conjugate() * gram * a
        for b, row in zip(born, GRAM, strict=True)
        for gram, a in zip(row, loop, strict=True)
    )


def scheme(mt, mu2):
    log = math.log(mu2) - 2 * math.log(mt)
    p2 = math.pi**2
    A = [1, log, log**2 / 2 + p2 / 12, log**3 / 6 + p2 * log / 12 - ZETA3 / 3]
    mass = {k - 1: -CF * sum(v * A[k - j] for j, v in enumerate([3, 4, 8, 16][: k + 1])) for k in range(4)}
    zh = {k - 1: (4 * TF / 3) * v for k, v in enumerate(A)}
    zg = {j: 2 * (v - (11 if j == -1 else 0)) for j, v in mass.items()}
    decoupling = {j: zh[j] for j in range(3)}
    mass2 = {
        p: 4 * CF * TF * v + product(decoupling, mass, p)
        for p, v in zip(range(-2, 1), [-0.5, 5 / 12, 143 / 24 + 13 * log / 6 + log**2 / 2 - 2 * p2 / 3])
    }
    # Czakon–Mitov–Moch Eq. (24) gives the complete renormalized two-gluon
    # external slot. Combine it with Z_Q, Z_m, Z_a and the one-loop products.
    ca = 3
    ext_cf = [0, -0.5, -log - 15 / 4]
    ext_ca = [35 / 36, 13 * log / 18 - 5 / 8, -5 * log / 4 + log**2 / 9 + 13 / 48 + 13 * p2 / 216]
    top = [0, 0.25 + log, 947 / 72 + 11 * log / 6 + 1.5 * log**2 - 5 * p2 / 4]
    beta1_h = -TF * (20 * ca / 3 + 4 * CF)
    za_finite = 4 * TF * (CF * (15 / 4 + log) + ca * (-8 / 9 + 5 * log / 3))
    z2b = {}
    for i, p in enumerate(range(-2, 1)):
        ext = 4 * TF * (CF * ext_cf[i] + ca * ext_ca[i])
        zq = 4 * CF * TF * top[i] + product(decoupling, mass, p)
        za_cross = -11 * zh[p + 1] + {-1: -beta1_h / 2, 0: za_finite}.get(p, 0)
        z2b[p] = ext + zq + mass2[p] + za_cross
    return zh, zg, mass, mass2, z2b


def analytic_light(current, s_hat, mu2):
    # W = -2 TF/3 times the massless bubble's regular gamma and scale factors
    # divided by (1-eps)(1-2eps/3)(1-2eps), including one native loop factor.
    x = complex(math.log(mu2 / s_hat), math.pi)
    w0 = -2 * TF / 3 * LOOP
    return dict(
        zip(
            range(-2, 3),
            [
                0j,
                0j,
                current * w0,
                current * w0 * (11 / 3 + x),
                current * w0 * (85 / 9 + 11 * x / 3 + x * x / 2 - math.pi**2 / 12),
            ],
        )
    )


def check_vectors(actual, expected, label, atol, rtol=3e-13):
    require(actual.keys() == expected.keys(), f"{label}: incorrect Laurent powers")
    for p in actual:
        close(actual[p], expected[p], f"{label}, epsilon^{p}", atol, rtol)


def check_events_and_projections(event, n, c, packet, public, full_colours):
    b = public["channels"]["gg"]
    rows, graph_reports = n["projections"], n["graph_reports"]
    born = [[z(x) for x in r["born"]] for r in b["helicities"]]
    labels = n["helicity_labels"]
    require(len(born) == len(labels) == len({tuple(h) for h in labels}) == 16, "incomplete helicity set")
    raw_full = packet["full"]
    fr = raw_full["result"]
    for doc in (n, raw_full, packet["light"]):
        require(
            doc["momenta"] == public["kinematics"]["momenta"]
            and doc["top_mass"] == public["kinematics"]["top_mass"],
            "event mismatch",
        )
    for rows_h in (b["helicities"], fr["helicities"], full_colours):
        require([h["helicities"] for h in rows_h] == labels, "helicity ordering mismatch")
    bb = sum(interference(h, h).real for h in born)
    for value in (
        2 * n["born_spin_colour_sum"],
        2 * b["born_spin_colour_sum"],
        2 * fr["born"],
        c["born_2BB_hv"],
    ):
        close(bb, value, "Born normalization", 0, 1e-14)
    require(
        n["output_last_power"] == raw_full["complete_through_epsilon_power"] == 2
        and raw_full["channel"] == "gg"
        and fr["n_light"] == 5,
        "full depth or flavour count",
    )
    close(raw_full["mu_squared"], n["mu_squared"], "full scale", 0, 1e-14)
    require(c["mu_squared"] == n["mu_squared"] and c["top_mass"] == n["top_mass"], "control scale")
    lq = packet["light"]["gg"]["light_quark_loop"]
    require(
        lq["epsilon_powers"] == fr["epsilon_powers"] == list(range(-2, 3)) and lq["n_light"] == 1,
        "packet powers or light multiplicity",
    )

    for part in ("central", "total"):
        row = rows[f"all:{part}"]
        colour, helicities = row["per_helicity_ordered_colour"], row["per_helicity_2<B|.>"]
        require(len(colour) == len(helicities) == 16, "incomplete native helicity packet")
        for h, (bj, colour_h) in enumerate(zip(born, colour)):
            by_colour = {i - 2: interference(bj, [z(x) for x in a]) for i, a in enumerate(colour_h)}
            check_vectors(by_colour, series(helicities[h]), f"{part} colour contraction {h}", bb * 2e-14)
        total = series(row["2<B|.>_hv"])
        for q, value in total.items():
            close(sum(z(h[q + 2]) for h in helicities), value, "sum over helicities", bb * 2e-14)
            close(
                sum(z(rows[f"{k}:{part}"]["2<B|.>_hv"][q + 2]) for k in EXPECTED_COUNTS),
                value,
                "sum over graph classes",
                bb * 2e-13,
            )
            if part == "total":
                close(
                    sum(z(rows["all:" + j]["2<B|.>_hv"][q + 2]) for j in ("numerator", "tree", "dotted")),
                    value,
                    "three internal-mass insertions",
                    bb * 2e-13,
                )
    for h, (a, bj) in enumerate(zip(full_colours, born, strict=True)):
        recovered = {i - 2: interference(bj, [z(v) for v in colour]) for i, colour in enumerate(a["bare"])}
        check_vectors(
            recovered,
            series(fr["helicities"][h]["bare_interference"]),
            f"full published colour packet, helicity {h}",
            bb * 3e-13,
        )
    for q, value in series(fr["bare_interference"]).items():
        close(
            sum(z(h["bare_interference"][q + 2]) for h in fr["helicities"]),
            value,
            "full spin sum",
            bb * 3e-13,
        )
    for cl, block in c["blocks"].items():
        for native_part, route in (("central", "central"), ("total", "D_route_A"), ("total", "D_route_B")):
            expected = series(block[route], -1)
            scale = max(map(abs, expected.values()))
            for q, v in expected.items():
                close(
                    z(rows[f"{cl}:{native_part}"]["2<B|.>_hv"][q + 2]), v, cl + " " + route, 4e-11 * scale
                )
    require(set(c["blocks"]) == {"open_H", "compton_R1", "compton_R2"}, "independent block coverage")
    for r in graph_reports:
        b1 = r["integrand_check"]
        require(b1["dimensions"] == [5, 7] and b1["samples"] == 6, "graph FD coverage")
        limit = 2e-9 if event == "authors_1tev" else 1.3e-5
        require(
            b1["largest_scaled_error"] < limit and r["numerator_degree_residual"] < 1e-15,
            "native integrand control",
        )
    for part in ("central", "total"):
        v = series(rows["all:" + part]["2<B|.>_hv"])
        current = series(rows["all:" + part + "@mu2=1"]["2<B|.>_hv"])
        check_vectors(shift(v, 1 / n["mu_squared"]), current, "direct native scale check", bb * 3e-13)
    current = sum(
        interference(bj, [z(h["light_error_scale"]), -z(h["light_error_scale"]), 0j])
        for bj, h in zip(born, b["helicities"], strict=True)
    )
    return bb, current


def source_errors(fr, h, d, light, packet_light, current, mu_mt):
    lmu = packet_light["mu_squared"]
    lq = packet_light["gg"]["light_quark_loop"]
    numerical = series(lq["bare_interference"])
    ana = shift(light, lmu / mu_mt)
    le = {
        p: abs(ana[p] - numerical[p])
        + abs(current) * lq["master_weight_abs_error"][p + 2]
        + 16 * sys.float_info.epsilon * max(abs(ana[p]), abs(numerical[p]))
        for p in range(3)
    }
    for p in range(3):
        close(ana[p], numerical[p], "analytic light vs numerical packet", abs(current) * 2e-14)
    by_power = lambda v: dict(zip(range(-2, 3), v, strict=True))
    return {
        "full_scalar": by_power(fr["master_abs_error"]),
        "full_numerator_roundoff": by_power(fr["numerator_roundoff_sensitivity"]),
        "full_projection_roundoff": by_power(fr["projection_roundoff_estimate"]),
        "heavy_central": by_power(h["abs_error"]),
        "heavy_derivative": by_power(d["abs_error"]),
        "analytic_light": le,
    }


def at_scale(mu2, n, packet, bb, full, lights, heavy, derivative, errors):
    mt = n["top_mass"]
    mu_mt = n["mu_squared"]
    bdb = z(packet["born_mass_interference_hv"])
    zh, zg, mass, mass2, z2b = scheme(mt, mu2)
    ratio = mu2 / mu_mt
    gauge = {p: full[p] - 5 * lights[p] - heavy[p] for p in heavy}
    g, h, d = [shift(r, ratio) for r in (gauge, heavy, derivative)]

    def terms_at(q, last, sources):
        gauge_at_scale, heavy_at_scale, derivative_at_scale = sources
        cut = lambda row: {j: v for j, v in row.items() if j <= last}
        v = add_known(product(zh, cut(gauge_at_scale), q), product(zg, cut(heavy_at_scale), q))
        m = product(mass, cut(derivative_at_scale), q)
        return {
            "one_loop_coupling_and_field": None if v is None else v / (bb * LOOP),
            "one_loop_mass_insertion": None if m is None else m / (bb * LOOP),
            "born_mass_times_one_loop_factor": 0j,
            "born_second_mass_derivative": 0j,
            "born_mass_two_loop": mass2.get(q, 0) * bdb / bb,
            "born_two_loop_constant": z2b.get(q, 0),
        }

    sources = (g, h, d)
    kinds = {p: terms_at(p, 2, sources) for p in POWERS}
    total = {p: add_known(*v.values()) for p, v in kinds.items()}
    for p in POWERS:
        close(add_known(*terms_at(p, 1, sources).values()), total[p], "depth +1", 0)
        close(add_known(*terms_at(p, 0, sources).values()), None if p == 0 else total[p], "depth 0", 0)
    for i, row in enumerate(sources):
        perturbed = list(sources)
        perturbed[i] = {**row, 2: row[2] + complex(1e6, -1e6)}
        require(all(terms_at(p, 2, perturbed) == kinds[p] for p in POWERS), "epsilon² changed a UV kind")
    factors = {name: shift(zh, ratio) for name in errors if name.startswith("full_")}
    factors["heavy_central"] = shift({k: zg[k] - zh[k] for k in zg}, ratio)
    factors["heavy_derivative"] = shift(mass, ratio)
    factors["analytic_light"] = shift(
        {k: -5 * v for k, v in zh.items()}, mu2 / packet["light"]["mu_squared"]
    )
    components = {
        name: {
            p: sum(abs(factors[name].get(p - j, 0)) * e for j, e in budget.items()) / (bb * LOOP)
            for p in POWERS
        }
        for name, budget in errors.items()
    }
    error = {p: sum(c[p] for c in components.values()) for p in POWERS}
    return kinds, total, components, error, d, g


def subset(selected, original, location):
    if isinstance(selected, dict):
        for key, value in selected.items():
            subset(value, original[key], f"{location}.{key}")
    elif isinstance(selected, list):
        require(len(selected) == len(original), f"{location}: list length differs")
        for i, (x, y) in enumerate(zip(selected, original)):
            subset(x, y, f"{location}[{i}]")
    else:
        require(selected == original, f"{location}: compact and original values differ")


def verify_worst(observed, golden):
    require(observed.keys() == golden.keys(), "missing or unexpected residual checks")
    for key, baseline in golden.items():
        value = observed[key]
        require(isinstance(value, (float, int)) and 0 <= value <= 4 * baseline, f"residual {key}: {value}")


def scale_identity(base, low, heavy, bb, mt):
    """Evaluate the two-scale d-dimensional RG relation in the published normalization."""
    log = math.log(1 / (mt * mt))
    residuals = []
    for p in POWERS:
        homogeneous = sum(
            v * (2 * log) ** (p - j) / math.factorial(p - j) for j, v in base.items() if j <= p
        )
        # 2 beta_0^pure (exp(2 L eps) - exp(L eps))/eps times H/(2BB ell).
        correction = 0j
        for j, value in heavy.items():
            if j <= p:
                k = p - j + 1
                correction += 22 * ((2 * log) ** k - log**k) / math.factorial(k) * value / (bb * LOOP)
        residuals.append(abs(low[p] - (homogeneous + correction)))
    require(max(residuals) < 8e-12, f"two-scale RG residual {max(residuals)}")
    return residuals


def verify_historical_ledger(ledger, golden):
    verify_worst(ledger["worst"], golden["worst"])
    for event, _, _ in EVENTS:
        for row in ledger[event]["uv"]:
            require(
                row["nh_counterterm_sum_eps-4..0"] == golden[f"{event}:{row['scale']}"]["nh_sum_scaled"],
                "historical signed UV rows",
            )


def verify_originals(root, manifest, fixture, golden):
    paths = {expected: root / file for file, expected in manifest["originals_sha256"].items()}
    for expected, file in paths.items():
        require(digest(file) == expected, f"original digest mismatch: {file}")
    campaign = root / "checks/native-campaign/gg-heavy-mass-insertion-20261208"
    log = dict(
        line.split(maxsplit=1)[::-1] for line in (campaign / "logs/sha256.txt").read_text().splitlines()
    )
    for name, expected in manifest["original_examples_sha256"].items():
        require(log[name] == expected, f"producer source digest log mismatch: {name}")
    native = read(campaign / "results/native.json")
    ledger = read(campaign / "results/assembly.json")
    verify_historical_ledger(ledger, golden)
    for event, _, _ in EVENTS:
        native[event]["born_spin_colour_sum"] = native[event]["born_2BB_hv"]
        packet = fixture["packets"][event]
        for source in ("full", "light"):
            subset(packet[source], read(paths[packet[source + "_source_sha256"]]), f"{event}.{source}")
        subset(packet["born_mass_interference_hv"], ledger[event]["2BDB"], f"{event}.Born mass")
    subset(fixture["native"], native, "native")
    subset(fixture["controls"], read(campaign / "controls/controls.json"), "controls")


def projection_digest(projections):
    encoded = json.dumps(projections, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def verify_native(raw, fixture, receipt):
    for key in ("closed_top", "generated_gg_one_loop", "by_class"):
        require(raw["graphs"][key] == fixture["native"]["graphs"][key], f"native graph inventory {key}")
    for event, _, _ in EVENTS:
        actual, frozen = raw[event], fixture["native"][event]
        evidence = receipt["native_regeneration"]["events"][event]
        require(
            actual["born_spin_colour_sum"] == frozen["born_spin_colour_sum"]
            and actual["born_2BB_hv"] == 2 * actual["born_spin_colour_sum"],
            "regenerated Born metadata",
        )
        for key in ("helicity_labels", "momenta", "mu_squared", "top_mass", "output_last_power"):
            require(actual[key] == frozen[key], f"regenerated {key}")
        projections = actual["projections"]
        require(
            len(projections) == evidence["projection_count"]
            and projection_digest(projections) == evidence["projections_sha256"],
            f"{event}: deterministic signed projections or propagated errors changed",
        )
        for now, original in zip(actual["graph_reports"], frozen["graph_reports"], strict=True):
            for key in original.keys() - {"integrand_check"}:
                require(now[key] == original[key], f"{event} {now['graph']}: graph field {key}")
            fd = now["integrand_check"]
            require(
                fd["dimensions"] == [5, 7]
                and fd["samples"] == 6
                and fd["steps"] == [0.002, 0.001]
                and 0 < fd["smallest_step_scale"] <= 1,
                "regenerated integrand sampling",
            )
            if now["graph"] == "D113":
                close(
                    fd["smallest_step_scale"],
                    evidence["box_D113"]["regenerated"]["smallest_step_scale"],
                    f"{event} D113 threshold step",
                    1e-13,
                    1e-12,
                )
            for key in ("largest_scaled_error", "largest_scaled_error_central", "largest_step_difference"):
                require(
                    0 <= fd[key] <= 4 * evidence["integrand_worst"][key], f"{event} {now['graph']}: {key}"
                )
        maximum = actual["checks"]["integrand_route_b1_worst"]
        for key in ("largest_scaled_error", "largest_scaled_error_central", "largest_step_difference"):
            require(
                maximum[key] == max(g["integrand_check"][key] for g in actual["graph_reports"]),
                f"{event}: incorrect maximum {key}",
            )
    print("Verified the regenerated native Born metadata, 52 graph checks, and all 42 projection objects.")


def run(report_path, originals, native_path):
    manifest = read(HERE / "manifest.json")
    for base, files in [
        (HERE, manifest["release_inputs_sha256"]),
        (ROOT, manifest["tracked_sources_sha256"]),
    ]:
        for file, expected in files.items():
            require(digest(base / file) == expected, f"source digest mismatch: {file}")
    fixture, golden = read(HERE / "inputs.json"), read(HERE / "golden.json")
    receipt = read(HERE / "verification.json")
    if originals:
        verify_originals(originals, manifest, fixture, golden)
    if native_path:
        verify_native(read(native_path), fixture, receipt)
    report = None if report_path is None else read(report_path)
    if report is not None:
        old_hash = manifest["originals_sha256"][
            "checks/native-campaign/gg-heavy-mass-insertion-20261208/results/assembly.json"
        ]
        if digest(report_path) == old_hash:
            verify_historical_ledger(report, golden)
            print(
                "Verified the immutable historical report's signed UV rows and residuals. "
                "Recomputing its superseding conditional error budget from the release inputs."
            )
            report = None
        else:
            verify_worst(report["worst"], golden["worst"])
    residue = read(ROOT / "benchmarks/renormalization/closed-top-gluon-residue-golden.json")["points"]
    gauge_reference = read(ROOT / "benchmarks/renormalization/gg-gauge-one-loop-golden.json")["results"]
    mixed = read(ROOT / "benchmarks/two-loop-complete-mixed-gg.json")["points"]
    graphs = fixture["native"]["graphs"]
    require(graphs["closed_top"] == 26 and graphs["generated_gg_one_loop"] == 164, "graph inventory")
    classes = graphs["by_class"]
    require(
        {c: len(g) for c, g in classes.items()} == EXPECTED_COUNTS
        and len({g for ids in classes.values() for g in ids}) == 26,
        "graph classes",
    )
    for event, name, energy in EVENTS:
        n, c, packet = fixture["native"][event], fixture["controls"][event], fixture["packets"][event]
        require(
            sorted((r["graph"], r["class"]) for r in n["graph_reports"])
            == sorted((g, cl) for cl, graphs in classes.items() for g in graphs),
            "native graph reports",
        )
        public = read(ROOT / f"one_loop_squared/fixtures/squared_amplitudes_{energy}.json")
        full_colours = (
            public["channels"]["gg"]["helicities"]
            if energy == "1tev"
            else read(ROOT / "one_loop_squared/fixtures/squared_controls_500gev_positive.json.gz")[
                "mu_mt_variant"
            ]["gg"]["helicities"]
        )
        bb, current = check_events_and_projections(event, n, c, packet, public, full_colours)
        if report is not None:
            checks = report[event]["blocks_native_vs_independent"]
            require(checks.keys() == c["blocks"].keys(), "control block coverage")
            for block, values in c["blocks"].items():
                for key in ("central", "D_route_A", "D_route_B"):
                    expected = series(values[key], -1)
                    actual = series(checks[block]["independent_" + key], -1)
                    check_vectors(
                        actual, expected, block + " " + key, 3e-11 * max(map(abs, expected.values()))
                    )
                require(
                    checks[block]["max_rel_central"] < 4e-11 and checks[block]["max_rel_D"] < 4e-11,
                    "fresh controls vs native",
                )
        d, h = (n["projections"][k] for k in ("all:total", "all:central"))
        derivative, heavy = (series(x["2<B|.>_hv"]) for x in (d, h))
        for p in (-2, -1):
            require(abs(derivative[p]) <= d["abs_error"][p + 2], "mass derivative pole cancellation")
        fr = packet["full"]["result"]
        if name == "authors":
            ancillary = read(ROOT / "benchmarks/full-gluon-ancillary-complex.json")
            for p, measured in zip(
                ancillary["native_epsilon_powers"], ancillary["independent_V1_native"], strict=True
            ):
                close(
                    z(fr["renormalized_interference"][p + 2]) / LOOP,
                    z(measured),
                    "full signed independent tensor projection",
                    3e-14,
                )
        s_hat = (2 * n["momenta"][0][0]) ** 2
        light = analytic_light(current, s_hat, n["mu_squared"])
        if report is not None:
            supplied = report[event]
            require(
                supplied["D_M1h_hv"]["helicity_labels"] == n["helicity_labels"], "Rust derivative labels"
            )
            for i, (row, ds, gs) in enumerate(
                zip(
                    public["channels"]["gg"]["helicities"],
                    supplied["D_M1h_hv"]["per_helicity"],
                    supplied["M1_gauge"]["per_helicity"],
                    strict=True,
                )
            ):
                require(gs["helicities"] == row["helicities"], "Rust gauge labels")
                check_vectors(
                    series(ds), series(d["per_helicity_2<B|.>"][i]), "Rust derivative helicity", bb * 2e-13
                )
                j = z(row["light_error_scale"])
                bj = interference([z(v) for v in row["born"]], [j, -j, 0j])
                lrow = analytic_light(bj, s_hat, n["mu_squared"])
                frow = series(fr["helicities"][i]["bare_interference"])
                hrow = series(h["per_helicity_2<B|.>"][i])
                expected = {p: frow[p] - 5 * lrow[p] - hrow[p] for p in frow}
                check_vectors(series(gs["gauge_eps-2..2"]), expected, "Rust gauge helicity", bb * 2e-13)
        errors = source_errors(fr, h, d, light, packet["light"], current, n["mu_squared"])
        h_ref = next(r["per_light"] for r in mixed if r["point"] == name)
        for p, field in enumerate(("heavy_one_loop_finite", "heavy_one_loop_epsilon_one")):
            close(heavy[p], z(h_ref[field]), "central heavy reference", bb * 1e-13)
        by_scale = {}
        for tag, mu2 in (("mu=mt", n["mu_squared"]), ("mu2=1GeV2", 1.0)):
            terms, total, components, err, ds, gs = at_scale(
                mu2, n, packet, bb, series(fr["bare_interference"]), light, heavy, derivative, errors
            )
            close(total[-4], 0, "structural fourth-order pole", 1e-12)
            close(total[-3], -4, "heavy coupling times the universal gg double pole", 1e-12)
            close(
                terms[-1]["one_loop_mass_insertion"],
                -3 * CF * ds[0] / (bb * LOOP),
                "mass insertion simple pole",
                3e-10,
            )
            if name == "archived":
                scales = next(r["scales"] for r in residue if r["point"] == name)
                hv = next(s for s in scales if s["scale"] == tag)["projections"][0]
                require(hv["projection"] == "HV", "wrong residue spin convention")
                for item in hv["Z2B_nh_complete_scaled"]:
                    close(terms[item["power"]]["born_two_loop_constant"], z(item), "archived heavy residue")
            ref = golden[f"{event}:{tag}"]
            by_scale[tag] = series(ref["nh_sum_scaled"], -4)
            audited = receipt["reviewed_ledger"][event]["scales"][tag]
            close(z(audited["finite_signed_uv"]), total[0], "reviewed finite coefficient")
            close(audited["modelled_finite_abs_error"], err[0], "reviewed conditional error", 3e-14, 5e-10)
            close(
                audited["independent_raw_bound"],
                err[0],
                "independently propagated conditional error",
                1e-13,
                0,
            )
            require(
                audited["max_independent_central_difference_eps-4..0"] < 2e-12, "independent UV comparison"
            )
            for i, p in enumerate(POWERS):
                close(total[p], z(ref["nh_sum_scaled"][i]), "signed UV addition")
                close(
                    terms[p]["one_loop_mass_insertion"],
                    z(ref["delta1_D_M1h_scaled"][i]),
                    "signed mass term",
                )
            for p in ds:
                close(ds[p] / bb, z(ref["D_M1h_over_2BB"][p + 2]), "signed derivative")
                close(gs[p] / bb, z(ref["gauge_over_2BB"][p + 2]), "signed gauge")
            guard = next(r for r in gauge_reference if r["event"] == name and r["scale"] == tag)
            for r in guard["gauge_scaled_by_2BB"]:
                close(gs[r["power"]] / bb, z(r), "MadLoop lower gauge", 3e-12)
            for r in guard["nh_one_loop_coupling_and_field_scaled"]:
                if r.get("unknown"):
                    require(r["power"] == 0, "gauge reference depth")
                else:
                    close(
                        terms[r["power"]]["one_loop_coupling_and_field"], z(r), "lower UV reference", 3e-10
                    )
            if report is not None:
                row = next(v for v in report[event]["uv"] if v["scale"] == tag)
                by_scale[tag] = series(row["nh_counterterm_sum_eps-4..0"], -4)
                require(
                    row["complete_through_epsilon_power"] == 0
                    and row["bare_two_loop_nh"] == {"status": "missing", "value": None}
                    and row["renormalized_two_loop_nh"]["value"] is None
                    and row["without_D_M1h"]["total"] is None
                    and row["without_D_M1h"]["missing"] == ["one-loop heavy mass derivative D M1"],
                    "missing-input status",
                )
                require(
                    {t["kind"] for t in row["kinds"]} == set(terms[0]) and len(row["kinds"]) == 6,
                    "UV kinds",
                )
                for t in row["kinds"]:
                    require(
                        t["absent"]
                        == (t["kind"] in ("born_mass_times_one_loop_factor", "born_second_mass_derivative"))
                        and t["missing"] == [],
                        "structural absence",
                    )
                    for i, p in enumerate(POWERS):
                        close(z(t["value"][i]) / (bb * LOOP**2), terms[p][t["kind"]], t["kind"])
                for i, p in enumerate(POWERS):
                    close(z(row["nh_counterterm_sum_eps-4..0"][i]), total[p], "Rust signed UV result")
                    close(row["real_interference_scaled_eps-4..0"][i], total[p].real, "real projection")
                    close(row["modelled_abs_error"][i], err[p], "conditional error", 3e-14, 5e-10)
                    for key, values in components.items():
                        close(row["error_components"][key][i], values[p], key, 3e-14, 5e-10)
                    for cutoff, key in [(0, "one_loop_through_eps0"), (1, "one_loop_through_eps1")]:
                        entry = row["depth_controls"][key][i]
                        close(
                            None if entry is None else z(entry),
                            None if cutoff == 0 and p == 0 else total[p],
                            key,
                        )
                for control in row["negative_controls"].values():
                    require(
                        control["shift_over_uncertainty"][1] > 1000,
                        "ineffective derivative negative control",
                    )
            print(
                f"{energy:6}  {tag:10}  UV eps^0  {total[0].real:+.9f} {total[0].imag:+.9f}i   modelled |error| {err[0]:.3g}"
            )
        scale_identity(by_scale["mu=mt"], by_scale["mu2=1GeV2"], heavy, bb, n["top_mass"])
    controls = independent_currents.verify(fixture)
    for event, result in controls.items():
        archived = receipt["independent_currents"][event]
        for key, row in result["classes"].items():
            for part in ("central", "derivative"):
                vector = [z(v) for v in row[part]]
                expected = [z(v) for v in archived["classes"][key][part]]
                require(
                    independent_currents.relative_difference(vector, expected) < 2e-8,
                    f"{event} {key}: independent current receipt {part}",
                )
    print(
        "Verified all four signed UV series, the scale identity and the epsilon² perturbations. "
        "Fixed-sign integrated derivative controls cover 20 of 26 graphs at both events."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, help="also verify a fresh Rust assembly")
    parser.add_argument(
        "--native", type=Path, help="verify a fresh native packet against the exact projection hashes"
    )
    parser.add_argument(
        "--verify-originals",
        type=Path,
        metavar="REPO",
        help="verify private production files under this original checkout",
    )
    options = parser.parse_args()
    try:
        run(options.report, options.verify_originals, options.native)
    except (OSError, KeyError, ValueError, TypeError, StopIteration) as exc:
        parser.exit(1, f"check failed: {exc}\n")
