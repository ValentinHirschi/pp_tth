"""Standard-library checks, per-source error budgets and the 61-ID union for the 28 gluon/ghost graphs."""
import copy
import gzip
import hashlib
import itertools
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
OPEN = HERE.parent / "gg-single-heavy-open-current"
STORED = tuple(range(-5, 3))
ORDERS = tuple(range(-4, 3))
ORDERS61 = tuple(range(-4, 2))
HELICITIES = ["".join(x) for x in itertools.product("-+", repeat=4)]
GROUPS = ("pure_gluon", "ghost", "union28")
COLUMNS = ("raw_2Re", "raw_2Im", "exp_2Re", "exp_2Im")
EVENTS = {"500": "archived", "500mu1": "archived", "1000": "authors1TeV",
          "640": "le4", "700": "q5zr", "750": "sqrt750"}
UNION_EVENTS = ("500", "500mu1", "1000", "640", "700")
EULER = 0.5772156649015328606065120900824024310
ULP = math.ulp(1.0)
SCALELESS = {"D1770", "D1783", "D1843", "D1856"}
REFERENCE_ZERO = {"D1815", "D1826"}
SOURCES = ("atom_quadrature", "binary64_event", "binary64_output", "scale_transport")


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if str(path).endswith(".gz") else raw)


def csum(seq):
    seq = list(seq)
    return complex(math.fsum(z.real for z in seq), math.fsum(z.imag for z in seq))


def series(rows):
    require(len(rows) == len(STORED), "Laurent depth of a stored row")
    out = [complex(*z) for z in rows]
    require(all(math.isfinite(z.real) and math.isfinite(z.imag) for z in out), "nonfinite coefficient")
    return out


def shift(values, log_factor):
    """Multiply a Laurent series starting at eps^-5 by exp(eps*log_factor), keeping signs and phases."""
    return [csum(values[i - j] * log_factor ** j / math.factorial(j) for j in range(i + 1))
            for i in range(len(values))]


def part(z, axis):
    return 2 * (z.real if axis == "2Re" else z.imag)


def columns(values):
    """Doubled real and imaginary parts at eps^-4..eps^2 from an undoubled eps^-5..eps^2 series."""
    return {axis: [part(values[k + 5], axis) for k in ORDERS] for axis in ("2Re", "2Im")}


def group_sum(rows, names):
    names = list(names)
    require(names and len(names) == len(set(names)) and all(n in rows for n in names), "invalid or duplicate graph")
    return [csum(rows[n][i] for n in names) for i in range(len(STORED))]


def members_of(event, group):
    return [n for n, g in event["graphs"].items() if group == "union28" or g["subset"] == group]


def graph_rows(block, tag):
    return {n: series(g[tag]) for n, g in block["graphs"].items()}


def helicity_rows(block):
    return {n: {h: series(g["helicities"][h]) for h in HELICITIES} for n, g in block["graphs"].items()}


def check_event(key, event):
    """Exact zeros, helicity and graph sums, the exp normalisation and the shared-contraction route."""
    native = event["native"]
    require(set(native["graphs"]) == set(event["selection"]), "directed roster differs from the census")
    zero_checks = 0
    for name, g in native["graphs"].items():
        meta = event["selection"][name]
        require((g["id"], g["subset"], g["closed_top"]) == (meta["id"], meta["subset"], meta["closed_top"]),
                "graph metadata " + name)
        require(g["scaleless"] == (name in SCALELESS), "scaleless taxonomy " + name)
        hel = {h: series(g["helicities"][h]) for h in HELICITIES}
        raw, exp = series(g["raw"]), series(g["exp"])
        require(raw[0] == 0 and exp[0] == 0, "eps^-5 coefficient")
        total = [csum(hel[h][i] for h in HELICITIES) for i in range(len(STORED))]
        for i, (a, b) in enumerate(zip(raw, total)):
            scale = sum(abs(hel[h][i]) for h in HELICITIES)
            require(abs(a - b) <= 8 * ULP * scale + 1e-300, f"{key} {name} helicity sum")
        lifted = shift(raw, 2 * EULER)
        for i, (a, b) in enumerate(zip(exp, lifted)):
            scale = sum(abs(raw[i - j]) * (2 * EULER) ** j / math.factorial(j) for j in range(i + 1))
            require(abs(a - b) <= 32 * ULP * scale + 1e-300, f"{key} {name} exp normalisation")
        if name in SCALELESS:
            require(all(z == 0 for h in HELICITIES for z in hel[h]), f"{key} {name} must vanish exactly")
            zero_checks += 1
        elif name in REFERENCE_ZERO:
            # (eps1 q.eps2 - eps2 q.eps1) vanishes analytically; 34-digit cancellation leaves <= 1e-41.
            require(all(abs(z) <= 1e-36 for h in HELICITIES for z in hel[h]), f"{key} {name} must vanish")
            zero_checks += 1
        else:
            require(any(z != 0 for z in raw), f"{key} {name} must be nonzero")
        for label in ("raw", "exp"):
            twenty = [float(x) for x in g[label + "_2Re_20digits"]]
            values = raw if label == "raw" else exp
            for a, b in zip(twenty, values[:6]):
                require(abs(a - 2 * b.real) <= 2 * ULP * abs(a), f"{key} {name} 20-digit string")
    top = event["top"]["graphs"]
    for name in REFERENCE_ZERO:
        require(abs(series(top[name]["raw"])[5]) > 1e-12, f"{key} {name} is nonzero with the top reference")
    for name in SCALELESS:
        require(all(z == 0 for z in series(top[name]["raw"])), f"{key} {name} scaleless with every reference")
    for group in GROUPS:
        names = members_of(native, group)
        for tag in ("raw", "exp"):
            rows = graph_rows(native, tag)
            summed = group_sum(rows, names)
            stored = series(native["subsets"][group][tag])
            for i, (a, b) in enumerate(zip(summed, stored)):
                scale = sum(abs(rows[n][i]) for n in names)
                require(abs(a - b) <= 16 * ULP * scale + 1e-300, f"{key} {group} {tag} graph sum")
            merged = native["subsets"][group]["merged"][tag]["merged_minus_graphwise"]
            require(all(abs(complex(*z)) <= 1e-26 for z in merged), f"{key} {group} shared contraction")
    born = math.fsum(event["born_by_helicity"].values())
    require(abs(born - float(event["born_sum_GeV_minus2"])) <= 1e-15 * born, "Born helicity sum")
    return zero_checks


def signed_helicity_sum(a, b, group_names, log_factor=0.0):
    """Sum over graphs and helicities of |2 component of exp(eps*log_factor)*(a-b)| at eps^-4..eps^2."""
    out = {axis: [0.0] * len(ORDERS) for axis in ("2Re", "2Im")}
    for n in group_names:
        for h in HELICITIES:
            d = [x - y for x, y in zip(a[n][h], b[n][h])]
            if log_factor:
                d = shift(d, log_factor)
            for axis in out:
                for i, k in enumerate(ORDERS):
                    out[axis][i] += abs(part(d[k + 5], axis))
    return out


def transported(rows, log_factor):
    return {n: {h: shift(v, log_factor) for h, v in hs.items()} for n, hs in rows.items()}


def error_budget(key, event, events):
    """Separate numerical sources. Each is a sum of absolute values before graph/helicity cancellation."""
    native, chart = helicity_rows(event["native"]), helicity_rows(event["chart"])
    result = {}
    for group in GROUPS:
        names = members_of(event["native"], group)
        result[group] = {}
        for tag, log_gamma in (("raw", 0.0), ("exp", 2 * EULER)):
            event_part = signed_helicity_sum(native, chart, names, log_gamma)
            rows = graph_rows(event["native"], tag)
            output = {axis: [16 * ULP * sum(abs(part(rows[n][k + 5], axis)) for n in names) for k in ORDERS]
                      for axis in ("2Re", "2Im")}
            if key == "500mu1":
                base = events["500"]
                log_mu = 2 * math.log(float(event["mu2"]) / float(base["mu2"]))
                moved = transported(helicity_rows(base["native"]), log_mu)
                scale = signed_helicity_sum(native, moved, names, log_gamma)
            else:
                scale = {axis: [0.0] * len(ORDERS) for axis in ("2Re", "2Im")}
            quad = event["production_quadrature"][group][tag]
            for axis in ("2Re", "2Im"):
                sources = {"atom_quadrature": quad["two_re" if axis == "2Re" else "two_im"],
                           "binary64_event": event_part[axis],
                           "binary64_output": output[axis],
                           "scale_transport": scale[axis]}
                result[group][f"{tag}_{axis}"] = {
                    "central": columns(series(event["native"]["subsets"][group][tag]))[axis],
                    "sources": sources,
                    "modelled_absolute_error": [math.fsum(v) for v in zip(*(sources[s] for s in SOURCES))],
                }
    return result


def independent_controls(key, event):
    """Light-sibling x threshold-split PV reconstruction and the direct two-parameter simplex."""
    out = {}
    native = event["native"]
    direct = event["direct"]
    worst_simplex = 0.0
    for group in GROUPS:
        for tag in ("raw", "exp"):
            stored = series(native["subsets"][group][tag])
            d = direct[group][tag]
            for axis, label in (("2Re", "two_re"), ("2Im", "two_im")):
                for i, k in enumerate(range(-4, 1)):
                    bound = d["quadrature_abs_" + axis][i] + d["roundoff_allowance"][i]
                    gap = abs(part(stored[k + 5], axis) - d[label][i])
                    require(gap <= bound + 1e-30, f"{key} {group} {tag} independent simplex outside its grid spread")
                    worst_simplex = max(worst_simplex, gap)
    out["direct_simplex_largest_absolute_difference"] = worst_simplex
    sibling = event.get("sibling")
    if sibling:
        worst_abs = worst_rel = worst_hel = 0.0
        for name, g in native["graphs"].items():
            other = sibling["heavy_from_light"][g["id"]]
            for tag in ("raw", "exp"):
                mine = series(g[tag])[1:6]
                for a, b in zip(mine, (complex(*z) for z in other[tag])):
                    gap = abs(a - b)
                    require(gap <= 4e-15 * abs(a) + 1e-25, f"{key} {name} light-sibling PV reconstruction")
                    worst_abs = max(worst_abs, gap)
                    if a:
                        worst_rel = max(worst_rel, gap / abs(a))
            for h, rows in zip(HELICITIES, sibling["undoubled_helicity_raw"][g["id"]]):
                for a, b in zip(series(g["helicities"][h])[1:6], (complex(*z) for z in rows)):
                    gap = abs(a - b)
                    require(gap <= 4e-15 * abs(a) + 1e-25, f"{key} {name} {h} light-sibling helicity")
                    worst_hel = max(worst_hel, gap)
        out["light_sibling_PV"] = {"coefficients_per_event": 28 * (2 + 16) * 5,
                                   "largest_absolute_difference": worst_abs,
                                   "largest_relative_difference": worst_rel,
                                   "largest_helicity_absolute_difference": worst_hel}
    out["atom_quadrature_largest_relative_atom_change"] = max(
        event["production_quadrature"]["largest_relative_atom_change"].values())
    return out


def top_reference(event):
    """Signed change (top-momentum polarisation reference minus opposite-beam reference)."""
    out = {}
    for group in GROUPS:
        names = members_of(event["native"], group)
        out[group] = {}
        for tag in ("raw", "exp"):
            beam = group_sum(graph_rows(event["native"], tag), names)
            top = group_sum(graph_rows(event["top"], tag), names)
            for axis in ("2Re", "2Im"):
                out[group][f"{tag}_{axis}"] = {
                    "top_reference": columns(top)[axis],
                    "top_minus_beam": [a - b for a, b in zip(columns(top)[axis], columns(beam)[axis])]}
    out["reference_zero_graphs_top_raw_2Re"] = {
        n: columns(series(event["top"]["graphs"][n]["raw"]))["2Re"] for n in sorted(REFERENCE_ZERO)}
    return out


def open_report():
    """Rerun the pinned standard-library 33 verifier; its corrected per-source errors feed the union."""
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "open33.json"
        subprocess.run([sys.executable, "-B", "-I", str(OPEN / "verify.py"), "--json", str(target)],
                       check=True, capture_output=True, text=True)
        return json.loads(target.read_text())


def union61(budgets, tops, events, report):
    out = {}
    for key in UNION_EVENTS:
        open_event = report["events"][key]
        require(abs(open_event["born_GeV_minus2"] - float(events[key]["born_sum_GeV_minus2"]))
                <= 1e-15 * open_event["born_GeV_minus2"], f"{key} common Born normalisation")
        require(abs(open_event["mu2_GeV2"] - float(events[key]["mu2"])) <= 1e-12 * open_event["mu2_GeV2"],
                f"{key} common scale")
        n = len(ORDERS61)
        beam33 = [csum(complex(*row[i]) for row in open_event["helicities"].values()) for i in range(n)]
        top33 = [csum(complex(*row[i]) for row in
                      open_event["physical_top_reference"]["undoubled_complex_helicities"].values()) for i in range(n)]
        row = {}
        for col in COLUMNS:
            tag, axis = col.split("_")
            mine = budgets[key]["union28"][f"{tag}_{axis}"]
            errors = open_event["modelled_errors"][col]
            open_central = open_event[col]
            require(len(open_central) == n, "33 Laurent depth")
            components = {
                "open33_native_grid_signed_transport": open_event["grid_variations"][col]["absolute_variation"],
                "open33_scale_transport_triangle_bound": errors["scale_transport_triangle_bound"],
                "open33_heavy_bubble_and_closed_vertex_replacement": errors["closed_replacement_absolute_variation"],
                "open33_modelled_absolute_error": errors["modelled_absolute_error"],
                "gluon_ghost28_modelled_absolute_error": mine["modelled_absolute_error"][:n],
            }
            row[col] = {
                "central": [a + b for a, b in zip(open_central, mine["central"][:n])],
                "open33_central": open_central,
                "gluon_ghost28_central": mine["central"][:n],
                "components": components,
                "modelled_absolute_error": [a + b for a, b in zip(errors["modelled_absolute_error"],
                                                                   mine["modelled_absolute_error"][:n])],
            }
        shift61 = {}
        for col in ("raw_2Re", "raw_2Im"):
            axis = col.split("_")[1]
            d33 = [part(t, axis) - part(b, axis) for t, b in zip(top33, beam33)]
            d28 = tops[key]["union28"][col]["top_minus_beam"][:n]
            shift61[col] = {"open33_top_minus_beam": d33, "gluon_ghost28_top_minus_beam": d28,
                            "union61_top_minus_beam": [a + b for a, b in zip(d33, d28)],
                            "union61_top_reference": [a + b + c for a, b, c in zip(row[col]["central"], d33, d28)]}
        row["polarisation_reference"] = shift61
        out[key] = row
    return out


def physical_points(points):
    """Rational masses, invariants and momentum conservation of the frozen binary64 four-vectors."""
    from fractions import Fraction
    out = {}
    for name, p in points.items():
        mom = p["momenta_GeV"]
        dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        mt, mh, s = (float(Fraction(p[k])) for k in ("mt", "mh", "s"))
        scale = s
        require(abs(2 * dot(mom[0], mom[1]) - s) <= 1e-12 * scale, name + " s")
        for i, m in ((2, mt), (3, mt), (4, mh)):
            require(abs(dot(mom[i], mom[i]) - m * m) <= 1e-9 * scale, f"{name} mass shell {i}")
        for j in range(4):
            require(abs(mom[0][j] + mom[1][j] - mom[2][j] - mom[3][j] - mom[4][j]) <= 1e-10 * math.sqrt(s),
                    name + " momentum conservation")
        if "rational_inputs" in p:
            r = p["rational_inputs"]
            require(all(Fraction(r[k]) == Fraction(p[k]) for k in ("mt", "mh", "s")), name + " rational inputs")
            for (a, b), label in (((0, 2), "y13"), ((1, 2), "y23"), ((0, 3), "y14"), ((1, 3), "y24")):
                require(abs(2 * dot(mom[a], mom[b]) - float(Fraction(r[label]))) <= 1e-10 * s, name + " " + label)
        out[name] = {"mt_GeV": p["mt"], "mh_GeV": p["mh"], "s_GeV2": str(p["s"]), "sqrt_s_GeV": math.sqrt(s),
                     "largest_relative_mass_shell_residual": max(
                         abs(dot(mom[i], mom[i]) - m * m) / (m * m) for i, m in ((2, mt), (3, mt), (4, mh)))}
    return out


def controls(data, budget500):
    """Convention-sensitive controls at 500 GeV, mu=m_t, against the modelled error of the union."""
    base = columns(series(data["native_union28_raw"]))
    err = {a: budget500["union28"][f"raw_{a}"]["modelled_absolute_error"] for a in ("2Re", "2Im")}
    out = {}
    for name, values in data["union28_raw"].items():
        c = columns(series(values))
        out[name] = {a: [x - y for x, y in zip(c[a], base[a])] for a in ("2Re", "2Im")}
    finite = ORDERS.index(0)
    for name, d in out.items():
        if name == "J_to_q":
            require(all(abs(v + base[a][i]) <= 1e-30 for a in d for i, v in enumerate(d[a])),
                    "longitudinal current must vanish identically")
        elif name == "conj_all":
            require(abs(d["2Re"][finite]) <= 1e3 * err["2Re"][finite], "global conjugation is 2Re-blind")
            require(abs(d["2Im"][finite]) > 1e6 * err["2Im"][finite], "global conjugation must flip 2Im")
        else:
            require(max(abs(d["2Re"][finite]), abs(d["2Im"][finite])) > 1e6 * err["2Re"][finite],
                    name + " escaped detection")
    massless = data["massless_vs_light"]
    for name, row in massless["graphs"].items():
        for tag in ("raw", "exp"):
            for a, b in zip(series(row[tag])[1:6], series(row["light_" + tag])[1:6]):
                require(abs(a - b) <= 1e-14 * abs(b) + 1e-30, name + " massless limit")
    return {"union28_raw_shift_from_control": out,
            "massless_limit_graphs_compared": len(massless["graphs"])}


def uv_identities(data):
    """Exact UV residues on the 28 routes: transversality, -15/2 self-energy and -3 vertex ratios; wrong sign fails."""
    from fractions import Fraction
    good, bad = data["ghost_sign_minus1"], data["ghost_sign_plus1"]
    require(good["SE"]["YM_transverse_residual"] == "0" == good["SE"]["TOP_transverse_residual"], "YM transversality")
    require(all(Fraction(good["SE"][k]) == Fraction(-15, 2) for k in ("YM_over_TOP_g", "YM_over_TOP_qq")), "-15/2")
    ratios = {v for case in good["V"].values() for v in case["YM_over_TOP_f_by_key"].values()}
    require(ratios == {"-3"} and len(good["V"]) == 4, "complete YM vertex is -3 times the closed-top f part")
    require(bad["SE"]["YM_transverse_residual"] != "0", "wrong ghost sign must break transversality")
    wrong = {v for case in bad["V"].values() for v in case["YM_over_TOP_f_by_key"].values()}
    require(wrong == {"-21/8"}, "wrong ghost sign vertex ratio")
    return {"self_energy_ratio": "-15/2", "vertex_ratio": "-3", "wrong_sign_transverse_residual":
            bad["SE"]["YM_transverse_residual"], "wrong_sign_vertex_ratio": "-21/8"}


def membership(selection):
    names = {g["name"]: g for g in selection["graphs"]}
    ids = {g["id"] for g in names.values()}
    require(len(names) == len(ids) == 28, "28 distinct directed IDs")
    open_membership = read(OPEN / "fixtures/membership.json.gz")
    outside = open_membership["outside_by_directed_id"]
    gauge = set().union(*(set(v) for k, v in outside.items() if k.startswith("open_H_s_channel_x_")))
    require(gauge == ids, "28 differ from the 33 release's excluded gauge-loop routes")
    open33 = set(open_membership["members"])
    require(open33 == set(selection["open33"]) and len(open33) == 33, "33 IDs")
    require(ids.isdisjoint(open33) and len(ids | open33) == 61, "28 and 33 overlap")
    light = {g["light_id"] for g in names.values()}
    require(len(light) == 28 and light.isdisjoint(ids), "light siblings")
    double = {r["id"] for r in read(HERE.parents[1] / "double_heavy_double_virtual/fixtures/census.json")
              ["channels"]["gg"]["graphs"]}
    require(len(double) == 44 and ids.isdisjoint(double), "double-heavy disjointness")
    short = read(HERE.parent / "two-loop-gg-short-light-union.json.gz")
    light_union = set(short["factorized"]) | set(short["short"])
    require(ids.isdisjoint(light_union), "light short-union disjointness")
    scaleless_all = set(open_membership["outside_with_scaleless_massless_subloop"])
    scaleless = {names[n]["id"] for n in SCALELESS}
    require(scaleless <= scaleless_all and {names[n]["id"] for n in REFERENCE_ZERO}.isdisjoint(scaleless_all),
            "scaleless versus reference-dependent zero")
    require(all(names[n]["proven_scaleless_in_inventory"] == (n in SCALELESS) for n in names), "census scaleless flags")
    counts = selection["counts"]
    require(sum(counts.values()) == 1019 and counts["nonfactorised"] + counts["closed_H"] == 958, "1,019 partition")
    return {"one_closed_top_routes": 1019, "counts": counts, "selected": 28, "union61": 61,
            "remaining_one_closed_top_routes": 1019 - 61,
            "disjoint_from": {"open33": 33, "double_heavy": 44, "light_siblings": 28,
                              "light_short_union": len(light_union)},
            "scaleless_zero": sorted(SCALELESS), "reference_dependent_zero": sorted(REFERENCE_ZERO),
            "graphs": [{k: g[k] for k in ("name", "id", "subset", "closed_top", "light_id", "light_name", "weight")}
                       for g in selection["graphs"]]}


def per_graph(event):
    out = {}
    for name, g in event["native"]["graphs"].items():
        row = {}
        for tag in ("raw", "exp"):
            c = columns(series(g[tag]))
            row[f"{tag}_2Re"], row[f"{tag}_2Im"] = c["2Re"], c["2Im"]
        out[g["id"]] = {"name": name, **row}
    return out


def build(selection, events, report, control_data, points):
    budgets = {k: error_budget(k, e, events) for k, e in events.items()}
    tops = {k: top_reference(e) for k, e in events.items()}
    result = {
        "schema": "gg-single-heavy-gluon-ghost-28-v1",
        "observable": "unaveraged 2Re/2Im sum_{16 HV helicities, SU(3) colours} B* M, bare, GeV^-2",
        "orders_28": list(ORDERS), "orders_61": list(ORDERS61),
        "inventory": membership(selection),
        "points": physical_points(points),
        "events": {},
        "union61": union61(budgets, tops, events, report),
        "controls_500": controls(control_data, budgets["500"]),
        "uv_identities": uv_identities(read(FIX / "uv-identities.json")),
    }
    for key, event in events.items():
        result["events"][key] = {
            "point": EVENTS[key], "mu2_GeV2": float(event["mu2"]), "mt_GeV": event["mt"],
            "born_GeV_minus2": float(event["born_sum_GeV_minus2"]),
            "groups": budgets[key], "graphs": per_graph(event),
            "polarisation_reference": tops[key],
            "independent": independent_controls(key, event),
        }
    return result


def compare_tables(new, old, path="results"):
    """Central values to binary64 precision; error components to five significant digits."""
    if isinstance(new, dict):
        require(isinstance(old, dict) and set(new) == set(old), f"{path}: keys differ")
        for k in new:
            compare_tables(new[k], old[k], f"{path}.{k}")
    elif isinstance(new, list):
        require(isinstance(old, list) and len(new) == len(old), f"{path}: length differs")
        for i, (a, b) in enumerate(zip(new, old)):
            compare_tables(a, b, f"{path}[{i}]")
    elif isinstance(new, float) or isinstance(old, float):
        require(isinstance(old, (int, float)) and isinstance(new, (int, float)), f"{path}: type")
        loose = any(w in path for w in ("sources", "modelled", "components", "independent", "_error",
                                        "residual", "relative", "largest"))
        tol = 1e-5 if loose else 1e-12
        require(new == old or abs(new - old) <= tol * max(abs(new), abs(old)), f"{path}: {new} versus {old}")
    else:
        require(new == old, f"{path}: {new!r} versus {old!r}")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
