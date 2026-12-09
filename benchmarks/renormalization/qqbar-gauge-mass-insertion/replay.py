"""Verify both fixed-event quark-channel one-loop insertions and UV additions."""

import argparse
import gzip
import hashlib
import json
import math
import oracles as oracle
from reduction_checks import check_signed_rows
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EVENTS = {
    "authors_1tev": "squared_amplitudes_1tev.json",
    "archived_500gev": "squared_amplitudes_500gev_positive.json",
}
VALUE = "2<B|.>_hv"
LOOP = 1 / (16 * math.pi**2)
UV_POWERS = range(-4, 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def digest(value):
    data = json.dumps(value, ensure_ascii=False, separators=(",", ":"), sort_keys=True,
                      allow_nan=False).encode()
    return hashlib.sha256(data).hexdigest()


def series(values):
    return [complex(*z) for z in values]


def close(actual, expected, label, *, atol=1e-26, rtol=2e-12):
    require(len(actual) == len(expected), f"{label}: truncated series")
    for i, (x, y) in enumerate(zip(actual, expected)):
        require(abs(x - y) <= atol + rtol * abs(y), f"{label}[{i}]: {x} versus {y}")


def check_tables(directory, name, golden):
    if isinstance(directory, Path):
        manifest = read(directory / f"manifest-{name}.json")
        table = read(directory / f"table-{name}.json")
    else:
        manifest, table = directory[name]["manifest"], directory[name]["table"]
    require(digest(manifest) == golden["manifest_sha256"], f"{name}: signed manifest differs")
    expected_source = {
        "rustred": "af92d53d7db0a6c53e1b14c98bbce10569c8edd4",
        "symbolica": "394f6e16d97823ac3920e95a5537741a26622dcd",
        "exporter_digest": "033c8e97f053729233e4e811d08316627b7a34828c98b009ff8ae59b2491a4d2",
    }
    require(all(table["source"][k] == v for k, v in expected_source.items()),
            f"{name}: signed table builder revision")
    require(all(table["point"][k] == v for k, v in manifest["point"].items()) and
            table["channel"] == "qqbar", f"{name}: table point")
    matrix = [{k: f[k] for k in ("coordinates", "family", "masters", "rows")} for f in table["families"]]
    require(len(matrix) == 19 and sum(len(f["rows"]) for f in matrix) == 1184, f"{name}: table coverage")
    require(digest(matrix) == golden["rustred_rows_sha256"], f"{name}: rational RustRed rows differ")
    check_signed_rows(manifest, table)
    return manifest


def checked_projection(item, graph_count, checked, ordered, label):
    values = series(item[VALUE])
    errors = item["abs_error"]
    require(len(values) == len(errors) == 5 and item["first_power"] == -2 and
            item["max_amplitude_below_eps^-2"] == 0., label + " order and subleading pole floor")
    parts = item["error_parts"]
    require(set(parts) == {"scalar_master", "projection_roundoff_estimate",
                           "numerator_roundoff_sensitivity"}, label + " error model")
    for part in parts.values():
        require(len(part) == 5 and all(math.isfinite(v) and v >= 0. for v in part),
                label + " finite, nonnegative uncertainties")
    close([sum(row) for row in zip(*parts.values())], errors, label + " error sum", atol=0.)
    holdout = item["numerator_holdout"]
    require(holdout["checked_graphs"] == (graph_count if checked else 0) and
            holdout["unchecked_graphs"] == (0 if checked else graph_count), label + " holdout coverage")
    if checked:
        require(holdout["sites"] > 0 and holdout["meets_tolerance"] is True and
                holdout["max_scaled_residual"] < holdout["requested_tolerance"], label + " central D7 holdout")
    else:
        require(holdout["sites"] == 0 and holdout["meets_tolerance"] is None and
                holdout["max_scaled_residual"] is None, label + " unmeasured numerator holdout")
    demands = item["master_demands"]
    require(len(demands) == len(ordered) == 33, label + " scalar basis")
    for j, (d, k) in enumerate(zip(demands, ordered)):
        v, high = d["first_weight_power"], d["highest_required_power"]
        sensitivity = d["highest_power_for_numerator_sensitivity"]
        lines = len(k["masses"])
        require((d["column"], d["key_sha256"], d["lines"]) == (j, digest(k), lines),
                label + f" scalar identity {j}")
        require((sensitivity is None and high is None) or (isinstance(sensitivity,int) and
                (high is None or sensitivity>=high) and sensitivity<=(3 if lines <= 2 else 2)),
                label + f" uncertainty scalar demand {j}")
        require((high is None and v is None) or
                (isinstance(v, int) and high == 2-v and high <= (3 if lines <= 2 else 2)),
                label + f" highest scalar power {j}")
    require(item["highest_master_power_used"] == max(
        (d["highest_power_for_numerator_sensitivity"] for d in demands if d["highest_power_for_numerator_sensitivity"] is not None), default=-2),
        label + " maximum scalar order")
    return values


def check_fixture(name, e, g, pr):
    label = lambda s: f"{name} {s}"
    fixture = read(ROOT / "one_loop_squared/fixtures" / EVENTS[name])
    require(fixture["kinematics"]["momenta"] == e["momenta"], label("momenta"))
    ch = fixture["channels"]["qqbar"]
    require(ch["epsilon_powers"] == ch["light"]["epsilon_powers"] == [-2, -1, 0, 1, 2] and
            ch["complete_through_epsilon_power"] == 2, label("fixture depth"))
    native = e["D_M1_gauge_per_helicity_octet_amplitude"]
    fixture_waves = ch["helicities"]
    require(len(native) == len(fixture_waves) == len({tuple(h["helicities"]) for h in native}) == 16,
            label("sixteen distinct helicities"))
    waves = {}
    for h, fix in zip(native, fixture_waves):
        key = tuple(h["helicities"])
        require(list(key) == fix["helicities"] and h["born"] == fix["born"][0] and
                fix["born"][1] == [0., 0.], label("fixed external waves"))
        waves[key] = (complex(*h["born"]), series(h["D_M1_octet"]))
        close(waves[key][1], series(g["D_M1_octet_by_helicity"][",".join(map(str,key))]), label(str(key)))
        if key[0] == key[1]:
            require(waves[key][0] == 0 and all(z == 0 for z in waves[key][1]), label("massless chirality"))
    for helicities, (b, dm) in waves.items():
        b2, dm2 = waves[tuple(-x for x in helicities)]
        close([b.conjugate()*dm[0]], [(b2.conjugate()*dm2[0]).conjugate()], label("leading pole parity"),
              atol=5e-21)
    factors = [4*b.conjugate() for b, _ in waves.values()]
    close([sum(w*dm[i] for w, (_, dm) in zip(factors, waves.values())) for i in range(5)],
          pr["gauge_D_total"], label("signed helicity interference"))
    full = [sum(w*complex(*h["bare"][i][0]) for w, h in zip(factors, fixture_waves)) for i in range(5)]
    light5 = [sum(5*w*complex(*h["light_bare"][i][0]) for w, h in zip(factors, fixture_waves)) for i in range(5)]
    verification = e["central_verification"]
    ref = verification["fixed_event_reference"]
    cerr = verification["reference_errors"]
    require(cerr["powers"] == cerr["heavy_scalar_powers"] == [-2,-1,0,1,2] and
            len(cerr["heavy_scalar_abs_error_by_order"]) == 5 and
            all(len(r) == 5 and all(x >= 0 and math.isfinite(x) for x in r)
                for r in cerr["heavy_scalar_abs_error_by_order"]), label("fixed-event heavy errors and order"))
    for k, reference in (("fixture_bare_total", full), ("light_bare", [v/5 for v in light5])):
        close(series(ref[k]), reference, label(k + " fixture waves"))
    heavy = series(e["closed_top_control"]["independent_closed_top"]["M1h_hv_eps-2_to_2"])
    close(series(ref["heavy_bare"]), heavy, label("central Feynman-parameter weight projection"))
    quantities = {
        "gauge_native_vs_archived": (pr["gauge_central"], [f-l-h for f,l,h in zip(full,light5,heavy)],
              e["M1_gauge_hv"]["abs_error"], verification["archived_gauge_modelled_abs_error"], "gauge_bare"),
        "heavy_native_vs_closed_top": (pr["heavy_central"], heavy, e["M1_heavy_hv"]["abs_error"],
              cerr["heavy_parameter_quadrature"], "heavy_bare"),
        "light5_native_vs_5_fixture_light": (pr["light_central"], light5, e["M1_light_all_five_hv"]["abs_error"],
              cerr["light5"], "light_bare"),
        "total_native_vs_fixture_bare_total": ([a+l+h for a,l,h in zip(pr["gauge_central"],pr["light_central"],pr["heavy_central"])],
              full, [sum(v) for v in zip(*(e[k]["abs_error"] for k in ("M1_gauge_hv","M1_heavy_hv","M1_light_all_five_hv")))],
              cerr["full"], "fixture_bare_total"),
    }
    close([sum(v) for v in zip(cerr["full"], cerr["light5"], cerr["heavy_parameter_quadrature"])],
          verification["archived_gauge_modelled_abs_error"], label("independent reference error sum"), atol=0.)
    for key, (actual, expected, native_err, ref_err, ref_key) in quantities.items():
        stored = series(ref[ref_key])
        if ref_key == "light_bare":
            stored = [5*z for z in stored]
        close(expected, stored, label(key + " independent register"))
        require(len(actual) == len(ref_err) == len(native_err) == len(verification[key]) == 5, label(key+" depth"))
        for i, (x, reference, error, other) in enumerate(zip(actual, stored, native_err, ref_err)):
            difference = abs(x-reference)
            require(abs(verification[key][i]["abs_dev"]-difference) <= 2e-15*difference + 1e-300,
                    label(key + " discrepancy register"))
            require(error >= 0 and other >= 0 and difference <= error+other, label(key + " combined uncertainty"))
    require(pr["heavy_central"][0] == pr["heavy_D_total"][0] == 0j, label("heavy double poles"))


def check_physics_and_uv(name, e, g, pr):
    label = lambda s: f"{name} {s}"
    p, mt, mu2 = e["momenta"], e["top_mass"], e["mu_squared"]
    uv = e["uv"]
    born = uv["born_projections_from_prior"]
    checks = oracle.check_born_and_leading_poles(p, mt, e, born)
    for k in ("2<B|B>", "2<B|DB>", "2<B|D2B>"):
        close([checks["born_traces"][k]], [uv["born_inputs_hv_from_prior"][k]], label(k))
    poles = checks["gauge_eps_m2_analytic"]
    for k, target in (("M1_gauge","gauge_central"),("total","gauge_D_total"),("numerator","gauge_D_numerator"),
                       ("tree","gauge_D_tree"),("dotted","gauge_D_dotted")):
        close([pr[target][0]], [poles[k+"_pred"]], label("independent soft pole " + k))
    heavyp = checks["heavy_eps_m1_analytic"]
    close([pr["heavy_D_tree"][1]], [heavyp["tree_pred"]], label("heavy tree simple pole"))
    close([pr["heavy_D_numerator"][1]+pr["heavy_D_dotted"][1]], [heavyp["num_plus_dot_pred"]],
          label("heavy numerator and dotted simple pole"))
    b, db = (checks["born_traces"][k] for k in ("2<B|B>", "2<B|DB>"))
    ir = oracle.check_one_loop_ir_poles_and_scale(p, mt, mu2, e, b, db)
    require(max(ir["ren_gauge_m2_rel_err"], ir["ren_gauge_m1_rel_err"]) < 1e-12, label("IR poles"))
    light = oracle.analytic_P_light(2*oracle.vdot(p[0],p[1]), mu2)
    for key, wave in (("light_central", b), ("light_D_total", db)):
        close(pr[key], [5*oracle.LOOP*v*wave for v in light], label("closed massless loop " + key))

    constants = oracle.build_uv_constants(mt, mu2)
    assembly = {r["monomial"]: r for r in uv["assembly"]}
    all_terms = {}
    for fl, label_uv, prefix in (("g", "n_l^0 n_h^0","gauge"), ("h","n_h","heavy"), ("l","n_l","light")):
        m, dm = (oracle.Series(-2, pr[prefix+k]) for k in ("_central","_D_total"))
        if fl == "l":
            m, dm = m.scale(0.2), dm.scale(0.2)
        terms = oracle.uv_terms(constants, fl, oracle.born_series(born), oracle.Series(-2,pr["gauge_central"]), m, dm)
        all_terms[fl] = oracle.sum_terms(terms)
        record = assembly[label_uv]
        require(record["missing"] == [] and len(record["terms"]) == 6 and
                {t["kind"] for t in record["terms"]} == set(terms),label(label_uv + " all six counterterms"))
        for t in record["terms"]:
            independent = terms[t["kind"]]
            require(independent.last >= 0 and t["missing"] == [], label(t["kind"] + " depth"))
            close([independent.at(i) for i in UV_POWERS], series(t["value_eps-4_to_0"]), label(label_uv+" "+t["kind"]))
        total = [all_terms[fl].at(i) for i in UV_POWERS]
        close(total, series(record["total_eps-4_to_0"]), label(label_uv+" complete UV addition"))
        if fl in ("g", "h"):
            close(total, series(g["UV_gauge_addition" if fl=="g" else "UV_heavy_addition"]), label(label_uv+" UV golden"))

    without = next(row for row in uv["assembly_without_D_M1_gauge"] if row["monomial"]=="n_l^0 n_h^0")
    require(without["missing"] == ["one-loop gauge mass derivative D M1"] and without["total_eps-4_to_0"] is None,
            label("missing native gauge insertion"))
    gauge_total = [all_terms["g"].at(p) for p in UV_POWERS]
    for k in ("M1_gauge", "D_M1_gauge"):
        short = uv["gauge_total_if_input_stops_at_eps0"][k]
        require(short[-1] is None, label(k+" positive epsilon demand"))
        close(series(short[:-1]), gauge_total[:-1], label(k+" pole completeness"))
    controls, depth = oracle.convention_controls(e,constants,poles)
    require(depth == [-1,-1] and len(controls) == 8, label("independent positive-order demand"))
    for k, trial in controls.items():
        require(max(trial["finite_uv_relative_shift"], trial["leading_pole_relative_shift"]) > 1e-3,
                label(k+" convention control"))
    for key, measured, delta in (("derivative_sign","D_M1_gauge_sign_flipped",[-2*z for z in pr["gauge_D_total"]]),
                                  ("yukawa_varied","yukawa_also_varied_D+1",pr["gauge_central"])):
        result = uv["negative_controls_gauge_total"][measured]
        independent = constants["delta1"].mul(oracle.Series(-2,delta)).scale(oracle.LOOP)
        close([independent.at(i) for i in UV_POWERS],series(result["shift_of_gauge_total_eps-4_to_0"]),label(key))
        close([controls[key]["finite_uv_relative_shift"]],[result["rel_shift_at_eps0"]],label(key+" finite change"))

    responses = {}
    for key, coeff, factor in (("gauge_total_from_D_M1_gauge_error","D_M1_gauge","delta1"),
                               ("gauge_total_from_M1_gauge_error","M1_gauge","F1_g"),
                               ("heavy_total_from_D_M1_heavy_error","D_M1_heavy","delta1"),
                               ("heavy_total_from_M1_heavy_error","M1_heavy","F1_g"),
                               ("heavy_total_from_M1_gauge_error","M1_gauge","F1_h")):
        responses[key] = oracle.uv_response(constants[factor], e[coeff+"_hv"]["abs_error"])
    for fl in ("gauge","heavy"):
        responses[fl+"_conditional_sum"] = [sum(row) for row in zip(*(v for k,v in responses.items() if k.startswith(fl+"_total")))]
    for key, independent in responses.items():
        close(independent,uv["error_responses"][key],label(key),atol=0.)
        close(independent,g["UV_one_loop_input_responses"][key],label(key+" golden"),atol=0.)
    return all_terms["g"].at(0), all_terms["h"].at(0)


def check_event(name, e, g, ordered, manifest):
    label = lambda s: f"{name} {s}"
    require(e["mu_squared"] == g["mu_squared_GeV2"] and e["top_mass"] == g["top_mass_GeV"] and
            e["output_last_power"] == 2 and g["bare_powers"] == list(range(-2,3)), label("point or depth"))
    reduced = e["reduction_point"]
    coord = [reduced["h"], *reduced["coordinates"]]
    require(coord == manifest["point"]["coordinates"], label("exact reduction chart"))
    if name == "authors_1tev":
        a = e["masters"]["provenance"]["fit_report"]
        delta = max(abs(Fraction(x)-Fraction(y)) for x,y in zip(coord,[a["h"],*a["coordinates"]]))
        require(0 < delta < Fraction(6,10**15) and e["masters"]["last_power"] == 3, label("author anchor"))
    else:
        elem = e["masters"]["provenance"]["elementary_eps3"]
        require(elem["columns"] == [i for i,k in enumerate(ordered) if len(k["masses"]) <= 2] and
                len(elem["columns"]) == 11 and elem["sha256"] == g["elementary_eps3_sha256"] and
                e["masters"]["last_power"] == 2, label("transport and elementary supplement"))
    for key in ("bare_two_loop_gauge","renormalized_two_loop_gauge","bare_two_loop_nh","renormalized_two_loop_nh"):
        require(e[key] is None and g[key] is None, label(key))
    targets = {}
    for fl, count, field in (("gauge",25,"gauge"),("heavy",4,"heavy"),("light",10,"light_all_five")):
        for key, report_key, sampled in (("_central","M1_",True),("_D_total","D_M1_",False)):
            target = fl+key
            item = e[report_key+field+"_hv"]
            targets[target] = checked_projection(item,count,sampled,ordered,label(target))
            require(digest(item["master_demands"]) == g["master_demand_sha256"][target], label(target+" column demands"))
        if fl != "light":
            parts = e["D_M1_"+fl+"_parts_hv"]
            for part in ("numerator","tree","dotted"):
                key = fl+"_D_"+part
                targets[key] = checked_projection(parts[part], count,False,ordered,label(key))
                require(digest(parts[part]["master_demands"]) == g["master_demand_sha256"][key], label(key+" column demands"))
            close([sum(z) for z in zip(*(targets[fl+"_D_"+k] for k in ("numerator","tree","dotted")))],
                  targets[fl+"_D_total"],label(fl+" derivative parts sum"))
    for k, key, field in (("M1_gauge","gauge_central","M1_gauge_hv"),("D_M1_gauge","gauge_D_total","D_M1_gauge_hv"),
                          ("M1_heavy","heavy_central","M1_heavy_hv"),("D_M1_heavy","heavy_D_total","D_M1_heavy_hv")):
        close(targets[key],series(g[k]),label(k+" golden"))
        close(e[field]["abs_error"],g[k+"_abs_error_model"],label(k+" model errors"),atol=0.)
    for fl in ("gauge","heavy"):
        parts = g["D_M1_"+fl+"_parts"]
        for part in ("numerator","tree","dotted"):
            close(targets[fl+"_D_"+part], series(parts[part]), label(fl+" "+part+" golden"))
    check_fixture(name,e,g,targets)
    control = e["closed_top_control"]
    independent = series(control["independent_closed_top"]["D_M1h_hv_eps-2_to_2"])
    close(independent, series(control["archived_lambda_projection"]), label("lambda register"))
    require(len(control["archived_stencil_truncation_abs"]) == len(independent) == 5 and
            2*max(control["archived_lambda_steps"]) < control["archived_lambda_distance_to_threshold"],
            label("closed-top stencil and threshold"))
    moved_scale = series(control["independent_closed_top"]["control_mu_over_m_fixed_shift_2eps_M1h"])
    close(moved_scale,[0j]+[2*z for z in series(control["independent_closed_top"]["M1h_hv_eps-2_to_2"])[:-1]],
          label("moving scale register +2 epsilon M1h"))
    for i,z in enumerate(targets["heavy_D_total"]):
        diff = abs(z-independent[i])
        allowed = control["archived_stencil_truncation_abs"][i]+e["D_M1_heavy_hv"]["abs_error"][i]+1e-14*abs(z)
        require(diff <= allowed, label(f"lambda derivative epsilon^{i-2}"))
    laporta = e["route_b_rustred_reduction"]
    require(laporta["exact_targets"]==0 and laporta["table_targets"]==laporta["rows_verified_equal_to_native_recurrence"]==1184 and
            laporta["projection"][VALUE] == e["D_M1_gauge_hv"][VALUE] and
            laporta["projection"]["master_demands"] == e["D_M1_gauge_hv"]["master_demands"], label("all 1184 exact rows"))
    for key, nrow in (("gauge_D_total",1184),("gauge_central",544)):
        rec = e["reduction"][key]
        require((rec["first_weight_power"],rec["unique_targets"],rec["graphs"],rec["last_power"]) == (-1,nrow,25,2),
                label(key+" graph and reduction census"))
    reports = e["graph_reports"]
    require(len(reports)==len({r["graph"] for r in reports})==29 and
            sum(r["content"]=="gauge" for r in reports)==25 and sum(r["content"]=="heavy" for r in reports)==4,
            label("derivative graph checks"))
    for r in reports:
        c = r["integrand_check"]
        require(c["dimensions"]==[5,7] and c["samples"]==6 and c["largest_scaled_error"]<1e-8 and
                c["largest_scaled_error_central"]<1e-10 and r["numerator_degree_residual"]<1e-12,
                label(r["graph"]+" integrand derivative"))
    min_d = min(r["integrand_check"]["smallest_step_scale"] for r in reports)
    scaled = [[x/e["top_mass"] for x in v] for v in e["momenta"]]
    samples = ((.37,-.12,.73,-.51,.38),(-.82,.69,.31,.17,1.27),(.29,.44,-.63,.92,.55))
    physical = []
    for f in manifest["families"]:
        for prop in f["family"]["propagators"]:
            if prop["mass"] == "top":
                for k in samples:
                    q = [k[mu]+sum(n*p[mu] for n,p in zip(prop["shift"],scaled)) for mu in range(4)]
                    physical.append(abs(oracle.vdot(q,q)-k[4]-1))
    close([min_d],[min(physical)],label("minimum dimensionless top denominator"))
    return check_physics_and_uv(name,e,g,targets)


def check(report, tables=None):
    golden = read(HERE/"golden.json")
    require(golden["schema"]=="pp_tth.qqbar_gauge_mass_insertion/1" and golden["uv_powers"]==list(UV_POWERS),
            "unsupported gauge benchmark")
    for path, expected in golden["input_sha256"].items():
        require(hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,f"source checksum: {path}")
    census = report["graphs"]
    require((census["total"],census["gauge"],census["light_all_five_flavours"],census["heavy"])==(39,25,10,4),
            "39 quark-channel graph census")
    ordered = read(ROOT/"benchmarks/master-bank-keys.json")["qqbar"]
    if tables is None:
        tables = read(HERE/"signed-tables.json.gz")
    for name in EVENTS:
        golden_event = golden["events"][name]
        manifest = check_tables(tables,name,golden_event)
        gauge, heavy = check_event(name,report[name],golden_event,ordered,manifest)
        print(f"{name}: 16 helicities, 1,184 signed targets and 10 negative controls; finite UV gauge {gauge:.12g}, n_h {heavy:.12g} GeV^-2")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path,default=HERE/"native-report.json.gz")
    parser.add_argument("--tables",type=Path,help="check freshly regenerated manifest-*.json and table-*.json")
    args = parser.parse_args()
    try:
        check(read(args.report),args.tables)
    except (OSError, ValueError, KeyError, TypeError, IndexError, StopIteration) as exc:
        parser.exit(1,f"replay failed: {exc}\n")
