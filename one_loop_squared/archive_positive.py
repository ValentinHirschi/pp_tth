"""Compact the 500 GeV positive-order campaign into the one_loop_squared release fixtures.

Maintainer tool. It reads the stored outputs of the native campaign that closed the eps^1 and
eps^2 orders of the 3-, 4- and 5-line masters at the archived 500 GeV point
(checks/native-campaign/pp-loop-squared-500gev-20261208, not tracked) and writes path-free,
deterministic fixtures next to the historical ones, which it never touches:

  fixtures/squared_amplitudes_500gev_positive.json    hybrid amplitudes M1 through eps^2 (primary)
  fixtures/squared_controls_500gev_positive.json.gz   transport-only variant and mu = m_t variant
  fixtures/squared_transport_500gev.json.gz           transported masters, path certificates,
                                                      two-leg route, eps^3 refusal, measured costs
  fixtures/squared_demand_500gev.json                 per-column master-order demand and its sources

Every binary64 number is copied unchanged; the transported masters keep their decimal strings.
Wall-clock fields stay out of the amplitude fixtures; the measured costs live in the transport
fixture's `costs` block. gzip output uses mtime 0 and no file name (same bytes as gzip -n).

Usage:  python -B one_loop_squared/archive_positive.py [CAMPAIGN_DIR [FIXTURE_DIR]]
"""
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import archive_squared as legacy  # noqa: E402  (same per-channel compaction as the historical fixtures)

CAMPAIGN = ROOT / "checks/native-campaign/pp-loop-squared-500gev-20261208"
CHANNELS = ("qqbar", "gg")
SOURCE_HYBRID = ("OneLOop 3.6 binary128 ordered scalars eps^-2..0 for every master; exact Feynman-parameter "
                 "tadpole/bubble eps^1..3; native mass-ray transport (Buccioni 1 TeV AMF boundary) eps^1..2 "
                 "for the 3-, 4- and 5-line masters")
SOURCE_TRANSPORT = ("native mass-ray transport from the Buccioni 1 TeV AMF boundary for every coefficient "
                    "eps^-2..2; tadpole/bubble eps^3 from the exact Feynman-parameter table")
VALUATION_FILE = "benchmarks/one-loop-graph-projections.json"
GG_1TEV_DEMAND_FILE = "benchmarks/full-virtual-buccioni.json"


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def fsha(path):
    return sha256(Path(path).read_bytes())


def dumps(doc):
    return json.dumps(doc, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"


def gz(text):
    return gzip.compress(text.encode(), compresslevel=9, mtime=0)


def head_blob(path):
    """Content of a tracked file at HEAD (the demand sources must be the committed versions)."""
    try:
        return subprocess.run(["git", "-C", str(ROOT), "show", f"HEAD:{path}"], check=True,
                              capture_output=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return (ROOT / path).read_bytes()


def oracle_hashes():
    o = "benchmarks/oracle/"
    return {o + n: fsha(ROOT / o / n) for n in
            ("ordered_scalar_bank.csv", "ordered_scalar_errors.csv", "ordered_elementary_positive.csv")}


def transport_profile(full):
    return full["scalar_source"]["transport_max_relative_error_by_lines_and_power"]


def channel(full, light, ch, variant, transport_sha):
    if full["point"] != "archived" or full["channel"] != ch or full["variant"] != variant:
        raise SystemExit(f"{ch}: unexpected export {full['point']}/{full['channel']}/{full['variant']}")
    c = legacy.channel(full, light, ch, "archived", None)
    src = full["scalar_source"]
    c["scalar_source"] = {
        "kind": "hybrid: OneLOop and exact elementary tables, native transport for 3-5-line positive orders"
                if variant == "hybrid" else "transport: native mass-ray transport for every coefficient",
        "description": SOURCE_HYBRID if variant == "hybrid" else SOURCE_TRANSPORT,
        "files_sha256": oracle_hashes(),
        "transport_fixture": "squared_transport_500gev.json.gz",
        "transport_raw_sha256": transport_sha,
        "transport_cells_used": src["transport_cells_used"],
        "elementary_eps3_cells_in_transport_variant": src["elementary_eps3_cells_in_transport_variant"],
        "transport_max_relative_error_by_lines_and_power": transport_profile(full),
    }
    c["requirements_for_epsilon_2"] = {
        "highest_master_power_needed": full["requirements_for_epsilon_2"]["highest_master_power_needed"],
        "per_column": "squared_demand_500gev.json",
        "missing_columns": {},
    }
    # The export's diagnostics.master_source said "native mass-ray transport eps^1..3 for 3-5 line masters".
    # That is wrong: the 3-5-line masters are transported (and needed) only through eps^2; eps^3 enters only
    # for tadpoles/bubbles, from the exact table. Store the corrected statement and keep the original quoted.
    c["diagnostics"]["master_source"] = c["scalar_source"]["description"]
    c["diagnostics"]["master_source_as_exported"] = full["result"]["diagnostics"]["master_source"]
    c["diagnostics"]["master_source_correction"] = (
        "as_exported overstates the transported range: 3-5-line masters enter through eps^2 only (transported "
        "eps^1, eps^2); eps^3 is used only for tadpoles/bubbles and comes from the exact Feynman-parameter table")
    c["scalar_source"]["profile_note"] = (
        "max error / max(1,|I|) over the cells the weights consume; the 1lines_eps3 and 2lines_eps3 entries are "
        "the exact table's errors, not transported values")
    c["variant"] = variant
    return c


def scale_variant(full, ch):
    """mu^2 = m_t^2 projection of the same hybrid masters: bare/renormalized colour vectors only."""
    r = full["result"]
    return {"mu_squared": full["mu_squared"], "epsilon_powers": r["epsilon_powers"],
            "helicities": [{"helicities": h["helicities"],
                            "bare": [legacy.vec(v) for v in h["bare_amplitudes"]],
                            "renormalized": [legacy.vec(v) for v in h["renormalized_amplitudes"]]}
                           for h in r["helicities"]]}


def amplitude_doc(campaign, variant, light, transport_shas):
    doc = {
        "schema": "pp_tth.one_loop_squared.amplitudes/1",
        "release": "500gev-positive",
        "component": "one_loop_squared input amplitudes M^(1) (not born_two_loop_interference 2Re<M0|M2>)",
        "point": "archived",
        "variant": variant,
        "description": "archived 500 GeV event, mu = 1 GeV, m_t = 173.3 GeV; M1 complete through eps^2",
        "complex_encoding": "[re, im] binary64; Laurent coefficients from epsilon_powers[0] upward; "
                            "colour components in colour_basis order",
        "normalization": "g_s = 1, y_t/sqrt2 = 1, 1/(16 pi^2) per loop, S_eps = (4pi)^eps exp(-eps gamma_E) "
                         "per loop; one colour vector per helicity, no spin or colour sum; GeV^-1",
        "kinematics": {"momenta": light["momenta"], "top_mass": light["top_mass"],
                       "higgs_mass": light["higgs_mass"], "mu_squared": light["mu_squared"]},
        "channels": {},
    }
    for ch in CHANNELS:
        full = json.loads((campaign / f"data/full_{ch}_archived_{variant}.json").read_text())
        if full["momenta"] != light["momenta"] or full["mu_squared"] != light["mu_squared"]:
            raise SystemExit(f"{ch}/{variant}: kinematics differ from the light-loop export")
        doc["channels"][ch] = channel(full, light, ch, variant, transport_shas[ch])
    return doc


def transport_doc(campaign):
    t = campaign / "transport"
    batch = json.loads((campaign / "logs/batch-timing.json").read_text())
    final = json.loads((campaign / "results/final_500gev.json").read_text())
    export_timing = json.loads((campaign / "data/export_timing.json").read_text())
    doc = {"schema": "pp_tth.one_loop_squared.transport_500gev/1",
           "normalization": "raw d^Dk/(i pi^(D/2)); m_t^2 = mu^2 = 1; D = 4 - 2 eps; Feynman +i0",
           "channels": {}, "two_leg": {}, "sqrt490_leg": {}, "eps3_attempts": {}}
    for ch in CHANNELS:
        cold, warm = (json.loads((t / f"archived-{ch}-2-{k}.json").read_text()) for k in ("cold", "warm"))
        if cold["values"] != warm["values"]:
            raise SystemExit(f"{ch}: cold and warm transports differ")
        doc["channels"][ch] = {"raw_sha256": fsha(t / f"archived-{ch}-2-cold.json"),
                               "warm_rerun_raw_sha256": fsha(t / f"archived-{ch}-2-warm.json"),
                               "warm_rerun_values_identical": True,
                               "solution": cold}
        doc["two_leg"][ch] = json.loads((t / f"two-leg-{ch}.json").read_text())
        mid = json.loads((t / f"sqrt490-{ch}-2.json").read_text())
        doc["sqrt490_leg"][ch] = {k: mid[k] for k in ("point", "accepted_charts", "real_contour_certificate",
                                                      "verified_digits", "working_bits", "construction_seconds",
                                                      "boundary_and_kernel_seconds", "transport_seconds")}
        doc["sqrt490_leg"][ch]["raw_sha256"] = fsha(t / f"sqrt490-{ch}-2.json")
        err = (campaign / f"logs/unit-archived-{ch}-3-attempt.err").read_text().strip().splitlines()
        doc["eps3_attempts"][ch] = {"exit": 1, "refusal": err[-1]}
    amf = ROOT / "checks/authors-amf-point"
    doc["boundary"] = {
        "description": "published Buccioni, Kreer, Liu, Tancredi (arXiv:2312.10015) one_loop_amflow finite-eps "
                       "AMF measurements at their exact 1 TeV ancillary point; eight regulators refit through eps^2 "
                       "inside master_bank mass-ray (source_fit in each solution)",
        "files_sha256": {n: fsha(amf / n) for n in ("calc.wl", "config", "results")} if amf.is_dir() else None,
    }
    doc["costs"] = {
        "symbolica_permit": {k: batch[k] for k in ("lock_wait_s", "lock_held_wall_s", "acquired_utc")},
        "units": batch["units"],
        "per_unit_transport": final["transport_timing"],
        "exporter_seconds": export_timing,
        "threads": 1,
        "note": "measured on the shared login node under load; not hashed into any expectation",
    }
    return doc


def column_lines(solution):
    return [len(m["masses"]) for m in solution["masters"]]


def demand_doc(transport, old500):
    """Per-column highest master order needed for M1 through eps^2: required = 2 - v_j, where v_j is
    the lowest eps power with a nonzero IBP weight of column j (VirtualProjection::required_master_orders).
    3-5-line columns: the historical 500 GeV fixture lists every one of them with the Rust-computed
    required_through. Tadpoles/bubbles: the weight valuations stored at the archived point."""
    val = json.loads(head_blob(VALUATION_FILE))
    neg = {"qqbar": [c[0] for c in val["qq_master_weight_valuations"]["points"][0]["negative_weight_power_columns"]],
           "gg": [c[0] for c in val["initial_binary64_gg_master_matrix"]["negative_weight_power_columns"]]}
    gg1tev = json.loads(head_blob(GG_1TEV_DEMAND_FILE))["required_master_orders"]
    out = {"schema": "pp_tth.one_loop_squared.demand_500gev/1",
           "rule": "M1 through eps^2 needs master j through eps^(2 - v_j); v_j = lowest eps power of a nonzero "
                   "weight (src/virtual_amplitude.rs required_master_orders, src/contraction/assembly.rs "
                   "first_power_for_master)",
           "sources": {
               "rust_demand_500gev": {"file": "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
                                      "path": "channels.<ch>.requirements_for_epsilon_2",
                                      "sha256": fsha(HERE / "fixtures/squared_amplitudes_500gev.json")},
               "weight_valuations_500gev": {"file": VALUATION_FILE,
                                            "path": {"qqbar": "qq_master_weight_valuations.points[0]",
                                                     "gg": "initial_binary64_gg_master_matrix"},
                                            "head_sha256": sha256(head_blob(VALUATION_FILE))},
               "rust_demand_gg_1tev": {"file": GG_1TEV_DEMAND_FILE, "path": "required_master_orders",
                                       "head_sha256": sha256(head_blob(GG_1TEV_DEMAND_FILE))}},
           "channels": {}}
    for ch in CHANNELS:
        lines = column_lines(transport["channels"][ch]["solution"])
        req = old500["channels"][ch]["requirements_for_epsilon_2"]
        cols = []
        for j, n in enumerate(lines):
            if n >= 3:
                m = req["missing_columns"][str(j)]
                v, through, src = 2 - m["required_through"], m["required_through"], "rust_demand_500gev"
            else:
                v = -1 if j in neg[ch] else 0
                through, src = 2 - v, "weight_valuations_500gev"
            cols.append({"column": j, "lines": n, "lowest_weight_power": v, "required_through": through,
                         "source": src})
        out["channels"][ch] = {
            "columns": cols,
            "highest_master_power_needed": req["highest_master_power_needed"],
            "by_propagator_count": req["by_propagator_count"],
            "elementary_needing_eps3": [c["column"] for c in cols if c["required_through"] == 3],
            "elementary_needing_only_eps2": [c["column"] for c in cols if c["lines"] <= 2 and c["required_through"] == 2],
            "multi_line_needing_eps2": [c["column"] for c in cols if c["lines"] >= 3 and c["required_through"] == 2],
        }
        if ch == "gg":
            out["channels"][ch]["rust_demand_1tev_same_columns"] = gg1tev
    import demand_exact
    exact = demand_exact.valuations()
    out["sources"]["exact_q_eps_valuations"] = {
        "file": "one_loop_squared/demand_exact.py",
        "note": "minimum eps power over every unique scalar target reduced exactly over Q(eps); a lower bound on "
                "the weighted valuation, hence an upper bound on the demand"}
    for ch in CHANNELS:
        e = exact[ch]
        out["channels"][ch]["exact_q_eps_valuations"] = {
            "min_target_eps_power": [c["min_target_eps_power"] for c in e["columns"]],
            "negative_power_columns": e["negative_power_columns"], "unique_targets": e["unique_targets"],
            "master_order_equals_transport": e["master_order_equals_transport"]}
    return out


def main():
    args = sys.argv[1:]
    campaign = Path(args[0]) if args else CAMPAIGN
    out = Path(args[1]) if len(args) > 1 else HERE / "fixtures"
    light = json.loads((campaign / "data/light_archived.json").read_text())
    old500 = json.loads((HERE / "fixtures/squared_amplitudes_500gev.json").read_text())
    transport = transport_doc(campaign)
    shas = {ch: transport["channels"][ch]["raw_sha256"] for ch in CHANNELS}
    files = {
        "squared_amplitudes_500gev_positive.json": dumps(amplitude_doc(campaign, "hybrid", light, shas)).encode(),
        "squared_demand_500gev.json": dumps(demand_doc(transport, old500)).encode(),
        "squared_transport_500gev.json.gz": gz(dumps(transport)),
    }
    controls = {"schema": "pp_tth.one_loop_squared.controls_500gev/1",
                "transport_variant": amplitude_doc(campaign, "transport", light, shas),
                "mu_mt_variant": {ch: scale_variant(json.loads(
                    (campaign / f"data/full_{ch}_archived_hybrid_mu_mt.json").read_text()), ch) for ch in CHANNELS},
                "light_raw_sha256": fsha(campaign / "data/light_archived.json")}
    files["squared_controls_500gev_positive.json.gz"] = gz(dumps(controls))
    out.mkdir(parents=True, exist_ok=True)
    for name, data in files.items():
        (out / name).write_bytes(data)
        print(f"wrote {name} ({len(data)} bytes, sha256 {sha256(data)})")


if __name__ == "__main__":
    main()
