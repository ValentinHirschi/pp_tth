"""Compact the one-loop squared amplitude export into the archived fixtures.

Reads the raw output of `cargo run --release --example one_loop_squared -- OUT_DIR`
(full_<qqbar|gg>_<archived|authors>.json, light_<archived|authors>.json) and writes

  one_loop_squared/fixtures/squared_amplitudes_500gev.json   archived 500 GeV point
  one_loop_squared/fixtures/squared_amplitudes_1tev.json     authors' 1 TeV point

Every number is a binary64 value copied unchanged (Python repr round-trips the exporter's
serde_json output exactly), so the fixtures are a deterministic function of the export.
Complex numbers are [re, im]. No absolute paths are copied.

Usage:  python -B one_loop_squared/archive_squared.py EXPORT_DIR [MASTERS_DIR [FIXTURE_DIR]]
MASTERS_DIR holds master-bank-{qqbar,gg}-conditioned-values.json (default EXPORT_DIR/masters).
"""
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

POINTS = {"archived": "500gev", "authors": "1tev"}
LABELS = {"archived": "archived 500 GeV event, mu = 1 GeV, m_t = 173.3 GeV",
          "authors": "authors' 1 TeV event (Buccioni et al.), mu = m_t = 175 GeV"}
COLOUR = {"qqbar": ["T^a_ji T^a_kl", "delta_ji delta_kl"],
          "gg": ["(T^a T^b)_kl", "(T^b T^a)_kl", "delta^ab delta_kl"]}
LIGHT_ERROR_FIELD = {"qqbar": "master_ratio_abs_error", "gg": "master_weight_abs_error"}


def c(z):
    return [z["re"], z["im"]]


def vec(row):
    return [c(z) for z in row]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def recorded(entry):
    """sha256 the exporter recorded for an input, if it recorded one (the cargo example does)."""
    return entry.get("sha256") if isinstance(entry, dict) else None


def scalar_source(full, ch, point, masters):
    """Canonical, path-safe description of the scalar source with content hashes.
    Hashes are computed here from the repository and the masters directory; when the
    exporter recorded its own hashes they must agree."""
    src = full["scalar_source"]
    oracle = "benchmarks/oracle/"
    files = {}
    for name in (["ordered_scalar_bank.csv", "ordered_scalar_errors.csv"] if point == "archived" else []) + [
            "ordered_elementary_positive.csv"]:
        files[oracle + name] = sha256(ROOT / oracle / name)
    exported = {k: recorded(src.get(k)) for k in ("bank", "errors", "positive")}
    for key, name in (("bank", "ordered_scalar_bank.csv"), ("errors", "ordered_scalar_errors.csv"),
                      ("positive", "ordered_elementary_positive.csv")):
        if exported[key] is not None and exported[key] != files[oracle + name]:
            raise SystemExit(f"{ch}/{point}: exporter used a different {name}")
    if point == "archived":
        return {"kind": "OneLOop ordered scalar bank (independent of the native AMF transport)",
                "description": src["source"], "files_sha256": files}
    path = Path(masters) / f"master-bank-{ch}-conditioned-values.json"
    digest = sha256(path)
    cond = src["conditioned"]
    if recorded(cond.get("file")) not in (None, digest):
        raise SystemExit(f"{ch}/{point}: exporter used different conditioned masters")
    m = json.loads(path.read_text())
    files[f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz (decompressed)"] = digest
    return {"kind": "Buccioni et al. AMFlow masters, conditioned fit through eps^3, with the "
                    "elementary positive orders of tadpoles and bubbles overlaid",
            "description": m["source"], "repository": m["repository"],
            "original_sha256": m["original_sha256"], "fit_highest_power": m["fit_highest_power"],
            "minimum_digits_by_order": m["minimum_digits_by_order"],
            "max_relative_uncertainty_by_order": m["max_relative_uncertainty_by_order"],
            "uncertainty": m["uncertainty"],
            "elementary_positive_cells_replaced": src["elementary_positive_cells_replaced"],
            "files_sha256": files}


def light_errors(values):
    """A reported 0.0 is not a certified zero: it means no estimate was produced
    (the gg weight vanishes structurally at eps^-2, so nothing was propagated)."""
    return [None if v == 0.0 else v for v in values]


def channel(full, light, ch, point, masters):
    r = full["result"]
    nb = len(COLOUR[ch])
    born_rows = {tuple(h["helicities"]): h for h in light[ch]["born"]["helicities"]}
    lq = light[ch]["light_quark_loop"]
    light_rows = {tuple(h["helicities"]): h for h in lq["helicities"]}
    hel = []
    for h in r["helicities"]:
        key = tuple(h["helicities"])
        b, lh = born_rows[key], light_rows[key]
        if ch == "qqbar":
            born = [c(b["amplitude"]), [0.0, 0.0]]
            lb = [[c(z), [0.0, 0.0]] for z in lh["bare_amplitude"]]
            lr = [[c(z), [0.0, 0.0]] for z in lh["renormalized_amplitude"]]
            current = c(b["amplitude"])
        else:
            born = [c(b["amplitudes"][0]), c(b["amplitudes"][1]), [0.0, 0.0]]
            lb = [[c(z[0]), c(z[1]), [0.0, 0.0]] for z in lh["bare_amplitudes"]]
            lr = [[c(z[0]), c(z[1]), [0.0, 0.0]] for z in lh["renormalized_amplitudes"]]
            current = c(b["light_quark_current"])
        assert all(len(v) == nb for v in h["bare_amplitudes"])
        hel.append({
            "helicities": list(key),
            "born_colour_sum": h["born"],
            "born": born,
            "bare": [vec(v) for v in h["bare_amplitudes"]],
            "renormalized": [vec(v) for v in h["renormalized_amplitudes"]],
            "colour_master_abs_error": h["colour_master_abs_error"],
            "colour_projection_roundoff_estimate": h["colour_projection_roundoff_estimate"],
            "colour_numerator_roundoff_sensitivity": h["colour_numerator_roundoff_sensitivity"],
            "light_bare": lb,
            "light_renormalized": lr,
            "light_error_scale": current,
        })
    diag = r["diagnostics"]
    return {
        "colour_basis": COLOUR[ch],
        "epsilon_powers": r["epsilon_powers"],
        "complete_through_epsilon_power": full["complete_through_epsilon_power"],
        "n_light_in_full_amplitude": r["n_light"],
        "born_spin_colour_sum": r["born"],
        "spin_summed_interference_error": {
            "master_abs_error": r["master_abs_error"],
            "projection_roundoff_estimate": r["projection_roundoff_estimate"],
            "numerator_roundoff_sensitivity": r["numerator_roundoff_sensitivity"],
        },
        "requirements_for_epsilon_2": full["requirements_for_epsilon_2"],
        "scalar_source": scalar_source(full, ch, point, masters),
        # wall-clock fields are run-dependent and kept out of the deterministic fixtures
        "diagnostics": {k: diag[k] for k in sorted(diag)
                        if not isinstance(diag[k], (dict, list)) and not k.endswith("_seconds")},
        "light": {
            "n_light": lq["n_light"],
            "epsilon_powers": lq["epsilon_powers"],
            "source": "LightQuarkCalculator: massless bubble by RustFlow DE transport "
                      "(boundary 22 digits, transport 16+4 digits, series order 80), binary64 projection",
            "reported_abs_error_kind": ("q qbar: ratio L/B per order" if ch == "qqbar"
                                        else "gg: scalar weight per order, multiplies light_error_scale"),
            "reported_abs_error": light_errors(lq[LIGHT_ERROR_FIELD[ch]]),
            "reported_zero_error_policy": "null = the source reported 0.0; this is NOT a certified zero error",
            "master_verified_digits": light[ch]["timing"]["master_verified_digits"],
            "working_bits": light[ch]["timing"]["working_bits"],
        },
        "helicities": hel,
    }


def build(export, point, masters):
    light = json.loads((export / f"light_{point}.json").read_text())
    doc = {
        "schema": "pp_tth.one_loop_squared.amplitudes/1",
        "component": "one_loop_squared input amplitudes M^(1) (not born_two_loop_interference 2Re<M0|M2>)",
        "point": point,
        "description": LABELS[point],
        "complex_encoding": "[re, im] binary64; Laurent coefficients from epsilon_powers[0] upward; "
                            "colour components in colour_basis order",
        "normalization": "g_s = 1, y_t/sqrt2 = 1, 1/(16 pi^2) per loop, S_eps = (4pi)^eps exp(-eps gamma_E) "
                         "per loop; one colour vector per helicity, no spin or colour sum; GeV^-1",
        "kinematics": {"momenta": light["momenta"], "top_mass": light["top_mass"],
                       "higgs_mass": light["higgs_mass"], "mu_squared": light["mu_squared"]},
        "channels": {},
    }
    for ch in ("qqbar", "gg"):
        full = json.loads((export / f"full_{ch}_{point}.json").read_text())
        assert full["mu_squared"] == light["mu_squared"] and full["momenta"] == light["momenta"]
        doc["channels"][ch] = channel(full, light, ch, point, masters)
    return doc


def dumps(doc):
    return json.dumps(doc, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"


def main():
    args = sys.argv[1:]
    if not args or len(args) > 3:
        raise SystemExit(__doc__)
    export = Path(args[0])
    masters = Path(args[1]) if len(args) > 1 else export / "masters"
    out = Path(args[2]) if len(args) > 2 else HERE / "fixtures"
    out.mkdir(parents=True, exist_ok=True)
    for point, tag in POINTS.items():
        text = dumps(build(export, point, masters))
        (out / f"squared_amplitudes_{tag}.json").write_text(text)
        print(f"wrote squared_amplitudes_{tag}.json ({len(text)} bytes, sha256 "
              f"{hashlib.sha256(text.encode()).hexdigest()})")


if __name__ == "__main__":
    main()
