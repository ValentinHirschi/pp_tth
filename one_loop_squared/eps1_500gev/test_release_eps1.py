"""Tests of the eps1_500gev package: replay, clean-archive replay, corruption and refusal controls.

  python -B -m unittest discover -s one_loop_squared/eps1_500gev -p 'test_release_eps1.py' -v
  EPS1_SKIP_SLOW=1 ...   skips the clean git-archive replay
  EPS1_FRESH=1 ...       also re-integrates two masters from scratch (~5 min, single-threaded)
"""
import copy
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import release_eps1 as R  # noqa: E402

ENTRY = HERE / "release_eps1.py"
ENV = dict(os.environ, **R.ENV1)


def cli(*args, cwd=None, env=None):
    p = subprocess.run([sys.executable, "-B", str(ENTRY), *map(str, args)], cwd=cwd or ROOT, env=env or ENV,
                       capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


class FixtureCopy:
    """A writable copy of fixtures/ for corruption tests (the tracked fixtures are never touched)."""

    def __enter__(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="eps1-test-"))
        self.fix = self.tmp / "fixtures"
        shutil.copytree(R.FIX, self.fix)
        return self

    def __exit__(self, *exc):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def json(self, name):
        return json.loads((self.fix / name).read_text())

    def write_json(self, name, doc):
        (self.fix / name).write_text(json.dumps(doc, indent=1) + "\n")

    def gz_json(self, name):
        return json.loads(gzip.decompress((self.fix / name).read_bytes()))

    def write_gz_json(self, name, doc, origin_key=None):
        b = json.dumps(doc).encode()
        (self.fix / name).write_bytes(gzip.compress(b, mtime=0))
        if origin_key:   # keep the integrity pin consistent so that the *semantic* checks are exercised
            o = self.json("origin.json")
            o["uncompressed_sha256"][origin_key] = hashlib.sha256(b).hexdigest()
            self.write_json("origin.json", o)


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = R.run()
        cls.doc = json.loads(R.RELEASE.read_text())

    def test_replay_passes_every_check(self):
        self.assertEqual(self.report["failures"], [])
        self.assertEqual(self.report["released_lower_order_pins_reproduced"], 86)

    def test_signed_values(self):
        exp = {"qqbar/bare": -0.10172567349304378, "qqbar/renormalized": -0.04668027657083065,
               "gg/bare": -0.45015043987045744, "gg/renormalized": -0.2902408293017806}
        for k, v in exp.items():
            r = self.report["release"]["results"][k]
            self.assertAlmostEqual(r["S1_total_nl5"] / v, 1.0, places=12)
            self.assertLess(r["S1_total_nl5"], 0.0)
            self.assertAlmostEqual((r["nl0"] + 5 * r["nl1"] + 25 * r["nl2"]) / v, 1.0, places=13)
            self.assertGreater(r["error_linear_estimated"], 0)
            self.assertLess(r["error_linear_estimated"], 1e-5 * abs(v))

    def test_pairs_factor_two_and_sum(self):
        for k, r in self.doc["results"].items():
            self.assertEqual(sorted(r["pairs"]), ["2Re<M_-1|M_2>", "2Re<M_-2|M_3>", "2Re<M_0|M_1>"])
            self.assertAlmostEqual(sum(r["pairs"].values()) / r["S1_total_nl5"], 1.0, places=12)
            self.assertAlmostEqual(r["pairs"]["2Re<M_-2|M_3>"] / r["r_Re_V3"], 1.0, places=12)
            self.assertAlmostEqual(r["r"] * r["V3"][0] / r["r_Re_V3"], 1.0, places=12)

    def test_helicity_sensitivity(self):
        for k, r in self.doc["results"].items():
            nz = [h for h in r["helicity"] if h["S1"] != 0]
            self.assertEqual(len(nz), 8 if k.startswith("qqbar") else 16)
            for h in r["helicity"]:
                if h["S1"] == 0:
                    self.assertEqual(h["error_linear"], 0.0)
                    self.assertIsNone(h["wrong_sheet_shift_over_helicity_error"])
            # each nonvanishing helicity resolves the eps^3 sheet against its own (matching) error
            self.assertGreater(r["helicity_wrong_sheet"]["wrong_sheet_min_abs_shift_over_helicity_error"], 10)
            self.assertLess(abs(r["helicity_wrong_sheet"]["wrong_sheet_spin_sum_shift"]),
                            1e-6 * r["error_linear_estimated"])

    def test_tags(self):
        t = self.doc["tags"]
        for k in ("units", "colour", "helicity", "regularization", "scale", "top_scheme", "flavour", "pairs"):
            self.assertIn(k, t)
        self.assertIn("HV", t["regularization"])
        self.assertIn("mu^2 = 1 GeV^2", t["scale"])
        self.assertIn("Not the Born x two-loop interference", t["quantity"])
        self.assertIn("not rigorous", self.doc["error_scope"]["kind"])
        self.assertTrue(self.doc["status"].startswith("released after independent physics review"))
        self.assertIn("VERIFIED", self.doc["status"])
        self.assertIn("empirical", self.doc["error_scope"]["calibration"])

    def test_historical_modes_untouched(self):
        """The 500gev-positive release still reports eps^1 as incomplete; this package does not change it."""
        exp = json.loads((ROOT / "one_loop_squared/fixtures/squared_expected_500gev_positive.json").read_text())
        self.assertEqual(exp["archived_positive/gg/renormalized/total/1"], ["incomplete", None])
        man = json.loads((ROOT / "one_loop_squared/fixtures/squared_release_manifest.json").read_text())
        self.assertNotIn("eps1_500gev", json.dumps(man))


class ReviewFindings(unittest.TestCase):
    """The independent review's findings are closed in the release document (fast, no pipeline)."""

    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads(R.RELEASE.read_text())
        cls.review = json.loads((R.FIX / "review_milestone.json").read_text())

    def review_fails(self, doc):
        f = []
        R.check_against_review(doc, self.review, f)
        return f

    def test_review_pinned(self):
        self.assertEqual(R.sha(R.FIX / "review_milestone.json"), R.REVIEW_SHA256)
        self.assertEqual(self.doc["review"]["sha256"], R.REVIEW_SHA256)
        self.assertEqual(self.review_fails(self.doc), [])

    def test_mutated_value_or_error_detected(self):
        for path, fac in ((("S1_total_nl5",), 1 + 1e-13), (("nl1",), 1 + 1e-10),
                          (("error_linear_estimated",), 1.01),
                          (("light_precision", "before_11897a9_flavour_errors_master_only", "nl0"), 1.01),
                          (("helicity_wrong_sheet", "wrong_sheet_min_abs_shift_over_helicity_error"), 1.01)):
            d = copy.deepcopy(self.doc)
            o = d["results"]["gg/renormalized"]
            for p in path[:-1]:
                o = o[p]
            o[path[-1]] *= fac
            self.assertTrue(self.review_fails(d), path)

    def test_corrected_elementary(self):
        ee = self.doc["elementary_endpoint"]
        for q in ("3", "4", "5"):
            self.assertLess(ee["corrected_vs_review_max_scaled"][q], 5e-14)
        self.assertGreater(ee["frozen_vs_review_max_scaled"]["4"], 1e-11)   # the frozen endpoint error is real ...
        for k, r in self.doc["results"].items():                             # ... and immaterial for S[1]
            self.assertLessEqual(abs(r["corrected_elementary_shift"]), 4.4e-16, k)
        d = copy.deepcopy(self.doc)
        d["results"]["qqbar/bare"]["corrected_elementary_shift"] = 3e-14
        self.assertTrue(self.review_fails(d))

    def test_flavour_errors(self):
        for k, r in self.doc["results"].items():
            fe = r["flavour_errors_linear_estimated"]
            self.assertEqual(sorted(fe), ["nl0", "nl1", "nl2"])
            # not additive: the total's own error is at most the weighted sum of the flavour bars
            self.assertLessEqual(r["error_linear_estimated"], (fe["nl0"] + 5 * fe["nl1"] + 25 * fe["nl2"]) * (1 + 1e-12))
            self.assertGreater(fe["nl0"], 0)
            # both light loops are analytic: zero master sensitivity, explicit (nonzero) evaluation/storage allowance
            c = r["flavour_error_components"]["nl2"]
            self.assertEqual(c["master_cells_scalar_only"], 0.0)
            self.assertGreater(c["light_analytic_evaluation_and_storage"], 0.0)
            self.assertEqual(fe["nl2"], c["light_analytic_evaluation_and_storage"])

    def test_conservative_error_kept_with_diagnostic(self):
        for k, r in self.doc["results"].items():
            dg = r["error_diagnostics_from_review"]
            self.assertLess(dg["correlated_raw_record_L1"], r["error_linear_estimated"] / 5, k)

    def test_costs_and_provenance(self):
        c = self.doc["costs_and_provenance"]
        s = json.dumps(c)
        for x in ("30147.1", "29442.6", "704.5"):
            self.assertIn(x, s)
        self.assertIn("1861", s)

    def test_driver_hash_at_process_start(self):
        src = (HERE / "eval3.py").read_text()
        self.assertIn("DRIVER_SHA256_AT_START = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()", src)
        self.assertIn('"driver_sha256": DRIVER_SHA256_AT_START', src)
        self.assertIn("driver_sha256_at_write_differs", src)

    def test_summary_timing_keys_sorted(self):
        src = (HERE / "summarize.py").read_text()
        self.assertIn('sorted({(r["kind"], r["N"]) for r in integ})', src)

    def test_review_pin_refused(self):
        with FixtureCopy() as fc:
            m = fc.json("review_milestone.json")
            m["verdicts"]["numerical_values"]["summary"] += " "
            (fc.fix / "review_milestone.json").write_text(json.dumps(m))
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("review", out)


class LightPrecision(unittest.TestCase):
    """The light precision update: n_l^2 against the pinned independent 80-digit study (fast, no pipeline)."""

    OLD = {"gg/bare": (-3.5868027120258334e-07, 8.893308926840998e-24),
           "gg/renormalized": (-7.470947461538794e-07, 2.814570145891772e-23),
           "qqbar/bare": (-4.712313796308856e-05, 0.0), "qqbar/renormalized": (-3.800022130894729e-05, 0.0)}

    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads(R.RELEASE.read_text())
        cls.dig = json.loads((R.FIX / "light_precision_digest.json").read_text())

    def fails(self, doc):
        f = []
        R.check_light_release(doc, self.dig, f)
        return f

    def test_pinned_and_clean(self):
        self.assertEqual(self.dig["independent_milestone_sha256"], R.LIGHT_PRECISION_SHA256)
        self.assertEqual(self.doc["light_precision"]["independent_study"]["milestone_sha256"], R.LIGHT_PRECISION_SHA256)
        self.assertEqual(self.fails(self.doc), [])
        self.assertIn("not an invalidation", self.doc["light_precision"]["scope"])
        for k in ("light_loop", "weight_roundoff", "chart", "per_event"):
            self.assertIn(k, self.doc["error_scope"])

    def test_before_after_and_80_digit(self):
        for k, (v_old, e_old) in self.OLD.items():
            r = self.doc["results"][k]
            lp = r["light_precision"]
            self.assertEqual(lp["before_11897a9"]["nl2"], v_old)
            self.assertEqual(lp["before_11897a9_flavour_errors_master_only"]["nl2"], e_old)
            self.assertEqual(lp["change"]["total"], 0.0)               # the totals do not move (mode A)
            a = r["flavour_error_components"]["nl2"]["light_analytic_evaluation_and_storage"]
            self.assertLessEqual(abs(lp["nl2_after_minus_80_digit"]), a)
            self.assertLess(lp["nl2_after_minus_80_digit_over_allowance"], 0.5)
            if k.startswith("gg"):
                h = lp["historical_subset_route"]
                self.assertGreater(h["actual_over_master_only"], 3000)  # 9370x / 3653x
                self.assertGreater(abs(h["actual_error_vs_80_digit"]), a)  # the old value is outside the new allowance
                self.assertLess(abs(lp["mode_B_fixed_A"]["total_shift_same_summation_order"]), 1e-16)

    def test_old_value_or_shrunk_allowance_detected(self):
        for k, (v_old, _) in self.OLD.items():
            if k.startswith("gg"):
                d = copy.deepcopy(self.doc)
                d["results"][k]["nl2"] = v_old                       # the 11897a9 cell is 8e-20 / 1e-19 off
                self.assertTrue(any("80-digit" in x for x in self.fails(d)), k)
        for mut in (lambda r: r["flavour_error_components"]["nl2"].update(light_analytic_evaluation_and_storage=0.0),
                    lambda r: r["flavour_error_components"]["nl2"].update(master_cells_scalar_only=1e-24),
                    lambda r: r["flavour_errors_linear_estimated"].update(nl0=r["flavour_errors_linear_estimated"]["nl0"] * 1.01),
                    lambda r: r["flavour_error_components"]["nl2"].update(light_analytic_evaluation_and_storage=1e-30)):
            d = copy.deepcopy(self.doc)
            mut(d["results"]["gg/renormalized"])
            self.assertTrue(self.fails(d))

    def test_cli_refuses_old_nl2_in_release_file(self):
        """Accuracy through the normal CLI: the tracked document with the 11897a9 gg nl2 restored fails."""
        with FixtureCopy() as fc:
            d = copy.deepcopy(self.doc)
            d["results"]["gg/bare"]["nl2"] = self.OLD["gg/bare"][0]
            p = fc.tmp / "old_nl2.json"
            p.write_text(json.dumps(d))
            rc, out = cli("--check", "--fast", "--release", p)
            self.assertEqual(rc, 1, out)
            self.assertIn("80-digit", out)

    def test_digest_pin_refused(self):
        with FixtureCopy() as fc:
            g = fc.json("light_precision_digest.json")
            g["independent_milestone_sha256"] = "0" * 64
            fc.write_json("light_precision_digest.json", g)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("light", out)

    def test_digest_value_corruption_detected(self):
        """A 3e-20 change of one 80-digit reference value (pin field kept) is caught by the light checks."""
        with FixtureCopy() as fc:
            g = fc.json("light_precision_digest.json")
            g["eps1_order_summary"]["gg/renormalized"]["independent_binary64_hel"] = "-7.4709474615395e-7"
            fc.write_json("light_precision_digest.json", g)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 1, out)
            self.assertIn("80-digit", out)


class RefinementQualification(unittest.TestCase):
    """The post-review refinement: separate component qualification of gg 49, 54, 60; values and errors unchanged."""

    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads(R.RELEASE.read_text())
        cls.rm = json.loads((R.FIX / "refinement_milestone.json").read_text())

    def fails(self, doc):
        f = []
        R.check_refinement(doc, self.rm, f)
        return f

    def test_pinned_and_consistent(self):
        self.assertEqual(R.sha(R.FIX / "refinement_milestone.json"), R.REFINEMENT_SHA256)
        self.assertEqual(self.fails(self.doc), [])
        q = self.doc["refinement"]["component_error_qualification"]
        self.assertEqual(q["sigma5_exceedances"], ["49", "54", "60"])
        for c, r in (("60", 2.218), ("49", 1.777), ("54", 1.168)):
            self.assertAlmostEqual(q["boxes"][c]["residual_ultrafine_over_sigma5"], r, places=3)
            self.assertLess(q["boxes"][c]["radius_ultrafine"], 1e-12)
        self.assertIn("not to the published native values", self.doc["refinement"]["conditional_coherent_radius_gg"]["scope"])
        self.assertIn("not an eight-digit guarantee", self.doc["refinement"]["coherent_replacement_gg"]["digits"])
        self.assertIn("historical", self.doc["error_scope"]["calibration"])

    def test_corruptions_detected(self):
        for mut in (lambda r: r["component_error_qualification"]["sigma5_exceedances"].pop(),
                    lambda r: r["component_error_qualification"]["boxes"]["60"].update(residual_ultrafine_over_sigma5=0.9),
                    lambda r: r["component_error_qualification"]["errors"]["gg/renormalized"]["total"].update(added=1e-9),
                    lambda r: r["component_error_qualification"]["S1_shift"].update({"gg/bare": 1e-9}),
                    lambda r: r["coherent_replacement_gg"]["results"]["gg/renormalized"].update(substituted=-0.2902409)):
            d = copy.deepcopy(self.doc)
            mut(d["refinement"])
            self.assertTrue(self.fails(d))

    def test_refinement_pin_refused(self):
        with FixtureCopy() as fc:
            b = fc.json("refinement_boxes.json")
            b["gg"]["60"]["eps3_independent"][0] += 1e-9
            fc.write_json("refinement_boxes.json", b)
            m = fc.json("refinement_milestone.json")
            m["status"] += " "
            (fc.fix / "refinement_milestone.json").write_text(json.dumps(m))
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("refinement", out)

    def test_changed_independent_value_detected(self):
        """A pre-frozen box value moved so that a fourth box exceeds sigma5: the qualification step refuses."""
        with FixtureCopy() as fc:
            b = fc.json("refinement_boxes.json")
            b["gg"]["59"]["eps3_independent"][0] += 1e-8
            fc.write_json("refinement_boxes.json", b)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("exceedances", out)


class ReleaseDocRefusals(unittest.TestCase):
    """Corruptions of the signed results document are refused (fast, no pipeline)."""

    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads(R.RELEASE.read_text())

    def fails(self, doc):
        f = []
        try:
            R.check_release_doc(doc, f)
        except (KeyError, TypeError) as e:
            f.append(f"missing field {e}")
        R.compare_docs(doc, self.doc, "", f)
        return f

    def test_clean(self):
        f = []
        R.check_release_doc(self.doc, f)
        self.assertEqual(f, [])

    def test_sign(self):
        d = copy.deepcopy(self.doc)
        d["results"]["gg/renormalized"]["S1_total_nl5"] *= -1
        self.assertTrue(self.fails(d))

    def test_flavour(self):
        d = copy.deepcopy(self.doc)
        r = d["results"]["qqbar/renormalized"]
        r["nl1"], r["nl2"] = r["nl2"], r["nl1"]
        self.assertTrue(any("nl0 + 5 nl1" in x for x in self.fails(d)))
        d = copy.deepcopy(self.doc)
        d["results"]["gg/bare"]["nl0"] = d["results"]["gg/bare"]["S1_total_nl5"]   # n_l = 0 relabelled as total
        self.assertTrue(self.fails(d))

    def test_scheme(self):
        d = copy.deepcopy(self.doc)
        r = d["results"]
        r["gg/bare"], r["gg/renormalized"] = r["gg/renormalized"], r["gg/bare"]
        self.assertTrue(any("swapped" in x for x in self.fails(d)))
        d = copy.deepcopy(self.doc)
        d["tags"]["top_scheme"] = "MSbar top mass"
        self.assertTrue(any("top-scheme" in x for x in self.fails(d)))

    def test_scale(self):
        d = copy.deepcopy(self.doc)
        d["tags"]["scale"] = "mu = m_t"
        self.assertTrue(any("scale" in x for x in self.fails(d)))

    def test_errors(self):
        for mut in ("zero", "drop", "shrink", "nan"):
            d = copy.deepcopy(self.doc)
            r = d["results"]["qqbar/bare"]
            if mut == "zero":
                r["error_linear_estimated"] = 0.0
            elif mut == "drop":
                del r["error_linear_estimated"]
            elif mut == "shrink":
                r["error_linear_estimated"] *= 0.1
            else:
                r["helicity"][5]["error_linear"] = math.nan
            self.assertTrue(self.fails(d), mut)

    def test_cli_refuses_corrupted_release_file(self):
        with FixtureCopy() as fc:
            d = copy.deepcopy(self.doc)
            d["results"]["qqbar/bare"]["S1_total_nl5"] *= -1
            p = fc.tmp / "bad.json"
            p.write_text(json.dumps(d))
            rc, out = cli("--check", "--fast", "--release", p)
            self.assertEqual(rc, 1, out)


class SourceRefusals(unittest.TestCase):
    """Corrupted inputs are refused by the pipeline (each runs the cached replay, controls skipped)."""

    def test_hash_corruption_refused(self):
        with FixtureCopy() as fc:
            b = bytearray((fc.fix / "masters_eps3.json").read_bytes())
            b[2000] ^= 1
            (fc.fix / "masters_eps3.json").write_bytes(bytes(b))
            rc, out = cli("--check", "--fast", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("manifest mismatch", out)

    def test_missing_eps4_refused(self):
        with FixtureCopy() as fc:
            el = fc.json("elementary.json")
            del el["channels"]["gg"]["12"]["4"]
            fc.write_json("elementary.json", el)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("eps^4", out)

    def test_sign_of_one_integration_detected(self):
        """Flip the sign of the eps^3 coefficient in the primary record of one box (gg 38): integrity re-hashed,
        so only the physics checks can catch it."""
        with FixtureCopy() as fc:
            raw = fc.gz_json("raw_integrations.json.gz")
            key = "93a20ab818485de6-direct-a"
            rec = json.loads(raw["records"][key]["text"])
            rec["laurent"]["3"] = [repr(-float(x)) for x in rec["laurent"]["3"]]
            t = json.dumps(rec, indent=1) + "\n"
            raw["records"][key] = {"text": t, "sha256": hashlib.sha256(t.encode()).hexdigest()}
            fc.write_gz_json("raw_integrations.json.gz", raw)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 1, out)
            self.assertIn("masters_eps3.json differs", out)
            self.assertIn("gg/", out)

    def test_wrong_parent_record_refused(self):
        """Refile the gg 70 box record under gg 71's key (contents re-hashed): refused by records_check."""
        with FixtureCopy() as fc:
            raw = fc.gz_json("raw_integrations.json.gz")
            m3 = fc.json("masters_eps3.json")["channels"]["gg"]
            k70, k71 = m3["70"]["key"], m3["71"]["key"]
            a, b = f"{k70}-d6-c", f"{k71}-d6-c"
            if a not in raw["records"]:
                a, b = f"{k70}-direct-a", f"{k71}-direct-a"
            raw["records"][a], raw["records"][b] = raw["records"][b], raw["records"][a]
            fc.write_gz_json("raw_integrations.json.gz", raw)
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 2, out)
            self.assertIn("records_check", out)

    def test_flavour_light_weights_detected(self):
        """Scale the closed-light-quark gg weights by 1.01: the historical light route (diagnostic) must be refused."""
        with FixtureCopy() as fc:
            w = fc.gz_json("weights_gg_L5_subset.json.gz")
            for r in w["rows"]:
                r["value"] = [[[1.01 * z[0], 1.01 * z[1]] for z in h] for h in r["value"]]
            fc.write_gz_json("weights_gg_L5_subset.json.gz", w, origin_key="weights_gg_L5_subset.json")
            rc, out = cli("--check", "--fast", "--no-manifest", "--fixtures", fc.fix)
            self.assertEqual(rc, 1, out)
            self.assertIn("light", out)

    def test_scale_and_scheme_detected(self):
        """A square computed at mu^2 = m_t^2 (scale) or with the schemes exchanged is refused by the
        reproduction of the released per-scheme S[n<=0]."""
        work = Path(tempfile.mkdtemp(prefix="eps1-scale-"))
        try:
            R.materialize(R.FIX, work)
            shutil.copy(R.FIX / "definitions.json", work / "results/definitions.json")
            shutil.copy(R.FIX / "elementary.json", work / "results/elementary.json")
            shutil.copy(R.FIX / "masters_eps3.json", work / "results/masters_eps3.json")
            env = dict(ENV, EPS1_WORKDIR=str(work))
            outs = {}
            for name, extra in (("mu1", []), ("mut", ["--mu2", str(173.3 ** 2)])):
                o = work / f"{name}.json"
                subprocess.run([sys.executable, "-B", str(HERE / "assemble_square.py"), "--light-dir",
                                str(work / "results/weights-light"), "--independent-positive", "--out", str(o), *extra],
                               cwd=HERE, env=env, check=True, capture_output=True)
                outs[name] = json.loads(o.read_text())
            f = []
            R.check_orders_le0(outs["mu1"], f)
            self.assertEqual(f, [])
            f = []
            R.check_orders_le0(outs["mut"], f)
            self.assertTrue(f)
            swapped = copy.deepcopy(outs["mu1"])
            for ch in swapped["channels"].values():
                r = ch["results"]
                r["bare"], r["renormalized"] = r["renormalized"], r["bare"]
            f = []
            R.check_orders_le0(swapped, f)
            self.assertTrue(f)
        finally:
            shutil.rmtree(work, ignore_errors=True)


@unittest.skipIf(os.environ.get("EPS1_SKIP_SLOW"), "EPS1_SKIP_SLOW set")
class CleanArchive(unittest.TestCase):
    """`git archive HEAD` (+ the package files of the working tree, if not yet committed) in an empty directory,
    replayed with a minimal environment; the historical release entry points still pass."""

    def test_clean_archive(self):
        if shutil.which("git") is None or not (ROOT / ".git").exists():
            self.skipTest("not a git checkout")
        tmp = Path(tempfile.mkdtemp(prefix="eps1-archive-"))
        try:
            arch = subprocess.run(["git", "-C", str(ROOT), "archive", "HEAD"], capture_output=True, check=True).stdout
            subprocess.run(["tar", "-x", "-C", str(tmp)], input=arch, check=True)
            overlay = []
            for p in [*(f"one_loop_squared/eps1_500gev/{q}" for q in R.PACKAGE_FILES),
                      *(f"one_loop_squared/eps1_500gev/fixtures/{q.name}" for q in R.FIX.iterdir()),
                      "examples/one_loop_squared_eps1_weights.rs"]:
                src, dst = ROOT / p, tmp / p
                if src.exists() and (not dst.exists() or dst.read_bytes() != src.read_bytes()):
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy(src, dst)
                    overlay.append(p)
            env = {"PATH": os.environ["PATH"], "HOME": os.environ.get("HOME", "/tmp"), **R.ENV1}
            for cmd in (["one_loop_squared/eps1_500gev/release_eps1.py", "--check"],
                        ["one_loop_squared/release_squared.py", "--check"],
                        ["one_loop_squared/replay_squared.py", "--check"]):
                p = subprocess.run([sys.executable, "-B", *cmd], cwd=tmp, env=env, capture_output=True, text=True)
                self.assertEqual(p.returncode, 0, f"{cmd}: {p.stdout[-2000:]} {p.stderr[-2000:]}")
            self.assertFalse((tmp / "checks").exists())
            print(f"\nclean archive replay ok; overlaid {len(overlay)} uncommitted files", file=sys.stderr)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


@unittest.skipUnless(os.environ.get("EPS1_FRESH"), "set EPS1_FRESH=1 for the fresh integrations (~5 min)")
class Fresh(unittest.TestCase):
    def test_fresh_spot_check(self):
        rep = R.run(controls=False, fresh=R.FRESH_DEFAULT)
        self.assertEqual(rep["failures"], [])
        for m in rep["fresh"]["masters"]:
            self.assertEqual(m["rc"], 0)
            self.assertLess(max(m["diff_over_sigma"].values()), 1)
        shutil.rmtree(rep["workdir"], ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
