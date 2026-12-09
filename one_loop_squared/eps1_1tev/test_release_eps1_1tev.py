"""Tests of the eps1_1tev package: replay, results document, mutation/refusal controls, clean-archive replay.

  python -B -m unittest discover -s one_loop_squared/eps1_1tev -p 'test_release_eps1_1tev.py' -v
  EPS1_SKIP_SLOW=1 ...   skips the clean git-archive replay
Each replay is one single-threaded process (~20-30 s). EPS1_MPMATH_PATH is passed through when set.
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
import release_eps1_1tev as RL  # noqa: E402

SCRIPT = HERE / "release_eps1_1tev.py"
DOC = json.loads((HERE / "results_eps1_1tev.json").read_text())


def cli(*args, cwd=None, script=SCRIPT):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    return subprocess.run([sys.executable, "-B", str(script), *map(str, args)], capture_output=True, text=True,
                          env=env, cwd=cwd or ROOT)


def gz_json(p):
    return json.loads(gzip.decompress(Path(p).read_bytes()))


def write_gz_json(p, d):
    Path(p).write_bytes(gzip.compress(json.dumps(d, indent=0, sort_keys=True).encode(), mtime=0))


class Replay(unittest.TestCase):
    report = None

    @classmethod
    def setUpClass(cls):
        tmp = Path(tempfile.mkdtemp(prefix="eps1-1tev-test-"))
        p = cli("--check", "--out", tmp / "r.json")
        cls.rc, cls.err = p.returncode, p.stderr
        cls.report = json.loads((tmp / "r.json").read_text()) if (tmp / "r.json").exists() else None
        shutil.rmtree(tmp, ignore_errors=True)

    def test_replay_passes_every_check(self):
        self.assertEqual(self.rc, 0, self.err[-2000:])
        self.assertEqual(self.report["failures"], [])

    def test_pins(self):
        pins = self.report["checks"]["pins"]
        self.assertEqual(len(pins["producer_products"]), 22)
        self.assertEqual(sum(v == "verified from the package" for v in pins["producer_products"].values()), 21)
        self.assertEqual(pins["producer_products"]["cargo-bin/release/weights-authors"],
                         "archive-time only (binary not shipped)")
        self.assertEqual(len(pins["frozen_code_sha256"]), 5)
        self.assertEqual(pins["records"], 155)
        self.assertEqual(pins["excluded_records"], ["9793428ce58bb7c5-direct-smoke"])

    def test_frozen_outputs_reproduced(self):
        fo = self.report["checks"]["frozen_outputs"]
        for n in ("definitions.json", "masters_eps3.json", "controls.json", "nl_errors.json", "closure.json",
                  "published_controls.json", "engine_compare.json", "shared_pinches.json"):
            self.assertEqual(fo[n], "identical", n)

    def test_point(self):
        pt = self.report["checks"]["point"]
        self.assertEqual(pt["mu_squared"], 30625.0)
        self.assertEqual(pt["top_mass"], 175.00000000000017)

    def test_doc_equals_tracked(self):
        self.assertTrue(self.report["checks"]["tracked_results_equal"])


class Document(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(RL.validate_doc(DOC), [])

    def test_signed_values(self):
        r = DOC["results"]
        self.assertAlmostEqual(r["qqbar/bare"]["S1"]["total"]["value"], -1.0791837578843341e-05, delta=1e-20)
        self.assertAlmostEqual(r["gg/renormalized"]["S1"]["total"]["value"], -8.43933425754379e-06, delta=1e-20)
        self.assertGreater(r["gg/bare"]["S1"]["total"]["value"], 0)       # the only positive total
        for k in RL.KEYS:
            s = r[k]["S1"]
            self.assertLess(abs(s["total"]["value"] - s["nl0"]["value"] - 5 * s["nl1"]["value"] - 25 * s["nl2"]["value"]),
                            1e-12 * abs(s["total"]["value"]))

    def test_producer_values_and_changes(self):
        """Totals keep the producer handoff's values; every change from the handoff is the reported one (REV-1, REV-4)."""
        ms = json.loads((HERE / "fixtures/producer_milestone.json").read_text())["results_central"]
        for k in RL.KEYS:
            s = DOC["results"][k]["S1"]
            self.assertEqual(s["total"]["value"], ms[k]["S1_total_nl5"])
            self.assertEqual(s["total"]["producer_handoff"]["error"], ms[k]["abs_error_linear_worst_case"])
            self.assertGreater(s["total"]["error"], ms[k]["abs_error_linear_worst_case"])
            self.assertLess(s["total"]["error"] / ms[k]["abs_error_linear_worst_case"] - 1, 1e-3)
            for p in RL.PIECES:
                pv = ms[k]["S1_total_nl5"] if p == "total" else ms[k][p]
                self.assertEqual(s[p]["producer_handoff"]["value"], pv)
                self.assertEqual(s[p]["change_from_producer"]["value"], s[p]["value"] - pv)
                comp = s[p]["error_components"]
                self.assertAlmostEqual(comp["master_cells"] + comp["triangle_undercoverage_REV4"]
                                       + comp["weight_and_contraction_roundoff_abs_term_sum_REV1"], s[p]["error"],
                                       delta=1e-12 * s[p]["error"])
            if k.startswith("qqbar"):     # q qbar light loop is analytic: the split is unchanged
                for p in ("nl0", "nl1", "nl2"):
                    self.assertEqual(s[p]["value"], ms[k][p])
        # gg nl2 moves to the exact light loop by far more than the handoff's quoted error (REV-1; the review's 29.8x
        # and 70.8x use a 65-digit reference, this center the binary64 kinematics: agreement to 0.2%)
        for sch, f in (("bare", 70.80), ("renormalized", 29.83)):
            x = DOC["results"][f"gg/{sch}"]["S1"]["nl2"]
            self.assertAlmostEqual(-x["change_from_producer"]["value"] / x["producer_handoff"]["error"], f, delta=0.1)

    def test_revisions_regression(self):
        """REV-1..4 against the signed review's numbers."""
        r = DOC["results"]
        for k, v in (("gg/renormalized", 5.312302504793029e-12), ("gg/bare", 5.82052849065393e-12),
                     ("qqbar/renormalized", 2.3953400156826435e-15), ("qqbar/bare", 3.173456041241725e-15)):
            self.assertAlmostEqual(r[k]["S1"]["total"]["error_components"]["weight_and_contraction_roundoff_abs_term_sum_REV1"],
                                   v, delta=1e-9 * v)
        lsd = json.loads((ROOT / "light_squared_double_virtual/fixtures/summary.json").read_text())
        pub = {r_["scheme"]: r_["one_loop_squared_hv"][5] for r_ in lsd["rows"]
               if r_["event"] == "authors_1tev" and r_["channel"] == "gg"}
        for sch in ("bare", "renormalized"):
            self.assertLess(abs(r[f"gg/{sch}"]["S1"]["nl2"]["value"] - pub[sch]), 2e-24)
        radius = {s_: DOC["historical_cell"]["exact_light_center_REV1_REV2"][s_]["1"]["numerical_radius_abs_term_sum"]
                  for s_ in ("bare", "renormalized")}
        self.assertAlmostEqual(radius["renormalized"], 1.1552676353576265e-16, delta=1e-25)
        self.assertAlmostEqual(radius["bare"], 6.567150385796802e-17, delta=1e-25)
        for k, lo, hi in (("gg/renormalized", 20.26203815540071, 2529.292600389085),
                          ("gg/bare", 17.8963151948781, 1902.1254010753212),
                          ("qqbar/renormalized", 211.56627735444619, 9177.489697915316),
                          ("qqbar/bare", 146.0145340047094, 6038.704430533424)):
            mm = r[k]["helicity"]["sheet_conj_I3_over_producer_sigma_h_min_max"]
            self.assertAlmostEqual(mm[0], lo, delta=1e-9 * lo)
            self.assertAlmostEqual(mm[1], hi, delta=1e-9 * hi)
            self.assertGreater(r[k]["helicity"]["sheet_conj_I3_over_sigma_h_min_max"][0], 5)
        t = DOC["revision"]["triangles"]
        self.assertAlmostEqual(t["uniform_factor_by_order"]["1"], 2.004, delta=1e-3)
        self.assertAlmostEqual(t["uniform_factor_by_order"]["2"], 1.283, delta=1e-3)
        self.assertAlmostEqual(t["uniform_factor_by_order"]["3"], 1.978, delta=1e-3)
        self.assertEqual(t["eps3_exact_ratios"]["17"], max(t["eps3_exact_ratios"].values()))
        self.assertLessEqual(t["max_share_of_error"], 4.93e-6)
        self.assertGreater(t["max_share_of_error"], 4.0e-6)
        self.assertEqual(DOC["review"]["source_sha256"], RL.REVIEW_SHA256)
        self.assertEqual(set(DOC["review"]["dispositions"]), {"REV-1", "REV-2", "REV-3", "REV-4"})

    def test_historical_cell(self):
        h = DOC["historical_cell"]
        self.assertEqual(h["sha256"], RL.HIST_SHA256)
        self.assertEqual(h["value_error"], [1.0612995861425256e-9, 5.497670972849264e-23])
        self.assertTrue(h["verdict"]["historical_value_stands"])
        self.assertFalse(h["verdict"]["erratum_needed"])
        self.assertAlmostEqual(h["native_route"]["gg/renormalized"]["0"]["diff_over_error"], 12.785354543555865, places=9)
        self.assertLess(abs(h["release_route"]["gg/renormalized"]["0"]["diff_over_error"]), 0.05)
        for k, v in h["light_weight_allowance"].items():
            self.assertLessEqual(max(v["measured_over_allowance_nl2"].values()), 1.0, k)
        for sch, cells in h["exact_light_center_REV1_REV2"].items():     # REV-2: no erratum
            for n in ("-2", "-1", "0"):
                x = cells[n]["over_released_error"]
                self.assertTrue(x is None or abs(x) < 0.05, (sch, n, x))
        # the released bytes at 11897a9 are the pinned ones (version-aware: needs git history)
        g = subprocess.run(["git", "-C", str(ROOT), "show", "11897a9:" + h["file"]], capture_output=True)
        if g.returncode == 0:
            self.assertEqual(hashlib.sha256(g.stdout).hexdigest(), RL.HIST_SHA256)
            self.assertEqual(json.loads(g.stdout)[h["key"]], h["value_error"])
        self.assertEqual(hashlib.sha256((ROOT / h["file"]).read_bytes()).hexdigest(), RL.HIST_SHA256)

    def test_mutations_detected(self):
        bad = []

        def mut(f):
            d = copy.deepcopy(DOC)
            f(d)
            return RL.validate_doc(d) or RL.num_diff(DOC, d)
        r = "results"
        bad.append(mut(lambda d: d[r]["gg/bare"]["S1"]["total"].__setitem__("value", -d[r]["gg/bare"]["S1"]["total"]["value"])))
        bad.append(mut(lambda d: d[r]["gg/renormalized"]["S1"]["nl1"].__setitem__("value", 1.01 * d[r]["gg/renormalized"]["S1"]["nl1"]["value"])))
        bad.append(mut(lambda d: d[r].__setitem__("qqbar/bare", d[r]["qqbar/renormalized"])))
        bad.append(mut(lambda d: d["tags"].__setitem__("scale", "mu^2 = 1 GeV^2")))
        bad.append(mut(lambda d: d["tags"].__setitem__("uncertainty_kind", "rigorous bound")))
        bad.append(mut(lambda d: d[r]["gg/bare"]["S1"]["total"].__setitem__("error", 0.0)))
        bad.append(mut(lambda d: d[r]["gg/bare"]["S1"]["nl0"].__setitem__("error", float("nan"))))
        bad.append(mut(lambda d: d[r]["qqbar/renormalized"]["S1"]["nl1"].pop("error")) if False else
                   mut(lambda d: d[r]["qqbar/renormalized"]["S1"]["nl1"].__setitem__("error", -1.0)))
        bad.append(mut(lambda d: d["historical_cell"].__setitem__("value_error", [1.0612995861432285e-9, 5.497670972849264e-23])))
        for i, b in enumerate(bad):
            self.assertTrue(b, f"mutation {i} not detected")


class Refusals(unittest.TestCase):
    """Corrupted copies of the fixtures: a refusal (exit 2) or a failure (exit 1)."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="eps1-1tev-mut-"))
        self.fix = self.tmp / "fixtures"
        shutil.copytree(HERE / "fixtures", self.fix)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_flipped_byte_refused(self):
        p = self.fix / "frozen/masters_eps3.json"
        b = bytearray(p.read_bytes())
        b[1000] ^= 1
        p.write_bytes(bytes(b))
        r = cli("--check", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])
        self.assertIn("manifest mismatch", r.stderr)

    def test_missing_parent_record_refused(self):
        raw = gz_json(self.fix / "raw_integrations.json.gz")
        lab = next(k for k, v in raw["records"].items() if json.loads(v["text"])["kind"] == "pinch")
        del raw["records"][lab]
        write_gz_json(self.fix / "raw_integrations.json.gz", raw)
        r = cli("--check", "--no-manifest", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])
        # semantic route: without the pins the recomputed masters miss a parent and are refused
        r = cli("--check", "--no-manifest", "--skip-pins", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])

    def test_wrong_parent_record_refused(self):
        raw = gz_json(self.fix / "raw_integrations.json.gz")
        d6 = sorted(k for k, v in raw["records"].items() if json.loads(v["text"])["kind"] == "d6")
        a, b = d6[0], d6[1]
        rec = json.loads(raw["records"][a]["text"])
        other = json.loads(raw["records"][b]["text"])["key"]
        new = a.replace(rec["key"], other) + "x"
        rec["label"], rec["key"] = new, other
        t = json.dumps(rec, indent=1) + "\n"
        raw["records"][new] = {"sha256": hashlib.sha256(t.encode()).hexdigest(), "text": t}
        write_gz_json(self.fix / "raw_integrations.json.gz", raw)
        r = cli("--check", "--no-manifest", "--skip-pins", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])
        self.assertIn("records_check", r.stderr)

    def test_eps3_sign_of_one_box_refused(self):
        raw = gz_json(self.fix / "raw_integrations.json.gz")
        lab = next(k for k, v in sorted(raw["records"].items())
                   if json.loads(v["text"])["kind"] == "direct" and json.loads(v["text"])["N"] == 4)
        rec = json.loads(raw["records"][lab]["text"])
        re_, im_ = rec["laurent"]["3"]
        rec["laurent"]["3"] = [repr(-float(re_)), repr(-float(im_))]
        t = json.dumps(rec, indent=1) + "\n"
        raw["records"][lab] = {"sha256": hashlib.sha256(t.encode()).hexdigest(), "text": t}
        write_gz_json(self.fix / "raw_integrations.json.gz", raw)
        r = cli("--check", "--no-manifest", "--skip-pins", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])
        self.assertIn("differ from the frozen masters", r.stderr)

    def test_light_weights_flavour_detected(self):
        name = "weights_gg_L5_subset.json"
        d = gz_json(self.fix / f"{name}.gz")
        for row in d["rows"]:
            row["value"] = [[[1.01 * x for x in z] for z in h] for h in row["value"]]
        b = json.dumps(d).encode()
        (self.fix / f"{name}.gz").write_bytes(gzip.compress(b, mtime=0))
        o = json.loads((self.fix / "origin.json").read_text())
        o["uncompressed_sha256"][name] = hashlib.sha256(b).hexdigest()
        (self.fix / "origin.json").write_text(json.dumps(o))
        r = cli("--check", "--no-manifest", "--skip-pins", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 1, r.stderr[-500:])
        self.assertIn("nl_errors.json", r.stderr)

    def test_scale_detected(self):
        d = copy.deepcopy(DOC)
        for k in RL.KEYS:   # the same table at mu^2 = 1 GeV^2 (the control value) is refused
            d["results"][k]["S1"]["total"]["value"] = d["results"][k]["variants"]["mu2_1GeV2_control"]["S1"]
        p = self.tmp / "results.json"
        p.write_text(json.dumps(d))
        r = cli("--check", "--release", p)
        self.assertEqual(r.returncode, 1, r.stderr[-500:])

    def test_review_digest_pinned(self):
        p = self.fix / "review_digest.json"
        d = json.loads(p.read_text())
        d["sheet_control_audit"]["gg"]["renormalized"]["true_physical_sheet_conj_I3_over_sigma_h_min_max"][0] = 0.06
        p.write_text(json.dumps(d))
        r = cli("--check", "--no-manifest", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 1, r.stderr[-500:])
        self.assertIn("REV-3 gg/renormalized", r.stderr)
        d["source_sha256"] = "0" * 64
        p.write_text(json.dumps(d))
        r = cli("--check", "--no-manifest", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 1, r.stderr[-500:])
        self.assertIn("review digest", r.stderr)

    def test_missing_eps4_cell_refused(self):
        p = self.fix / "frozen/elementary.json"
        d = json.loads(p.read_text())
        ch = d["channels"]["gg"]
        del ch[sorted(ch)[0]]["4"]
        p.write_text(json.dumps(d, indent=1) + "\n")
        r = cli("--check", "--no-manifest", "--fixtures", self.fix)
        self.assertEqual(r.returncode, 2, r.stderr[-500:])


@unittest.skipIf(os.environ.get("EPS1_SKIP_SLOW"), "EPS1_SKIP_SLOW set")
class CleanArchive(unittest.TestCase):
    """`git archive HEAD` (+ the package files of the working tree, if not yet committed) in an empty directory,
    then --check there: no untracked file, build tree or private path is needed."""

    def test_clean_archive(self):
        tmp = Path(tempfile.mkdtemp(prefix="eps1-1tev-archive-"))
        try:
            arch = subprocess.run(["git", "-C", str(ROOT), "archive", "HEAD"], capture_output=True, check=True).stdout
            subprocess.run(["tar", "-x", "-C", str(tmp)], input=arch, check=True)
            st = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--", "one_loop_squared/eps1_1tev"],
                                capture_output=True, text=True, check=True).stdout
            overlay = [ln[3:] for ln in st.splitlines() if ln[3:].strip()]
            for rel in overlay:
                src = ROOT / rel
                if src.is_dir():
                    shutil.copytree(src, tmp / rel, dirs_exist_ok=True,
                                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
                elif src.exists():
                    (tmp / rel).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy(src, tmp / rel)
            r = cli("--check", cwd=tmp, script=tmp / "one_loop_squared/eps1_1tev/release_eps1_1tev.py")
            self.assertEqual(r.returncode, 0, r.stderr[-2000:])
            print(f"\nclean archive replay ok; overlaid {len(overlay)} uncommitted paths", file=sys.stderr)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
