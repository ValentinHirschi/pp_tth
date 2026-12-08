"""Tests of the 500gev-positive one_loop_squared release (release_squared.py).

  python -B -m unittest discover -s one_loop_squared -p 'test_release_squared.py' -v

SQUARED_SKIP_SLOW=1 skips the exact Q(eps) demand recomputation (~45 s) and the clean git-archive replay.
"""
import copy
import gzip
import json
import math
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import release_squared as R  # noqa: E402

rs = R.rs
SLOW = os.environ.get("SQUARED_SKIP_SLOW") != "1"
REPORT = R.report()
POINT = REPORT["point"]["channels"]
DOC = R.load_json(R.AMPS)

# Files this release adds or changes (relative to pp_tth). The portable test overlays exactly these on HEAD.
INTENDED = ["ONE_LOOP_SQUARED.md", "one_loop_squared/replay_squared.py", "one_loop_squared/release_squared.py",
            "one_loop_squared/archive_positive.py", "one_loop_squared/anchor_squared.py",
            "one_loop_squared/demand_exact.py", "one_loop_squared/test_release_squared.py"] + [
            f"one_loop_squared/fixtures/{n}" for n in R.RELEASE_FILES + (R.MANIFEST,)]


def orders(ch, s, piece, rep=None):
    return (rep or REPORT["point"])["channels"][ch]["schemes"][s]["orders"][piece]


def copy_fixtures():
    tmp = tempfile.TemporaryDirectory()
    for f in R.FIXTURES.iterdir():
        shutil.copy(f, Path(tmp.name) / f.name)
    return tmp


def truncated(doc, drop_m=0, drop_l=0):
    """Remove the highest `drop_m` Laurent orders of M1 (and its error arrays), `drop_l` of L."""
    d = copy.deepcopy(doc)
    for c in d["channels"].values():
        if drop_m:
            c["epsilon_powers"] = c["epsilon_powers"][:-drop_m]
            for k in c["spin_summed_interference_error"]:
                c["spin_summed_interference_error"][k] = c["spin_summed_interference_error"][k][:-drop_m]
        for h in c["helicities"]:
            if drop_m:
                for k in ("bare", "renormalized", "colour_master_abs_error",
                          "colour_projection_roundoff_estimate", "colour_numerator_roundoff_sensitivity"):
                    h[k] = h[k][:-drop_m]
            if drop_l:
                h["light_bare"] = h["light_bare"][:-drop_l]
                h["light_renormalized"] = h["light_renormalized"][:-drop_l]
        if drop_l:
            c["light"]["reported_abs_error"] = c["light"]["reported_abs_error"][:-drop_l]
    return d


class Integrity(unittest.TestCase):
    def test_release_manifest_and_historical_pins(self):
        m = R.verify_release()
        self.assertEqual(set(m["files"]), set(R.RELEASE_FILES))
        self.assertEqual(set(m["historical_pins"]), set(R.HISTORICAL))
        old = json.loads((R.FIXTURES / "squared_manifest.json").read_text())
        self.assertEqual(set(old["files"]), set(rs.HISTORICAL_FIXTURES))

    def test_light_double_virtual_digests_still_hold(self):
        man = R.LIGHT_DV / "manifest.json"
        if not man.exists():
            self.skipTest("light_squared_double_virtual not in this checkout")
        for path, want in json.loads(man.read_text())["sha256"].items():
            if path.startswith("one_loop_squared/"):
                self.assertEqual(R.fsha(R.ROOT / path), want, path)

    def test_one_digit_edit_is_rejected(self):
        with copy_fixtures() as t:
            p = Path(t) / R.AMPS
            text = p.read_text()
            i = text.index('"renormalized":[[[') + len('"renormalized":[[[')
            i += text[i] == "-"
            p.write_text(text[:i] + str((int(text[i]) + 1) % 10) + text[i + 1:])
            with self.assertRaises(SystemExit):
                R.verify_release(Path(t))

    def test_historical_fixture_edit_is_rejected(self):
        with copy_fixtures() as t:
            p = Path(t) / "squared_expected.json"
            p.write_text(p.read_text().replace("0.0015", "0.0016", 1))
            with self.assertRaises(SystemExit):
                R.verify_release(Path(t))

    def test_path_safety(self):
        texts = [(R.FIXTURES / n).read_text() for n in (R.AMPS, R.DEMAND, R.EXPECTED, R.MANIFEST)]
        texts += [gzip.decompress((R.FIXTURES / n).read_bytes()).decode() for n in (R.CONTROLS, R.TRANSPORT)]
        texts.append(json.dumps(REPORT, default=float))
        for t in texts:
            for bad in ("/shared/", "/home/", "/common/", "/tmp/", "/Users/", "/nix/store"):
                self.assertNotIn(bad, t)

    def test_deterministic_encoding(self):
        import archive_positive as ap
        for n in (R.AMPS, R.DEMAND):
            text = (R.FIXTURES / n).read_text()
            self.assertEqual(ap.dumps(json.loads(text)), text)
        for n in (R.CONTROLS, R.TRANSPORT):
            raw = (R.FIXTURES / n).read_bytes()
            text = gzip.decompress(raw).decode()
            self.assertEqual(ap.dumps(json.loads(text)), text)
            self.assertEqual(ap.gz(text), raw)

    def test_historical_manifest_writer_ignores_release_files(self):
        with copy_fixtures() as t:
            saved = rs.FIXTURES, rs.MANIFEST
            try:
                rs.FIXTURES, rs.MANIFEST = Path(t), Path(t) / "squared_manifest.json"
                rs.write_manifest()
            finally:
                rs.FIXTURES, rs.MANIFEST = saved
            self.assertEqual((Path(t) / "squared_manifest.json").read_bytes(),
                             (R.FIXTURES / "squared_manifest.json").read_bytes())


class Results(unittest.TestCase):
    def test_finite_complete_eps1_incomplete(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for p in rs.PIECES:
                    o = orders(ch, s, p)["0"]
                    self.assertEqual(o["status"], "complete", (ch, s, p))
                o = orders(ch, s, "total")["1"]
                self.assertEqual((o["status"], o["value"], o["modelled_abs_error"]), ("incomplete", None, None))

    def test_pinned_expectation(self):
        want = R.load_json(R.EXPECTED)
        got = R.compact(REPORT)
        self.assertEqual(set(want), set(got))
        self.assertEqual([k for k in want if not R.same(want[k], got[k])], [])

    def test_conditional_errors_nonzero_and_linear(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for p in rs.PIECES:
                    for n, o in orders(ch, s, p).items():
                        if o["status"] != "complete" or o["value"] == 0.0:
                            continue
                        self.assertGreater(o["modelled_abs_error"], 0.0, (ch, s, p, n))
                        bd = o["error_breakdown"]   # components overlap in the double-pole deviation term
                        self.assertLessEqual(max(bd.values()), o["modelled_abs_error"] * (1 + 1e-12))
                        self.assertGreaterEqual(sum(bd.values()), o["modelled_abs_error"] * (1 - 1e-10))
                        if p in ("nl1", "nl2"):   # pieces that contain L carry a nonzero light error
                            self.assertGreater(bd["light_source"], 0.0, (ch, s, p, n))

    def test_exact_pole_identities_inside_modelled_error(self):
        n = 0
        for ch in rs.CHANNELS:
            for e in POINT[ch]["exact_pole_identities"]:
                self.assertLessEqual(e["residual_over_modelled"], 1.0, e)
                n += 1
        self.assertEqual(n, 14)

    def test_published_totals(self):
        want = {("qqbar", "renormalized"): (8.2016502808e-03, 2.4e-08), ("qqbar", "bare"): (1.8061136399e-02, 2.4e-08),
                ("gg", "renormalized"): (5.8161412239e-02, 1.0e-06), ("gg", "bare"): (8.9793047878e-02, 1.0e-06)}
        for (ch, s), (v, e) in want.items():
            o = orders(ch, s, "total")["0"]
            self.assertAlmostEqual(o["value"], v, delta=1e-12)
            self.assertAlmostEqual(o["modelled_abs_error"] / e, 1.0, delta=0.05)

    def test_closure_hermiticity_reconstruction(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                sc = POINT[ch]["schemes"][s]
                self.assertLess(sc["flavour_closure_max_rel"], 1e-14)
                self.assertLess(sc["hermiticity_imag_over_abs_max"], 1e-14)
                f = POINT[ch]["flavour_reconstruction_from_n_0_1_2"][s]
                self.assertEqual(f["orders"], [-4, 0])
                self.assertLess(f["pieces_from_n_0_1_2_max_rel"], 1e-14)
                self.assertLess(f["prediction_n_5_vs_direct_total_max_rel"], 1e-13)

    def test_physical_and_per_nl2_are_separate(self):
        s = R.summary(REPORT)
        phys = s["physical_all_flavour_one_loop_squared"]
        for ch in rs.CHANNELS:
            for sc in rs.SCHEMES:
                e = phys[f"archived_500gev/{ch}/{sc}"]
                total = e["total"]["value"]
                parts = e["nl0"]["value"] + 5 * e["nl1"]["value"] + 25 * e["nl2"]["value"]
                self.assertAlmostEqual(total / parts, 1.0, delta=1e-14)
                self.assertGreater(abs(total - 25 * e["nl2"]["value"]), 0.5 * abs(total))
        dv = REPORT["per_nl2_double_virtual"]
        if dv["status"] != "assembled":
            self.skipTest(dv["status"])
        self.assertIn("n_l^2 only", dv["definition"])
        self.assertLess(dv["max_rel_nl2_vs_light_dv"], 1e-12)
        for r in dv["rows"]:
            for a, b, c in zip(r["born_two_loop_nl2"], r["one_loop_squared_nl2_this_release"], r["double_virtual_nl2"]):
                if b is not None:
                    self.assertEqual(c, a + b)
        self.assertNotIn("total", " ".join(s["per_nl2_double_virtual_finite"]))


class Convolution(unittest.TestCase):
    def test_signed_explicit_colour_all_helicities(self):
        signs = set()
        for ch in rs.CHANNELS:
            self.assertLess(POINT[ch]["checks"]["explicit_colour_signed_convolution_max_rel"], 1e-13)
            self.assertLess(POINT[ch]["checks"]["explicit_gram_max_abs_difference"], 1e-14)
            self.assertLess(POINT[ch]["checks"]["finite_regulator_dft_vs_convolution_max_rel"], 1e-8)
            self.assertGreater(POINT[ch]["checks"]["finite_regulator_positivity_min_over_real_eps"], 0.1)
            for s in rs.SCHEMES:
                signs |= {math.copysign(1, o["value"]) for o in orders(ch, s, "total").values() if o["value"]}
        self.assertEqual(signs, {1.0, -1.0})

    def _finite(self, doc, ch="qqbar", s="renormalized"):
        return R.point_report(doc)[0]["channels"][ch]["schemes"][s]["orders"]["total"]["0"]

    def test_phase_mutations_are_caught(self):
        base = orders("qqbar", "renormalized", "total")["0"]
        for k in (1, 2):   # conjugate M1 at eps^1 or eps^2 in every helicity (wrong sheet)
            d = copy.deepcopy(DOC)
            for h in d["channels"]["qqbar"]["helicities"]:
                h["renormalized"][k + 2] = [[z[0], -z[1]] for z in h["renormalized"][k + 2]]
            got = self._finite(d)
            self.assertGreater(abs(got["value"] - base["value"]), 1e3 * base["modelled_abs_error"], k)

    def test_helicity_and_conjugation_mutations_are_caught(self):
        base = orders("gg", "bare", "total")["0"]
        d = copy.deepcopy(DOC)
        d["channels"]["gg"]["helicities"] = d["channels"]["gg"]["helicities"][:-1]
        got = self._finite(d, "gg", "bare")
        self.assertGreater(abs(got["value"] - base["value"]), 1e3 * base["modelled_abs_error"])
        # transposition without complex conjugation
        G = rs.gram("gg")
        wrong = 0.0
        for h in DOC["channels"]["gg"]["helicities"]:
            M = rs.cvec(h["bare"])
            wrong += sum((M[i + 2] @ G @ M[-i + 2]).real for i in range(-2, 3))
        self.assertGreater(abs(wrong - base["value"]), 1e3 * base["modelled_abs_error"])


class MissingOrders(unittest.TestCase):
    def test_amplitude_truncation(self):
        rep1 = R.point_report(truncated(DOC, drop_m=1))[0]
        rep2 = R.point_report(truncated(DOC, drop_m=2))[0]
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for p in ("total", "nl0"):
                    self.assertEqual(orders(ch, s, p, rep1)["0"]["status"], "incomplete", (ch, s, p))
                    self.assertEqual(orders(ch, s, p, rep1)["-1"]["status"], "complete")
                    self.assertEqual(orders(ch, s, p, rep2)["-1"]["status"], "incomplete")
                    self.assertIsNone(orders(ch, s, p, rep2)["-1"]["value"])
                # 2Re<A|L> at eps^0 needs A only through eps^(0 - lead(L)): eps^1 or eps^0
                self.assertEqual(orders(ch, s, "nl1", rep1)["0"]["status"], "complete", (ch, s))
                want = "complete" if rs.LIGHT_LEAD[(ch, s)] == 0 else "incomplete"
                self.assertEqual(orders(ch, s, "nl1", rep2)["0"]["status"], want, (ch, s))
                for n in ("-4", "-3", "-2"):
                    self.assertEqual(orders(ch, s, "total", rep2)[n]["value"], orders(ch, s, "total")[n]["value"])

    def test_light_truncation(self):
        doc = truncated(DOC, drop_l=1)
        for ch in rs.CHANNELS:
            res = rs.channel_result(ch, rs.channel_data(doc, ch), "all")
            for s in rs.SCHEMES:
                c = res[s]["complete"]
                self.assertEqual(c["total"], 0)
                self.assertEqual(c["nl1"], -1, (ch, s))       # needs L through eps^2
                self.assertEqual(c["nl2"], 1 + rs.LIGHT_LEAD[(ch, s)])

    def test_master_cell_mutations(self):
        proof = REPORT["demand_proof"]["channels"]
        dem = R.load_json(R.DEMAND)
        tr = R.load_json(R.TRANSPORT)
        elem = R.elementary_table()
        oneloop = {k: tuple(v) for k, v in R.oneloop_table()[0].items()}
        for ch in rs.CHANNELS:
            lines = [len(m["masses"]) for m in tr["channels"][ch]["solution"]["masters"]]
            req = [c["required_through"] for c in dem["channels"][ch]["columns"]]
            cells = R.supplied_cells(ch, lines, oneloop, elem, (1, 2))
            self.assertEqual(R.m1_complete_through(req, cells), 2)
            for j in proof[ch]["multi_line_needing_eps2"]:
                self.assertEqual(R.m1_complete_through(req, cells - {(j, 2)}), 1, (ch, j))
            for j in proof[ch]["elementary_needing_eps3"]:
                self.assertEqual(R.m1_complete_through(req, cells - {(j, 3)}), 1, (ch, j))
            for j in proof[ch]["elementary_needing_only_eps2"]:
                self.assertEqual(R.m1_complete_through(req, cells - {(j, 3)}), 2, (ch, j))
                self.assertEqual(R.m1_complete_through(req, cells - {(j, 2)}), 1, (ch, j))
            # eps^3 of the 3-5-line masters is unavailable and not needed
            self.assertFalse(any((j, 3) in cells for j, n in enumerate(lines) if n >= 3))

    def test_demand_proof_and_its_mutation(self):
        want = {"qqbar": ([0, 1, 2, 3, 4, 5, 6, 7, 10], [8, 9], 22), "gg": ([0, 1, 2, 3, 4, 5, 6, 7, 12], [8, 9, 10, 11], 69)}
        for ch, (e3, e2, multi) in want.items():
            c = REPORT["demand_proof"]["channels"][ch]
            self.assertTrue(c["ok"], c["checks"])
            self.assertEqual(c["elementary_needing_eps3"], e3)
            self.assertEqual(c["elementary_needing_only_eps2"], e2)
            self.assertEqual(len(c["multi_line_needing_eps2"]), multi)
            self.assertEqual(c["multi_line_needing_eps3"], [])
        with copy_fixtures() as t:
            p = Path(t) / R.DEMAND
            d = json.loads(p.read_text())
            d["channels"]["qqbar"]["columns"][8]["required_through"] = 3
            p.write_text(json.dumps(d))
            self.assertFalse(R.demand_proof(Path(t))["channels"]["qqbar"]["ok"])

    @unittest.skipUnless(SLOW, "SQUARED_SKIP_SLOW=1")
    def test_exact_q_eps_valuations_recomputed(self):
        import demand_exact
        t = time.perf_counter()
        got = demand_exact.valuations()
        print(f"\n  exact Q(eps) demand recomputation: {time.perf_counter() - t:.1f} s", file=sys.stderr)
        dem = R.load_json(R.DEMAND)
        for ch in rs.CHANNELS:
            self.assertEqual([c["min_target_eps_power"] for c in got[ch]["columns"]],
                             dem["channels"][ch]["exact_q_eps_valuations"]["min_target_eps_power"])
            self.assertTrue(got[ch]["master_order_equals_transport"])


class Controls(unittest.TestCase):
    C = REPORT["controls"]

    def test_chart(self):
        c = self.C["chart"]
        self.assertTrue(c["h_is_binary64_(125/173.3)^2"] and c["both_channels_same_chart"])
        self.assertLess(c["max_rel_offset_binary64_vs_exact_decimal_chart"], 4e-16)
        self.assertLess(c["max_rel_offset_binary64_chart_vs_exact_chart_of_fixture_momenta"], 4e-16)

    def test_boundary_and_paths(self):
        for ch, c in self.C["boundary_1tev_and_paths"].items():
            self.assertTrue(c["same_published_files_as_1tev_release"])
            self.assertEqual((c["samples"], c["fit_powers"]), (8, [-2, 2]))
            self.assertEqual(c["certificate"]["waypoints"], [])
            self.assertEqual(c["certificate"]["checked_surfaces"], {"qqbar": 54, "gg": 102}[ch])
            self.assertLess(c["two_leg_route_max_diff_over_allowance"], 1e-3)
            self.assertIn("requested accuracy was not reached", c["eps3_attempt"])

    def test_scalar_comparisons(self):
        c = self.C["scalars_transport_vs_oneloop_and_exact"]
        for ch in rs.CHANNELS:
            for k, w in c[ch]["oneloop"].items():
                self.assertLess(w["max_scaled"], 5e-15)
                self.assertLess(w["max_over_combined"], 5.0)   # chart offset not in either budget
            for k, w in c[ch]["elementary"].items():
                self.assertLess(w["max_over_combined"], 1.0)

    def test_d061(self):
        c = self.C["d061"]
        self.assertTrue(c["same_binary64_chart"])
        self.assertEqual([r["power"] for r in c["rows"]], [-2, -1, 0, 1])
        self.assertLess(max(r["diff_over_transport_error"] for r in c["rows"]), 1e-6)

    def test_variants_scale_history(self):
        self.assertLess(self.C["transport_variant"]["max_difference_over_combined_modelled_error"], 1e-2)
        for ch, c in self.C["mu_scale"].items():
            self.assertLess(max(c["max_diff_over_max_norm_by_power"].values()), 1e-15)
        h = self.C["historical_500gev_release"]
        self.assertEqual((h["complete_entries_compared"], h["incomplete_totals_completed"]), (62, 8))
        self.assertLessEqual(h["max_diff_over_combined_modelled_error"], 1e-6)
        self.assertLess(h["partial_formula_max_rel"], 1e-14)

    def test_madloop_and_light(self):
        for ch in rs.CHANNELS:
            m = POINT[ch]["madloop_anchor"]
            self.assertLess(m["M_minus2_row_vs_MadLoop_max_rel"], 1e-10)
        lc = REPORT["point"]["light_checks"]
        self.assertLess(lc["qqbar_light_amplitude_vs_closed_form_max_rel_eps^-1..2"], 1e-14)
        self.assertLess(lc["qqbar_bare_nl2_spin_sum_vs_closed_form_max_rel_eps^-2..0"], 1e-14)

    def test_positive_order_anchors(self):
        c = self.C["positive_order_anchors"]
        cols = {ch: sorted({r["column"] for r in c[ch]["rows"]}) for ch in rs.CHANNELS}
        self.assertEqual(cols, {"qqbar": [17, 18], "gg": [21, 24, 31, 32]})
        for ch in rs.CHANNELS:
            self.assertTrue(c[ch]["ok"])
            self.assertEqual({r["power"] for r in c[ch]["rows"]}, {0, 1, 2})

    def test_anchor_mutations(self):
        tr = R.load_json(R.TRANSPORT)
        cases = [("gg", 31, 2, lambda v: [str(float(v[0]) * (1 + 1e-6)), v[1]]),      # positive order, 1e-6
                 ("gg", 31, 1, lambda v: [v[0], str(-float(v[1]))]),                   # phase / sheet at eps^1
                 ("gg", 31, 2, lambda v: [v[0], str(-float(v[1]))]),                   # phase / sheet at eps^2
                 ("qqbar", 17, 1, lambda v: [str(float(v[0]) + 1e-12), v[1]])]         # eps^1 at 1e-12
        for ch, col, k, f in cases:
            sols = {c: copy.deepcopy(tr["channels"][c]["solution"]) for c in rs.CHANNELS}
            v = sols[ch]["values"][k + 2][col]
            sols[ch]["values"][k + 2][col] = f(v) + v[2:]
            self.assertFalse(R.positive_anchors(tr, sols)[ch]["ok"], (ch, col, k))
        swap = {c: copy.deepcopy(tr["channels"][c]["solution"]) for c in rs.CHANNELS}
        v = swap["gg"]["values"]
        v[3][21], v[4][21] = v[4][21], v[3][21]
        self.assertFalse(R.positive_anchors(tr, swap)["gg"]["ok"])

    def test_uncertainty_model_regression(self):
        c = self.C["uncertainty_model_regression"]
        self.assertGreater(c["transport"]["campaign_model_max_identity_residual_over_error"], 12.0)
        for v in c.values():
            self.assertLessEqual(v["release_model_max_identity_residual_over_error"], 1.0)
            self.assertIn("gg/renormalized/nl2/eps^-2", v["campaign_model_nonzero_residual_with_zero_error"])
        small = c["hybrid"]["finite_small_flavour_error_release_over_campaign"]
        self.assertAlmostEqual(small["qqbar/renormalized/nl1"], 5.37, delta=0.01)
        self.assertAlmostEqual(small["gg/bare/nl1"], 11.92, delta=0.01)
        self.assertTrue(all(math.isinf(v) for k, v in small.items() if k.endswith("nl2")))


class Portable(unittest.TestCase):
    @unittest.skipUnless(SLOW, "SQUARED_SKIP_SLOW=1")
    def test_replay_from_clean_git_archive(self):
        try:
            head = subprocess.run(["git", "-C", str(R.ROOT), "rev-parse", "HEAD"], check=True,
                                  capture_output=True, text=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            self.skipTest("not a git checkout")
        with tempfile.TemporaryDirectory() as t:
            t0 = time.perf_counter()
            tar = Path(t) / "head.tar"
            with open(tar, "wb") as f:
                subprocess.run(["git", "-C", str(R.ROOT), "archive", head], check=True, stdout=f)
            tree = Path(t) / "tree"
            with tarfile.open(tar) as a:
                a.extractall(tree, filter="data")
            for rel in INTENDED:
                (tree / rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy(R.ROOT / rel, tree / rel)
            self.assertFalse((tree / "checks").exists())
            t1 = time.perf_counter()
            env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME")}
            runs = {}
            for cmd in (["one_loop_squared/release_squared.py", "--check"],
                        ["one_loop_squared/replay_squared.py", "--check"]):
                s = time.perf_counter()
                r = subprocess.run([sys.executable, "-I", "-B", *cmd], cwd=tree, env=env, capture_output=True, text=True)
                runs[cmd[0]] = time.perf_counter() - s
                self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
                self.assertIn('"differences": []', r.stdout)
            self.assertEqual(list(tree.rglob("__pycache__")), [])
            print(f"\n  clean archive {head[:12]}: extract+overlay {t1 - t0:.1f} s, "
                  + ", ".join(f"{k.split('/')[-1]} {v:.1f} s" for k, v in runs.items()), file=sys.stderr)


if __name__ == "__main__":
    unittest.main()
