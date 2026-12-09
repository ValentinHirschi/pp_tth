"""Regression, holdout and intentional-perturbation tests (python -B -m unittest)."""

import hashlib
import json
import math
import unittest
from pathlib import Path

import clifford as cl
import compute as cp
import quark as qk
from series import add
from vacuum import C_HEAVY, analytic_J1, log_moments, polarization, z_heavy

HERE = Path(__file__).resolve().parent
DOC, DIGEST = cp.load_inputs()
EVENTS = DOC["events"]
POLY = {n: qk.cdr_polynomials(e["momenta_GeV"], e["top_mass_GeV"]) for n, e in EVENTS.items()}
QIN = {n: cp.quark_inputs(e["momenta_GeV"], e["top_mass_GeV"], e["mu_squared_GeV2"]) for n, e in EVENTS.items()}


def hv_ref(name, ch="qqbar"):
    h = EVENTS[name]["hv_dhh"][ch]
    return {
        "bare": {t: cp.padp(cp.cser(v)) for t, v in h["bare"].items()},
        "uv": {t: cp.padp(cp.cser(v)) for t, v in h["uv_renormalized"].items()},
    }


def agarwal_with(poly_hook):
    original = qk.cdr_polynomials

    def patched(mom, m):
        G, d = original(mom, m)
        return poly_hook(G), d

    qk.cdr_polynomials = patched
    try:
        return cp.agarwal(DOC)
    finally:
        qk.cdr_polynomials = original


class Algebra(unittest.TestCase):
    def test_clifford(self):
        for d in (4, 6, 8):
            self.assertEqual(cl.check_algebra(d), 0.0)
            n = len(cl.gammas(d)[0])
            self.assertAlmostEqual(cl.trace(cl.identity(n)), 4.0, places=14)
            # Tr(g^mu g_mu) = 4 D in the CDR normalization
            g = cl.gammas(d)
            tr = sum(cl.metric(m) * cl.trace_product(g[m], g[m]) for m in range(d))
            self.assertAlmostEqual(tr.real, 4 * d, places=12)

    def test_vacuum(self):
        for r in (8.324207227476276, 4.08454, -2.72112, 32.6531):
            self.assertLess(abs(log_moments(r, 7, 1)[1] - analytic_J1(r)), 1e-14)
        p0 = polarization(0.0, 1.0, 3.0)
        z = z_heavy(1.0, 3.0)
        for k in range(-1, 3):
            self.assertLess(abs(p0[k] + z[k]), 1e-15)
        self.assertAlmostEqual(C_HEAVY, (2 / 3) / (16 * math.pi**2), places=18)

    def test_spin_sums_linear_in_D(self):
        for name, (G, diag) in POLY.items():
            self.assertLess(diag["linearity_D8_relative"], 1e-13)
            for k in (("B", "Sp"), ("Sg", "Sp"), ("Sp", "Sp")):
                self.assertEqual(abs(G[k][1]), 0.0)


class Holdouts(unittest.TestCase):
    def test_d4_reproduces_hv_release(self):
        for name in EVENTS:
            d4 = cp.direct(qk.hv_poly(POLY[name][0]), QIN[name])
            ref = hv_ref(name)
            self.assertLess(cp.max_diff(d4, ref, ("bare", "uv")), 3e-19)

    def test_agarwal(self):
        rows = cp.agarwal(DOC)
        self.assertEqual(len(rows), 12)
        self.assertLess(max(abs(r["pull"]) for r in rows if r["pull"] is not None), 1.5)
        self.assertLess(max(abs(r["new_minus_hv_package"]) for r in rows), 1e-11)

    def test_inputs_digest_recorded(self):
        res = json.loads((HERE / "fixtures/results.json").read_text())
        text = (HERE / "fixtures/inputs.json").read_text()
        self.assertEqual(res["inputs_sha256"], hashlib.sha256(text.encode()).hexdigest())


class Perturbations(unittest.TestCase):
    """Each deliberate error must be caught by an external comparison."""

    def pulls(self, rows):
        return max(abs(r["difference"]) / r["csv_tolerance"] for r in rows if r["power"] >= -1)

    def test_flipped_cdr_born_polynomial(self):
        def hook(G):
            G = dict(G)
            G["B", "B"] = {0: G["B", "B"][0], 1: -G["B", "B"][1]}
            return G

        self.assertGreater(self.pulls(agarwal_with(hook)), 1e3)

    def test_dropped_metric_evanescent_overlap(self):
        def hook(G):
            G = dict(G)
            for k in (("B", "Sg"), ("Sg", "B")):
                G[k] = {0: G[k][0], 1: 0j}
            return G

        self.assertGreater(self.pulls(agarwal_with(hook)), 3)

    def test_hv_spin_sums_instead_of_cdr(self):
        self.assertGreater(self.pulls(agarwal_with(qk.hv_poly)), 1e3)

    def test_bare_polarization_in_uv_slot(self):
        x = QIN["archived"]
        G = POLY["archived"][0]
        wrong = qk.assemble(G, x["ps"], x["pk"], x["fm"], x["fp"])
        self.assertGreater(abs(wrong["sum"][-2]), 1e-9)

    def test_wrong_bridge(self):
        x = dict(QIN["archived"])
        x["pk"] = x["ps"]
        d4 = cp.direct(qk.hv_poly(POLY["archived"][0]), x)
        self.assertGreater(cp.max_diff(d4, hv_ref("archived"), ("bare",)), 1e-9)

    def test_unconjugated_square(self):
        x = QIN["authors"]
        G = qk.hv_poly(POLY["authors"][0])
        m1 = {"B": x["ps"], "Sg": x["fm"], "Sp": x["fp"]}
        sq = {}
        for a in qk.STRUCTURES:
            for b in qk.STRUCTURES:
                sq = add(sq, cp.mul(cp.mul(m1[a], qk.bil(G, a, b), -2, 3), m1[b], -4, 0))
        ref = hv_ref("authors")["bare"]["square_M1"][0]
        self.assertGreater(abs(sq[0] - ref), 1e-12)

    def test_gluon_shift_sign_and_component(self):
        for name, ev in EVENTS.items():
            g = cp.gluon_event(name, ev)
            c = C_HEAVY
            V = {int(k): complex(*v) for k, v in ev["mixed_gg_hv_V_2B_M1h_bare"].items()}
            ell = math.log(ev["mu_squared_GeV2"] / ev["top_mass_GeV"] ** 2)
            good = g["cdr"]["bare"]["interference_2M0M2"][0] - g["cdr"]["uv"]["interference_2M0M2"][0]
            want = -c * (V[1] + g["dV1"] + ell * V[0])
            self.assertLess(abs(good - want), 1e-16)
            flipped = good + 2 * c * g["dV1"]
            self.assertGreater(abs(flipped - want), 1e-9)
            partial = g["dV1"] - g["dV1_components"]["symmetric_closed_H"]
            mixed = ev["mixed_dlh_cdr"]["gg"]["renormalized"]["one_loop_cross_2L_H"]["0"]
            hv = ev["mixed_dlh_hv"]["gg"]["renormalized"]["one_loop_cross_2L_H"]["0"]
            self.assertGreater(abs(complex(*mixed) - complex(*hv) - c * partial), 1e-9)

    def test_swapped_flavour_weights(self):
        dhh = {
            n: {"qqbar": cp.quark_event(n, e, e["hv_dhh"]["qqbar"], *POLY[n]), "gg": cp.gluon_event(n, e)}
            for n, e in EVENTS.items()
        }
        ok, _ = cp.hv_quadratic_holdout(DOC, dhh)
        bad, _ = cp.hv_quadratic_holdout(DOC, dhh, {"nl2": 5, "nlnh": 25, "nh2": 1})
        self.assertLess(ok, 1e-19)
        self.assertGreater(bad, 1e-8)

    def test_double_counted_square_breaks_closure(self):
        res = json.loads((HERE / "fixtures/results.json").read_text())
        for r in res["quadratic_cdr_nl5_nh1"]:
            w = r["weighted_25_5_1"]
            if abs(w["square_M1"][-1]) > 1e-12:
                self.assertGreater(abs(w["sum"][-1] - w["interference_2M0M2"][-1] - 2 * w["square_M1"][-1]), 1e-12)


if __name__ == "__main__":
    unittest.main()
