"""Selection rules, independent analytic checks and observable invariants."""

import math
import unittest
from dataclasses import replace

import numpy as np
from scipy.special import spherical_jn, spherical_yn

from directicc import Case, RadialWave, angular_factor, channels, compute, synthetic_case
from directicc.angular import coefficients, ell
from directicc.data import C
from directicc.engine import assess, exact_sum
from directicc.fields import field
from directicc.verify import _moment, verify


class AngularTests(unittest.TestCase):
    def test_sign_parity_and_multiplicity(self):
        self.assertEqual(channels(-1, "e1"), (1, -2))
        self.assertEqual(channels(-1, "M1"), (-1, 2))
        self.assertEqual(channels(-1, "E2"), (2, -3))
        self.assertEqual(channels(1, "E1"), (-1, 2))
        self.assertEqual(coefficients(-1, 2, "E2"), (-5, -1, 2))
        self.assertEqual(coefficients(-1, 2, "M1"), (1, 1, 0))
        self.assertEqual(angular_factor(-1, 1, "E1"), 1/3)
        self.assertEqual(angular_factor(-1, -2, "E1"), 2/3)

    def test_angular_closure(self):
        # Sum over final j of (2j+1) times the squared 3j symbol equals one.
        for i in (-32, -7, -2, -1, 1, 3, 8, 32):
            for kind in "EM":
                for rank in range(1, 11):
                    with self.subTest(initial=i, rank=rank, kind=kind):
                        xl = kind + str(rank)
                        ks = channels(i, xl)
                        self.assertEqual(len(ks), min(2 * abs(i), 2 * rank + 1))
                        for k in ks:
                            self.assertEqual((ell(i) + ell(k) + rank + (kind == "M")) % 2, 0)
                            self.assertLessEqual(abs(abs(i) - abs(k)), rank)
                            self.assertLessEqual(rank, abs(i) + abs(k) - 1)
                        weight = math.fsum(angular_factor(i, k, xl) for k in ks)
                        self.assertAlmostEqual(weight, 2 * abs(i) / (rank * (rank + 1)), places=13)

    def test_forbidden(self):
        for i, transition in ((0, "M1"), (True, "E2"), (1.0, "E2"), (33, "E2"),
                              (1, "M11"), (1, "E0"), (-2, "E1+M2"), (-1, "E01")):
            with self.subTest(i=i, transition=transition), self.assertRaises(ValueError):
                channels(i, transition)
        with self.assertRaisesRegex(ValueError, "forbidden"):
            angular_factor(-1, -1, "E1")


class NumericalTests(unittest.TestCase):
    def test_original_field_integral_and_cancellation_checks(self):
        data = verify()
        self.assertEqual(data["fields"]["count"], 220)
        self.assertEqual(data["integrals"]["count"], 80)
        self.assertLess(data["fields"]["max_relative"], 2e-12)
        self.assertLess(data["integrals"]["max_relative"], 1e-7)
        self.assertTrue(data["sc_pole_rejected"])
        self.assertGreater(data["cancellation"]["condition"], 1e10)
        self.assertEqual(data["cancellation"]["full_set"], "WEAK")
        self.assertEqual(data["cancellation"]["own_total"], "REVIEW")

    def test_field_surface_and_branches(self):
        for n in range(11):
            for b in (1e-8, 0.5, 0.500001, 2.0):
                np.testing.assert_allclose(field(n, [b], b, True), field(n, [b], b), rtol=2e-14)
        for z in (0, -1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                field(0, [z], 0.3)
        with self.assertRaisesRegex(ValueError, "outside"):
            field(0, [0.2], 0.1, True)
        with self.assertRaisesRegex(ValueError, "near a zero"):
            field(0, [1.0], math.pi, True)

    def test_rating_boundaries(self):
        self.assertEqual(assess(1j, 1e-6, 1, 1), "PASS")
        self.assertEqual(assess(0j, 1e-6, 1, 1), "WEAK")
        self.assertEqual(assess(0j, 0, 1, 0), "REVIEW")
        self.assertEqual(assess(1j, 1e-5, 1, 1), "REVIEW")
        self.assertEqual(exact_sum(iter([1e30j, 1 + 2j, -1e30j])), 1 + 2j)

    def test_other_initial_kappas_and_exact_magnetic_zeros(self):
        # Independent powers and amplitudes, reusing the reference moment formula.
        grids = synthetic_case()

        def exponents(k):
            return (k + 1, k) if k > 0 else (-k, 1 - k)

        def wave(k, r, ratio):
            g, f = exponents(k)
            envelope = np.exp(-2 * r)
            return RadialWave(k, r, r**g * envelope, ratio * r**f * envelope)

        nonzero, zeros = 0, 0
        for i, xl in ((1, "M1"), (-2, "E1"), (2, "E2"), (-3, "M2"), (3, "M3"), (4, "E4")):
            rank, electric = int(xl[1:]), xl[0] == "E"
            bound = wave(i, grids.bound.r_a0, -0.17)
            finals = tuple(wave(k, grids.continuum[0].r_a0, 0.11) for k in channels(i, xl))
            case = Case(xl, grids.photon_energy_keV, 7.0, bound, finals, synthetic=True)
            result = compute(case)
            gi, fi = exponents(i)
            for p in result.partials:
                with self.subTest(initial=i, transition=xl, final=p.kappa, model=p.model):
                    def integrate(order, degree):
                        return _moment(order, degree, case.beta, case.q, p.model == "SC")

                    gf, ff = exponents(p.kappa)
                    a = 0.11 * integrate(rank - int(electric), gi + ff)
                    b = -0.17 * integrate(rank - int(electric), fi + gf)
                    if electric:
                        c = integrate(rank, gi + gf) - 0.17 * 0.11 * integrate(rank, fi + ff)
                        target = (i - p.kappa) * (a + b) + rank * (b - a + c)
                    else:
                        target = (i + p.kappa) * (a + b)
                    if target == 0:
                        self.assertFalse(electric)
                        self.assertEqual(p.kappa, -i)
                        self.assertEqual(p.coefficients, (0, 0, 0))
                        self.assertEqual(p.amplitude, 0j)
                        self.assertEqual(p.alpha, 0.0)
                        self.assertIsNone(p.relative)
                        self.assertEqual(p.status, "WEAK")
                        zeros += 1
                    else:
                        self.assertLess(abs((p.amplitude - target) / target), 1e-7)
                        nonzero += 1
        self.assertEqual((nonzero, zeros), (54, 2))


class IntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = synthetic_case("E2")
        cls.result = compute(cls.case, samples=1800)

    def test_full_subshell_incoherent_sum(self):
        reference = {"SC": 3.90410087149148e-7, "NP": 3.90410051013491e-7}
        for model, total in self.result.totals.items():
            self.assertTrue(total.complete)
            self.assertEqual(total.status, "PASS")
            self.assertTrue(math.isclose(total.alpha, reference[model], rel_tol=5e-9))
            terms = [self.result.partial(k, model) for k in self.case.allowed]
            self.assertEqual(total.alpha, math.fsum(p.scale * abs(p.amplitude)**2 for p in terms))
            self.assertEqual(total.delta_alpha, math.fsum(p.delta_alpha for p in terms))
            self.assertLess(total.delta_alpha, 2e-6 * total.alpha)

    def test_profile_consistency(self):
        for p in self.result.partials:
            with self.subTest(model=p.model, kappa=p.kappa):
                cols = self.result.profiles[p.kappa]
                r = cols["r_a0"]
                self.assertTrue(np.all(np.diff(r) > 0))
                self.assertLessEqual(len(r), 1800)
                self.assertEqual(r[0], 2e-6)
                self.assertEqual(r[-1], 24.0)
                self.assertIn(self.case.q, r)
                self.assertIn(0.8 * r[-1], r)
                prefix = cols[p.model + "_cumulative_re"] + 1j * cols[p.model + "_cumulative_im"]
                self.assertEqual(prefix[-1], p.amplitude)
                self.assertEqual(prefix[0], p.origin)
                inner = exact_sum(c * v for c, v in zip(p.coefficients, p.inner))
                outer = exact_sum(c * v for c, v in zip(p.coefficients, p.outer))
                np.testing.assert_allclose(prefix[r == self.case.q], inner, rtol=2e-14)
                np.testing.assert_allclose(inner + outer, p.amplitude, rtol=2e-14)
                self.assertTrue(np.all(np.isfinite(list(cols.values()))))

    def test_derivative_is_per_x_with_one_measure_factor(self):
        # Explicit E2, i=-1, k=2. Evaluate at all sampled exterior points.
        c = self.result.profiles[2]
        use = c["r_a0"] > self.case.q
        G, F, g, f = [c[key][use] for key in ("bound_G", "bound_F", "continuum_G", "continuum_F")]
        z = self.case.beta * c["r_a0"][use]
        h1 = spherical_jn(1, z) + 1j * spherical_yn(1, z)
        h2 = spherical_jn(2, z) + 1j * spherical_yn(2, z)
        target = C * ((-5*G*f - F*g) * h1 + 2*(G*g + F*f) * h2)
        for model in ("SC", "NP"):
            actual = c[model+"_integrand_re"] + 1j * c[model+"_integrand_im"]
            np.testing.assert_allclose(actual[use], target, rtol=5e-13, atol=1e-22)

    def test_profile_resolution_does_not_change_integrals(self):
        for samples in (0, 64, 8192):
            result = compute(self.case, samples=samples)
            self.assertEqual(result.partials, self.result.partials)
            self.assertEqual(bool(result.profiles), bool(samples))
            if samples:
                radii = result.profiles[2]["r_a0"]
                self.assertLessEqual(len(radii), samples)
                self.assertIn(self.case.q, radii)
        for samples in (1, 63, 8193, -1, True, 65.0):
            with self.assertRaises(ValueError):
                compute(self.case, samples=samples)

    def test_global_sign_and_quadratic_scaling(self):
        w = self.case.continuum[0]
        changed = RadialWave(w.kappa, w.r_a0, -2*w.G, -2*w.F)
        result = compute(replace(self.case, continuum=(changed,)))
        self.assertEqual(result.case.missing, (-3,))
        for model, total in result.totals.items():
            ref = self.result.partial(w.kappa, model)
            self.assertFalse(total.complete)
            self.assertEqual(total.status, "PARTIAL")
            self.assertAlmostEqual(result.partial(w.kappa, model).amplitude, -2 * ref.amplitude)
            self.assertAlmostEqual(total.alpha / ref.alpha, 4.0)

    def test_short_support_triggers_review(self):
        w = self.case.continuum[0]
        mask = w.r_a0 < 1.0
        short = RadialWave(w.kappa, w.r_a0[mask], w.G[mask], w.F[mask])
        result = compute(replace(self.case, continuum=(short,)), samples=128)
        self.assertEqual(result.profiles[2]["r_a0"][-1], short.r_a0[-1])
        for p in result.partials:
            self.assertGreater(p.sensitivity.tail, 1e-6 * abs(p.amplitude))
            self.assertEqual(p.status, "REVIEW")

    def test_zero_amplitude_is_reportable(self):
        case = synthetic_case("M1")
        def no_small(wave):
            return replace(wave, F=np.zeros_like(wave.F))
        result = compute(replace(case, bound=no_small(case.bound),
                                 continuum=tuple(map(no_small, case.continuum))))
        for p in result.partials:
            self.assertEqual(p.alpha, 0)
            self.assertIsNone(p.condition)
            self.assertIsNone(p.relative)
            self.assertEqual(p.status, "REVIEW")
            self.assertEqual(p.outer[2], 0j)
