########################################################################################
##
##                                  TESTS FOR
##                                 'utils.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np

from pathsim_fusion.utils import kremser_factor, wall_flux

# TESTS ================================================================================

K, P, DELTA = 2e-3, 3e-8, 1e-3  # film coefficient, wall permeability, wall thickness


class TestWallFlux(unittest.TestCase):
    """Flux through the liquid film and the wall into vacuum."""

    def test_henry_series_resistance(self):
        """The film flux equals the wall flux at the interface, k (c - c_i) = P / delta sqrt(c_i / K_H)."""
        k_h = 5e-4
        c = np.array([1e-6, 1e-3, 0.5, 10.0])
        flux, _ = wall_flux(c, K, P, DELTA, "henry", k_h)
        c_i = c - flux / K
        np.testing.assert_allclose(flux, P / DELTA * np.sqrt(c_i / k_h), rtol=1e-9)

    def test_sieverts_series_resistance(self):
        """The film flux equals the wall flux at the interface, k (c - c_i) = P / delta c_i / K_S."""
        k_s = 5e-4
        c = np.array([1e-6, 1e-3, 0.5, 10.0])
        flux, _ = wall_flux(c, K, P, DELTA, "sieverts", k_s)
        c_i = c - flux / K
        np.testing.assert_allclose(flux, P / DELTA * c_i / k_s, rtol=1e-12)

    def test_henry_dilute_limit(self):
        """Far below the crossover the film limits, J -> k c, without cancellation."""
        c = np.array([1e-30, 1e-20])
        flux, derivative = wall_flux(c, K, P, DELTA, "henry", 5e-4)
        np.testing.assert_allclose(flux, K * c, rtol=1e-12)
        np.testing.assert_allclose(derivative, K, rtol=1e-12)

    def test_derivative(self):
        """The derivative matches central differences for both laws."""
        c = np.array([1e-4, 0.1, 3.0])
        h = 1e-6 * c
        for law in ("henry", "sieverts"):
            with self.subTest(law=law):
                _, derivative = wall_flux(c, K, P, DELTA, law, 5e-4)
                upper, _ = wall_flux(c + h, K, P, DELTA, law, 5e-4)
                lower, _ = wall_flux(c - h, K, P, DELTA, law, 5e-4)
                np.testing.assert_allclose(
                    derivative, (upper - lower) / (2 * h), rtol=1e-7
                )

    def test_impermeable_wall(self):
        """A wall without permeability carries no flux, also at zero concentration."""
        c = np.array([0.0, 1.0])
        for law in ("henry", "sieverts"):
            with self.subTest(law=law):
                flux, derivative = wall_flux(c, K, 0.0, DELTA, law, 5e-4)
                np.testing.assert_array_equal(flux, 0.0)
                np.testing.assert_array_equal(derivative, 0.0)


class TestKremserFactor(unittest.TestCase):
    """Decontamination factor of a countercurrent column."""

    def test_closed_form(self):
        """The factor is (A^(N+1) - 1) / (A - 1) away from A = 1."""
        for a, n in ((0.5, 10), (1.7, 25), (3.0, 4)):
            with self.subTest(a=a, n=n):
                self.assertAlmostEqual(
                    kremser_factor(a, n) / ((a ** (n + 1) - 1) / (a - 1)),
                    1.0,
                    places=12,
                )

    def test_unit_absorption_factor(self):
        """At A = 1 every stage adds one, DF = N + 1."""
        self.assertEqual(kremser_factor(1.0, 30), 31.0)

    def test_no_stages(self):
        """Without stages nothing is removed."""
        self.assertEqual(kremser_factor(2.0, 0), 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
