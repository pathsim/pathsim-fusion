########################################################################################
##
##                                  TESTS FOR
##                                 'utils.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np

from pathsim_fusion.utils import kremser_factor, surface_wall_flux, wall_flux

# TESTS ================================================================================

K, P, DELTA = 2e-3, 3e-8, 1e-3  # film coefficient, wall permeability, wall thickness


class TestWallFlux(unittest.TestCase):
    """Flux through the liquid film and the wall into vacuum."""

    def test_henry_series_resistance(self):
        """The film flux equals the wall flux at the interface, k (c - c_i) = P / delta sqrt(c_i / K_H)."""
        k_h = 5e-4
        c = np.array([1e-6, 1e-3, 0.5, 10.0])
        flux, _, _ = wall_flux(c, K, P, DELTA, "henry", k_h)
        c_i = c - flux / K
        np.testing.assert_allclose(flux, P / DELTA * np.sqrt(c_i / k_h), rtol=1e-9)

    def test_sieverts_series_resistance(self):
        """The film flux equals the wall flux at the interface, k (c - c_i) = P / delta c_i / K_S."""
        k_s = 5e-4
        c = np.array([1e-6, 1e-3, 0.5, 10.0])
        flux, _, _ = wall_flux(c, K, P, DELTA, "sieverts", k_s)
        c_i = c - flux / K
        np.testing.assert_allclose(flux, P / DELTA * c_i / k_s, rtol=1e-12)

    def test_henry_dilute_limit(self):
        """Far below the crossover the film limits, J -> k c, without cancellation."""
        c = np.array([1e-30, 1e-20])
        flux, derivative, _ = wall_flux(c, K, P, DELTA, "henry", 5e-4)
        np.testing.assert_allclose(flux, K * c, rtol=1e-12)
        np.testing.assert_allclose(derivative, K, rtol=1e-12)

    def test_derivative(self):
        """The derivative matches central differences for both laws."""
        c = np.array([1e-4, 0.1, 3.0])
        h = 1e-6 * c
        for law in ("henry", "sieverts"):
            with self.subTest(law=law):
                _, derivative, _ = wall_flux(c, K, P, DELTA, law, 5e-4)
                upper, _, _ = wall_flux(c + h, K, P, DELTA, law, 5e-4)
                lower, _, _ = wall_flux(c - h, K, P, DELTA, law, 5e-4)
                np.testing.assert_allclose(
                    derivative, (upper - lower) / (2 * h), rtol=1e-7
                )

    def test_impermeable_wall(self):
        """A wall without permeability carries no flux, also at zero concentration."""
        c = np.array([0.0, 1.0])
        for law in ("henry", "sieverts"):
            with self.subTest(law=law):
                flux, derivative, _ = wall_flux(c, K, 0.0, DELTA, law, 5e-4)
                np.testing.assert_array_equal(flux, 0.0)
                np.testing.assert_array_equal(derivative, 0.0)

    def test_back_pressure_series_resistance(self):
        """Against a gas at p, film and wall carry the same flux, k (c - c_i) = beta (sqrt(p_i) - sqrt(p))."""
        beta = P / DELTA
        c = np.array([1e-3, 0.5, 10.0])
        for law, solubility, exponent in (("henry", 5e-4, 2), ("sieverts", 5e-4, 1)):
            for p in (1e-2, 3.0, 1e3):
                with self.subTest(law=law, p=p):
                    flux, _, _ = wall_flux(c, K, P, DELTA, law, solubility, p)
                    s_i = flux / beta + np.sqrt(p)
                    c_i = solubility * s_i**exponent
                    np.testing.assert_allclose(
                        K * (c - c_i), flux, rtol=1e-9, atol=1e-18
                    )

    def test_back_pressure_equilibrium(self):
        """No flux when the liquid is in equilibrium with the gas behind the wall."""
        p = 40.0
        for law, solubility, c_eq in (
            ("henry", 5e-4, 5e-4 * 40.0),
            ("sieverts", 5e-4, 5e-4 * np.sqrt(40.0)),
        ):
            with self.subTest(law=law):
                flux, _, _ = wall_flux(
                    np.array([c_eq]), K, P, DELTA, law, solubility, p
                )
                self.assertAlmostEqual(flux[0] / (K * c_eq), 0.0, places=12)

    def test_pressure_derivative(self):
        """The derivative wrt the back pressure matches central differences."""
        c = np.array([1e-3, 0.5, 10.0])
        p, h = 3.0, 1e-4
        for law in ("henry", "sieverts"):
            with self.subTest(law=law):
                _, _, derivative = wall_flux(c, K, P, DELTA, law, 5e-4, p)
                upper, _, _ = wall_flux(c, K, P, DELTA, law, 5e-4, p + h)
                lower, _, _ = wall_flux(c, K, P, DELTA, law, 5e-4, p - h)
                np.testing.assert_allclose(
                    derivative, (upper - lower) / (2 * h), rtol=1e-6
                )


class TestSurfaceWallFlux(unittest.TestCase):
    """Flux from a gas through a wall with surface dissociation and recombination."""

    ARGS = (1e-10, 2e-3, 0.5, 1e-9, 1.0)  # permeability, thickness, K_S, k_r, PRF

    def test_limits(self):
        """Surface-limited k_r K_S^2 p / 2 at low and diffusion-limited P sqrt(p) / dx at high pressure."""
        permeability, thickness, k_s, k_r, _ = self.ARGS
        low, _ = surface_wall_flux(1e-12, *self.ARGS)
        high, _ = surface_wall_flux(1e20, *self.ARGS)
        self.assertAlmostEqual(low / (k_r * k_s**2 * 1e-12 / 2), 1.0, places=4)
        self.assertAlmostEqual(
            high / (permeability * np.sqrt(1e20) / thickness), 1.0, places=3
        )

    def test_derivative(self):
        """The derivative matches central differences."""
        for p in (1e-3, 1.0, 1e4):
            with self.subTest(p=p):
                _, derivative = surface_wall_flux(p, *self.ARGS)
                h = 1e-6 * p
                upper, _ = surface_wall_flux(p + h, *self.ARGS)
                lower, _ = surface_wall_flux(p - h, *self.ARGS)
                self.assertAlmostEqual(
                    derivative / ((upper - lower) / (2 * h)), 1.0, places=6
                )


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

    def test_theoretical_plates(self):
        """Eq. 2 of Perevezentsev et al. (2009) recovers N from the column ends.

        N = ln(dY_B / dY_T) / ln(alpha / lambda), with dY = Y - X / alpha, a
        clean liquid feed (X_T = 0), the mass balance G (Y_B - Y_T) = L X_B of
        their Eq. 3 and DF = Y_B / Y_T.
        """
        for alpha, ratio, n in ((1.1, 0.85, 20), (5.0, 2.0, 25), (1.07, 1.2, 40)):
            with self.subTest(alpha=alpha, ratio=ratio, n=n):
                y_b = 1.0
                y_t = y_b / kremser_factor(alpha / ratio, n)
                x_b = ratio * (y_b - y_t)
                plates = np.log((y_b - x_b / alpha) / y_t) / np.log(alpha / ratio)
                self.assertAlmostEqual(plates, n, places=6)


if __name__ == "__main__":
    unittest.main(verbosity=2)
