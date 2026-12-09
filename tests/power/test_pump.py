########################################################################################
##
##                                  TESTS FOR
##                               'power._pump.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from scipy.constants import g as G
from scipy.integrate import solve_ivp

from pathsim_fusion.power._pump import (
    coastdown_speed,
    pump_head,
    rotor_acceleration,
    shaft_power,
)

# CONSTANTS ============================================================================

# MSRE prototype fuel pump rated point: 15 m at 272 m³/h and 1150 rpm (Robb 2016)
Q_MSRE = 272.0 / 3600.0
H_MSRE = 15.0
OMEGA_MSRE = 1150.0 * 2.0 * np.pi / 60.0

# FLiBe density [kg/m³]
RHO_FLIBE = 1940.0

# TESTS ================================================================================


class TestPumpHead(unittest.TestCase):
    """Test 'pump_head', the characteristic curve with the affinity laws."""

    def test_nominal_curve(self):
        """At nominal speed the head is the curve h_0 - r Q^n."""
        H = pump_head(np.array([0.0, 0.05, 0.1]), 1.0, h_0=20.0, r=800.0)
        np.testing.assert_allclose(H, [20.0, 18.0, 12.0])
        self.assertAlmostEqual(pump_head(0.04, 1.0, h_0=20.0, r=1e3, n=1.5), 20.0 - 8.0)

    def test_affinity_laws(self):
        """The rated point moves to (s Q, s^2 H) at relative speed s (Robb 2016, eq. 11)."""
        for n in [1.5, 2.0, 2.5]:
            r = (20.0 - H_MSRE) / Q_MSRE**n
            for s in [0.3, 0.7, 1.4]:
                with self.subTest(n=n, s=s):
                    H = pump_head(s * Q_MSRE, s, h_0=20.0, r=r, n=n)
                    self.assertAlmostEqual(H, s**2 * H_MSRE)

    def test_stopped_pump(self):
        """A stopped pump has no shutoff head and resists flow for n = 2."""
        self.assertEqual(pump_head(0.0, 0.0, h_0=20.0, r=800.0), 0.0)
        self.assertAlmostEqual(pump_head(0.05, 0.0, h_0=20.0, r=800.0), -2.0)
        self.assertEqual(pump_head(0.05, 0.0, h_0=20.0, r=800.0, n=1.5), 0.0)

    def test_invalid(self):
        """Negative flow or speed, bad curve parameters, and a stop with n > 2 are rejected."""
        cases = [
            {"Q": -0.1},
            {"Q": float("nan")},
            {"omega_rel": -0.1},
            {"omega_rel": np.array([1.0, -1.0])},
            {"h_0": 0.0},
            {"h_0": float("nan")},
            {"r": -1.0},
            {"n": 0.0},
            {"n": 2.5, "omega_rel": 0.0},
        ]
        for kwargs in cases:
            args = {"Q": 0.05, "omega_rel": 1.0, "h_0": 20.0, "r": 800.0, **kwargs}
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                pump_head(**args)


class TestShaftPower(unittest.TestCase):
    """Test 'shaft_power', hydraulic power over efficiency."""

    def test_hand_value(self):
        """The MSRE rated point in FLiBe needs rho g H Q / eta."""
        W = shaft_power(Q_MSRE, H_MSRE, RHO_FLIBE, eta=0.7)
        self.assertAlmostEqual(W, RHO_FLIBE * 9.80665 * H_MSRE * Q_MSRE / 0.7)

    def test_default_efficiency(self):
        """The default efficiency is the Modelica 0.8."""
        self.assertAlmostEqual(shaft_power(1.0, 1.0, 1.0), G / 0.8)

    def test_invalid(self):
        """Non-positive density and efficiencies outside (0, 1] are rejected."""
        for kwargs in [{"rho": 0.0}, {"rho": float("nan")}, {"eta": 0.0}, {"eta": 1.1}]:
            args = {"Q": 0.1, "H": 10.0, "rho": 1000.0, "eta": 0.8, **kwargs}
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                shaft_power(**args)


class TestRotor(unittest.TestCase):
    """Test 'rotor_acceleration' and 'coastdown_speed'."""

    def test_torque_balance(self):
        """Each torque enters with its sign; a balanced rotor does not accelerate."""
        self.assertAlmostEqual(
            rotor_acceleration(100.0, 50.0, 2000.0, 2.0, T_f=10.0), 10.0
        )
        self.assertAlmostEqual(rotor_acceleration(100.0, 20.0, 2000.0, 2.0), 0.0)
        self.assertAlmostEqual(rotor_acceleration(100.0, 0.0, 2000.0, 0.5), -40.0)

    def test_coastdown_closed_form(self):
        """Half speed at t_half = I omega_0^2 / W_0, a third at 2 t_half."""
        omega_0, W_0, I = 120.0, 1.2e4, 0.5
        t_half = I * omega_0**2 / W_0
        np.testing.assert_allclose(
            coastdown_speed(np.array([0.0, t_half, 2 * t_half]), omega_0, W_0, I),
            [omega_0, omega_0 / 2, omega_0 / 3],
        )

    def test_coastdown_matches_pump_in_loop(self):
        """A tripped MSRE-like pump on a quadratic loop follows the closed form."""
        h_0 = 20.0
        r = (h_0 - H_MSRE) / Q_MSRE**2
        k = H_MSRE / Q_MSRE**2
        I, eta = 0.5, 0.7

        def loop(omega):
            # operating point of the curve on the loop resistance H = k Q^2
            omega_rel = omega / OMEGA_MSRE
            Q = omega_rel * np.sqrt(h_0 / (r + k))
            H = pump_head(Q, omega_rel, h_0, r)
            return shaft_power(Q, H, RHO_FLIBE, eta)

        def rhs(t, y):
            return [rotor_acceleration(y[0], 0.0, loop(y[0]), I)]

        W_0 = loop(OMEGA_MSRE)
        self.assertAlmostEqual(W_0, shaft_power(Q_MSRE, H_MSRE, RHO_FLIBE, eta))

        t = np.linspace(0.0, 10.0, 21)
        sol = solve_ivp(rhs, (0.0, 10.0), [OMEGA_MSRE], t_eval=t, rtol=1e-10, atol=1e-8)
        np.testing.assert_allclose(
            sol.y[0], coastdown_speed(t, OMEGA_MSRE, W_0, I), rtol=1e-7
        )

    def test_invalid(self):
        """Non-positive speeds, powers, inertias and negative times are rejected."""
        cases = [
            lambda: rotor_acceleration(0.0, 1.0, 1.0, 1.0),
            lambda: rotor_acceleration(float("nan"), 1.0, 1.0, 1.0),
            lambda: rotor_acceleration(1.0, 1.0, 1.0, 0.0),
            lambda: coastdown_speed(-1.0, 1.0, 1.0, 1.0),
            lambda: coastdown_speed(1.0, 0.0, 1.0, 1.0),
            lambda: coastdown_speed(1.0, 1.0, 0.0, 1.0),
            lambda: coastdown_speed(1.0, 1.0, 1.0, float("nan")),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


if __name__ == "__main__":
    unittest.main()
