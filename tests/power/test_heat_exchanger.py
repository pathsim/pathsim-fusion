########################################################################################
##
##                                  TESTS FOR
##                           'power._heat_exchanger.py'
##
########################################################################################

# IMPORTS ==============================================================================

import math
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from pathsim_fusion.power._heat_exchanger import (
    counterflow_duty,
    duty_rate,
    effectiveness_counterflow,
    log_mean_temperature_difference,
    ntu_counterflow,
    overall_conductance,
    wall_time_constant,
)

# CONSTANTS ============================================================================

# ARC intermediate heat exchanger, one of three loops (Colliva 2025, Table 3.18)
T_H_IN, T_H_OUT = 908.15, 800.15
T_C_IN, T_C_OUT = 593.15, 853.15
M_FLIBE = 815.0
Q_LOOP = 210e6

# FLiBe heat capacity [J/(kg K)]
CP_FLIBE = 2386.0

# TESTS ================================================================================


def _eps_reference(NTU, d):
    """Counterflow effectiveness written without cancellation, d = 1 - C_r."""
    a = -math.expm1(-d * NTU)
    return a / (d + (1.0 - d) * a)


class TestEffectiveness(unittest.TestCase):
    """Test 'effectiveness_counterflow' and its inverse 'ntu_counterflow'."""

    def test_textbook_values(self):
        """Hand values of the counterflow formula and its limits."""
        e = math.exp(-0.5 * 2.0)
        self.assertAlmostEqual(
            effectiveness_counterflow(2.0, 0.5), (1 - e) / (1 - 0.5 * e)
        )
        self.assertAlmostEqual(effectiveness_counterflow(2.0, 0.0), 1 - math.exp(-2.0))
        np.testing.assert_allclose(
            effectiveness_counterflow([0.0, 1.0, 4.0], 1.0), [0.0, 0.5, 0.8]
        )
        self.assertAlmostEqual(effectiveness_counterflow(1e3, 0.7), 1.0)

    def test_continuous_at_balanced_streams(self):
        """Approaching C_r = 1 gives the balanced limit NTU / (1 + NTU)."""
        for d in [1e-8, 1e-10, 1e-12]:
            with self.subTest(d=d):
                self.assertAlmostEqual(effectiveness_counterflow(2.0, 1 - d), 2.0 / 3.0)

    def test_round_trip(self):
        """The NTU of an effectiveness gives that effectiveness back, arrays included."""
        NTU = np.array([0.01, 0.5, 2.0, 8.0])
        for C_r in [0.0, 0.3, 0.9, 1.0]:
            with self.subTest(C_r=C_r):
                eps = effectiveness_counterflow(NTU, C_r)
                np.testing.assert_allclose(ntu_counterflow(eps, C_r), NTU, rtol=1e-10)

    def test_invalid(self):
        """Negative NTU, C_r outside [0, 1] and eps outside [0, 1) are rejected."""
        cases = [
            lambda: effectiveness_counterflow(-0.1, 0.5),
            lambda: effectiveness_counterflow(float("nan"), 0.5),
            lambda: effectiveness_counterflow(1.0, -0.1),
            lambda: effectiveness_counterflow(1.0, 1.1),
            lambda: ntu_counterflow(1.0, 0.5),
            lambda: ntu_counterflow(-0.1, 0.5),
            lambda: ntu_counterflow(0.5, 1.1),
            lambda: ntu_counterflow(float("nan"), 0.5),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


class TestEffectivenessPrecision(unittest.TestCase):
    """Test the precision of the effectiveness at small NTU and near-balanced streams."""

    def test_small_ntu_near_balanced(self):
        """No cancellation error for tiny NTU or C_r just below 1."""
        for d in [0.5, 1e-5, 1e-8, 1.5e-9]:
            for NTU in [1e-6, 0.3, 2.0]:
                with self.subTest(d=d, NTU=NTU):
                    eps = float(effectiveness_counterflow(NTU, 1.0 - d))
                    self.assertAlmostEqual(eps / _eps_reference(NTU, d), 1.0, places=9)

    def test_round_trip_near_balanced(self):
        """The NTU round trip keeps its precision just below C_r = 1."""
        for d in [2e-9, 1e-6]:
            with self.subTest(d=d):
                eps = effectiveness_counterflow(2.0, 1.0 - d)
                self.assertAlmostEqual(
                    float(ntu_counterflow(eps, 1.0 - d)), 2.0, places=10
                )


class TestDuty(unittest.TestCase):
    """Test 'counterflow_duty', 'overall_conductance' and the LMTD."""

    def test_arc_design_point(self):
        """UA sized by the LMTD returns the ARC loop duty and both outlets."""
        C_h = M_FLIBE * CP_FLIBE
        C_c = Q_LOOP / (T_C_OUT - T_C_IN)

        # the FLiBe side closes the energy balance with this heat capacity
        self.assertAlmostEqual(C_h * (T_H_IN - T_H_OUT) / Q_LOOP, 1.0, places=3)

        dT_lm = log_mean_temperature_difference(T_H_IN - T_C_OUT, T_H_OUT - T_C_IN)
        Q, T_h_out, T_c_out = counterflow_duty(T_H_IN, T_C_IN, C_h, C_c, Q_LOOP / dT_lm)
        self.assertAlmostEqual(Q / Q_LOOP, 1.0, places=4)
        self.assertAlmostEqual(T_h_out, T_H_OUT, places=1)
        self.assertAlmostEqual(T_c_out, T_C_OUT, places=2)

    def test_matches_lmtd(self):
        """The effectiveness-NTU duty equals UA times the LMTD of its own outlets."""
        for C_h, C_c in [(2e3, 1e3), (1e3, 2e3), (1.5e3, 1.5e3 * (1 + 1e-4))]:
            with self.subTest(C_h=C_h, C_c=C_c):
                UA = 2.5e3
                Q, T_h_out, T_c_out = counterflow_duty(500.0, 300.0, C_h, C_c, UA)
                dT_lm = log_mean_temperature_difference(
                    500.0 - T_c_out, T_h_out - 300.0
                )
                self.assertAlmostEqual(Q / (UA * dT_lm), 1.0, places=6)

    def test_energy_balance_and_limits(self):
        """Both streams carry the duty; no conductance gives no duty; reversed inlets."""
        Q, T_h_out, T_c_out = counterflow_duty(500.0, 300.0, 2e3, 1e3, 1e3)
        self.assertAlmostEqual(2e3 * (500.0 - T_h_out), Q)
        self.assertAlmostEqual(1e3 * (T_c_out - 300.0), Q)

        Q, T_h_out, T_c_out = counterflow_duty(500.0, 300.0, 2e3, 1e3, 0.0)
        self.assertEqual((Q, T_h_out, T_c_out), (0.0, 500.0, 300.0))

        Q, _, _ = counterflow_duty(300.0, 500.0, 2e3, 1e3, 1e3)
        self.assertLess(Q, 0.0)

    def test_overall_conductance(self):
        """Resistances add in series, including a double-wall gap."""
        self.assertAlmostEqual(overall_conductance(2e3, 2e3), 1e3)
        UA = overall_conductance(1e4, 4e3, R_wall=1e-4, R_gap=2e-4)
        self.assertAlmostEqual(UA, 1.0 / (1e-4 + 1e-4 + 2e-4 + 2.5e-4))

    def test_lmtd(self):
        """Hand value and the equal-ends limit, approached continuously."""
        self.assertAlmostEqual(
            log_mean_temperature_difference(207.0, 55.0), 152.0 / math.log(207.0 / 55.0)
        )
        self.assertAlmostEqual(log_mean_temperature_difference(40.0, 40.0), 40.0)

        # near equal ends the LMTD is the arithmetic mean to second order
        dT_b = 40.0 * (1 + 1e-8)
        self.assertAlmostEqual(
            log_mean_temperature_difference(40.0, dT_b), (40.0 + dT_b) / 2, places=11
        )

    def test_invalid(self):
        """Non-positive capacity rates, conductances and end differences are rejected."""
        cases = [
            lambda: counterflow_duty(500.0, 300.0, 0.0, 1e3, 1e3),
            lambda: counterflow_duty(500.0, 300.0, 1e3, -1.0, 1e3),
            lambda: counterflow_duty(500.0, 300.0, 1e3, 1e3, -1.0),
            lambda: overall_conductance(0.0, 1e3),
            lambda: overall_conductance(1e3, float("nan")),
            lambda: overall_conductance(1e3, 1e3, R_wall=-1e-4),
            lambda: overall_conductance(1e3, 1e3, R_gap=-1e-4),
            lambda: log_mean_temperature_difference(0.0, 10.0),
            lambda: log_mean_temperature_difference(10.0, -1.0),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


class TestWallLag(unittest.TestCase):
    """Test 'wall_time_constant' and 'duty_rate'."""

    def test_wall_time_constant(self):
        """The wall node between fixed fluid temperatures relaxes with M c / (hA_h + hA_c)."""
        M_w, c_w, hA_h, hA_c = 2e3, 450.0, 3e4, 1e4
        tau = wall_time_constant(M_w, c_w, hA_h, hA_c)
        self.assertAlmostEqual(tau, M_w * c_w / (hA_h + hA_c))

        def rhs(t, T):
            return [(hA_h * (600.0 - T[0]) - hA_c * (T[0] - 400.0)) / (M_w * c_w)]

        T_inf = (hA_h * 600.0 + hA_c * 400.0) / (hA_h + hA_c)
        sol = solve_ivp(rhs, (0.0, tau), [400.0], rtol=1e-10, atol=1e-10)
        self.assertAlmostEqual(
            (sol.y[0, -1] - T_inf) / (400.0 - T_inf), math.exp(-1.0), places=7
        )

    def test_duty_rate(self):
        """The lagged duty approaches the quasi-static duty at 1 / tau_w."""
        self.assertAlmostEqual(duty_rate(1e6, 3e6, 20.0), 1e5)
        np.testing.assert_allclose(
            duty_rate(np.array([1.0, 3.0]), 2.0, 2.0), [0.5, -0.5]
        )

    def test_invalid(self):
        """Non-positive wall properties and time constants are rejected."""
        cases = [
            lambda: wall_time_constant(0.0, 450.0, 1.0, 1.0),
            lambda: wall_time_constant(1.0, 0.0, 1.0, 1.0),
            lambda: wall_time_constant(1.0, 450.0, 0.0, 1.0),
            lambda: wall_time_constant(1.0, 450.0, 1.0, float("nan")),
            lambda: duty_rate(0.0, 1.0, 0.0),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


if __name__ == "__main__":
    unittest.main()
