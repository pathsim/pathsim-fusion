########################################################################################
##
##                                  TESTS FOR
##                              'power._turbine.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np

from pathsim_fusion.power._turbine import (
    expansion,
    isentropic_efficiency,
    stodola_coefficient,
    stodola_flow,
    stodola_flow_ratio,
)

# CONSTANTS ============================================================================

# specific gas constant of steam [J/(kg K)]
R_STEAM = 461.5

# ARC HP section design pressures (Colliva et al. 2024) [Pa]
P_HP_IN = 250e5
P_HP_OUT = 60e5

# ARC LP section design pressures (Colliva et al. 2024) [Pa]
P_LP_IN = 5e5
P_LP_OUT = 0.0495e5

# TESTS ================================================================================


class TestStodolaFlow(unittest.TestCase):
    """Test 'stodola_coefficient', 'stodola_flow' and 'stodola_flow_ratio'."""

    def test_design_point_round_trip(self):
        """The fitted coefficient returns the design flow at the design point."""
        K_t = stodola_coefficient(300.0, P_HP_IN, P_HP_OUT, 70.0)
        self.assertAlmostEqual(stodola_flow(P_HP_IN, P_HP_OUT, 70.0, K_t), 300.0)
        self.assertAlmostEqual(
            stodola_flow_ratio(
                P_HP_IN, P_HP_OUT, 800.0, 300.0, P_HP_IN, P_HP_OUT, 800.0
            ),
            300.0,
        )

    def test_coefficient_closed_form(self):
        """The coefficient matches the ThermoPower expression by hand."""
        m_n, p_in, p_out, rho = 250.0, 1e7, 2e6, 40.0
        expected = m_n / (np.sqrt(p_in * rho) * np.sqrt(1.0 - 0.2**2))
        self.assertAlmostEqual(stodola_coefficient(m_n, p_in, p_out, rho), expected)

    def test_condensing_section_flow_follows_inlet_pressure(self):
        """With a low back pressure and fixed inlet temperature, flow is linear in p_in."""
        T = 500.0
        K_t = stodola_coefficient(200.0, P_LP_IN, P_LP_OUT, P_LP_IN / (R_STEAM * T))
        p_in = np.array([0.5, 0.75, 1.0]) * P_LP_IN
        m = stodola_flow(p_in, P_LP_OUT, p_in / (R_STEAM * T), K_t)
        np.testing.assert_allclose(m / 200.0, p_in / P_LP_IN, rtol=2e-4)

    def test_no_pressure_drop_no_flow(self):
        """Equal inlet and outlet pressures give zero flow in both forms."""
        self.assertEqual(stodola_flow(1e6, 1e6, 5.0, 1e-3), 0.0)
        self.assertEqual(
            stodola_flow_ratio(1e6, 1e6, 500.0, 10.0, 2e6, 1e6, 500.0), 0.0
        )

    def test_ratio_form_equals_cone_law_for_ideal_gas(self):
        """For rho = p / (R T) Flügel's form and the cone law agree off design."""
        m_n, T_n = 300.0, 820.0
        K_t = stodola_coefficient(m_n, P_HP_IN, P_HP_OUT, P_HP_IN / (R_STEAM * T_n))

        p_in = np.array([120e5, 180e5, 250e5])
        p_out = np.array([40e5, 50e5, 60e5])
        T_in = np.array([780.0, 800.0, 830.0])
        m_cone = stodola_flow(p_in, p_out, p_in / (R_STEAM * T_in), K_t)
        m_ratio = stodola_flow_ratio(p_in, p_out, T_in, m_n, P_HP_IN, P_HP_OUT, T_n)
        np.testing.assert_allclose(m_ratio, m_cone, rtol=1e-12)

    def test_hotter_inlet_passes_less_flow(self):
        """At fixed pressures the flow scales with 1 / sqrt(T_in)."""
        m_cold = stodola_flow_ratio(
            P_HP_IN, P_HP_OUT, 700.0, 300.0, P_HP_IN, P_HP_OUT, 700.0
        )
        m_hot = stodola_flow_ratio(
            P_HP_IN, P_HP_OUT, 2800.0, 300.0, P_HP_IN, P_HP_OUT, 700.0
        )
        self.assertAlmostEqual(m_hot / m_cold, 0.5)

    def test_partial_arc_scales_flow(self):
        """The admission fraction scales the flow linearly."""
        K_t = 2e-3
        full = stodola_flow(P_HP_IN, P_HP_OUT, 70.0, K_t)
        self.assertAlmostEqual(
            stodola_flow(P_HP_IN, P_HP_OUT, 70.0, K_t, theta=0.6), 0.6 * full
        )

    def test_invalid_pressures(self):
        """Non-positive, NaN or reversed pressures are rejected in both forms."""
        cases = [
            (0.0, 1e5),
            (-1e6, 1e5),
            (float("nan"), 1e5),
            (1e6, 0.0),
            (1e6, float("nan")),
            (1e6, 2e6),
            (np.array([1e6, 1e6]), np.array([5e5, 2e6])),
        ]
        for p_in, p_out in cases:
            with self.subTest(p_in=p_in, p_out=p_out):
                with self.assertRaises(ValueError):
                    stodola_flow(p_in, p_out, 5.0, 1e-3)
                with self.assertRaises(ValueError):
                    stodola_flow_ratio(p_in, p_out, 500.0, 10.0, 2e6, 1e6, 500.0)

    def test_invalid_state_and_design_point(self):
        """Non-positive densities, temperatures, flows and design points are rejected."""
        cases = [
            lambda: stodola_flow(2e6, 1e6, 0.0, 1e-3),
            lambda: stodola_flow(2e6, 1e6, float("nan"), 1e-3),
            lambda: stodola_flow_ratio(2e6, 1e6, 0.0, 10.0, 2e6, 1e6, 500.0),
            lambda: stodola_flow_ratio(2e6, 1e6, 500.0, 10.0, 2e6, 1e6, 0.0),
            lambda: stodola_flow_ratio(2e6, 1e6, 500.0, 10.0, 2e6, 2e6, 500.0),
            lambda: stodola_coefficient(0.0, 2e6, 1e6, 5.0),
            lambda: stodola_coefficient(float("nan"), 2e6, 1e6, 5.0),
            lambda: stodola_coefficient(10.0, 2e6, 1e6, 0.0),
            lambda: stodola_coefficient(10.0, 2e6, 2e6, 5.0),
            lambda: stodola_coefficient(10.0, 1e6, 2e6, 5.0),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()

    def test_invalid_coefficient_and_admission(self):
        """A non-positive coefficient or an admission outside [0, 1] is rejected."""
        cases = [
            {"K_t": 0.0},
            {"K_t": -1e-3},
            {"K_t": float("nan")},
            {"theta": -0.5},
            {"theta": 1.5},
            {"theta": float("nan")},
        ]
        for kwargs in cases:
            args = {"K_t": 1e-3, **kwargs}
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                stodola_flow(2e6, 1e6, 5.0, **args)


class TestIsentropicEfficiency(unittest.TestCase):
    """Test 'isentropic_efficiency', the part-load efficiency curve."""

    def test_default_curve(self):
        """The ThermoSysPro defaults give 0.80 at full flow and a peak near q = 0.97."""
        self.assertAlmostEqual(isentropic_efficiency(1.0), 0.7999)

        q_peak = -2.6944 / (2 * -1.3889)
        self.assertAlmostEqual(q_peak, 0.97, places=2)
        q = np.linspace(0.6, 1.2, 601)
        self.assertAlmostEqual(q[np.argmax(isentropic_efficiency(q))], q_peak, places=2)

    def test_floor(self):
        """At low flow the efficiency is held at the floor."""
        np.testing.assert_allclose(isentropic_efficiency([0.0, 0.1]), [0.35, 0.35])
        self.assertAlmostEqual(isentropic_efficiency(0.0, eta_min=0.1), 0.1)

    def test_custom_coefficients(self):
        """Custom coefficients evaluate the quadratic term by term."""
        eta = isentropic_efficiency(0.5, a=-0.4, b=0.6, c=0.6, eta_min=0.0)
        self.assertAlmostEqual(eta, -0.4 * 0.25 + 0.6 * 0.5 + 0.6)

    def test_invalid_flow(self):
        """Negative or NaN relative flow is rejected."""
        for q in [-0.1, float("nan"), [0.5, -0.1]]:
            with self.subTest(q=q), self.assertRaises(ValueError):
                isentropic_efficiency(q)


class TestExpansion(unittest.TestCase):
    """Test 'expansion', the outlet enthalpy and shaft power of a stage group."""

    def test_hand_values(self):
        """Outlet enthalpy and power match the ThermoPower relations by hand."""
        h_out, P_m = expansion(300.0, 3.3e6, 2.9e6, 0.874, eta_mech=0.98)
        self.assertAlmostEqual(h_out, 3.3e6 - 0.874 * 0.4e6)
        self.assertAlmostEqual(P_m, 0.98 * 300.0 * 0.874 * 0.4e6)

    def test_limits(self):
        """An ideal stage expands to h_is; a zero-efficiency stage does no work."""
        h_out, P_m = expansion(10.0, 3e6, 2.5e6, 1.0, eta_mech=1.0)
        self.assertAlmostEqual(h_out, 2.5e6)
        self.assertAlmostEqual(P_m, 10.0 * 0.5e6)

        h_out, P_m = expansion(10.0, 3e6, 2.5e6, 0.0)
        self.assertAlmostEqual(h_out, 3e6)
        self.assertEqual(P_m, 0.0)

    def test_default_mechanical_efficiency(self):
        """The default mechanical efficiency is the ThermoPower 0.98."""
        _, P_m = expansion(1.0, 1e6, 0.0, 1.0)
        self.assertAlmostEqual(P_m, 0.98e6)

    def test_arrays(self):
        """Arrays of flows and efficiencies broadcast."""
        h_out, P_m = expansion(
            np.array([1.0, 2.0]), 1e6, 0.5e6, np.array([0.8, 0.9]), 1.0
        )
        np.testing.assert_allclose(h_out, [0.6e6, 0.55e6])
        np.testing.assert_allclose(P_m, [0.4e6, 0.9e6])

    def test_invalid(self):
        """An isentropic enthalpy above the inlet or efficiencies outside [0, 1] are rejected."""
        cases = [
            {"h_is": 1.1e6},
            {"h_is": float("nan")},
            {"eta_is": -0.1},
            {"eta_is": 1.1},
            {"eta_is": float("nan")},
            {"eta_mech": 1.1},
            {"eta_mech": float("nan")},
        ]
        for kwargs in cases:
            args = {"m": 1.0, "h_in": 1e6, "h_is": 0.5e6, "eta_is": 0.9, **kwargs}
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                expansion(**args)


if __name__ == "__main__":
    unittest.main()
