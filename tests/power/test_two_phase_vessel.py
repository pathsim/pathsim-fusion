########################################################################################
##
##                                  TESTS FOR
##                         'power._two_phase_vessel.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from scipy.integrate import solve_ivp

from pathsim_fusion.power._two_phase_vessel import (
    saturation,
    vessel_mass_energy,
    vessel_pressure_level,
    vessel_rates,
)
from pathsim_fusion.properties._water import T_sat, props_pT

# CONSTANTS ============================================================================

# EU-DEMO deaerator pressure and a two-tank volume scale (Szogradi 2021: 3.5 bar,
# 418 m³ tanks)
P_DEA = 3.5e5
V_DEA = 418.0

# TESTS ================================================================================


class TestVesselState(unittest.TestCase):
    """Test 'vessel_mass_energy' and its inverse 'vessel_pressure_level'."""

    def test_round_trip(self):
        """Pressure and level come back from mass and energy, with and without metal."""
        for p in [5e3, P_DEA, 60e5, 150e5]:
            for fill in [1e-3, 0.3, 0.97]:
                for C_m in [0.0, 5e6]:
                    with self.subTest(p=p, fill=fill, C_m=C_m):
                        M, E = vessel_mass_energy(p, fill * V_DEA, V_DEA, C_m)
                        p_r, V_l = vessel_pressure_level(M, E, V_DEA, C_m)
                        self.assertAlmostEqual(p_r / p, 1.0, places=9)
                        self.assertAlmostEqual(V_l / (fill * V_DEA), 1.0, places=8)

    def test_mass_and_energy_by_hand(self):
        """Mass and energy add the phases and the metal at the saturation temperature."""
        T_s, rho_l, rho_v, h_l, h_v = saturation(P_DEA)
        M, E = vessel_mass_energy(P_DEA, 100.0, V_DEA, C_m=2e6)
        self.assertAlmostEqual(M, rho_l * 100.0 + rho_v * 318.0)
        E_ref = rho_l * 100.0 * h_l + rho_v * 318.0 * h_v - P_DEA * V_DEA + 2e6 * T_s
        self.assertAlmostEqual(E / E_ref, 1.0, places=12)

    def test_saturation(self):
        """Saturation properties match the IF97 phases at the saturation temperature."""
        T_s, rho_l, rho_v, h_l, h_v = saturation(1e5)
        self.assertAlmostEqual(T_s, float(T_sat(1e5)))
        self.assertAlmostEqual(h_l / props_pT(1e5, T_s - 1e-6)[1], 1.0, places=6)
        self.assertAlmostEqual(h_v / props_pT(1e5, T_s + 1e-6)[1], 1.0, places=6)
        self.assertGreater(rho_l, 900.0)
        self.assertLess(rho_v, 1.0)

    def test_invalid(self):
        """Bad volumes, levels, metal and states with no two-phase solution are rejected."""
        M, E = vessel_mass_energy(P_DEA, 100.0, V_DEA)
        cases = [
            lambda: vessel_mass_energy(P_DEA, 100.0, 0.0),
            lambda: vessel_mass_energy(P_DEA, -1.0, V_DEA),
            lambda: vessel_mass_energy(P_DEA, 500.0, V_DEA),
            lambda: vessel_mass_energy(P_DEA, 100.0, V_DEA, C_m=-1.0),
            lambda: vessel_mass_energy(20e6, 100.0, V_DEA),
            lambda: vessel_pressure_level(0.0, E, V_DEA),
            lambda: vessel_pressure_level(M, E, 0.0),
            lambda: vessel_pressure_level(M, E, V_DEA, C_m=-1.0),
            # far more energy than any saturated state of this mass can hold
            lambda: vessel_pressure_level(M, 10 * E, V_DEA),
            # more liquid than the vessel holds
            lambda: vessel_pressure_level(5 * M, 5 * E, V_DEA),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


class TestVesselRates(unittest.TestCase):
    """Test 'vessel_rates' and the vessel behaviour it gives when integrated."""

    def test_steady_deaerator(self):
        """The L0 deaerator steam demand holds a deaerator in steady state."""
        _, _, _, h_l, _ = saturation(P_DEA)
        h_c = props_pT(P_DEA * 3, 380.0)[1]  # subcooled condensate
        h_s = props_pT(6e5, 470.0)[1]  # extraction steam
        m_c = 150.0
        m_s = m_c * (h_l - h_c) / (h_s - h_l)

        dM, dE = vessel_rates([m_c, m_s], [h_c, h_s], m_c + m_s, 0.0, P_DEA)
        self.assertAlmostEqual(dM, 0.0, places=10)
        self.assertAlmostEqual(dE / (m_c * h_c), 0.0, places=10)

    def test_by_hand(self):
        """Each flow and the heat enter the balances with their sign and enthalpy."""
        _, _, _, h_l, h_v = saturation(P_DEA)
        dM, dE = vessel_rates([2.0, 3.0], [1e5, 3e6], 1.5, 0.5, P_DEA, Q=-1e6)
        self.assertAlmostEqual(dM, 3.0)
        self.assertAlmostEqual(dE, 2e5 + 9e6 - 1.5 * h_l - 0.5 * h_v - 1e6)

    def test_heated_closed_vessel(self):
        """Heating a closed vessel conserves mass, adds Q t and raises the pressure."""
        V, C_m, Q = 10.0, 1e6, 5e6
        M0, E0 = vessel_mass_energy(P_DEA, 5.0, V, C_m)

        def rhs(t, y):
            p, _ = vessel_pressure_level(y[0], y[1], V, C_m)
            return vessel_rates(0.0, 0.0, 0.0, 0.0, p, Q)

        sol = solve_ivp(rhs, (0.0, 600.0), [M0, E0], rtol=1e-10, atol=1e-3)
        M1, E1 = sol.y[:, -1]
        self.assertAlmostEqual(M1, M0, places=8)
        self.assertAlmostEqual((E1 - E0) / (Q * 600.0), 1.0, places=8)

        p1, V_l1 = vessel_pressure_level(M1, E1, V, C_m)
        self.assertGreater(p1, P_DEA)
        self.assertGreater(V_l1, 5.0)  # the hotter liquid expands

    def test_venting_flashes_the_liquid(self):
        """Venting steam lowers the pressure and boils off liquid (flashing)."""
        V = 10.0
        M0, E0 = vessel_mass_energy(P_DEA, 5.0, V)
        M_l0 = saturation(P_DEA)[1] * 5.0

        def rhs(t, y):
            p, _ = vessel_pressure_level(y[0], y[1], V)
            return vessel_rates(0.0, 0.0, 0.0, 0.2, p)

        sol = solve_ivp(rhs, (0.0, 60.0), [M0, E0], rtol=1e-10, atol=1e-3)
        M1, E1 = sol.y[:, -1]
        p1, V_l1 = vessel_pressure_level(M1, E1, V)

        self.assertAlmostEqual(M0 - M1, 12.0, places=6)
        self.assertLess(p1, P_DEA)
        self.assertLess(V_l1, 5.0)

        # the liquid mass fell: the vented steam came from flashing liquid
        self.assertLess(saturation(p1)[1] * V_l1, M_l0 - 5.0)

    def test_mismatched_inflows(self):
        """Inflow flows and enthalpies must pair up."""
        with self.assertRaises(ValueError):
            vessel_rates([1.0, 2.0], [1e5], 0.0, 0.0, P_DEA)

    def test_scalar_and_array_inflows(self):
        """A single inflow may be a float or a one-element array."""
        a = vessel_rates(2.0, 1e5, 1.0, 0.0, P_DEA)
        b = vessel_rates(np.array([2.0]), np.array([1e5]), 1.0, 0.0, P_DEA)
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
