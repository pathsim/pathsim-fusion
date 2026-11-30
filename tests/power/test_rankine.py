########################################################################################
##
##                                  TESTS FOR
##                              'power._rankine.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

from pathsim_fusion.power._rankine import reheat_rankine
from pathsim_fusion.properties._water import T_sat, h_ps, props_pT, s_ph

# CONSTANTS ============================================================================

# ARC Rankine cycle results (Colliva et al. 2024, Tables 4, 5, 7)
Q_ARC = 645e6
W_NET_ARC = 297.0e6
W_SECTIONS_ARC = (86.4e6, 120.6e6, 104.8e6)
H_HP_OUT_ARC = 2970.6e3

# TESTS ================================================================================


class TestReheatRankine(unittest.TestCase):
    """Test 'reheat_rankine', the design-point heat balance."""

    def _closure(self, r):
        """Relative energy imbalance of a cycle result."""
        lhs = r["Q_sg"] + r["Q_rh"] + r["W_pump"]
        return (lhs - r["W_turbine"] - r["Q_cond"]) / r["Q_sg"]

    def test_energy_and_mass_closure(self):
        """Energy and mass close for several heater layouts."""
        cases = [
            {},
            {"n_lp_heaters": 0},
            {"n_lp_heaters": 6, "p_condensate": 110e5},
            {"extractions": (), "n_lp_heaters": 0},
            {"dT_heater": 3.0},
        ]
        for kwargs in cases:
            with self.subTest(**kwargs):
                r = reheat_rankine(**kwargs)
                self.assertAlmostEqual(self._closure(r), 0.0, places=12)
                self.assertAlmostEqual(
                    r["m_exhaust"] + sum(r["m_extraction"]), 344.0, places=9
                )
                self.assertTrue(all(m > 0 for m in r["m_extraction"]))

    def test_no_heaters_by_hand(self):
        """Without extractions the cycle matches a hand calculation from the properties."""
        r = reheat_rankine(extractions=(), n_lp_heaters=0, eta_pump=1.0, eta_gen=1.0)

        h1 = props_pT(250e5, 813.15)[1]
        h2 = h1 - 0.874 * (h1 - h_ps(60e5, s_ph(250e5, h1)))
        h3 = props_pT(60e5, 773.15)[1]
        h4 = h3 - 0.869 * (h3 - h_ps(5e5, s_ph(60e5, h3)))
        h5 = h4 - 0.85 * (h4 - h_ps(0.0495e5, s_ph(5e5, h4)))
        h6 = props_pT(0.045e5, float(T_sat(0.045e5)) - 1e-6)[1]
        h7 = h_ps(10e5, s_ph(0.045e5, h6))
        h8 = h_ps(250e5, s_ph(10e5, h7))

        m = 344.0
        self.assertAlmostEqual(
            r["W_turbine"] / (m * (h1 - h2 + h3 - h5)), 1.0, places=9
        )
        self.assertAlmostEqual(r["W_pump"] / (m * (h8 - h6)), 1.0, places=6)
        self.assertAlmostEqual(r["Q_sg"] / (m * (h1 - h8)), 1.0, places=9)
        self.assertAlmostEqual(r["Q_cond"] / (m * (h5 - h6)), 1.0, places=9)

    def test_top_heater_outlet(self):
        """The feedwater leaves the top heater at the extraction saturation temperature."""
        for dT in [0.0, 5.0]:
            with self.subTest(dT=dT):
                r = reheat_rankine(dT_heater=dT)
                self.assertAlmostEqual(r["T_feed"], float(T_sat(100e5)) - dT, places=5)

    def test_regeneration_and_efficiency_trends(self):
        """Feedwater heating and better turbines both raise the net efficiency."""
        base = reheat_rankine()["eta_net"]
        self.assertGreater(
            base, reheat_rankine(extractions=(), n_lp_heaters=0)["eta_net"]
        )
        self.assertGreater(reheat_rankine(eta_lp=0.9)["eta_net"], base)
        self.assertLess(reheat_rankine(dT_heater=5.0)["eta_net"], base)

    def test_arc_design_point(self):
        """Scaled to 645 MW of heat, the cycle reproduces the ARC balance of Colliva 2024."""
        r = reheat_rankine()
        r = reheat_rankine(m_steam=344.0 * Q_ARC / (r["Q_sg"] + r["Q_rh"]))
        self.assertAlmostEqual((r["Q_sg"] + r["Q_rh"]) / Q_ARC, 1.0, places=9)

        self.assertAlmostEqual(r["eta_net"], 0.46, delta=0.002)
        self.assertAlmostEqual(r["W_net"] / W_NET_ARC, 1.0, delta=0.005)
        self.assertAlmostEqual(r["h_hp_out"] / H_HP_OUT_ARC, 1.0, delta=0.001)
        for key, W_ref in zip(("W_hp", "W_ip", "W_lp"), W_SECTIONS_ARC):
            with self.subTest(section=key):
                self.assertAlmostEqual(r[key] / W_ref, 1.0, delta=0.03)

    def test_low_pressure_heaters_below_condensate_pressure(self):
        """A low-pressure extraction above the condensate pump outlet would boil."""
        with self.assertRaisesRegex(ValueError, "p_condensate"):
            reheat_rankine(p_condensate=5e5)

    def test_heater_must_heat(self):
        """A heater whose target is below its feedwater inlet is rejected, not negative."""
        with self.assertRaises(ValueError):
            reheat_rankine(extractions=(0.05e5, 100e5), n_lp_heaters=1, dT_heater=5.0)

    def test_invalid(self):
        """Bad flows, pressure orders, efficiencies and heater layouts are rejected."""
        cases = [
            {"m_steam": 0.0},
            {"p_reheat": 300e5},
            {"p_lp_in": 70e5},
            {"p_cond": 0.06e5},
            {"eta_hp": 0.0},
            {"eta_lp": 1.1},
            {"eta_pump": float("nan")},
            {"eta_gen": 0.0},
            {"dT_heater": -1.0},
            {"extractions": (2e5, 2e5)},
            {"extractions": (60e5,), "n_lp_heaters": 0},
            {"extractions": (300e5,), "n_lp_heaters": 0},
            {"extractions": (0.01e5,), "n_lp_heaters": 0},
            {"n_lp_heaters": 7},
            {"n_lp_heaters": -1},
        ]
        for kwargs in cases:
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                reheat_rankine(**kwargs)


if __name__ == "__main__":
    unittest.main()
