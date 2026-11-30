########################################################################################
##
##                                  TESTS FOR
##                            'properties._water.py'
##
########################################################################################

# IMPORTS ==============================================================================

import builtins
import unittest
from unittest import mock

import numpy as np

from pathsim_fusion.properties import _water as w

try:
    from CoolProp.CoolProp import PropsSI
except ImportError:  # pragma: no cover
    PropsSI = None

# CONSTANTS ============================================================================

# IF97 verification values (IAPWS R7-97(2012)): T [K], p [MPa], v [m³/kg],
# h [kJ/kg], s [kJ/(kg K)], cp [kJ/(kg K)]

# region 1, Table 5
REGION_1 = [
    (300.0, 3.0, 0.100215168e-2, 0.115331273e3, 0.392294792, 0.417301218e1),
    (300.0, 80.0, 0.971180894e-3, 0.184142828e3, 0.368563852, 0.401008987e1),
    (500.0, 3.0, 0.120241800e-2, 0.975542239e3, 0.258041912e1, 0.465580682e1),
]

# region 2, Table 15
REGION_2 = [
    (300.0, 0.0035, 0.394913866e2, 0.254991145e4, 0.852238967e1, 0.191300162e1),
    (700.0, 0.0035, 0.923015898e2, 0.333568375e4, 0.101749996e2, 0.208141274e1),
    (700.0, 30.0, 0.542946619e-2, 0.263149474e4, 0.517540298e1, 0.103505092e2),
]

# region 3, Table 33: T [K], rho [kg/m³], p [MPa], h, s, cp
REGION_3 = [
    (650.0, 500.0, 0.255837018e2, 0.186343019e4, 0.405427273e1, 0.138935717e2),
    (650.0, 200.0, 0.222930643e2, 0.237512401e4, 0.485438792e1, 0.446579342e2),
    (750.0, 500.0, 0.783095639e2, 0.225868845e4, 0.446971906e1, 0.634165359e1),
]

# region 4, Tables 35 and 36
P_SAT = [(300.0, 0.353658941e-2), (500.0, 0.263889776e1), (600.0, 0.123443146e2)]
T_SAT = [(0.1, 0.372755919e3), (1.0, 0.453035632e3), (10.0, 0.584149488e3)]

# TESTS ================================================================================


class TestVerificationTables(unittest.TestCase):
    """Test the IF97 region equations against the verification tables of the release."""

    def _check(self, rho, h, s, cp, v_ref, h_ref, s_ref, cp_ref, rtol=1e-8):
        np.testing.assert_allclose(
            [1.0 / rho, h / 1e3, s / 1e3, cp / 1e3],
            [v_ref, h_ref, s_ref, cp_ref],
            rtol=rtol,
        )

    def test_region_1(self):
        """Compressed liquid, Table 5."""
        for T, p, v, h, s, cp in REGION_1:
            with self.subTest(T=T, p=p):
                self._check(*w.props_pT(p * 1e6, T), v, h, s, cp)

    def test_region_2(self):
        """Superheated vapour, Table 15."""
        for T, p, v, h, s, cp in REGION_2:
            with self.subTest(T=T, p=p):
                self._check(*w.props_pT(p * 1e6, T), v, h, s, cp)

    def test_region_3_at_given_density(self):
        """Dense supercritical and near-critical states, Table 33, at the table density."""
        for T, rho, p, h, s, cp in REGION_3:
            with self.subTest(T=T, rho=rho):
                self._check(*w._region_props(3, p * 1e6, T, rho=rho), 1 / rho, h, s, cp)

    def test_region_3_from_pressure(self):
        """The same states from (p, T), through the region 3 backward density."""
        for T, rho, p, h, s, cp in REGION_3:
            with self.subTest(T=T, rho=rho):
                self._check(*w.props_pT(p * 1e6, T), 1 / rho, h, s, cp, rtol=1e-4)

    def test_saturation(self):
        """Saturation pressure and temperature, Tables 35 and 36."""
        for T, p in P_SAT:
            with self.subTest(T=T):
                self.assertAlmostEqual(w.p_sat(T) / (p * 1e6), 1.0, places=8)
        for p, T in T_SAT:
            with self.subTest(p=p):
                self.assertAlmostEqual(w.T_sat(p * 1e6) / T, 1.0, places=8)

    def test_saturation_round_trip(self):
        """T_sat inverts p_sat along the whole line, arrays included."""
        T = np.linspace(273.16, 647.0, 50)
        np.testing.assert_allclose(w.T_sat(w.p_sat(T)), T, rtol=1e-9)

    def test_constants(self):
        """Critical point and the region 1 to 3 saturation boundary."""
        self.assertAlmostEqual(w.p_sat(w.T_C) / w.P_C, 1.0, places=6)
        self.assertAlmostEqual(w.P_SAT_13 / 16.529164253e6, 1.0, places=8)


class TestBackwardCalls(unittest.TestCase):
    """Test the (p, h) and (p, s) calls."""

    def test_single_phase_round_trip(self):
        """T_ph and h_ps return the state that props_pT started from, in every region."""
        cases = [
            (5e3, 300.0),  # subcooled condensate
            (1e6, 450.0),  # feedwater, region 1
            (25e6, 600.0),  # region 1 at 250 bar
            (25e6, 660.0),  # region 3 on the 250 bar feedwater path
            (25e6, 800.0),  # region 2, main steam
            (6e6, 773.15),  # ARC reheat, region 2
            (5e3, 400.0),  # superheated vapour at condenser pressure
        ]
        for p, T in cases:
            with self.subTest(p=p, T=T):
                rho, h, s, _ = w.props_pT(p, T)
                self.assertAlmostEqual(w.T_ph(p, h), T, places=6)
                self.assertAlmostEqual(w.h_ps(p, s) / h, 1.0, places=9)
                self.assertAlmostEqual(w.rho_ph(p, h) / rho, 1.0, places=8)
                self.assertAlmostEqual(w.s_ph(p, h) / s, 1.0, places=9)

    def test_vapour_below_triple_point_pressure(self):
        """Below 611 Pa there is no dome: vapour states solve directly."""
        _, h, s, _ = w.props_pT(500.0, 400.0)
        self.assertAlmostEqual(w.T_ph(500.0, h), 400.0, places=6)
        self.assertAlmostEqual(w.h_ps(500.0, s) / h, 1.0, places=9)

    def test_two_phase(self):
        """Inside the dome: saturation temperature, lever rule for h, s and volume."""
        p = 5e3
        T_s = float(w.T_sat(p))
        _, h_l, s_l, _ = w._region_props(1, p, T_s)
        rho_v, h_v, s_v, _ = w._region_props(2, p, T_s)
        rho_l = w._region_props(1, p, T_s)[0]

        h = h_l + 0.9 * (h_v - h_l)
        self.assertAlmostEqual(w.T_ph(p, h), T_s, places=9)
        self.assertAlmostEqual(w.quality_ph(p, h), 0.9, places=12)
        self.assertAlmostEqual(w.s_ph(p, h), s_l + 0.9 * (s_v - s_l), places=6)
        self.assertAlmostEqual(
            w.rho_ph(p, h), 1.0 / (0.9 / rho_v + 0.1 / rho_l), places=10
        )

        # an isentropic expansion into the dome lands on the lever rule
        s = s_l + 0.85 * (s_v - s_l)
        self.assertAlmostEqual(w.h_ps(p, s), h_l + 0.85 * (h_v - h_l), places=6)

    def test_quality_clipped(self):
        """Subcooled liquid has quality 0 and superheated vapour quality 1."""
        self.assertEqual(w.quality_ph(1e6, 1e5), 0.0)
        self.assertEqual(w.quality_ph(1e6, 3.5e6), 1.0)

    def test_isentropic_expansion_arc_lp(self):
        """Expanding ARC LP steam (5 bar, 500 °C) to the condenser ends wet, below h_in."""
        h_in, s_in = w.props_pT(5e5, 773.15)[1:3]
        h_is = w.h_ps(4.95e3, s_in)
        self.assertLess(h_is, h_in)
        self.assertLess(w.quality_ph(4.95e3, h_is), 1.0)
        self.assertAlmostEqual(w.s_ph(4.95e3, h_is) / s_in, 1.0, places=9)

    @unittest.skipIf(PropsSI is None, "CoolProp not installed")
    def test_against_iapws95(self):
        """Close to IAPWS-95 (CoolProp HEOS) away from the critical point.

        IF97 departs from IAPWS-95 by up to about 0.02 % in liquid enthalpy, which
        CoolProp's own IF97 back end shows at the same states.
        """
        for p, T in [(5e3, 300.0), (1e6, 450.0), (25e6, 800.0), (6e6, 773.15)]:
            with self.subTest(p=p, T=T):
                rho, h, s, _ = w.props_pT(p, T)
                ref = [PropsSI(k, "P", p, "T", T, "HEOS::Water") for k in "DHS"]
                np.testing.assert_allclose([rho, h, s], ref, rtol=3e-4)


class TestValidation(unittest.TestCase):
    """Test the range checks and the missing-dependency error."""

    def test_out_of_range(self):
        """States outside the covered range are rejected."""
        cases = [
            lambda: w.props_pT(0.0, 300.0),
            lambda: w.props_pT(101e6, 300.0),
            lambda: w.props_pT(1e6, 270.0),
            lambda: w.props_pT(1e6, 1100.0),
            lambda: w.props_pT(float("nan"), 300.0),
            lambda: w.p_sat(270.0),
            lambda: w.p_sat(650.0),
            lambda: w.T_sat(500.0),
            lambda: w.T_sat(23e6),
            lambda: w.T_ph(1e6, -1e6),
            lambda: w.T_ph(1e6, 1e7),
            lambda: w.h_ps(1e6, 2e4),
            lambda: w.quality_ph(20e6, 2e6),
        ]
        for i, call in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()

    def test_missing_chemicals(self):
        """Without 'chemicals' a property call names the optional extra."""
        real_import = builtins.__import__

        def fake_import(name, *args, **kwargs):
            if name == "chemicals":
                raise ImportError("no chemicals")
            return real_import(name, *args, **kwargs)

        with (
            mock.patch("builtins.__import__", fake_import),
            self.assertRaisesRegex(ImportError, r"pathsim-fusion\[water\]"),
        ):
            w.props_pT(1e6, 300.0)

        # saturation needs no dependency
        with mock.patch("builtins.__import__", fake_import):
            self.assertGreater(w.p_sat(373.15), 0.0)


if __name__ == "__main__":
    unittest.main()
