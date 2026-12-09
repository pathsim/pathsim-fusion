########################################################################################
##
##                                     TESTS FOR
##                         'tritium/tritium_extraction_l1.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.constants import R, g
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.special import lambertw

from pathsim_fusion.tritium import (
    BubbleColumnExtractor,
    BubbleColumnStaged,
    LiquidVacuumContactor,
    PermeatorAgainstVacuum,
    VacuumSieveTray,
)

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.1, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def steady_efficiency(blk, c_in):
    """Steady efficiency of a cell chain, solved cell by cell from the inlet."""
    rate, area = blk.transport_rate, blk.specific_area
    c_up = c_in
    for _ in range(blk.n_cells):

        def balance(c, c_up=c_up):
            return rate * (c_up - c) - area * blk._flux(np.array([c]))[0][0]

        c_up = brentq(balance, 0.0, c_up, xtol=1e-14 * c_in, rtol=1e-14)
    return 1 - c_up / c_in


TES_PORTS = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

# FLiBe in a nickel tube at 973.15 K, Tables I to III of Rader et al. (2018).
# The nickel solubility 953 exp(-10.7 kJ/mol / RT) is in mol/m3/MPa^0.5, the
# unit with which xi = 174 of Table III follows at C0 = 1 mol/m3.
T_FLIBE = 973.15
PAV = {
    "length": 50.0,
    "inner_diameter": 0.0254,
    "outer_diameter": 0.0259,
    "velocity": 2.5,
    "n_tubes": 1,
    "mass_transfer_coefficient": 1.71e-4,
    "permeability": 7.43e-7 * 0.953 * np.exp(-(44.1e3 + 10.7e3) / (R * T_FLIBE)),
    "solubility_law": "henry",
    "solubility": 8.27e-9 * np.exp(4.27e-3 * T_FLIBE),
    "n_cells": 20,
    "initial_value": 0.0,
}

# Pb-17Li in a RAFM tube at 743.15 K, Tables I to III of Rader et al. (2018)
T_PBLI = 743.15
PAV_PBLI = {
    **PAV,
    "length": 37.3,
    "inner_diameter": 0.010,
    "outer_diameter": 0.011,
    "velocity": 1.768,
    "mass_transfer_coefficient": 4.14e-4,
    "permeability": 1e-7 * 0.872 * np.exp(-(13.2e3 + 28.6e3) / (R * T_PBLI)),
    "solubility_law": "sieverts",
    "solubility": 1.26e-3 * np.exp(-1.35e3 / (R * T_PBLI)),
}

VST = {
    "droplet_diameter": 1.2e-3,
    "fall_height": 0.5,
    "nozzle_velocity": 4.0,
    "diffusivity": 3.4e-7,
    "n_terms": 200,
    "initial_value": 0.0,
}

# column of Malara (1995)
BCE = {
    "height": 3.0,
    "diameter": 0.5,
    "flow_rate": 0.0596,
    "gas_holdup": 0.04,
    "volumetric_transfer_coefficient": 1.26e-2,
    "dispersion_coefficient": 0.0,
    "initial_value": 0.0,
}

BCS = {
    "height": 3.0,
    "diameter": 0.5,
    "flow_rate": 0.0596,
    "gas_holdup": 0.04,
    "volumetric_transfer_coefficient": 1.26e-2,
    "gas_flow_rate": 0.19,
    "gas_pressure": 5.0e5,
    "solubility": 9.7e-4,
    "n_cells": 20,
    "initial_value": 0.0,
}

# film with C(0) = 1 at an inflow of 1e-3 mol/s (c_in = 1 mol/m3)
LVC = {
    "height": 2.0,
    "film_thickness": 2e-3,
    "film_width": 1.0,
    "velocity": 0.5,
    "mass_transfer_coefficient": 2e-4,
    "recombination_coefficient": 2e-4,
    "n_cells": 20,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestPorts(unittest.TestCase):
    """The L1 extraction blocks keep the ports of the L0 TritiumExtractionSystem."""

    def test_ports(self):
        for cls in (
            PermeatorAgainstVacuum,
            VacuumSieveTray,
            BubbleColumnExtractor,
            LiquidVacuumContactor,
        ):
            with self.subTest(cls=cls.__name__):
                self.assertIsNone(cls.input_port_labels)
                self.assertEqual(cls.output_port_labels, TES_PORTS)
        self.assertIsNone(BubbleColumnStaged.input_port_labels)
        self.assertEqual(
            BubbleColumnStaged.output_port_labels, {**TES_PORTS, "y_T2_out": 4}
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so no block closes an algebraic loop."""
        for cls, params in [
            (PermeatorAgainstVacuum, PAV),
            (VacuumSieveTray, VST),
            (BubbleColumnExtractor, BCE),
            (LiquidVacuumContactor, LVC),
        ]:
            with self.subTest(cls=cls.__name__):
                self.assertEqual(len(cls(**params)), 0)


class TestPermeatorAgainstVacuum(unittest.TestCase):
    """Test the 'PermeatorAgainstVacuum' block."""

    def test_geometry(self):
        blk = PermeatorAgainstVacuum(**PAV)
        self.assertAlmostEqual(blk.flow_rate, 2.5 * np.pi * 0.0254**2 / 4)
        self.assertAlmostEqual(blk.volume, 50.0 * np.pi * 0.0254**2 / 4)

    def test_initial_outputs(self):
        """Initial inventory is spread over the cells; nothing leaves at zero."""
        blk = PermeatorAgainstVacuum(**{**PAV, "n_cells": 4, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_sieverts_tanks_in_series(self):
        """Linear flux: steady efficiency is that of N tanks in series exactly."""
        for n_cells in (1, 10):
            with self.subTest(n_cells=n_cells):
                blk = PermeatorAgainstVacuum(
                    **{
                        **PAV,
                        "solubility_law": "sieverts",
                        "solubility": 1e-3,
                        "n_cells": n_cells,
                    }
                )
                out = run_to_steady(blk, 1.0, 200.0)
                zeta = blk.permeability / (
                    blk.mass_transfer_coefficient * blk.solubility * blk.wall_thickness
                )
                tau = blk.volume / blk.flow_rate
                rate = blk.specific_area * blk.mass_transfer_coefficient * zeta
                expected = 1 - (1 + rate / (1 + zeta) * tau / n_cells) ** (-n_cells)
                self.assertAlmostEqual(out[1], expected, places=5)
                self.assertAlmostEqual(out[1] + out[2], 1.0, places=5)

    def test_henry_converges_to_rader(self):
        """Henry liquid: many cells approach the closed form of Rader et al."""
        blk = PermeatorAgainstVacuum(**{**PAV, "n_cells": 200})
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 200.0)

        k = blk.mass_transfer_coefficient
        c_star = (blk.permeability / (2 * k * blk.wall_thickness)) ** 2 / blk.solubility
        xi = c_star / (inflow / blk.flow_rate)
        ntu = blk.specific_area * k * blk.volume / blk.flow_rate
        root = np.sqrt(1 / xi + 1)
        w = np.real(lambertw(np.exp(root + np.log(root - 1) - ntu - 1)))
        expected = 1 - xi * (w**2 + 2 * w)

        self.assertAlmostEqual(out[1] / inflow, expected, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)

    def test_rader_efficiencies(self):
        """Steady efficiencies of Table III of Rader et al. (2018), 0.690 and 0.415.

        Table III gives the efficiencies and the mass-transfer coefficients to
        three digits. The rounding of K_T moves the efficiency by up to 1e-3,
        that of the efficiency by 5e-4. 2000 cells are within 2e-4 of the
        continuous tube.
        """
        for params, c_in, expected in [(PAV_PBLI, 1.0, 0.690), (PAV, 1.0, 0.415)]:
            with self.subTest(liquid=params["solubility_law"]):
                blk = PermeatorAgainstVacuum(**{**params, "n_cells": 2000})
                self.assertAlmostEqual(
                    steady_efficiency(blk, c_in), expected, delta=1.5e-3
                )


class TestVacuumSieveTray(unittest.TestCase):
    """Test the 'VacuumSieveTray' block."""

    def test_fall_time(self):
        """Fall time solves h = v0 t + g t^2 / 2."""
        blk = VacuumSieveTray(**VST)
        t = blk.fall_time
        self.assertAlmostEqual(4.0 * t + g * t**2 / 2, 0.5)

    def test_efficiency_limits(self):
        """A large droplet releases almost nothing, a tiny one almost everything."""
        large = VacuumSieveTray(**{**VST, "droplet_diameter": 1.0})
        tiny = VacuumSieveTray(**{**VST, "droplet_diameter": 1e-5})
        self.assertLess(large.efficiency, 1e-2)
        self.assertGreater(tiny.efficiency, 0.999)

    def test_efficiency_short_times(self):
        """Release from a sphere of radius a at short times (Crank, Eq. 6.20).

        For D t / a^2 << 1 the released fraction is
        6 sqrt(D t / (pi a^2)) - 3 D t / a^2, up to terms of order
        exp(-a^2 / (D t)). The droplet diameter is d = 2 a.
        """
        blk = VacuumSieveTray(**{**VST, "droplet_diameter": 3e-3})
        x = blk.diffusivity * blk.fall_time / (blk.droplet_diameter / 2) ** 2
        self.assertLess(x, 0.02)
        expected = 6 * np.sqrt(x / np.pi) - 3 * x
        self.assertAlmostEqual(blk.efficiency / expected, 1.0, places=9)

    def test_outputs(self):
        blk = VacuumSieveTray(**{**VST, "initial_value": 3.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        outflow = 3.0 / blk.fall_time
        self.assertAlmostEqual(blk.outputs[0], 3.0)
        self.assertAlmostEqual(blk.outputs[1], blk.efficiency * outflow)
        self.assertAlmostEqual(blk.outputs[2], (1 - blk.efficiency) * outflow)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_steady_state(self):
        blk = VacuumSieveTray(**VST)
        out = run_to_steady(blk, 2.0, 5.0)
        self.assertAlmostEqual(out[0], 2.0 * blk.fall_time, places=5)
        self.assertAlmostEqual(out[1], 2.0 * blk.efficiency, places=5)


class TestBubbleColumnExtractor(unittest.TestCase):
    """Test the 'BubbleColumnExtractor' block."""

    def test_plug_flow(self):
        blk = BubbleColumnExtractor(**BCE)
        ntu = blk.volumetric_transfer_coefficient * blk.tau
        self.assertAlmostEqual(blk.efficiency, 1 - np.exp(-ntu))

    def test_dispersion_closed_form(self):
        """The closed form solves the axial dispersion model with closed ends.

        Liquid balance in z / H from the inlet, (1/Bo) c'' - c' - N_TU c = 0,
        with c - c' / Bo = 1 at the inlet and c' = 0 at the outlet, solved
        numerically.
        """
        for dispersion in (1e-2, 0.1, 1.0):
            with self.subTest(dispersion=dispersion):
                blk = BubbleColumnExtractor(
                    **{**BCE, "dispersion_coefficient": dispersion}
                )
                ntu = blk.volumetric_transfer_coefficient * blk.tau
                u_l = blk.flow_rate / (np.pi * blk.diameter**2 / 4)
                bo = u_l * blk.height / ((1 - blk.gas_holdup) * dispersion)

                def rhs(z, y, bo=bo, ntu=ntu):
                    return np.vstack((y[1], bo * (y[1] + ntu * y[0])))

                def bc(inlet, outlet, bo=bo):
                    return np.array([inlet[0] - inlet[1] / bo - 1, outlet[1]])

                z = np.linspace(0, 1, 101)
                guess = np.vstack((np.exp(-ntu * z), -ntu * np.exp(-ntu * z)))
                sol = solve_bvp(rhs, bc, z, guess, tol=1e-10, max_nodes=100000)
                self.assertEqual(sol.status, 0)
                self.assertAlmostEqual(blk.efficiency, 1 - sol.sol(1.0)[0], places=9)

    def test_dispersion_limits(self):
        """Small dispersion tends to plug flow; dispersion lowers the efficiency."""
        plug = BubbleColumnExtractor(**BCE).efficiency
        small = BubbleColumnExtractor(**{**BCE, "dispersion_coefficient": 1e-6})
        large = BubbleColumnExtractor(**{**BCE, "dispersion_coefficient": 1.0})
        self.assertAlmostEqual(small.efficiency, plug, places=4)
        self.assertLess(large.efficiency, plug)

    def test_outputs(self):
        blk = BubbleColumnExtractor(**{**BCE, "initial_value": 3.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        outflow = 3.0 / blk.tau
        self.assertAlmostEqual(blk.outputs[0], 3.0)
        self.assertAlmostEqual(blk.outputs[1], blk.efficiency * outflow)
        self.assertAlmostEqual(blk.outputs[2], (1 - blk.efficiency) * outflow)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_steady_state(self):
        blk = BubbleColumnExtractor(**BCE)
        out = run_to_steady(blk, 2.0, 200.0)
        self.assertAlmostEqual(out[0] / (2.0 * blk.tau), 1.0, places=4)
        self.assertAlmostEqual(out[1] / (2.0 * blk.efficiency), 1.0, places=4)


class TestBubbleColumnStaged(unittest.TestCase):
    """Test the 'BubbleColumnStaged' block."""

    def test_dilute_limit(self):
        """A large gas flow removes the back-pressure: N tanks in series."""
        blk = BubbleColumnStaged(**{**BCS, "gas_flow_rate": 1e6, "n_cells": 10})
        out = run_to_steady(blk, 1e-3, 1000.0)
        tau = blk.volume_cell * blk.n_cells / blk.flow_rate
        ntu = blk.volumetric_transfer_coefficient * tau
        expected = 1 - (1 + ntu / 10) ** -10
        self.assertAlmostEqual(out[1] / 1e-3, expected, places=4)

    def test_back_pressure(self):
        """Low gas flow lowers the efficiency from 0.112 to 0.078 (Malara flows)."""
        blk = BubbleColumnStaged(**BCS)
        inflow = 3.09e-2 * blk.flow_rate
        out = run_to_steady(blk, inflow, 1000.0)
        self.assertAlmostEqual(out[1] / inflow, 0.078, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)
        self.assertAlmostEqual(out[1], 2 * blk.gas_flow_rate * out[4], places=10)


class TestLiquidVacuumContactor(unittest.TestCase):
    """Test the 'LiquidVacuumContactor' block."""

    def test_geometry(self):
        blk = LiquidVacuumContactor(**LVC)
        self.assertAlmostEqual(blk.flow_rate, 0.5 * 2e-3 * 1.0)
        self.assertAlmostEqual(blk.volume, 2.0 * 2e-3 * 1.0)
        self.assertAlmostEqual(blk.specific_area, 1 / 2e-3)
        self.assertAlmostEqual(blk.tau, 2.0 * 2e-4 / (0.5 * 2e-3))

    def test_flux_closes_the_series_resistance(self):
        """The flux equals both K_t (c - c_s) and K_r c_s^2, for any concentration."""
        k_t, k_r = 2e-4, 3e-3
        blk = LiquidVacuumContactor(**{**LVC, "recombination_coefficient": k_r})
        c = np.array([1e-6, 0.1, 1.0, 50.0])
        flux, derivative = blk._flux(c)
        c_s = np.array(
            [
                brentq(lambda s, c=c: k_r * s**2 - k_t * (c - s), 0, c, xtol=1e-30)
                for c in c
            ]
        )
        np.testing.assert_allclose(flux, k_r * c_s**2, rtol=1e-10)
        np.testing.assert_allclose(flux, k_t * (c - c_s), rtol=1e-10)
        h = 1e-7 * c
        numeric = (blk._flux(c + h)[0] - blk._flux(c - h)[0]) / (2 * h)
        np.testing.assert_allclose(derivative, numeric, rtol=1e-6)
        self.assertEqual(blk._flux(np.array([-1.0]))[0][0], 0.0)

    def test_flux_surface_limited(self):
        """At C >> 1 the flux tends to K_r c^2, also where K_t (c - c_s) cancels."""
        blk = LiquidVacuumContactor(**{**LVC, "recombination_coefficient": 1e-12})
        c = np.array([1e-3, 1.0])
        flux, _ = blk._flux(c)
        np.testing.assert_allclose(flux, 1e-12 * c**2, rtol=1e-7)

    def test_jacobian(self):
        """The analytic jacobian matches central finite differences."""
        blk = LiquidVacuumContactor(**{**LVC, "n_cells": 4})
        x = np.array([0.2, 1.0, 3.0, 10.0])
        u = np.array([1e-3, 2e-4])
        h = 1e-6
        numeric = np.array(
            [
                (blk.func_dyn(x + h * e, u, 0.0) - blk.func_dyn(x - h * e, u, 0.0))
                / (2 * h)
                for e in np.eye(4)
            ]
        ).T
        np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), numeric, atol=1e-6)

    def test_initial_outputs(self):
        """Initial inventory is spread over the cells; extraction follows the flux."""
        blk = LiquidVacuumContactor(**{**LVC, "n_cells": 4, "initial_value": 0.02})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        c = 0.02 / blk.volume
        self.assertAlmostEqual(blk.outputs[0], 0.02)
        flux, _ = blk._flux(np.array([c]))
        self.assertAlmostEqual(blk.outputs[1], blk.volume * blk.specific_area * flux[0])
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * c)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_liquid_limited_tanks_in_series(self):
        """Fast recombination: N tanks in series, tending to 1 - exp(-tau)."""
        for n_cells in (1, 10):
            with self.subTest(n_cells=n_cells):
                blk = LiquidVacuumContactor(
                    **{**LVC, "recombination_coefficient": 1e9, "n_cells": n_cells}
                )
                out = run_to_steady(blk, 1e-3, 60.0)
                expected = 1 - (1 + blk.tau / n_cells) ** (-n_cells)
                self.assertAlmostEqual(out[1] / 1e-3, expected, places=4)
                self.assertAlmostEqual((out[1] + out[2]) / 1e-3, 1.0, places=6)
        blk = LiquidVacuumContactor(
            **{**LVC, "recombination_coefficient": 1e9, "n_cells": 200}
        )
        out = run_to_steady(blk, 1e-3, 60.0)
        self.assertAlmostEqual(out[1] / 1e-3, 1 - np.exp(-blk.tau), places=3)

    def test_surface_limited_converges_to_alberghi(self):
        """Slow recombination: many cells approach 1 - 1 / (tau / C(0) + 1)."""
        recombination = 1e-9
        blk = LiquidVacuumContactor(
            **{**LVC, "recombination_coefficient": recombination, "n_cells": 200}
        )
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 60.0)
        c_0 = inflow / blk.flow_rate
        C_0 = blk.mass_transfer_coefficient / (recombination * c_0)
        expected = 1 - 1 / (blk.tau / C_0 + 1)
        self.assertAlmostEqual(out[1] / inflow / expected, 1.0, places=3)

    def test_mixed_regime_cells_by_hand(self):
        """C(0) = 1: each cell's steady balance, solved by hand, matches the outputs."""
        blk = LiquidVacuumContactor(**{**LVC, "n_cells": 5})
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 60.0)

        # flux by hand: positive root of K_r c_s^2 + K_t c_s - K_t c = 0
        k_t, k_r = LVC["mass_transfer_coefficient"], LVC["recombination_coefficient"]
        rate = blk.n_cells * blk.flow_rate / blk.volume
        c_upstream = inflow / blk.flow_rate
        cells = []
        for _ in range(blk.n_cells):

            def balance(c, c_up=c_upstream):
                c_s = (-k_t + np.sqrt(k_t**2 + 4 * k_r * k_t * c)) / (2 * k_r)
                return rate * (c_up - c) - blk.specific_area * k_r * c_s**2

            c_upstream = brentq(balance, 0.0, c_upstream)
            cells.append(c_upstream)

        self.assertAlmostEqual(out[2], blk.flow_rate * cells[-1], places=9)
        self.assertAlmostEqual(out[0], blk.volume / blk.n_cells * sum(cells), places=9)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=6)


# RUN TESTS LOCALLY ====================================================================

if __name__ == "__main__":
    unittest.main(verbosity=2)
