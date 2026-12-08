########################################################################################
##
##                                     TESTS FOR
##                 'tritium/fc_13_heat_exchanger_permeation/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.special import lambertw

from pathsim_fusion.tritium import (
    DoubleWallPermeation,
    PermeatorAgainstVacuum,
    SteamGeneratorPermeation,
    TubeBankPermeation,
)
from pathsim_fusion.tritium.fc_13_heat_exchanger_permeation.l1_double_wall_permeation import (
    R_GAS,
)

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration, dt=0.1):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=dt, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


HX_PORTS = {"inventory": 0, "permeated": 1, "returned": 2, "loss": 3}

# nickel tube of Rader et al. (2018), with a barrier
TBP = {
    "length": 50.0,
    "inner_diameter": 0.0254,
    "outer_diameter": 0.0259,
    "velocity": 2.5,
    "n_tubes": 1,
    "mass_transfer_coefficient": 1.71e-4,
    "permeability": 4.3e-10,
    "permeation_reduction_factor": 10.0,
    "solubility_law": "henry",
    "solubility": 5.3e-7,
    "n_cells": 20,
    "initial_value": 0.0,
}

# steam generator of Franza (2013) area and wall, generic wall constants
SGP = {
    "area": 40060.0,
    "wall_thickness": 3e-3,
    "permeability": 1e-11,
    "solubility": 0.5,
    "recombination_coefficient": 1e-9,
    "permeation_reduction_factor": 1.0,
}

# Rader tube with a PbLi-like Sieverts liquid, inside a swept helium gap
DWP = {
    "length": 50.0,
    "inner_diameter": 0.0254,
    "outer_diameter": 0.0259,
    "velocity": 2.5,
    "n_tubes": 1,
    "mass_transfer_coefficient": 1.71e-4,
    "permeability": 4.3e-10,
    "solubility_law": "sieverts",
    "solubility": 1e-3,
    "gap_volume": 0.1,
    "gap_temperature": 800.0,
    "gap_pressure": 1e5,
    "sweep_flow": 0.01,
    "outer_wall_area": 10.0,
    "outer_wall_thickness": 2e-3,
    "outer_wall_permeability": 1e-10,
    "outer_permeation_reduction_factor": 1.0,
    "n_cells": 10,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestTubeBankPermeation(unittest.TestCase):
    """Test the 'TubeBankPermeation' block."""

    def test_ports(self):
        """Keeps the ports of the L0 HeatExchangerPermeation, no passthrough."""
        self.assertIsNone(TubeBankPermeation.input_port_labels)
        self.assertEqual(TubeBankPermeation.output_port_labels, HX_PORTS)
        self.assertEqual(len(TubeBankPermeation(**TBP)), 0)

    def test_effective_permeability(self):
        blk = TubeBankPermeation(**TBP)
        self.assertAlmostEqual(blk.effective_permeability, 4.3e-11)

    def test_initial_outputs(self):
        """Initial inventory is spread over the cells; nothing is lost."""
        blk = TubeBankPermeation(**{**TBP, "n_cells": 4, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertGreater(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_no_barrier_is_permeator(self):
        """With PRF = 1 the block is the permeator against vacuum."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                params = {**TBP, "solubility_law": law, "solubility": solubility}
                tbp = TubeBankPermeation(
                    **{**params, "permeation_reduction_factor": 1.0}
                )
                params.pop("permeation_reduction_factor")
                pav = PermeatorAgainstVacuum(**params)
                out_tbp = run_to_steady(tbp, 1e-3, 100.0)
                out_pav = run_to_steady(pav, 1e-3, 100.0)
                np.testing.assert_allclose(out_tbp, out_pav, rtol=1e-12)

    def test_sieverts_tanks_in_series(self):
        """Linear flux: steady fraction permeated is that of N tanks in series."""
        blk = TubeBankPermeation(
            **{**TBP, "solubility_law": "sieverts", "solubility": 1e-3}
        )
        out = run_to_steady(blk, 1.0, 200.0)
        zeta = blk.permeability / (
            blk.permeation_reduction_factor
            * blk.mass_transfer_coefficient
            * blk.solubility
            * blk.wall_thickness
        )
        tau = blk.volume / blk.flow_rate
        rate = blk.specific_area * blk.mass_transfer_coefficient * zeta / (1 + zeta)
        expected = 1 - (1 + rate * tau / blk.n_cells) ** (-blk.n_cells)
        self.assertAlmostEqual(out[1], expected, places=6)
        self.assertAlmostEqual(out[1] + out[2], 1.0, places=6)

    def test_henry_converges_to_rader(self):
        """Henry liquid: many cells approach Rader's closed form with P_m / PRF."""
        blk = TubeBankPermeation(**{**TBP, "n_cells": 200})
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 200.0)

        k = blk.mass_transfer_coefficient
        p_m = blk.permeability / blk.permeation_reduction_factor
        c_star = (p_m / (2 * k * blk.wall_thickness)) ** 2 / blk.solubility
        xi = c_star / (inflow / blk.flow_rate)
        ntu = blk.specific_area * k * blk.volume / blk.flow_rate
        root = np.sqrt(1 / xi + 1)
        w = np.real(lambertw(np.exp(root + np.log(root - 1) - ntu - 1)))
        expected = 1 - xi * (w**2 + 2 * w)

        self.assertAlmostEqual(out[1] / inflow, expected, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)

    def test_barrier_reduces_permeation(self):
        """A larger PRF lets less tritium through and raises the inventory."""
        low = run_to_steady(TubeBankPermeation(**TBP), 1e-3, 200.0)
        high = run_to_steady(
            TubeBankPermeation(**{**TBP, "permeation_reduction_factor": 100.0}),
            1e-3,
            200.0,
        )
        self.assertLess(high[1], low[1])
        self.assertGreater(high[0], low[0])

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = TubeBankPermeation(
                    **{**TBP, "solubility_law": law, "solubility": solubility}
                )
                x = np.linspace(1e-4, 5e-3, blk.n_cells)
                u = np.array([1e-3])
                f = blk.func_dyn
                jac = blk.jac_dyn(x, u, 0.0)
                eps = 1e-9
                fd = np.column_stack(
                    [
                        (f(x + eps * e, u, 0.0) - f(x - eps * e, u, 0.0)) / (2 * eps)
                        for e in np.eye(blk.n_cells)
                    ]
                )
                np.testing.assert_allclose(jac, fd, rtol=1e-5, atol=1e-10)


class TestSteamGeneratorPermeation(unittest.TestCase):
    """Test the 'SteamGeneratorPermeation' block."""

    def test_ports(self):
        """Partial pressure in, permeation rate out, with passthrough."""
        self.assertEqual(
            SteamGeneratorPermeation.input_port_labels, {"partial_pressure": 0}
        )
        self.assertEqual(SteamGeneratorPermeation.output_port_labels, {"permeated": 0})
        self.assertEqual(len(SteamGeneratorPermeation(**SGP)), 1)

    def test_no_pressure_no_flux(self):
        blk = SteamGeneratorPermeation(**SGP)
        self.assertEqual(blk.flux(0.0), 0.0)
        self.assertEqual(blk.flux(-5.0), 0.0)

    def test_steady_balance(self):
        """The flux balances both surfaces and the bulk, barrier on the bulk only."""
        for prf in (1.0, 50.0):
            blk = SteamGeneratorPermeation(
                **{**SGP, "permeation_reduction_factor": prf}
            )
            k_r, k_s = blk.recombination_coefficient, blk.solubility
            diffusivity = blk.permeability / (prf * k_s)
            for p in (1e-3, 1.0, 10.0, 1e3):
                with self.subTest(prf=prf, p=p):
                    flux = blk.flux(p)
                    c_down = np.sqrt(flux / k_r)  # downstream recombination
                    c_up = c_down + flux * blk.wall_thickness / diffusivity  # bulk
                    upstream = k_r * (k_s**2 * p - c_up**2)  # upstream surface
                    self.assertAlmostEqual(upstream / flux, 1.0, places=8)

    def test_diffusion_limit(self):
        """Fast surfaces: the flux is P sqrt(p) / (PRF dx)."""
        for prf in (1.0, 50.0):
            with self.subTest(prf=prf):
                blk = SteamGeneratorPermeation(
                    **{
                        **SGP,
                        "recombination_coefficient": 1e6,
                        "permeation_reduction_factor": prf,
                    }
                )
                expected = blk.permeability / (prf * blk.wall_thickness) * np.sqrt(10.0)
                self.assertAlmostEqual(blk.flux(10.0) / expected, 1.0, places=3)

    def test_surface_limit(self):
        """Slow surfaces: the flux is k_r K_S^2 p / 2 and ignores the PRF."""
        for prf in (1.0, 50.0):
            with self.subTest(prf=prf):
                blk = SteamGeneratorPermeation(
                    **{
                        **SGP,
                        "recombination_coefficient": 1e-16,
                        "permeation_reduction_factor": prf,
                    }
                )
                expected = blk.recombination_coefficient * blk.solubility**2 * 10.0 / 2
                self.assertAlmostEqual(blk.flux(10.0) / expected, 1.0, places=4)

    def test_monotonic(self):
        """More partial pressure, more permeation; a barrier lowers it."""
        blk = SteamGeneratorPermeation(**SGP)
        barrier = SteamGeneratorPermeation(
            **{**SGP, "permeation_reduction_factor": 100.0}
        )
        pressures = np.logspace(-4, 4, 17)
        fluxes = [blk.flux(p) for p in pressures]
        self.assertTrue(np.all(np.diff(fluxes) > 0))
        for p in pressures:
            self.assertLess(barrier.flux(p), blk.flux(p))

    def test_simulation(self):
        """In a simulation the output is the area times the flux."""
        blk = SteamGeneratorPermeation(**SGP)
        src = Constant(3.0)
        sim = Simulation(
            [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.1, log=False
        )
        sim.run(0.5)
        self.assertAlmostEqual(blk.outputs[0] / (blk.area * blk.flux(3.0)), 1.0)


class TestDoubleWallPermeation(unittest.TestCase):
    """Test the 'DoubleWallPermeation' block."""

    def test_ports(self):
        """Keeps the ports of the L0 HeatExchangerPermeation, no passthrough."""
        self.assertIsNone(DoubleWallPermeation.input_port_labels)
        self.assertEqual(DoubleWallPermeation.output_port_labels, HX_PORTS)
        self.assertEqual(len(DoubleWallPermeation(**DWP)), 0)

    def test_gap_properties(self):
        blk = DoubleWallPermeation(**DWP)
        self.assertAlmostEqual(blk.sweep_rate, 0.01 * R_GAS * 800.0 / (0.1 * 1e5))
        self.assertAlmostEqual(blk.outer_conductance, 1e-10 * 10.0 / 2e-3)
        self.assertAlmostEqual(blk.gap_partial_pressure(2.0), 2.0 * R_GAS * 8000.0)
        self.assertEqual(blk.gap_partial_pressure(-1.0), 0.0)

    def test_initial_outputs(self):
        """The liquid holds the initial inventory; the empty gap releases nothing."""
        blk = DoubleWallPermeation(**{**DWP, "n_cells": 4, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertEqual(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_steady_state_sieverts(self):
        """Linear inner flux: tanks in series, then a quadratic in sqrt(n_gap)."""
        blk = DoubleWallPermeation(**DWP)
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 3000.0)

        zeta = blk.permeability / (
            blk.mass_transfer_coefficient * blk.solubility * blk.wall_thickness
        )
        rate = blk.specific_area * blk.mass_transfer_coefficient * zeta / (1 + zeta)
        tau = blk.volume / blk.flow_rate
        into_gap = inflow * (1 - (1 + rate * tau / blk.n_cells) ** (-blk.n_cells))
        a = blk.sweep_rate
        b = blk.outer_conductance * np.sqrt(
            R_GAS * blk.gap_temperature / blk.gap_volume
        )
        root = (-b + np.sqrt(b**2 + 4 * a * into_gap)) / (2 * a)  # sqrt(n_gap)

        self.assertAlmostEqual(out[1] / (a * root**2), 1.0, places=5)
        self.assertAlmostEqual(out[2] / (inflow - into_gap), 1.0, places=5)
        self.assertAlmostEqual(out[3] / (b * root), 1.0, places=5)

    def test_mass_balance(self):
        """At steady state the three outlets carry the inflow, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = DoubleWallPermeation(
                    **{**DWP, "solubility_law": law, "solubility": solubility}
                )
                out = run_to_steady(blk, 1e-3, 3000.0)
                self.assertAlmostEqual(np.sum(out[1:]) / 1e-3, 1.0, places=5)

    def test_sweep_limits(self):
        """No sweep: all leaks through the outer wall. Strong sweep: no leak."""
        no_sweep = run_to_steady(
            DoubleWallPermeation(**{**DWP, "sweep_flow": 0.0}), 1e-3, 5e5
        )
        self.assertEqual(no_sweep[1], 0.0)
        self.assertAlmostEqual(no_sweep[3] / (1e-3 - no_sweep[2]), 1.0, places=4)

        strong = run_to_steady(
            DoubleWallPermeation(**{**DWP, "sweep_flow": 1e3}), 1e-3, 3000.0
        )
        self.assertLess(strong[3], 1e-3 * strong[1])

    def test_inner_wall_is_tube_bank(self):
        """The liquid side is the tube bank without a barrier."""
        dwp = run_to_steady(DoubleWallPermeation(**DWP), 1e-3, 3000.0)
        tbp = run_to_steady(
            TubeBankPermeation(
                **{
                    **{k: DWP[k] for k in TBP if k in DWP},
                    "permeation_reduction_factor": 1.0,
                }
            ),
            1e-3,
            3000.0,
        )
        self.assertAlmostEqual(dwp[2] / tbp[2], 1.0, places=6)

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = DoubleWallPermeation(
                    **{**DWP, "solubility_law": law, "solubility": solubility}
                )
                x = np.append(np.linspace(1e-4, 5e-3, blk.n_cells), 1e-2)
                u = np.array([1e-3])
                jac = blk.jac_dyn(x, u, 0.0)
                eps = 1e-9
                fd = np.column_stack(
                    [
                        (
                            blk.func_dyn(x + eps * e, u, 0.0)
                            - blk.func_dyn(x - eps * e, u, 0.0)
                        )
                        / (2 * eps)
                        for e in np.eye(blk.n_cells + 1)
                    ]
                )
                np.testing.assert_allclose(jac, fd, rtol=1e-5, atol=1e-10)

    def test_jacobian_empty_gap(self):
        """The slope of the outer leak stays finite when the gap is empty."""
        blk = DoubleWallPermeation(**DWP)
        jac = blk.jac_dyn(np.zeros(blk.n_cells + 1), np.array([0.0]), 0.0)
        self.assertTrue(np.all(np.isfinite(jac)))
        self.assertLess(jac[-1, -1], 0.0)


if __name__ == "__main__":
    unittest.main()
