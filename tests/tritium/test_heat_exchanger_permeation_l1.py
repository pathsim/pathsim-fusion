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
from scipy.constants import R
from scipy.optimize import brentq

from pathsim_fusion.tritium import DoubleWallPermeation, SteamGeneratorPermeation
from pathsim_fusion.tritium.fc_13_heat_exchanger_permeation.l1_steam_generator_permeation import (
    surface_wall_flux,
)
from pathsim_fusion.utils import wall_flux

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
    "outer_wall_solubility": 0.5,
    "outer_wall_recombination_coefficient": 1e-9,
    "outer_permeation_reduction_factor": 1.0,
    "n_cells": 10,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestSteamGeneratorPermeation(unittest.TestCase):
    """Test the 'SteamGeneratorPermeation' block."""

    def test_ports(self):
        """Partial pressure in, permeation rate out, with passthrough."""
        self.assertEqual(
            SteamGeneratorPermeation.input_port_labels, {"partial_pressure": 0}
        )
        self.assertEqual(SteamGeneratorPermeation.output_port_labels, {"permeated": 0})
        self.assertEqual(len(SteamGeneratorPermeation(**SGP)), 1)

    def test_flux_at_zero_pressure(self):
        """No pressure, no flux; the slope there is the surface limit k_r K_S^2 / 2."""
        blk = SteamGeneratorPermeation(**SGP)
        flux, derivative = blk._flux(0.0)
        self.assertEqual(flux, 0.0)
        self.assertAlmostEqual(derivative / (1e-9 * 0.5**2 / 2), 1.0, places=12)

    def test_quartic_root(self):
        """The flux is k_r K_S^2 v^2 p with v the positive root of the quartic."""

        def quartic(v, w):
            return w**2 * v**4 + 2 * w * v**3 + 2 * v**2 - 1

        for prf in (1.0, 50.0):
            for p in (1e-6, 1.0, 1e3, 1e8):
                with self.subTest(prf=prf, p=p):
                    w = prf * 1e-9 * 0.5**2 * np.sqrt(p) * 3e-3 / 1e-11
                    v = brentq(quartic, 0.0, 1 / np.sqrt(2), (w,), 1e-16)
                    flux, _ = surface_wall_flux(p, 1e-11, 3e-3, 0.5, 1e-9, prf)
                    self.assertAlmostEqual(flux / (1e-9 * 0.5**2 * v**2 * p), 1.0, 10)

    def test_derivative(self):
        """The derivative matches central finite differences, through p = 0."""
        blk = SteamGeneratorPermeation(**SGP)
        for p in (-1.0, 1e-3, 1.0, 1e3, 1e6):
            with self.subTest(p=p):
                h = 1e-6 * max(abs(p), 1e-2)
                numeric = (blk._flux(p + h)[0] - blk._flux(p - h)[0]) / (2 * h)
                self.assertAlmostEqual(blk._flux(p)[1] / numeric, 1.0, places=6)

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
                    flux, _ = blk._flux(p)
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
                self.assertAlmostEqual(blk._flux(10.0)[0] / expected, 1.0, places=3)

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
                self.assertAlmostEqual(blk._flux(10.0)[0] / expected, 1.0, places=4)

    def test_monotonic(self):
        """More partial pressure, more permeation; a barrier lowers it."""
        blk = SteamGeneratorPermeation(**SGP)
        barrier = SteamGeneratorPermeation(
            **{**SGP, "permeation_reduction_factor": 100.0}
        )
        pressures = np.logspace(-4, 4, 17)
        fluxes = [blk._flux(p)[0] for p in pressures]
        self.assertTrue(np.all(np.diff(fluxes) > 0))
        for p in pressures:
            self.assertLess(barrier._flux(p)[0], blk._flux(p)[0])

    def test_simulation(self):
        """In a simulation the output is the area times the flux."""
        blk = SteamGeneratorPermeation(**SGP)
        src = Constant(3.0)
        sim = Simulation(
            [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.1, log=False
        )
        sim.run(0.5)
        self.assertAlmostEqual(blk.outputs[0] / (blk.area * blk._flux(3.0)[0]), 1.0)


class TestDoubleWallPermeation(unittest.TestCase):
    """Test the 'DoubleWallPermeation' block."""

    def test_ports(self):
        """Keeps the ports of the L0 HeatExchangerPermeation, no passthrough."""
        self.assertIsNone(DoubleWallPermeation.input_port_labels)
        self.assertEqual(DoubleWallPermeation.output_port_labels, HX_PORTS)
        self.assertEqual(len(DoubleWallPermeation(**DWP)), 0)

    def test_gap_properties(self):
        blk = DoubleWallPermeation(**DWP)
        self.assertAlmostEqual(blk.pressure_per_mol, R * 800.0 / 0.1)
        self.assertAlmostEqual(blk.sweep_rate, 0.01 * R * 800.0 / (0.1 * 1e5))

    def test_initial_outputs(self):
        """The liquid holds the initial inventory; the empty gap releases nothing."""
        blk = DoubleWallPermeation(**{**DWP, "n_cells": 4, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertEqual(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_inner_flux_series_resistance(self):
        """The inner flux closes film and wall against the gap back-pressure.

        Film k (c - c_i) and wall (P_m / delta) (sqrt(p_i) - sqrt(p)) carry the
        same flux, with c_i = K_S sqrt(p_i) or K_H p_i, solved here numerically
        for sqrt(p_i). At p = 0 the flux is utils.wall_flux.
        """

        def residual(s, c, p, k, beta, solubility, exponent):
            return k * (c - solubility * s**exponent) - beta * (s - np.sqrt(p))

        c = np.array([1e-3, 0.1, 1.0])
        for law, solubility, exponent in (("henry", 5.3e-7, 2), ("sieverts", 1e-3, 1)):
            blk = DoubleWallPermeation(
                **{**DWP, "solubility_law": law, "solubility": solubility}
            )
            k = blk.mass_transfer_coefficient
            beta = blk.permeability / blk.wall_thickness
            for p in (0.0, 2.0, 1e3, 3e5):
                with self.subTest(law=law, p=p):
                    flux, _, _ = blk._inner_flux(c, p)
                    args = (p, k, beta, solubility, exponent)
                    s_i = np.array(
                        [brentq(residual, 0.0, 1e6, (c_k, *args), 1e-15) for c_k in c]
                    )
                    np.testing.assert_allclose(
                        flux, beta * (s_i - np.sqrt(p)), rtol=1e-6
                    )
            flux, _, _ = blk._inner_flux(c, 0.0)
            reference, _ = wall_flux(
                c, k, blk.permeability, blk.wall_thickness, law, solubility
            )
            np.testing.assert_allclose(flux, reference, rtol=1e-12)

    def test_steady_state_sieverts(self):
        """Steady state against a hand solution of the cells and the gap.

        For a Sieverts liquid each cell relaxes linearly to K_S sqrt(p), so the
        tritium into the gap follows from N tanks in series for a given gap
        pressure p, and p closes the gap balance with the sweep and the outer wall.
        """
        inflow = 1e-3
        blk = DoubleWallPermeation(**DWP)
        k, k_s = DWP["mass_transfer_coefficient"], DWP["solubility"]
        beta = DWP["permeability"] / blk.wall_thickness
        conductance = k * beta / (k * k_s + beta)
        tau_cell = blk.volume / blk.flow_rate / DWP["n_cells"]
        decay = (1 + blk.specific_area * conductance * tau_cell) ** -DWP["n_cells"]
        c_in = inflow / blk.flow_rate

        def outlets(p, sweep_flow):
            """Tritium into the gap, swept, returned and leaked at the gap pressure p."""
            c_out = k_s * np.sqrt(p) + (c_in - k_s * np.sqrt(p)) * decay
            leak, _ = surface_wall_flux(p, 1e-10, 2e-3, 0.5, 1e-9, 1.0)
            return (
                blk.flow_rate * (c_in - c_out),
                2 * sweep_flow * p / DWP["gap_pressure"],
                blk.flow_rate * c_out,
                DWP["outer_wall_area"] * leak,
            )

        def gap_balance(p, sweep_flow):
            into_gap, swept, _, leaked = outlets(p, sweep_flow)
            return into_gap - swept - leaked

        for sweep_flow in (0.01, 1.0):
            with self.subTest(sweep_flow=sweep_flow):
                blk = DoubleWallPermeation(**{**DWP, "sweep_flow": sweep_flow})
                out = run_to_steady(blk, inflow, 3000.0)
                p = brentq(gap_balance, 0.0, (c_in / k_s) ** 2, (sweep_flow,), 1e-12)
                _, swept, returned, leaked = outlets(p, sweep_flow)
                self.assertAlmostEqual(
                    blk.pressure_per_mol * blk.engine.get()[-1] / p, 1.0, places=5
                )
                np.testing.assert_allclose(
                    out[1:], [swept, returned, leaked], rtol=1e-5
                )

    def test_mass_balance(self):
        """At steady state the three outlets carry the inflow, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = DoubleWallPermeation(
                    **{**DWP, "solubility_law": law, "solubility": solubility}
                )
                out = run_to_steady(blk, 1e-3, 3000.0)
                self.assertAlmostEqual(np.sum(out[1:]) / 1e-3, 1.0, places=5)

    def test_closed_gap_equilibrium(self):
        """No sweep and no outer leak: the gap comes to equilibrium with the inlet.

        The liquid then leaves as it came, and the gap holds the pressure at
        which the liquid at the inlet concentration is in equilibrium, c_in / K_H
        for a Henry liquid and (c_in / K_S)^2 for a Sieverts liquid.
        """
        inflow = 1e-5
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = DoubleWallPermeation(
                    **{
                        **DWP,
                        "solubility_law": law,
                        "solubility": solubility,
                        "sweep_flow": 0.0,
                        "outer_wall_recombination_coefficient": 0.0,
                    }
                )
                out = run_to_steady(blk, inflow, 3e6, dt=10.0)
                c_in = inflow / blk.flow_rate
                p = c_in / solubility if law == "henry" else (c_in / solubility) ** 2
                n_gap = p * DWP["gap_volume"] / (R * DWP["gap_temperature"])
                self.assertEqual(out[1], 0.0)
                self.assertEqual(out[3], 0.0)
                self.assertAlmostEqual(out[2] / inflow, 1.0, places=5)
                self.assertAlmostEqual(
                    out[0] / (blk.volume * c_in + 2 * n_gap), 1.0, places=4
                )

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            for n_gap in (1e-2, 1e-6):
                with self.subTest(law=law, n_gap=n_gap):
                    blk = DoubleWallPermeation(
                        **{**DWP, "solubility_law": law, "solubility": solubility}
                    )
                    x = np.append(np.linspace(1e-4, 5e-3, blk.n_cells), n_gap)
                    u = np.array([1e-3])
                    steps = np.append(np.full(blk.n_cells, 1e-9), 1e-3 * n_gap)
                    jac = blk.jac_dyn(x, u, 0.0)
                    fd = np.column_stack(
                        [
                            (
                                blk.func_dyn(x + h * e, u, 0.0)
                                - blk.func_dyn(x - h * e, u, 0.0)
                            )
                            / (2 * h)
                            for e, h in zip(np.eye(blk.n_cells + 1), steps)
                        ]
                    )
                    np.testing.assert_allclose(jac, fd, rtol=1e-5, atol=1e-10)

    def test_jacobian_empty_gap(self):
        """At an empty gap the jacobian is finite, and the outer wall keeps its slope."""
        blk = DoubleWallPermeation(**DWP)
        jac = blk.jac_dyn(np.zeros(blk.n_cells + 1), np.array([0.0]), 0.0)
        self.assertTrue(np.all(np.isfinite(jac)))
        _, slope = surface_wall_flux(0.0, 1e-10, 2e-3, 0.5, 1e-9, 1.0)
        expected = -DWP["outer_wall_area"] * slope / 2 * blk.pressure_per_mol
        self.assertAlmostEqual(jac[-1, -1] / (expected - blk.sweep_rate), 1.0, 12)


if __name__ == "__main__":
    unittest.main()
