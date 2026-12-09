########################################################################################
##
##                                     TESTS FOR
##                    'tritium/fc_10_breeding_blanket/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import WellMixedBlanket

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.1, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# FLiBe-like blanket behind a nickel wall (Rader et al. 2018 wall and liquid)
WMB = {
    "volume": 10.0,
    "flow_rate": 0.5,
    "wall_area": 50.0,
    "wall_thickness": 2e-3,
    "mass_transfer_coefficient": 1e-4,
    "permeability": 4.3e-10,
    "solubility_law": "henry",
    "solubility": 5.3e-7,
    "decay_constant": 1e-3,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestWellMixedBlanket(unittest.TestCase):
    """Test the 'WellMixedBlanket' block."""

    def test_ports(self):
        """L0 BreedingBlanket ports, plus the wall flux to the coolant."""
        self.assertIsNone(WellMixedBlanket.input_port_labels)
        self.assertEqual(
            WellMixedBlanket.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "permeated": 3},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so the block closes no algebraic loop."""
        self.assertEqual(len(WellMixedBlanket(**WMB)), 0)

    def test_initial_outputs(self):
        """Every output follows from the initial concentration."""
        blk = WellMixedBlanket(**{**WMB, "initial_value": 4.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        c = 4.0 / blk.volume
        self.assertAlmostEqual(blk.outputs[0], 4.0)
        self.assertAlmostEqual(blk.outputs[1], blk.flow_rate * c)
        self.assertAlmostEqual(blk.outputs[2], blk.decay_constant * 4.0)
        flux, _ = blk._flux(np.array([c]))
        self.assertAlmostEqual(blk.outputs[3], blk.wall_area * flux[0])
        self.assertGreater(blk.outputs[3], 0.0)

    def test_jacobian(self):
        """The analytic jacobian matches a finite difference, for both liquids."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = WellMixedBlanket(
                    **{**WMB, "solubility_law": law, "solubility": solubility}
                )
                x = np.array([0.7])
                u = np.array([0.3, 0.2])
                h = 1e-7
                fd = blk.func_dyn(x + h, u, 0.0) - blk.func_dyn(x - h, u, 0.0)
                fd = fd / (2 * h)
                self.assertAlmostEqual(blk.jac_dyn(x, u, 0.0)[0, 0], fd[0], places=6)

    def test_sieverts_steady_state(self):
        """Linear flux: the steady concentration is the inflow over the total rate."""
        blk = WellMixedBlanket(
            **{**WMB, "solubility_law": "sieverts", "solubility": 1e-3}
        )
        out = run_to_steady(blk, 1e-3, 400.0)

        k = blk.mass_transfer_coefficient
        zeta = blk.permeability / (k * blk.solubility * blk.wall_thickness)
        rate = (
            blk.flow_rate
            + blk.wall_area * k * zeta / (1 + zeta)
            + blk.decay_constant * blk.volume
        )
        c = 1e-3 / rate
        np.testing.assert_allclose(
            out,
            [
                blk.volume * c,
                blk.flow_rate * c,
                blk.decay_constant * blk.volume * c,
                blk.wall_area * k * zeta / (1 + zeta) * c,
            ],
            rtol=1e-5,
        )

    def test_henry_steady_state(self):
        """Henry liquid in the nonlinear regime: steady state against a hand solution.

        With the interface pressure p_i, the film and the wall carry the same
        flux, J = k (c - K_H p_i) = (P_m / delta) sqrt(p_i), so c is
        K_H s^2 + J / k with s = sqrt(p_i), and the steady balance
        inflow = (Q + lambda V) c + A J is a quadratic in s.
        """
        blk = WellMixedBlanket(**WMB)
        inflow = 10.0
        out = run_to_steady(blk, inflow, 400.0)

        k, K_H = WMB["mass_transfer_coefficient"], WMB["solubility"]
        conductance = WMB["permeability"] / WMB["wall_thickness"]
        removal = WMB["flow_rate"] + WMB["decay_constant"] * WMB["volume"]
        a = removal * K_H
        b = removal * conductance / k + WMB["wall_area"] * conductance
        s = (-b + np.sqrt(b**2 + 4 * a * inflow)) / (2 * a)
        flux = conductance * s
        c = K_H * s**2 + flux / k

        # nonlinear regime: the film and the wall both carry a share of the drop
        self.assertGreater(K_H * s**2 / c, 0.1)
        self.assertGreater(flux / k / c, 0.1)
        np.testing.assert_allclose(
            out,
            [
                WMB["volume"] * c,
                WMB["flow_rate"] * c,
                WMB["decay_constant"] * WMB["volume"] * c,
                WMB["wall_area"] * flux,
            ],
            rtol=1e-5,
        )

    def test_henry_impermeable_wall(self):
        """A wall without permeability gives no flux and no NaN."""
        blk = WellMixedBlanket(**{**WMB, "permeability": 0.0})
        flux, derivative = blk._flux(np.array([0.0, 1.0]))
        np.testing.assert_array_equal(flux, [0.0, 0.0])
        np.testing.assert_array_equal(derivative, [0.0, 0.0])

    def test_mass_balance(self):
        """Inventory change equals the inflow minus outflow, loss and permeated."""
        blk = WellMixedBlanket(**WMB)
        src = Constant(2.0)
        sim = Simulation(
            [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.05, log=False
        )
        sim.run(5.0)
        blk.update(sim.time)
        x = blk.engine.get()
        rate = blk.func_dyn(x, np.array([2.0]), sim.time)[0] * blk.volume
        out = blk.outputs
        self.assertAlmostEqual(rate, 2.0 - out[1] - out[2] - out[3], places=10)

    def test_film_limited(self):
        """A very permeable wall leaves the liquid film as the only resistance."""
        blk = WellMixedBlanket(
            **{**WMB, "solubility_law": "sieverts", "solubility": 1e-3}
        )
        blk.permeability = 1e3
        c = np.array([0.4])
        flux, _ = blk._flux(c)
        self.assertAlmostEqual(flux[0], blk.mass_transfer_coefficient * 0.4, places=9)
