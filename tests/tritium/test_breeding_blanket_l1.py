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
from scipy.optimize import brentq

from pathsim_fusion.tritium import MultiRegionBlanket, WellMixedBlanket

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

MRB = {
    **WMB,
    "structure_residence_time": 50.0,
    "coolant_residence_time": 20.0,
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
        self.assertAlmostEqual(
            blk.outputs[3], blk.wall_area * blk._flux(np.array([c]))[0]
        )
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
        """Henry liquid in the nonlinear regime: the balance closes at steady state."""
        blk = WellMixedBlanket(**WMB)
        inflow = 10.0
        out = run_to_steady(blk, inflow, 400.0)

        def balance(c):
            removal = (blk.flow_rate + blk.decay_constant * blk.volume) * c
            return removal + blk.wall_area * blk._flux(np.array([c]))[0] - inflow

        c = brentq(balance, 0.0, inflow / blk.flow_rate)
        k = blk.mass_transfer_coefficient
        c_star = (blk.permeability / (2 * k * blk.wall_thickness)) ** 2 / blk.solubility
        self.assertGreater(c / c_star, 1.0)
        np.testing.assert_allclose(out[0] / blk.volume, c, rtol=1e-5)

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
        self.assertAlmostEqual(
            blk._flux(c)[0], blk.mass_transfer_coefficient * 0.4, places=9
        )


class TestMultiRegionBlanket(unittest.TestCase):
    """Test the 'MultiRegionBlanket' block."""

    def test_ports(self):
        """L0 BreedingBlanket ports first, then the coolant and region outputs."""
        self.assertIsNone(MultiRegionBlanket.input_port_labels)
        self.assertEqual(
            MultiRegionBlanket.output_port_labels,
            {
                "inventory": 0,
                "outflow": 1,
                "loss": 2,
                "coolant_outflow": 3,
                "breeder_inventory": 4,
                "structure_inventory": 5,
                "coolant_inventory": 6,
            },
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so the block closes no algebraic loop."""
        self.assertEqual(len(MultiRegionBlanket(**MRB)), 0)

    def test_outputs(self):
        """Every output follows from distinct region inventories."""
        blk = MultiRegionBlanket(**MRB)
        x = np.array([3.0, 0.5, 0.2])
        out = blk.func_alg(x, np.array([]), 0.0)
        np.testing.assert_allclose(
            out,
            [
                3.7,
                blk.flow_rate / blk.volume * 3.0,
                blk.decay_constant * 3.7,
                0.2 / blk.coolant_residence_time,
                3.0,
                0.5,
                0.2,
            ],
        )

    def test_initial_value(self):
        """The initial inventory sits in the breeder; wall and coolant start empty."""
        blk = MultiRegionBlanket(**{**MRB, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[4], 2.0)
        self.assertEqual(blk.outputs[5], 0.0)
        self.assertEqual(blk.outputs[6], 0.0)

    def test_jacobian(self):
        """The analytic jacobian matches a finite difference, for both liquids."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = MultiRegionBlanket(
                    **{**MRB, "solubility_law": law, "solubility": solubility}
                )
                x = np.array([7.0, 0.4, 0.1])
                u = np.array([0.3, 0.2])
                h = 1e-6
                fd = np.column_stack(
                    [
                        (
                            blk.func_dyn(x + h * e, u, 0.0)
                            - blk.func_dyn(x - h * e, u, 0.0)
                        )
                        / (2 * h)
                        for e in np.eye(3)
                    ]
                )
                np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), fd, atol=1e-8)

    def test_reduces_to_well_mixed(self):
        """The breeder region behaves as the WellMixedBlanket with the same inputs."""
        well_mixed = WellMixedBlanket(**WMB)
        multi = MultiRegionBlanket(**MRB)
        out_w = run_to_steady(well_mixed, 10.0, 400.0)
        out_m = run_to_steady(multi, 10.0, 400.0)
        np.testing.assert_allclose(out_m[4], out_w[0], rtol=1e-5)
        np.testing.assert_allclose(out_m[1], out_w[1], rtol=1e-5)

    def test_steady_state(self):
        """Wall and coolant hold the permeated flow for their residence times."""
        blk = MultiRegionBlanket(
            **{**MRB, "solubility_law": "sieverts", "solubility": 1e-3}
        )
        out = run_to_steady(blk, 1e-3, 2000.0)

        k = blk.mass_transfer_coefficient
        zeta = blk.permeability / (k * blk.solubility * blk.wall_thickness)
        lam = blk.decay_constant
        rate_wall = blk.wall_area * k * zeta / (1 + zeta)
        c = 1e-3 / (blk.flow_rate + rate_wall + lam * blk.volume)
        permeated = rate_wall * c
        tau_s = blk.structure_residence_time
        tau_c = blk.coolant_residence_time
        structure = permeated * tau_s / (1 + lam * tau_s)
        coolant = structure / tau_s * tau_c / (1 + lam * tau_c)
        np.testing.assert_allclose(
            out[4:], [blk.volume * c, structure, coolant], rtol=1e-5
        )

    def test_mass_balance(self):
        """Inventory change equals the inflow minus outflow, coolant removal and loss."""
        blk = MultiRegionBlanket(**MRB)
        src = Constant(2.0)
        sim = Simulation(
            [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.05, log=False
        )
        sim.run(30.0)
        blk.update(sim.time)
        x = blk.engine.get()
        rate = np.sum(blk.func_dyn(x, np.array([2.0]), sim.time))
        out = blk.outputs
        self.assertAlmostEqual(rate, 2.0 - out[1] - out[2] - out[3], places=10)
        self.assertAlmostEqual(out[0], out[4] + out[5] + out[6], places=12)


if __name__ == "__main__":
    unittest.main()
