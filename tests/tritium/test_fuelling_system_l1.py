########################################################################################
##
##                                     TESTS FOR
##                    'tritium/fc_02_fuelling_system/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.special import gammainc

from pathsim_fusion.tritium import PelletFuellingSplit, PelletInjectionLine

# HELPERS ==============================================================================


def outputs(blk):
    """Return the outputs of the block as an array, in port order."""
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def run(blk, inputs, duration, dt=1.0):
    """Feed constant values into the input ports and return the outputs at the end."""
    sources = [Constant(value) for value in np.atleast_1d(inputs)]
    connections = [Connection(src, blk[i]) for i, src in enumerate(sources)]
    sim = Simulation([*sources, blk], connections, Solver=ESDIRK43, dt=dt, log=False)
    sim.run(duration)
    return outputs(blk)


# Coleman et al. (2019), Table 2
PFS = {
    "freeze_time": 1800.0,
    "n_tanks": 10,
    "fuelling_efficiency": 0.7,
    "pump_efficiency": 0.6,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# residence times are placeholders, the thesis gives volumes only
PIL = {
    "manifold_residence_time": 600.0,
    "liquefier_residence_time": 300.0,
    "extruder_residence_time": 200.0,
    "n_cells": 5,
    "loss_fraction": 0.2,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestPelletFuellingSplit(unittest.TestCase):
    """Test the 'PelletFuellingSplit' block."""

    def test_ports(self):
        """The L0 FuellingSystem ports come first, so the block can replace it."""
        self.assertIsNone(PelletFuellingSplit.input_port_labels)
        self.assertEqual(
            PelletFuellingSplit.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "vessel_gas": 3, "recovered": 4},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so the block closes no algebraic loop."""
        self.assertEqual(len(PelletFuellingSplit(**PFS)), 0)

    def test_initial_outputs(self):
        """Initial inventory is spread over the tanks; the last tank feeds the split."""
        blk = PelletFuellingSplit(
            **{**PFS, "n_tanks": 4, "initial_value": 2.0, "decay_constant": 0.1}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        released = 4 / 1800.0 * 0.5
        expected = [
            2.0,
            0.7 * released,
            0.2,
            0.4 * 0.3 * released,
            0.6 * 0.3 * released,
        ]
        np.testing.assert_allclose(outputs(blk), expected, rtol=1e-12)

    def test_balance(self):
        """The rhs equals inflow minus every outflow, for any state."""
        blk = PelletFuellingSplit(**{**PFS, "n_tanks": 5, "decay_constant": 1e-3})
        x = np.array([0.3, 1.2, 0.0, 2.5, 0.7])
        u = np.array([0.4, 0.1])
        out = blk.func_alg(x, u, 0.0)
        self.assertAlmostEqual(np.sum(blk.func_dyn(x, u, 0.0)), 0.5 - np.sum(out[1:]))

    def test_jacobian(self):
        """The analytic jacobian matches finite differences."""
        blk = PelletFuellingSplit(**{**PFS, "n_tanks": 4, "decay_constant": 1e-3})
        x = np.array([0.3, 1.2, 0.5, 2.5])
        u = np.array([0.4])
        h = 1e-6
        numeric = np.column_stack(
            [
                (blk.func_dyn(x + h * e, u, 0.0) - blk.func_dyn(x - h * e, u, 0.0))
                / (2 * h)
                for e in np.eye(4)
            ]
        )
        np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), numeric, atol=1e-9)

    def test_steady_state(self):
        """At steady state the inventory is feed times freeze time, and the split holds."""
        blk = PelletFuellingSplit(**PFS)
        out = run(blk, 2.0, 30000.0, dt=10.0)
        np.testing.assert_allclose(
            out, [2.0 * 1800.0, 1.4, 0.0, 0.24, 0.36], rtol=1e-6, atol=1e-9
        )

    def test_delay_is_erlang(self):
        """A step through N tanks leaves as the Erlang distribution of mean t_f."""
        for n_tanks in (1, 10):
            with self.subTest(n_tanks=n_tanks):
                blk = PelletFuellingSplit(
                    **{**PFS, "n_tanks": n_tanks, "fuelling_efficiency": 1.0}
                )
                out = run(blk, 1.0, 1800.0)
                self.assertAlmostEqual(out[1], gammainc(n_tanks, n_tanks), places=4)

    def test_decay(self):
        """With decay, the inventory and the outflow drop and decay is the loss."""
        lam = 1e-4
        blk = PelletFuellingSplit(**{**PFS, "n_tanks": 1, "decay_constant": lam})
        out = run(blk, 1.0, 50000.0, dt=10.0)
        inventory = 1.0 / (1 / 1800.0 + lam)
        np.testing.assert_allclose(out[0], inventory, rtol=1e-5)
        np.testing.assert_allclose(out[2], lam * inventory, rtol=1e-5)
        np.testing.assert_allclose(np.sum(out[1:]), 1.0, rtol=1e-5)


class TestPelletInjectionLine(unittest.TestCase):
    """Test the 'PelletInjectionLine' block."""

    def test_ports(self):
        """The L0 FuellingSystem outputs come first, so the block can replace it."""
        self.assertEqual(
            PelletInjectionLine.input_port_labels,
            {"inflow": 0, "puff_in": 1, "dwell": 2},
        )
        self.assertEqual(
            PelletInjectionLine.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "puff_out": 3},
        )

    def test_passthrough(self):
        """The puff and the dwell input reach the outputs directly."""
        self.assertEqual(len(PelletInjectionLine(**PIL)), 1)

    def test_initial_outputs(self):
        """Initial inventory starts in the manifold; the puff passes through."""
        blk = PelletInjectionLine(
            **{**PIL, "initial_value": 2.0, "decay_constant": 0.1}
        )
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 0.3
        blk.inputs[1] = 0.7
        blk.update(0.0)
        np.testing.assert_allclose(outputs(blk), [2.0, 0.0, 0.2, 0.7], rtol=1e-12)

    def test_pellet_fraction(self):
        """Burn sends 1 - f of the extruded fuel to the plasma, dwell sends none."""
        blk = PelletInjectionLine(**PIL)
        x = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5])
        extruded = 5 / 200.0 * 1.5
        for dwell, fraction in [(0.0, 0.8), (1.0, 0.0)]:
            with self.subTest(dwell=dwell):
                out = blk.func_alg(x, np.array([0.0, 0.0, dwell]), 0.0)
                self.assertAlmostEqual(out[1], fraction * extruded)

    def test_balance(self):
        """The rhs equals inflow minus pellets and decay; the puff is not held."""
        blk = PelletInjectionLine(**{**PIL, "decay_constant": 1e-3})
        x = np.array([0.3, 1.2, 0.0, 2.5, 0.7, 0.4, 0.9])
        for dwell in (0.0, 0.3, 1.0):
            with self.subTest(dwell=dwell):
                u = np.array([0.5, 0.8, dwell])
                out = blk.func_alg(x, u, 0.0)
                self.assertAlmostEqual(
                    np.sum(blk.func_dyn(x, u, 0.0)), 0.5 - out[1] - out[2]
                )

    def test_jacobian(self):
        """The analytic jacobian matches finite differences, in burn and dwell."""
        blk = PelletInjectionLine(**{**PIL, "n_cells": 3, "decay_constant": 1e-3})
        x = np.array([0.3, 1.2, 0.5, 2.5, 0.8])
        h = 1e-6
        for dwell in (0.0, 1.0):
            with self.subTest(dwell=dwell):
                u = np.array([0.4, 0.1, dwell])
                numeric = np.column_stack(
                    [
                        (
                            blk.func_dyn(x + h * e, u, 0.0)
                            - blk.func_dyn(x - h * e, u, 0.0)
                        )
                        / (2 * h)
                        for e in np.eye(5)
                    ]
                )
                np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), numeric, atol=1e-9)

    def test_steady_state(self):
        """In burn every pellet fed leaves, and the returned loss raises the hold-up."""
        blk = PelletInjectionLine(**PIL)
        out = run(blk, [2.0, 0.5, 0.0], 30000.0, dt=10.0)
        inventory = 2.0 * (600.0 + 300.0 + 200.0) / (1 - 0.2)
        np.testing.assert_allclose(
            out, [inventory, 2.0, 0.0, 0.5], rtol=1e-5, atol=1e-9
        )

    def test_dwell(self):
        """In dwell no pellets leave and the feed accumulates in the line."""
        blk = PelletInjectionLine(**PIL)
        out = run(blk, [2.0, 0.5, 1.0], 1000.0, dt=10.0)
        np.testing.assert_allclose(out, [2000.0, 0.0, 0.0, 0.5], rtol=1e-6, atol=1e-9)

    def test_dead_time(self):
        """With a short manifold and liquefier, the extruder delays like N tanks."""
        blk = PelletInjectionLine(
            **{
                **PIL,
                "manifold_residence_time": 1e-3,
                "liquefier_residence_time": 1e-3,
                "loss_fraction": 0.0,
            }
        )
        out = run(blk, [1.0, 0.0, 0.0], 200.0, dt=0.1)
        self.assertAlmostEqual(out[1], gammainc(5, 5), places=3)


if __name__ == "__main__":
    unittest.main()
