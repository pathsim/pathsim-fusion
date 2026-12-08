########################################################################################
##
##                                     TESTS FOR
##                  'tritium/fc_14_plasma_facing_component/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import PlasmaFacingDelayLag

# HELPERS ==============================================================================


def outputs(blk):
    """Outputs of the block as an array, in port order."""
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def run(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow into the block and return its outputs at the end.

    Also integrates the outflow and the loss, so that the mass balance can be
    checked: the second return value is the cumulative outflow plus loss.
    """
    src = Constant(inflow)
    out_int = Integrator()
    loss_int = Integrator()
    sim = Simulation(
        [src, blk, out_int, loss_int],
        [
            Connection(src, blk),
            Connection(blk[1], out_int),
            Connection(blk[2], loss_int),
        ],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return outputs(blk), out_int.outputs[0] + loss_int.outputs[0]


PFC_PORTS = {"inventory": 0, "outflow": 1, "loss": 2}

PFDL = {
    "dead_time": 100.0,
    "lag_time": 50.0,
    "n_stages": 20,
    "steady_fraction": 1.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestPlasmaFacingDelayLag(unittest.TestCase):
    """Test the 'PlasmaFacingDelayLag' block."""

    def test_ports(self):
        """Same ports as the L0 PlasmaFacingComponent, and no passthrough."""
        self.assertIsNone(PlasmaFacingDelayLag.input_port_labels)
        self.assertEqual(PlasmaFacingDelayLag.output_port_labels, PFC_PORTS)
        self.assertEqual(len(PlasmaFacingDelayLag(**PFDL)), 0)

    def test_initial_outputs(self):
        """The initial inventory sits in the wall and decays; nothing leaves yet."""
        blk = PlasmaFacingDelayLag(
            **{**PFDL, "initial_value": 3.0, "decay_constant": 1e-3}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertTrue(np.allclose(outputs(blk), [3.0, 0.0, 3e-3]))

    def test_steady_state(self):
        """Outflow f u and inventory u (tau0 + tau1), for any number of stages."""
        for n_stages, f in [(0, 1.0), (1, 1.0), (20, 1.0), (20, 0.5)]:
            with self.subTest(n_stages=n_stages, f=f):
                blk = PlasmaFacingDelayLag(
                    **{**PFDL, "n_stages": n_stages, "steady_fraction": f}
                )
                out, _ = run(blk, 2.0, 3000.0)
                self.assertAlmostEqual(out[1], 2.0 * f, places=5)
                if f == 1.0:
                    dead_time = PFDL["dead_time"] if n_stages else 0.0
                    expected = 2.0 * (dead_time + PFDL["lag_time"])
                    self.assertAlmostEqual(out[0], expected, places=3)

    def test_two_lags_in_series(self):
        """One stage: the step response is that of two first-order lags."""
        blk = PlasmaFacingDelayLag(**{**PFDL, "n_stages": 1})
        out, _ = run(blk, 2.0, 60.0, dt=0.1)
        t0, t1, t = PFDL["dead_time"], PFDL["lag_time"], 60.0
        expected = 2.0 * (1 - (t0 * np.exp(-t / t0) - t1 * np.exp(-t / t1)) / (t0 - t1))
        self.assertAlmostEqual(out[1], expected, places=4)

    def test_dead_time(self):
        """Many stages: almost nothing leaves before the dead time."""
        blk = PlasmaFacingDelayLag(**{**PFDL, "n_stages": 50})
        out, _ = run(blk, 2.0, 50.0)
        self.assertLess(out[1], 1e-4)
        self.assertAlmostEqual(out[0], 100.0, places=2)

    def test_mass_balance(self):
        """Inventory plus cumulative outflow and loss equals what came in."""
        blk = PlasmaFacingDelayLag(
            **{**PFDL, "decay_constant": 1e-3, "steady_fraction": 0.7}
        )
        out, removed = run(blk, 2.0, 400.0)
        self.assertAlmostEqual(out[0] + removed, 2.0 * 400.0, places=3)


if __name__ == "__main__":
    unittest.main()
