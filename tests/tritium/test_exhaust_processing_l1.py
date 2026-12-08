########################################################################################
##
##                                     TESTS FOR
##              'tritium/fc_05_tokamak_exhaust_processing/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import ExhaustDecontaminationChain

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=dt, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# ITER-like chain: permeator, impurity processing, PERMCAT
EDC = {
    "residence_times": [96.0, 2400.0, 600.0],
    "decontamination_factors": [150.0, 64.0, 10.0],
    "decay_constant": 0.0,
    "initial_value": [0.0, 0.0, 0.0],
}

# TESTS ================================================================================


class TestExhaustDecontaminationChain(unittest.TestCase):
    """Test the 'ExhaustDecontaminationChain' block."""

    def test_ports(self):
        """L0 ports first at their L0 indices, then the waste."""
        self.assertIsNone(ExhaustDecontaminationChain.input_port_labels)
        self.assertEqual(
            ExhaustDecontaminationChain.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "waste": 3},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(ExhaustDecontaminationChain(**EDC)), 0)

    def test_initial_outputs(self):
        """Each step releases I_k / tau_k, split by 1 / DF_k."""
        blk = ExhaustDecontaminationChain(
            **{**EDC, "decay_constant": 1e-3, "initial_value": [1.0, 2.0, 3.0]}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        leaving = np.array([1.0 / 96.0, 2.0 / 2400.0, 3.0 / 600.0])
        onward = 1 / np.array([150.0, 64.0, 10.0])
        self.assertAlmostEqual(blk.outputs[0], 6.0)
        self.assertAlmostEqual(blk.outputs[1], np.sum((1 - onward) * leaving))
        self.assertAlmostEqual(blk.outputs[2], 6e-3)
        self.assertAlmostEqual(blk.outputs[3], leaving[2] / 10.0)

    def test_jacobian(self):
        """The analytic jacobian matches finite differences of the rhs."""
        blk = ExhaustDecontaminationChain(**{**EDC, "decay_constant": 1e-4})
        x = np.array([0.3, 1.2, 0.7])
        u = np.array([0.5, 0.25])
        f0 = blk.op_dyn(x, u, 0.0)
        eps = 1e-6
        numeric = np.column_stack(
            [(blk.op_dyn(x + eps * e, u, 0.0) - f0) / eps for e in np.eye(3)]
        )
        np.testing.assert_allclose(blk.op_dyn.jac_x(x, u, 0.0), numeric, atol=1e-8)

    def test_steady_state(self):
        """Steady inventory is sum of in_k tau_k, waste is inflow / prod(DF)."""
        blk = ExhaustDecontaminationChain(**EDC)
        out = run_to_steady(blk, 2.0, 40000.0)
        inventory = 2.0 * (96.0 + 2400.0 / 150.0 + 600.0 / (150.0 * 64.0))
        waste = 2.0 / (150.0 * 64.0 * 10.0)
        self.assertAlmostEqual(out[0] / inventory, 1.0, places=4)
        self.assertAlmostEqual(out[3] / waste, 1.0, places=4)
        self.assertAlmostEqual(out[1] + out[2] + out[3], 2.0, places=4)

    def test_steady_state_with_decay(self):
        """With decay, each step holds in_k / (1 / tau_k + lambda)."""
        lam = 1e-4
        blk = ExhaustDecontaminationChain(**{**EDC, "decay_constant": lam})
        out = run_to_steady(blk, 1.0, 40000.0)
        rates = 1 / np.array([96.0, 2400.0, 600.0])
        onward = 1 / np.array([150.0, 64.0, 10.0])
        inv = np.zeros(3)
        feed = 1.0
        for k in range(3):
            inv[k] = feed / (rates[k] + lam)
            feed = onward[k] * rates[k] * inv[k]
        self.assertAlmostEqual(out[0] / inv.sum(), 1.0, places=4)
        self.assertAlmostEqual(out[2], lam * inv.sum(), places=6)
        self.assertAlmostEqual(out[1] + out[2] + out[3], 1.0, places=4)

    def test_single_step(self):
        """One step with DF = 1 sends everything to the waste, as a plain tank."""
        blk = ExhaustDecontaminationChain(
            residence_times=[50.0],
            decontamination_factors=[1.0],
            decay_constant=0.0,
            initial_value=[0.0],
        )
        out = run_to_steady(blk, 1.0, 2000.0)
        self.assertAlmostEqual(out[0], 50.0, places=3)
        self.assertAlmostEqual(out[1], 0.0, places=8)
        self.assertAlmostEqual(out[3], 1.0, places=5)


if __name__ == "__main__":
    unittest.main()
