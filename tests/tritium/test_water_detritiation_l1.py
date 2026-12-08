########################################################################################
##
##                                     TESTS FOR
##         'tritium/fc_15_water_detritiation_system/l1_water_detritiation_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import WaterDetritiationCECE

# HELPERS ==============================================================================


def run(blk, inflow, duration, dt=10.0):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=dt, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


WDS_PORTS = {"inventory": 0, "outflow": 1, "loss": 2, "release": 3}

# ITER-like CECE: 30 Nm3/h electrolyser module, 38 L of water, ISS draw 280 mol/h
CECE = {
    "n_stages": 10,
    "separation_factor": 4.63,
    "electrolysis_separation_factor": 5.0,
    "gas_flow": 0.37,
    "liquid_flow": 0.45,
    "iss_flow": 0.078,
    "electrolyser_holdup": 2111.0,
    "decay_constant": 1.78e-9,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestWaterDetritiationCECE(unittest.TestCase):
    """Test the 'WaterDetritiationCECE' block."""

    def test_ports(self):
        """L0 water detritiation ports, plus the release to the stack."""
        self.assertIsNone(WaterDetritiationCECE.input_port_labels)
        self.assertEqual(WaterDetritiationCECE.output_port_labels, WDS_PORTS)

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(WaterDetritiationCECE(**CECE)), 0)

    def test_detritiation_factor(self):
        """Kremser factor is the geometric sum of A^k, and N + 1 at A = 1."""
        blk = WaterDetritiationCECE(**CECE)
        a = blk.separation_factor * blk.liquid_flow / blk.gas_flow
        expected = np.sum(a ** np.arange(blk.n_stages + 1))
        self.assertAlmostEqual(blk.detritiation_factor / expected, 1.0)

        blk = WaterDetritiationCECE(**{**CECE, "liquid_flow": 0.37 / 4.63})
        self.assertAlmostEqual(blk.detritiation_factor, CECE["n_stages"] + 1)

        blk = WaterDetritiationCECE(**{**CECE, "n_stages": 0})
        self.assertAlmostEqual(blk.detritiation_factor, 1.0)

    def test_outputs(self):
        """Outputs from the electrolyser fraction and the column factor."""
        blk = WaterDetritiationCECE(**{**CECE, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        y_bottom = 2.0 / (2111.0 * 5.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[1], 0.078 * y_bottom)
        self.assertAlmostEqual(blk.outputs[2], 1.78e-9 * 2.0)
        self.assertAlmostEqual(
            blk.outputs[3], 0.37 * y_bottom / blk.detritiation_factor
        )

    def test_transient(self):
        """Linear ODE: the inventory follows (u / k)(1 - exp(-k t))."""
        blk = WaterDetritiationCECE(**CECE)
        inflow, duration = 1e-6, 1e5
        out = run(blk, inflow, duration, dt=100.0)
        k = blk.removal_rate
        expected = inflow / k * (1 - np.exp(-k * duration))
        self.assertAlmostEqual(out[0] / expected, 1.0, places=4)

    def test_steady_state_balance(self):
        """At steady state the feed leaves by the ISS, the stack and decay."""
        blk = WaterDetritiationCECE(**{**CECE, "n_stages": 1})
        inflow = 1e-6
        out = run(blk, inflow, 5e6, dt=1000.0)
        self.assertAlmostEqual(out[0] / (inflow / blk.removal_rate), 1.0, places=5)
        self.assertAlmostEqual((out[1] + out[2] + out[3]) / inflow, 1.0, places=5)
        self.assertGreater(out[3], 0.0)


if __name__ == "__main__":
    unittest.main()
