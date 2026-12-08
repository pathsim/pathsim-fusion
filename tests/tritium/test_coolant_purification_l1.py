########################################################################################
##
##                                     TESTS FOR
##                    'tritium/fc_12_coolant_purification/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import BypassCoolantPurification

# HELPERS ==============================================================================


def run_with_balance(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow, integrate outflow and loss, return the end state.

    Returns the outputs of the block and the cumulative outflow and loss.
    """
    src = Constant(inflow)
    int_out = Integrator()
    int_loss = Integrator()
    sim = Simulation(
        [src, blk, int_out, int_loss],
        [
            Connection(src, blk),
            Connection(blk[1], int_out),
            Connection(blk[2], int_loss),
        ],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    outputs = np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])
    return outputs, int_out.outputs[0], int_loss.outputs[0]


# helium-cooled loop of Franza (2013), Sec. 3
FRANZA = {
    "coolant_mass": 22600.0,
    "coolant_flow": 2400.0,
    "bypass_fraction": 0.001,
    "efficiency": 0.95,
    "leak_rate": 0.0,
    "coolant_pressure": 8.0e6,
    "coolant_molar_mass": 4.0026e-3,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# small loop with a short residence time, for fast simulations
BYPASS = {
    "coolant_mass": 100.0,
    "coolant_flow": 10.0,
    "bypass_fraction": 0.1,
    "efficiency": 0.5,
    "leak_rate": 1e-4,
    "coolant_pressure": 8.0e6,
    "coolant_molar_mass": 4.0026e-3,
    "decay_constant": 2e-4,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestBypassCoolantPurification(unittest.TestCase):
    """Test the 'BypassCoolantPurification' block."""

    def test_ports(self):
        """L0 CoolantPurification ports plus the partial pressure, no passthrough."""
        self.assertIsNone(BypassCoolantPurification.input_port_labels)
        self.assertEqual(
            BypassCoolantPurification.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "partial_pressure": 3},
        )
        self.assertEqual(len(BypassCoolantPurification(**BYPASS)), 0)

    def test_franza_residence_time(self):
        """Franza (2013) loop: the tritium stays about 2.75 h in the coolant."""
        blk = BypassCoolantPurification(**FRANZA)
        self.assertAlmostEqual(blk.tau / 3600, 2.75, places=2)

    def test_initial_outputs(self):
        """Outputs follow from the initial inventory."""
        blk = BypassCoolantPurification(**{**BYPASS, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        moles_coolant = BYPASS["coolant_mass"] / BYPASS["coolant_molar_mass"]
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[1], 2.0 / blk.tau)
        self.assertAlmostEqual(blk.outputs[2], (1e-4 + 2e-4) * 2.0)
        self.assertAlmostEqual(blk.outputs[3], 8.0e6 * 2.0 / moles_coolant)

    def test_steady_state(self):
        """At steady state the inflow leaves as outflow plus loss."""
        blk = BypassCoolantPurification(**BYPASS)
        out, _, _ = run_with_balance(blk, 3.0, 5000.0)
        rate = 1 / blk.tau + 1e-4 + 2e-4
        self.assertAlmostEqual(out[0] * rate / 3.0, 1.0, places=5)
        self.assertAlmostEqual((out[1] + out[2]) / 3.0, 1.0, places=5)

    def test_mass_balance(self):
        """During the transient, inventory plus what left equals what came in."""
        blk = BypassCoolantPurification(**{**BYPASS, "initial_value": 50.0})
        out, cum_out, cum_loss = run_with_balance(blk, 0.5, 300.0)
        self.assertAlmostEqual(out[0] + cum_out + cum_loss, 50.0 + 0.5 * 300.0, 4)


if __name__ == "__main__":
    unittest.main()
