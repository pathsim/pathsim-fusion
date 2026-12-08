########################################################################################
##
##                                     TESTS FOR
##                            'tritium/fc_18_stack/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import StackReleaseDose

# HELPERS ==============================================================================


def run_releases(blk, release_ht, release_hto, duration, dt=0.1):
    """Feed constant HT and HTO releases into the block and return its outputs."""
    src_ht, src_hto = Constant(release_ht), Constant(release_hto)
    sim = Simulation(
        [src_ht, src_hto, blk],
        [Connection(src_ht, blk[0]), Connection(src_hto, blk[1])],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# distinct values so that a swapped form or port fails
SRD = {
    "dose_factor_ht": 4.49e-5,
    "dose_factor_hto": 1.86e-6,
    "accounting_period": 10.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestStackReleaseDose(unittest.TestCase):
    """Test the 'StackReleaseDose' block."""

    def test_ports(self):
        """L0 Stack outputs first, then the period releases and the dose."""
        self.assertEqual(
            StackReleaseDose.input_port_labels, {"release_ht": 0, "release_hto": 1}
        )
        self.assertEqual(
            StackReleaseDose.output_port_labels,
            {
                "inventory": 0,
                "loss": 1,
                "cumulative_ht": 2,
                "cumulative_hto": 3,
                "dose": 4,
            },
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(StackReleaseDose(**SRD)), 0)

    def test_initial_outputs(self):
        """Initial release is cumulative only; the period starts empty."""
        blk = StackReleaseDose(**{**SRD, "decay_constant": 0.1, "initial_value": 4.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        np.testing.assert_allclose(blk.outputs[0], 4.0)
        np.testing.assert_allclose(blk.outputs[1], 0.4)
        np.testing.assert_allclose(
            [blk.outputs[2], blk.outputs[3], blk.outputs[4]], 0.0
        )

    def test_period_release_and_dose(self):
        """Within one period the releases integrate and the dose sums the forms."""
        out = run_releases(
            StackReleaseDose(**{**SRD, "accounting_period": 100.0}), 1.0, 3.0, 5.0
        )
        np.testing.assert_allclose(out[0], 20.0, rtol=1e-8)
        np.testing.assert_allclose(out[1], 0.0)
        np.testing.assert_allclose(out[2], 5.0, rtol=1e-8)
        np.testing.assert_allclose(out[3], 15.0, rtol=1e-8)
        np.testing.assert_allclose(out[4], 4.49e-5 * 5.0 + 1.86e-6 * 15.0, rtol=1e-8)

    def test_period_reset(self):
        """The period release restarts each period; the cumulative one does not."""
        out = run_releases(StackReleaseDose(**SRD), 1.0, 3.0, 25.0)
        np.testing.assert_allclose(out[0], 100.0, rtol=1e-8)
        np.testing.assert_allclose(out[2], 5.0, rtol=1e-6)
        np.testing.assert_allclose(out[3], 15.0, rtol=1e-6)
        np.testing.assert_allclose(out[4], 4.49e-5 * 5.0 + 1.86e-6 * 15.0, rtol=1e-6)

    def test_decay(self):
        """Cumulative release with decay follows (u/lambda)(1 - exp(-lambda t))."""
        lam = 0.05
        out = run_releases(
            StackReleaseDose(
                **{**SRD, "decay_constant": lam, "accounting_period": 1000.0}
            ),
            1.0,
            3.0,
            40.0,
            dt=0.01,
        )
        expected = 4.0 / lam * (1 - np.exp(-lam * 40.0))
        np.testing.assert_allclose(out[0], expected, rtol=1e-4)
        np.testing.assert_allclose(out[1], lam * expected, rtol=1e-4)
        # the period release counts what left the stack, without decay
        np.testing.assert_allclose(out[2], 40.0, rtol=1e-8)
        np.testing.assert_allclose(out[3], 120.0, rtol=1e-8)


if __name__ == "__main__":
    unittest.main()
