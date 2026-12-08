########################################################################################
##
##                                     TESTS FOR
##                 'tritium/fc_04_direct_internal_recycling/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim.solvers import EUF

from pathsim_fusion.tritium import DirectRecyclingSplit

# HELPERS ==============================================================================

SPECIES_IN = {"n_H_in": 0, "n_D_in": 1, "n_T_in": 2, "n_He_in": 3, "n_Z_in": 4}

# distinct decoy values on every species port, so a swapped port fails loudly
FEED = [1.0, 2.0, 3.0, 4.0, 5.0]

DRS = {"efficiency": 0.8, "cutoff_pressure": 1.0}


def outputs_of(blk, inputs):
    """Set the inputs of the bare block, update it and return its outputs."""
    blk.set_solver(EUF, parent=None)
    for i, value in enumerate(inputs):
        blk.inputs[i] = value
    blk.update(0.0)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# TESTS ================================================================================


class TestDirectRecyclingSplit(unittest.TestCase):
    """Test the 'DirectRecyclingSplit' block."""

    def test_ports(self):
        self.assertEqual(
            DirectRecyclingSplit.input_port_labels, {**SPECIES_IN, "p_in": 5}
        )
        self.assertEqual(
            DirectRecyclingSplit.output_port_labels,
            {
                "perm_H": 0,
                "perm_D": 1,
                "perm_T": 2,
                "ret_H": 3,
                "ret_D": 4,
                "ret_T": 5,
                "ret_He": 6,
                "ret_Z": 7,
            },
        )

    def test_init(self):
        blk = DirectRecyclingSplit(**DRS)
        self.assertEqual(blk.efficiency, 0.8)
        self.assertEqual(blk.cutoff_pressure, 1.0)

    def test_passthrough(self):
        """The outputs follow the inputs directly, with no state in between."""
        self.assertEqual(len(DirectRecyclingSplit(**DRS)), 1)

    def test_split_above_cutoff(self):
        """Each hydrogen isotope is split by the efficiency; He and Z stay."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 2.0])
        expected = [0.8, 1.6, 2.4, 0.2, 0.4, 0.6, 4.0, 5.0]
        np.testing.assert_allclose(out, expected, rtol=1e-12)

    def test_cutoff(self):
        """Below the cut-off pressure everything goes to the retentate."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 0.5])
        np.testing.assert_allclose(out, [0, 0, 0, *FEED], rtol=1e-12)

    def test_at_cutoff(self):
        """The foil pump still works at exactly the cut-off pressure."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 1.0])
        self.assertAlmostEqual(out[2], 0.8 * 3.0)

    def test_species_balance(self):
        """Permeate plus retentate equals the feed, species by species."""
        for eta in (0.0, 0.3, 1.0):
            with self.subTest(efficiency=eta):
                blk = DirectRecyclingSplit(efficiency=eta, cutoff_pressure=1.0)
                out = outputs_of(blk, [*FEED, 10.0])
                np.testing.assert_allclose(out[0:3] + out[3:6], FEED[0:3])
                np.testing.assert_allclose(out[6:8], FEED[3:5])

    def test_runtime_edit(self):
        """A changed efficiency is used at the next update."""
        blk = DirectRecyclingSplit(**DRS)
        blk.efficiency = 0.5
        out = outputs_of(blk, [*FEED, 2.0])
        self.assertAlmostEqual(out[2], 1.5)


if __name__ == "__main__":
    unittest.main()
