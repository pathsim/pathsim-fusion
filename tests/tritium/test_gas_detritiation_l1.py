########################################################################################
##
##                                     TESTS FOR
##                    'tritium/fc_16_gas_detritiation_system/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import GasDetritiationOxidiserDryer

# HELPERS ==============================================================================


def run_with_totals(blk, inflow_ht, inflow_hto, duration):
    """Feed constant HT and HTO into the block and integrate every flow output.

    Returns the block and the time integrals of outputs 1 to 4.
    """
    src_ht = Constant(inflow_ht)
    src_hto = Constant(inflow_hto)
    totals = [Integrator() for _ in range(4)]
    connections = [Connection(src_ht, blk[0]), Connection(src_hto, blk[1])]
    connections += [Connection(blk[i + 1], totals[i]) for i in range(4)]
    sim = Simulation(
        [src_ht, src_hto, blk, *totals],
        connections,
        Solver=ESDIRK43,
        dt=1.0,
        log=False,
    )
    sim.run(duration)
    return np.array([total.outputs[0] for total in totals])


GDS_PORTS = {
    "inventory": 0,
    "outflow": 1,
    "release_ht": 2,
    "release_hto": 3,
    "loss": 4,
}

# catalyst at 673 K (Longhurst 1989), dryer in the ITER design range
GOD = {
    "conversion_factor": 220.0,
    "decontamination_factor": 1.0e3,
    "water_inflow": 0.1,
    "bed_capacity": 100.0,
    "regeneration_time": 50.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestGasDetritiationOxidiserDryer(unittest.TestCase):
    """Test the 'GasDetritiationOxidiserDryer' block."""

    def test_ports(self):
        self.assertEqual(
            GasDetritiationOxidiserDryer.input_port_labels,
            {"inflow_ht": 0, "inflow_hto": 1},
        )
        self.assertEqual(GasDetritiationOxidiserDryer.output_port_labels, GDS_PORTS)

    def test_passthrough(self):
        """The releases to the stack follow the inputs directly."""
        self.assertEqual(len(GasDetritiationOxidiserDryer(**GOD)), 1)

    def test_outputs(self):
        """Distinct inputs and a decaying initial inventory: check every output."""
        blk = GasDetritiationOxidiserDryer(
            **{**GOD, "decay_constant": 1e-3, "initial_value": 3.0}
        )
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 1.0
        blk.inputs[1] = 2.0
        blk.update(0.0)
        cf, df = GOD["conversion_factor"], GOD["decontamination_factor"]
        self.assertAlmostEqual(blk.outputs[0], 3.0)
        self.assertEqual(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], 1.0 / cf)
        self.assertAlmostEqual(blk.outputs[3], (2.0 + 1.0 - 1.0 / cf) / df)
        self.assertAlmostEqual(blk.outputs[4], 3e-3)

    def test_beds_swap_when_full(self):
        """Between swaps the active bed fills linearly, the other one empties."""
        blk = GasDetritiationOxidiserDryer(**GOD)
        run_with_totals(blk, 1.0, 2.0, 1100.0)
        captured = (2.0 + 1.0 - 1.0 / GOD["conversion_factor"]) * (
            1 - 1 / GOD["decontamination_factor"]
        )
        t_fill = GOD["bed_capacity"] / GOD["water_inflow"]
        active, water, regenerating = blk.engine.get()
        self.assertAlmostEqual(water, 0.1 * (1100.0 - t_fill), places=6)
        self.assertAlmostEqual(active, captured * (1100.0 - t_fill), places=4)
        expected = captured * t_fill * np.exp(-(1100.0 - t_fill) / 50.0)
        np.testing.assert_allclose(regenerating, expected, rtol=1e-3)

    def test_no_swap_before_full(self):
        blk = GasDetritiationOxidiserDryer(**GOD)
        totals = run_with_totals(blk, 1.0, 2.0, 900.0)
        self.assertEqual(blk.engine.get()[2], 0.0)
        self.assertEqual(totals[0], 0.0)

    def test_mass_balance(self):
        """Over several swaps, with decay: inflow = inventory + all outflows."""
        blk = GasDetritiationOxidiserDryer(
            **{**GOD, "decay_constant": 1e-4, "initial_value": 5.0}
        )
        totals = run_with_totals(blk, 1.0, 2.0, 3500.0)
        self.assertGreater(totals[0], 0.0)
        self.assertGreater(totals[3], 0.0)
        self.assertAlmostEqual(
            blk.outputs[0] + np.sum(totals), 5.0 + 3.0 * 3500.0, places=4
        )


if __name__ == "__main__":
    unittest.main()
