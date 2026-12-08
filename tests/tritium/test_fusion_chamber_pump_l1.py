########################################################################################
##
##                                     TESTS FOR
##                       'tritium/fc_03_fusion_chamber_pump/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Adder, Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import BatchCryopump

# HELPERS ==============================================================================

# Hauer et al. (2007) cycle: 8 pumps, 4 open at a time
BCP = {
    "n_pumps": 8,
    "pumping_time": 600.0,
    "regeneration_time": 600.0,
    "release_time": 100.0,
    "dir_fraction": 0.3,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}


def periodic_inventories(params, inflow, phases):
    """Pump inventories in the periodic steady state at the given cycle phases."""
    n_open = params["n_pumps"] * params["pumping_time"]
    n_open /= params["pumping_time"] + params["regeneration_time"]
    collected = inflow * params["pumping_time"] / n_open
    decay = np.exp(-params["regeneration_time"] / params["release_time"])
    peak = collected / (1 - decay)
    residual = peak * decay
    return np.where(
        phases < params["pumping_time"],
        residual + inflow / n_open * phases,
        peak * np.exp(-(phases - params["pumping_time"]) / params["release_time"]),
    )


# TESTS ================================================================================


class TestBatchCryopump(unittest.TestCase):
    """Test the 'BatchCryopump' block."""

    def test_ports(self):
        """L0 FusionChamberPump ports first, then the largest pump inventory."""
        self.assertIsNone(BatchCryopump.input_port_labels)
        self.assertEqual(
            BatchCryopump.output_port_labels,
            {
                "inventory": 0,
                "recycled": 1,
                "exhaust": 2,
                "loss": 3,
                "max_pump_inventory": 4,
            },
        )
        self.assertEqual(len(BatchCryopump(**BCP)), 0)

    def test_phases(self):
        """Half the pumps pump at any time; each switches when its phase starts."""
        blk = BatchCryopump(**BCP)
        for t in (0.0, 75.0, 150.0, 599.0, 1234.5, 1e5 + 17.0):
            with self.subTest(t=t):
                self.assertEqual(np.count_nonzero(blk.pumping(t)), 4)
        # pump 1 starts pumping at 150 s, pump 0 stops at 600 s
        self.assertFalse(blk.pumping(149.9)[1])
        self.assertTrue(blk.pumping(150.0)[1])
        self.assertTrue(blk.pumping(599.9)[0])
        self.assertFalse(blk.pumping(600.0)[0])
        self.assertTrue(blk.pumping(1200.0)[0])

    def test_events(self):
        """One scheduled event per distinct switch time in the cycle."""
        blk = BatchCryopump(**BCP)
        starts = sorted(evt.t_start for evt in blk.events)
        self.assertTrue(np.allclose(starts, np.arange(8) * 150.0))
        for evt in blk.events:
            self.assertEqual(evt.t_period, 1200.0)

    def test_initial_outputs(self):
        """Regenerating pumps release their share of the initial inventory."""
        blk = BatchCryopump(**{**BCP, "initial_value": 8.0, "decay_constant": 0.01})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        released = 4 * 1.0 / 100.0
        self.assertAlmostEqual(blk.outputs[0], 8.0)
        self.assertAlmostEqual(blk.outputs[1], 0.3 * released)
        self.assertAlmostEqual(blk.outputs[2], 0.7 * released)
        self.assertAlmostEqual(blk.outputs[3], 0.01 * 8.0)
        self.assertAlmostEqual(blk.outputs[4], 1.0)

    def test_jacobian(self):
        """The analytic jacobian matches finite differences."""
        blk = BatchCryopump(**{**BCP, "decay_constant": 0.01})
        x = np.linspace(1.0, 8.0, 8)
        u = np.array([2.0, 3.0])
        jac = blk.jac_dyn(x, u, 300.0)
        f0 = blk.func_dyn(x, u, 300.0)
        for j in range(8):
            dx = np.zeros(8)
            dx[j] = 1e-6
            column = (blk.func_dyn(x + dx, u, 300.0) - f0) / 1e-6
            self.assertTrue(np.allclose(jac[:, j], column, atol=1e-6))

    def test_periodic_steady_state(self):
        """After many cycles the pump inventories follow the analytic cycle."""
        blk = BatchCryopump(**BCP)
        src = Constant(1.0)
        sim = Simulation(
            [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=1.0, log=False
        )
        sim.run(12000.0)

        phases = np.mod(-np.arange(8) * 150.0, 1200.0)
        expected = periodic_inventories(BCP, 1.0, phases)
        self.assertAlmostEqual(
            blk.outputs[0], np.sum(expected), delta=1e-4 * np.sum(expected)
        )
        self.assertAlmostEqual(
            blk.outputs[4], np.max(expected), delta=1e-4 * np.max(expected)
        )

    def test_mass_balance(self):
        """Inflow equals the change of inventory plus everything released or lost."""
        blk = BatchCryopump(**{**BCP, "initial_value": 4.0, "decay_constant": 1e-4})
        src = Constant(2.0)
        total = Adder()
        acc = Integrator()
        sim = Simulation(
            [src, blk, total, acc],
            [
                Connection(src, blk),
                Connection(blk[1], total[0]),
                Connection(blk[2], total[1]),
                Connection(blk[3], total[2]),
                Connection(total, acc),
            ],
            Solver=ESDIRK43,
            dt=1.0,
            log=False,
        )
        sim.run(3000.0)
        balance = blk.outputs[0] - 4.0 + acc.outputs[0]
        self.assertAlmostEqual(balance, 2.0 * 3000.0, delta=1e-2)


if __name__ == "__main__":
    unittest.main()
