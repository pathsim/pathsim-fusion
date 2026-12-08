########################################################################################
##
##                                     TESTS FOR
##                       'tritium/fc_09_secondary_pump' (L1 blocks)
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import CryoViscousCompressor, LiquidRingPumpCascade

# CONSTANTS ============================================================================

R = 8.314462618  # molar gas constant [J/mol/K]

# DIRL loop of Schwenzer 2024, Table A.1
LRP = {
    "ring_volume": 52.5,
    "transfer_volume": 5.4,
    "ring_pumping_speed": 1.197,
    "transfer_pumping_speed": 0.532,
    "temperature": 300.0,
    "minimum_ring_pressure": 100.0,
    "initial_value": [0.0] * 10,
}

# two units taking turns, 1000 s phases (Day 2013 cycle)
CVC = {
    "n_units": 2,
    "accumulation_time": 1000.0,
    "regeneration_time": 1000.0,
    "release_time": 100.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# distinct inflows per species, so a swapped port shows up [mol/s]
FLOWS = [0.01, 0.2, 0.15, 0.02, 0.005]

# HELPERS ==============================================================================


def outputs(blk):
    """Return all outputs of the block as an array."""
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def run_lrp(blk, flows, duration):
    """Feed constant species inflows into the cascade and run it."""
    srcs = [Constant(v) for v in flows]
    connections = [Connection(s, blk[i]) for i, s in enumerate(srcs)]
    sim = Simulation(srcs + [blk], connections, Solver=ESDIRK43, dt=1.0, log=False)
    sim.run(duration)
    return outputs(blk)


def run_cvc(blk, inflow, duration):
    """Feed a constant inflow into the compressor; return it and the released total."""
    src = Constant(inflow)
    released = Integrator()
    sim = Simulation(
        [src, blk, released],
        [Connection(src, blk), Connection(blk[1], released)],
        Solver=ESDIRK43,
        dt=1.0,
        log=False,
    )
    sim.run(duration)
    return outputs(blk), released.outputs[0]


# TESTS ================================================================================


class TestLiquidRingPumpCascade(unittest.TestCase):
    """Test the 'LiquidRingPumpCascade' block."""

    def test_ports(self):
        species = ["H", "D", "T", "He", "Z"]
        self.assertEqual(
            LiquidRingPumpCascade.input_port_labels,
            {f"n_{sp}_in": i for i, sp in enumerate(species)},
        )
        self.assertEqual(
            LiquidRingPumpCascade.output_port_labels,
            {
                **{f"n_{sp}_out": i for i, sp in enumerate(species)},
                "p_ring": 5,
                "p_transfer": 6,
                "inventory": 7,
            },
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(LiquidRingPumpCascade(**LRP)), 0)

    def test_initial_outputs(self):
        """Pressures count hydrogen as diatomic; outflows come from the transfer line."""
        initial = [1.0, 2.0, 3.0, 0.5, 0.2, 0.3, 0.4, 0.5, 0.1, 0.05]
        blk = LiquidRingPumpCascade(**{**LRP, "initial_value": initial})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        out = outputs(blk)
        rate_t = 0.532 / 5.4
        np.testing.assert_allclose(out[:5], rate_t * np.array(initial[5:]))
        self.assertAlmostEqual(out[5], (3.0 + 0.5 + 0.2) * R * 300.0 / 52.5)
        self.assertAlmostEqual(out[6], (0.6 + 0.1 + 0.05) * R * 300.0 / 5.4)
        self.assertAlmostEqual(out[7], 3.0 + 0.5)

    def test_jacobian(self):
        """The analytic jacobian matches finite differences above and below p_min."""
        blk = LiquidRingPumpCascade(**LRP)
        func, jac = blk.op_dyn._func, blk.op_dyn._jac_x
        u = np.zeros(5)
        for scale in (1.0, 1e-3):
            with self.subTest(scale=scale):
                x = scale * np.array(
                    [1.0, 2.0, 3.0, 0.5, 0.2, 0.3, 0.4, 0.5, 0.1, 0.05]
                )
                eps = 1e-7 * scale
                fd = np.array(
                    [
                        (func(x + eps * e, u, 0) - func(x - eps * e, u, 0)) / (2 * eps)
                        for e in np.eye(10)
                    ]
                ).T
                np.testing.assert_allclose(jac(x, u, 0), fd, atol=1e-6)

    def test_steady_state(self):
        """Steady state: outflows equal inflows, pressures and inventory analytic."""
        out = run_lrp(LiquidRingPumpCascade(**LRP), FLOWS, 2000.0)
        np.testing.assert_allclose(out[:5], FLOWS, rtol=1e-5)

        molecules = 0.5 * sum(FLOWS[:3]) + sum(FLOWS[3:])
        p_ring = molecules * R * 300.0 / 1.197 + 100.0
        p_transfer = molecules * R * 300.0 / 0.532
        self.assertAlmostEqual(out[5] / p_ring, 1.0, places=5)
        self.assertAlmostEqual(out[6] / p_transfer, 1.0, places=5)

        ring_t = FLOWS[2] * 52.5 / 1.197 * p_ring / (p_ring - 100.0)
        transfer_t = FLOWS[2] * 5.4 / 0.532
        self.assertAlmostEqual(out[7] / (ring_t + transfer_t), 1.0, places=5)

    def test_dwell_holds_ring_pressure(self):
        """With no inflow the ring line settles at p_min and the transfer line empties."""
        initial = [0.0, 5.0, 5.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0]
        blk = LiquidRingPumpCascade(**{**LRP, "initial_value": initial})
        out = run_lrp(blk, [0.0] * 5, 3000.0)
        self.assertAlmostEqual(out[5], 100.0, places=4)
        self.assertAlmostEqual(out[6], 0.0, places=4)
        # the ring line keeps the D/T split of its initial content
        ring_t = 100.0 * 52.5 / (R * 300.0)
        self.assertAlmostEqual(out[7], ring_t, places=4)

    def test_linear_pumps(self):
        """With p_min = 0 the two lines are linear tanks in series."""
        n0 = 2.0
        initial = [0.0, 0.0, n0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        blk = LiquidRingPumpCascade(
            **{**LRP, "minimum_ring_pressure": 0.0, "initial_value": initial}
        )
        t = 60.0
        out = run_lrp(blk, [0.0] * 5, t)
        a, b = 1.197 / 52.5, 0.532 / 5.4
        ring = n0 * np.exp(-a * t)
        transfer = n0 * a / (b - a) * (np.exp(-a * t) - np.exp(-b * t))
        self.assertAlmostEqual(out[7] / (ring + transfer), 1.0, places=3)
        self.assertAlmostEqual(out[2] / (b * transfer), 1.0, places=3)


class TestCryoViscousCompressor(unittest.TestCase):
    """Test the 'CryoViscousCompressor' block."""

    def test_ports(self):
        """The ports are those of the L0 SecondaryPump."""
        self.assertIsNone(CryoViscousCompressor.input_port_labels)
        self.assertEqual(
            CryoViscousCompressor.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(CryoViscousCompressor(**CVC)), 0)

    def test_phases_at_start(self):
        """Units are staggered over the cycle; phases wrap around its end."""
        self.assertEqual(list(CryoViscousCompressor(**CVC).accumulating), [True, False])
        four = CryoViscousCompressor(
            **{**CVC, "n_units": 4, "accumulation_time": 500.0}
        )
        self.assertEqual(list(four.accumulating), [True, False, False, True])

    def test_initial_outputs(self):
        """Regenerating units release, every unit decays."""
        blk = CryoViscousCompressor(
            **{**CVC, "decay_constant": 1e-3, "initial_value": 4.0}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        out = outputs(blk)
        self.assertAlmostEqual(out[0], 4.0)
        self.assertAlmostEqual(out[1], 2.0 / 100.0)
        self.assertAlmostEqual(out[2], 4e-3)

    def test_jacobian(self):
        """The jacobian is diagonal: release for regenerating units, decay for all."""
        blk = CryoViscousCompressor(**{**CVC, "decay_constant": 1e-3})
        jac = blk.op_dyn._jac_x(np.ones(2), np.zeros(1), 0.0)
        np.testing.assert_allclose(jac, np.diag([-1e-3, -1e-2 - 1e-3]))

    def test_cycle(self):
        """One unit freezes the inflow, then releases it with the release time."""
        out, _ = run_cvc(CryoViscousCompressor(**CVC), 0.1, 1000.0)
        self.assertAlmostEqual(out[0], 100.0, places=6)

        blk = CryoViscousCompressor(**CVC)
        run_cvc(blk, 0.1, 2000.0)
        state = blk.engine.state
        self.assertAlmostEqual(state[1], 100.0, places=6)
        self.assertAlmostEqual(state[0] / (100.0 * np.exp(-10.0)), 1.0, places=2)

    def test_overlapping_units(self):
        """Several units accumulating share the inflow; phases switch after t_acc."""
        params = {
            **CVC,
            "n_units": 4,
            "accumulation_time": 1500.0,
            "regeneration_time": 500.0,
        }
        blk = CryoViscousCompressor(**params)
        self.assertEqual(list(blk.accumulating), [True, False, True, True])
        run_cvc(blk, 0.3, 100.0)
        np.testing.assert_allclose(blk.engine.state, [10.0, 0.0, 10.0, 10.0])

        blk = CryoViscousCompressor(**params)
        run_cvc(blk, 0.3, 600.0)
        self.assertEqual(list(blk.accumulating), [True, True, False, True])

    def test_single_unit(self):
        """With no unit accumulating, the inflow goes to the regenerating unit."""
        blk = CryoViscousCompressor(**{**CVC, "n_units": 1})
        run_cvc(blk, 0.1, 2000.0)
        expected = 0.1 * 100.0 + (100.0 - 10.0) * np.exp(-10.0)
        self.assertAlmostEqual(blk.engine.state[0], expected, places=3)

    def test_mass_balance(self):
        """Over many cycles, inventory plus released equals what came in."""
        out, released = run_cvc(CryoViscousCompressor(**CVC), 0.1, 20500.0)
        self.assertAlmostEqual(out[0] + released, 0.1 * 20500.0, places=6)

    def test_reset(self):
        """Reset restores the state and the phases at t = 0."""
        blk = CryoViscousCompressor(**CVC)
        run_cvc(blk, 0.1, 1500.0)
        self.assertEqual(list(blk.accumulating), [False, True])
        blk.reset()
        self.assertEqual(list(blk.accumulating), [True, False])
        np.testing.assert_allclose(blk.engine.state, [0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
