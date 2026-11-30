########################################################################################
##
##                                  TESTS FOR
##                         'power.pulsed_power_source.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Integrator
from pathsim.solvers import ESDIRK43, RKCK54

from pathsim_fusion.power import PulsedPowerSource

# TESTS ================================================================================


class TestPulsedPowerSource(unittest.TestCase):
    """Test the 'PulsedPowerSource' block, the pulse and dwell power schedule."""

    def _state(self, blk, t):
        """Power and plasma state of 'blk' at time 't'."""
        blk.update(t)
        return blk.outputs[0], blk.outputs[1]

    def test_init(self):
        """Defaults are the ARC-like cycle and every parameter is stored."""
        blk = PulsedPowerSource()
        self.assertEqual(blk.P_pulse, 630e6)
        self.assertEqual(blk.f_dwell, 0.01)
        self.assertEqual(blk.t_burn, 1800.0)
        self.assertEqual(blk.t_dwell, 120.0)
        self.assertEqual(blk.t_ramp_up, 100.0)
        self.assertEqual(blk.t_ramp_down, 100.0)
        self.assertEqual(blk.t_start, 1800.0)

        blk = PulsedPowerSource(
            P_pulse=1.0,
            f_dwell=0.2,
            t_burn=10.0,
            t_dwell=3.0,
            t_ramp_up=2.0,
            t_ramp_down=1.0,
            t_start=5.0,
        )
        self.assertEqual(
            (
                blk.P_pulse,
                blk.f_dwell,
                blk.t_burn,
                blk.t_dwell,
                blk.t_ramp_up,
                blk.t_ramp_down,
                blk.t_start,
            ),
            (1.0, 0.2, 10.0, 3.0, 2.0, 1.0, 5.0),
        )

    def test_invalid_parameters(self):
        """Negative, out-of-range, NaN and zero-length cycles are rejected."""
        cases = [
            {"P_pulse": -1.0},
            {"P_pulse": float("nan")},
            {"f_dwell": -0.1},
            {"f_dwell": 1.1},
            {"f_dwell": float("nan")},
            {"t_burn": -1.0},
            {"t_dwell": -1.0},
            {"t_ramp_up": -1.0},
            {"t_ramp_down": -1.0},
            {"t_start": -1.0},
            {"t_start": float("nan")},
            {"t_burn": 0.0, "t_dwell": 0.0, "t_ramp_up": 0.0, "t_ramp_down": 0.0},
        ]
        for kwargs in cases:
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                PulsedPowerSource(**kwargs)

        # boundary values are allowed
        PulsedPowerSource(P_pulse=0.0, f_dwell=0.0)
        PulsedPowerSource(f_dwell=1.0, t_start=0.0)

    def test_ports(self):
        """No inputs, power on port 0, plasma state on port 1, no passthrough."""
        blk = PulsedPowerSource()
        self.assertEqual(blk.input_port_labels, {})
        self.assertEqual(blk.output_port_labels, {"P": 0, "burn": 1})
        self.assertEqual(len(blk), 0)

    def test_initial_outputs(self):
        """Outputs are set at construction, so they are valid before any update."""
        blk = PulsedPowerSource(P_pulse=2.0, t_start=0.0, t_ramp_down=0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0 * 0.01)
        self.assertAlmostEqual(blk.outputs[1], 0.0)

    def test_waveform(self):
        """Power and state against hand-derived values through two cycles."""
        # period 1 + 3 + 2 + 10 = 16, first ramp-down at 5
        blk = PulsedPowerSource(
            P_pulse=100.0,
            f_dwell=0.2,
            t_burn=10.0,
            t_dwell=3.0,
            t_ramp_up=2.0,
            t_ramp_down=1.0,
            t_start=5.0,
        )
        cases = [
            (0.0, 1.0),  # before t_start
            (4.9, 1.0),
            (5.0, 1.0),  # start of ramp-down
            (5.25, 0.75),
            (6.0, 0.0),  # start of dwell
            (8.9, 0.0),
            (9.0, 0.0),  # start of ramp-up
            (9.5, 0.25),
            (10.5, 0.75),
            (11.0, 1.0),  # start of burn
            (20.9, 1.0),
            (21.5, 0.5),  # second ramp-down
            (23.0, 0.0),
            (26.0, 0.5),  # second ramp-up
            (5.0 + 16.0 * 100 + 2.0, 0.0),  # dwell of a late cycle
            (5.0 + 16.0 * 100 + 7.0, 1.0),  # burn of a late cycle
        ]
        for t, g in cases:
            with self.subTest(t=t):
                P, burn = self._state(blk, t)
                self.assertAlmostEqual(burn, g)
                self.assertAlmostEqual(P, 100.0 * (0.2 + 0.8 * g))

    def test_zero_ramps(self):
        """Without ramps the power steps between the two levels."""
        blk = PulsedPowerSource(
            P_pulse=1.0, t_ramp_up=0.0, t_ramp_down=0.0, t_dwell=120.0, t_start=0.0
        )
        self.assertAlmostEqual(self._state(blk, 0.0)[1], 0.0)
        self.assertAlmostEqual(self._state(blk, 119.9)[1], 0.0)
        self.assertAlmostEqual(self._state(blk, 120.0)[1], 1.0)
        self.assertAlmostEqual(self._state(blk, 1919.9)[1], 1.0)
        self.assertAlmostEqual(self._state(blk, 1920.0)[1], 0.0)

    def test_events(self):
        """One schedule per distinct corner, repeating with the cycle period."""
        blk = PulsedPowerSource()
        self.assertEqual(
            [e.t_start for e in blk.events], [1800.0, 1900.0, 2020.0, 2120.0]
        )
        for e in blk.events:
            self.assertEqual(e.t_period, 2120.0)

        # zero-length phases give no duplicate corners
        blk = PulsedPowerSource(t_ramp_up=0.0, t_ramp_down=0.0, t_start=0.0)
        self.assertEqual([e.t_start for e in blk.events], [0.0, 120.0])
        blk = PulsedPowerSource(t_burn=0.0, t_start=0.0)
        self.assertEqual([e.t_start for e in blk.events], [0.0, 100.0, 220.0])

        # two instances do not share events
        a, b = PulsedPowerSource(), PulsedPowerSource()
        self.assertTrue(all(ea is not eb for ea, eb in zip(a.events, b.events)))

    def test_runtime_edit(self):
        """Editing a parameter rebuilds the events and is validated."""
        blk = PulsedPowerSource()
        blk.t_dwell = 300.0
        self.assertEqual(
            [e.t_start for e in blk.events], [1800.0, 1900.0, 2200.0, 2300.0]
        )
        self.assertEqual(blk.events[0].t_period, 2300.0)
        self.assertAlmostEqual(self._state(blk, 2150.0)[1], 0.0)

        with self.assertRaises(ValueError):
            blk.t_burn = -5.0

    def test_colliva_cycle_energy(self):
        """Energy and burn time over the seven-cycle ARC run of Colliva (2025).

        A 500 s steady phase, then seven cycles of 2120 s, ending at 15340 s,
        the end of the last pulse in Colliva's Table 3.23.
        """
        P, f = 630e6, 0.01
        energy = P * 500.0 + 7 * P * (1800.0 + f * 120.0 + (1.0 + f) * 100.0)
        burn_time = 500.0 + 7 * (1800.0 + 100.0)

        for Solver in [RKCK54, ESDIRK43]:
            with self.subTest(Solver=Solver.__name__):
                src = PulsedPowerSource(t_start=500.0)
                E, B = Integrator(), Integrator()
                sim = Simulation(
                    [src, E, B],
                    [Connection(src[0], E), Connection(src[1], B)],
                    Solver=Solver,
                    dt=50.0,
                    log=False,
                )
                sim.run(15340.0)
                self.assertAlmostEqual(sim.time, 15340.0)
                np.testing.assert_allclose(E.outputs[0], energy, rtol=1e-8)
                np.testing.assert_allclose(B.outputs[0], burn_time, rtol=1e-8)


if __name__ == "__main__":
    unittest.main()
