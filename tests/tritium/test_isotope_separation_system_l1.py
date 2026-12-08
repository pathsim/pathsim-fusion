########################################################################################
##
##                                     TESTS FOR
##              'tritium/fc_06_isotope_separation_system/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import CryogenicDistillationShortcut

# HELPERS ==============================================================================


def run_to_steady(blk, feed, duration, dt=1.0):
    """Feed constant H, D, T flows into the block and return its outputs at the end."""
    sources = [Constant(value) for value in feed]
    sim = Simulation(
        [*sources, blk],
        [Connection(src, blk[i]) for i, src in enumerate(sources)],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def initial_outputs(blk):
    """Outputs of the block at t = 0, from its initial state."""
    blk.set_solver(EUF, parent=None)
    blk.update(0.0)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


INPUT_PORTS = {"n_H_in": 0, "n_D_in": 1, "n_T_in": 2}

OUTPUT_PORTS = {
    "n_H_top": 0,
    "n_D_top": 1,
    "n_T_top": 2,
    "n_H_bottom": 3,
    "n_D_bottom": 4,
    "n_T_bottom": 5,
    "inventory": 6,
}

SHORTCUT = {
    "residence_time": 100.0,
    "distillate_fraction": 0.3,
    "relative_volatility": 1.5,
    "n_stages": 10,
    "n_light": 1,
    "initial_value": [0.0, 0.0, 0.0],
}

# distinct feed on every port, so a swapped port fails
FEED = [0.2, 0.5, 0.3]

# TESTS ================================================================================


class TestCryogenicDistillationShortcut(unittest.TestCase):
    """Test the 'CryogenicDistillationShortcut' block."""

    def test_ports(self):
        self.assertEqual(CryogenicDistillationShortcut.input_port_labels, INPUT_PORTS)
        self.assertEqual(CryogenicDistillationShortcut.output_port_labels, OUTPUT_PORTS)

    def test_no_passthrough(self):
        """Outputs depend on the hold-ups only, so the block closes no algebraic loop."""
        self.assertEqual(len(CryogenicDistillationShortcut(**SHORTCUT)), 0)

    def test_split_fenske(self):
        """The split meets the Fenske ratio and averages back to the hold-up."""
        blk = CryogenicDistillationShortcut(**SHORTCUT)
        s = 1.5**10
        for x_mean in (1e-6, 0.2, 0.5, 0.9):
            with self.subTest(x_mean=x_mean):
                x_top, x_bottom = blk.split(x_mean)
                ratio = (x_top / (1 - x_top)) / (x_bottom / (1 - x_bottom))
                self.assertAlmostEqual(ratio / s, 1.0, places=9)
                self.assertAlmostEqual(0.3 * x_top + 0.7 * x_bottom, x_mean)
                self.assertGreater(x_top, x_mean)
                self.assertLess(x_bottom, x_mean)

    def test_split_limits(self):
        """No separation at alpha = 1; pure hold-ups give pure products."""
        flat = CryogenicDistillationShortcut(**{**SHORTCUT, "relative_volatility": 1.0})
        x_top, x_bottom = flat.split(0.4)
        self.assertAlmostEqual(x_top, 0.4)
        self.assertAlmostEqual(x_bottom, 0.4)

        blk = CryogenicDistillationShortcut(**SHORTCUT)
        self.assertEqual(blk.split(0.0), (0.0, 0.0))
        x_top, x_bottom = blk.split(1.0)
        self.assertAlmostEqual(x_top, 1.0)
        self.assertAlmostEqual(x_bottom, 1.0)

    def test_initial_outputs(self):
        """Outputs from the initial hold-ups, against a hand calculation."""
        hold_up = [1.0, 2.0, 3.0]
        for n_light in (1, 2):
            with self.subTest(n_light=n_light):
                blk = CryogenicDistillationShortcut(
                    **{**SHORTCUT, "n_light": n_light, "initial_value": hold_up}
                )
                out = initial_outputs(blk)

                light = sum(hold_up[:n_light])
                x_top, x_bottom = blk.split(light / 6.0)
                outflow = 6.0 / 100.0
                expected_top, expected_bottom = [], []
                for i, n in enumerate(hold_up):
                    is_light = i < n_light
                    group = light if is_light else 6.0 - light
                    f_top = x_top if is_light else 1 - x_top
                    f_bottom = x_bottom if is_light else 1 - x_bottom
                    expected_top.append(0.3 * outflow * f_top * n / group)
                    expected_bottom.append(0.7 * outflow * f_bottom * n / group)

                np.testing.assert_allclose(out[:3], expected_top, rtol=1e-12)
                np.testing.assert_allclose(out[3:6], expected_bottom, rtol=1e-12)
                self.assertAlmostEqual(out[6], 3.0)
                self.assertAlmostEqual(np.sum(out[:6]), outflow)

    def test_empty_column(self):
        """An empty column releases nothing."""
        out = initial_outputs(CryogenicDistillationShortcut(**SHORTCUT))
        np.testing.assert_array_equal(out, np.zeros(7))

    def test_steady_state(self):
        """At steady state the products are the Fenske split of the feed."""
        for n_light in (1, 2):
            with self.subTest(n_light=n_light):
                blk = CryogenicDistillationShortcut(**{**SHORTCUT, "n_light": n_light})
                out = run_to_steady(blk, FEED, 3000.0)

                # species balance closes, every species has hold-up u_i tau
                np.testing.assert_allclose(out[:3] + out[3:6], FEED, rtol=1e-6)
                self.assertAlmostEqual(out[6], FEED[2] * 100.0, places=4)

                # light-key fraction of the top is the Fenske split of the feed
                x_feed = sum(FEED[:n_light])
                x_top, x_bottom = blk.split(x_feed)
                top = np.sum(out[:3])
                bottom = np.sum(out[3:6])
                self.assertAlmostEqual(top, 0.3, places=6)
                self.assertAlmostEqual(np.sum(out[:n_light]) / top, x_top, places=6)
                self.assertAlmostEqual(
                    np.sum(out[3 : 3 + n_light]) / bottom, x_bottom, places=6
                )


if __name__ == "__main__":
    unittest.main()
