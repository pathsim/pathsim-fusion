########################################################################################
##
##                                  TESTS FOR
##                           'power.shaft_generator.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Source
from pathsim.solvers import ESDIRK43, EUF, RKCK54

from pathsim_fusion.power import ShaftGenerator

# TESTS ================================================================================


class TestShaftGenerator(unittest.TestCase):
    """Test the 'ShaftGenerator' block, the single-mass swing equation."""

    def _run(self, blk, P_m, P_e, duration, Solver=RKCK54):
        """Run 'blk' with mechanical power 'P_m' and load 'P_e' (floats or f(t))."""
        src_m = Source(P_m) if callable(P_m) else Constant(P_m)
        src_e = Source(P_e) if callable(P_e) else Constant(P_e)
        sim = Simulation(
            [blk, src_m, src_e],
            [Connection(src_m, blk["P_m"]), Connection(src_e, blk["P_e"])],
            Solver=Solver,
            dt=0.01,
            log=False,
        )
        sim.run(duration)
        return blk.outputs[0], blk.outputs[1]

    def test_init(self):
        """Defaults are the ARC-class machine and every parameter is stored."""
        blk = ShaftGenerator()
        self.assertEqual(blk.H, 4.0)
        self.assertEqual(blk.D, 0.0)
        self.assertEqual(blk.S_base, 307.1e6)
        self.assertEqual(blk.f_0, 60.0)
        self.assertEqual(blk.omega_0, 1.0)

        blk = ShaftGenerator(H=6.0, D=1.5, S_base=1e9, f_0=50.0, omega_0=0.98)
        self.assertEqual(
            (blk.H, blk.D, blk.S_base, blk.f_0, blk.omega_0),
            (6.0, 1.5, 1e9, 50.0, 0.98),
        )

    def test_invalid_parameters(self):
        """Non-positive, negative, NaN and non-scalar parameters are rejected."""
        cases = [
            {"H": 0.0},
            {"H": -1.0},
            {"H": float("nan")},
            {"D": -0.1},
            {"D": float("nan")},
            {"S_base": 0.0},
            {"S_base": -1.0},
            {"f_0": 0.0},
            {"f_0": float("nan")},
            {"omega_0": float("nan")},
            {"omega_0": float("inf")},
            {"omega_0": [1.0, 1.0]},
        ]
        for kwargs in cases:
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                ShaftGenerator(**kwargs)

    def test_runtime_parameter_change_is_validated(self):
        """Setting a parameter after construction re-runs the validation."""
        blk = ShaftGenerator()
        with self.assertRaises(ValueError):
            blk.H = -1.0

    def test_runtime_parameter_change_takes_effect(self):
        """A changed inertia keeps the state and changes the acceleration."""
        blk = ShaftGenerator(D=0.0, S_base=1.0, H=1.0)
        blk.set_solver(EUF, parent=None)
        blk.H = 2.0
        self.assertAlmostEqual(blk.op_dyn(0.0, np.array([1.0, 0.0]), 0.0), 0.25)

    def test_ports(self):
        """Port labels match the port order and the block has no passthrough."""
        self.assertEqual(ShaftGenerator.input_port_labels, {"P_m": 0, "P_e": 1})
        self.assertEqual(ShaftGenerator.output_port_labels, {"omega": 0, "f": 1})

        blk = ShaftGenerator()
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 3e8
        blk.inputs[1] = 1e8
        self.assertEqual(len(blk), 0)

    def test_outputs_at_start(self):
        """Speed and frequency follow the initial speed, whatever the inputs."""
        blk = ShaftGenerator(f_0=50.0, omega_0=1.02)
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 3e8
        blk.inputs[1] = 1e8
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 1.02)
        self.assertAlmostEqual(blk.outputs[1], 51.0)

    def test_rhs(self):
        """The rhs and its jacobian match the swing equation with distinct inputs."""
        H, D, S = 3.0, 1.5, 2e8
        blk = ShaftGenerator(H=H, D=D, S_base=S)
        x, u = 0.01, np.array([3e8, 1e8])
        expected = ((3e8 - 1e8) / S - D * x) / (2 * H)
        self.assertAlmostEqual(blk.func_dyn(x, u, 0.0), expected)
        self.assertAlmostEqual(blk.jac_dyn(x, u, 0.0), -D / (2 * H))

        # swapping the inputs reverses the sign of the power imbalance
        expected_swapped = ((1e8 - 3e8) / S - D * x) / (2 * H)
        self.assertAlmostEqual(blk.func_dyn(x, u[::-1], 0.0), expected_swapped)

    def test_balanced_power_holds_speed(self):
        """With mechanical power equal to the load the speed stays synchronous."""
        omega, f = self._run(ShaftGenerator(D=1.0), 2.5e8, 2.5e8, 10.0)
        self.assertAlmostEqual(omega, 1.0, places=10)
        self.assertAlmostEqual(f, 60.0, places=8)

    def test_load_rejection_ramp(self):
        """Losing the whole load with no damping accelerates at 1/(2H) pu/s."""
        H, S = 4.0, 307.1e6
        omega, f = self._run(ShaftGenerator(H=H, S_base=S), S, 0.0, 1.0)

        # 12.5 %/s for H = 4 s (BoP-17)
        self.assertAlmostEqual(omega, 1.0 + 1.0 / (2 * H), places=8)
        self.assertAlmostEqual(f, 60.0 * (1.0 + 1.0 / (2 * H)), places=6)

    def test_damped_step_response(self):
        """A damped step settles exponentially to dP/D with time constant 2H/D."""
        H, D, S, dP = 4.0, 2.0, 307.1e6, 0.1
        tau = 2 * H / D
        for Solver in (RKCK54, ESDIRK43):
            with self.subTest(Solver=Solver.__name__):
                blk = ShaftGenerator(H=H, D=D, S_base=S)
                omega, _ = self._run(blk, (1 + dP) * S, S, 2 * tau, Solver)
                expected = 1.0 + dP / D * (1 - np.exp(-2.0))
                self.assertAlmostEqual(omega, expected, places=5)

    def test_load_step_down_slows_shaft(self):
        """An extra load decelerates the shaft and lowers the frequency."""
        S = 307.1e6
        omega, f = self._run(ShaftGenerator(S_base=S), S, lambda t: 1.1 * S, 2.0)
        self.assertAlmostEqual(omega, 1.0 - 0.1 * 2.0 / 8.0, places=8)
        self.assertLess(f, 60.0)


if __name__ == "__main__":
    unittest.main()
