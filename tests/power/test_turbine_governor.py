########################################################################################
##
##                                  TESTS FOR
##                          'power.turbine_governor.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, DynamicalSystem, Source
from pathsim.solvers import ESDIRK43, EUF, RKCK54

from pathsim_fusion.power import TurbineGovernor

# TESTS ================================================================================


class TestTurbineGovernor(unittest.TestCase):
    """Test the 'TurbineGovernor' block, the TGOV1 steam governor."""

    def _run_open_loop(self, gov, omega, P_ref, duration, Solver=RKCK54, dt_max=None):
        """Run 'gov' with prescribed speed and reference (floats or f(t))."""
        src_w = Source(omega) if callable(omega) else Constant(omega)
        src_r = Source(P_ref) if callable(P_ref) else Constant(P_ref)
        sim = Simulation(
            [gov, src_w, src_r],
            [Connection(src_w, gov["omega"]), Connection(src_r, gov["P_ref"])],
            Solver=Solver,
            dt=0.01,
            log=False,
            **({} if dt_max is None else {"dt_max": dt_max}),
        )
        sim.run(duration)
        return gov.outputs[0], gov.outputs[1]

    def test_init(self):
        """Defaults are TGOV1 fleet values with the ARC HP share, all stored."""
        gov = TurbineGovernor()
        self.assertEqual(
            (gov.R, gov.T_v, gov.T_rh, gov.F_HP, gov.D_t),
            (0.05, 0.5, 6.0, 0.277, 0.0),
        )
        self.assertEqual((gov.V_min, gov.V_max), (0.0, 1.0))
        self.assertEqual((gov.P_base, gov.P_init), (307.1e6, 307.1e6))

        gov = TurbineGovernor(
            R=0.04,
            T_v=0.2,
            T_rh=8.0,
            F_HP=0.3,
            D_t=0.5,
            V_min=0.1,
            V_max=1.05,
            P_base=1e9,
            P_init=5e8,
        )
        self.assertEqual(
            (gov.R, gov.T_v, gov.T_rh, gov.F_HP, gov.D_t, gov.V_min, gov.V_max),
            (0.04, 0.2, 8.0, 0.3, 0.5, 0.1, 1.05),
        )
        self.assertEqual((gov.P_base, gov.P_init), (1e9, 5e8))

    def test_invalid_parameters(self):
        """Non-positive constants, bad fractions and limits, and P_init outside them."""
        cases = [
            {"R": 0.0},
            {"R": float("nan")},
            {"T_v": 0.0},
            {"T_rh": -1.0},
            {"F_HP": -0.1},
            {"F_HP": 1.1},
            {"D_t": -0.1},
            {"V_min": 1.0, "V_max": 1.0},
            {"V_max": float("nan")},
            {"P_base": 0.0},
            {"P_init": 1.1 * 307.1e6},
            {"P_init": -1.0},
        ]
        for kwargs in cases:
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                TurbineGovernor(**kwargs)

    def test_runtime_parameter_change_is_validated(self):
        """Setting a parameter after construction re-runs the validation."""
        gov = TurbineGovernor()
        with self.assertRaises(ValueError):
            gov.R = 0.0

    def test_ports(self):
        """Port labels match the order; passthrough only with turbine damping."""
        self.assertEqual(TurbineGovernor.input_port_labels, {"omega": 0, "P_ref": 1})
        self.assertEqual(TurbineGovernor.output_port_labels, {"P_m": 0, "valve": 1})

        for D_t, expected in [(0.0, 0), (0.5, 1)]:
            with self.subTest(D_t=D_t):
                gov = TurbineGovernor(D_t=D_t)
                gov.set_solver(EUF, parent=None)
                gov.inputs[0] = 1.01
                gov.inputs[1] = 2e8
                self.assertEqual(len(gov), expected)

    def test_starts_in_steady_state(self):
        """At synchronous speed with P_ref = P_init the outputs do not move."""
        gov = TurbineGovernor(P_base=1e9, P_init=6e8)
        P_m, valve = self._run_open_loop(gov, 1.0, 6e8, 30.0)
        self.assertAlmostEqual(P_m / 1e9, 0.6, places=10)
        self.assertAlmostEqual(valve, 0.6, places=10)

    def test_rhs_and_outputs(self):
        """The rhs and the outputs match the TGOV1 equations for distinct inputs."""
        gov = TurbineGovernor(
            R=0.04, T_v=0.2, T_rh=8.0, F_HP=0.3, D_t=0.5, P_base=1e9, P_init=5e8
        )
        x, u = np.array([0.5, 0.4]), np.array([1.01, 6e8])
        demand = 0.6 - 0.01 / 0.04
        expected = [(demand - 0.5) / 0.2, (0.5 - 0.4) / 8.0]
        np.testing.assert_allclose(gov.func_dyn(x, u, 0.0), expected)
        np.testing.assert_allclose(
            gov.jac_dyn(x, u, 0.0), [[-1 / 0.2, 0.0], [1 / 8.0, -1 / 8.0]]
        )

        P_m = 1e9 * (0.3 * 0.5 + 0.7 * 0.4 - 0.5 * 0.01)
        np.testing.assert_allclose(gov.func_alg(x, u, 0.0), [P_m, 0.5])

    def test_reference_step_response(self):
        """A reference step gives the valve lag then the reheat lead-lag, in closed form."""
        T_v, T_rh, F = 0.5, 6.0, 0.277
        for Solver in (RKCK54, ESDIRK43):
            with self.subTest(Solver=Solver.__name__):
                gov = TurbineGovernor(P_base=1.0, P_init=0.5)
                t_end = 4.0
                P_m, valve = self._run_open_loop(gov, 1.0, 0.6, t_end, Solver)
                x_v = 1 - np.exp(-t_end / T_v)
                x_rh = 1 - (
                    T_rh * np.exp(-t_end / T_rh) - T_v * np.exp(-t_end / T_v)
                ) / (T_rh - T_v)
                self.assertAlmostEqual(valve, 0.5 + 0.1 * x_v, places=4)
                self.assertAlmostEqual(
                    P_m, 0.5 + 0.1 * (F * x_v + (1 - F) * x_rh), places=4
                )

    def test_droop(self):
        """In steady state the power changes by -dw / R, through the turbine damping too."""
        gov = TurbineGovernor(R=0.05, D_t=1.0, P_base=1.0, P_init=0.5)
        P_m, valve = self._run_open_loop(gov, 1.01, 0.5, 100.0, ESDIRK43)
        self.assertAlmostEqual(valve, 0.5 - 0.01 / 0.05, places=6)
        self.assertAlmostEqual(P_m, 0.5 - 0.01 / 0.05 - 1.0 * 0.01, places=6)

    def test_valve_limits(self):
        """Large speed errors drive the valve onto its limits and the power with it."""
        for omega, limit in [(0.95, 1.0), (1.05, 0.2)]:
            with self.subTest(omega=omega):
                gov = TurbineGovernor(V_min=0.2, P_base=1.0, P_init=0.6)
                P_m, valve = self._run_open_loop(gov, omega, 0.6, 100.0, ESDIRK43)
                self.assertAlmostEqual(valve, limit, places=8)
                self.assertAlmostEqual(P_m, limit, places=5)

    def test_valve_state_stays_on_limit(self):
        """The hidden valve state does not drift past either limit (non-windup)."""
        for omega, limit in [(0.98, 1.0), (1.05, 0.2)]:
            with self.subTest(omega=omega):
                gov = TurbineGovernor(V_min=0.2, P_base=1.0, P_init=0.9)
                self._run_open_loop(gov, omega, 0.9, 60.0)
                self.assertAlmostEqual(gov.engine.state[0], limit, places=6)

    def test_outputs_clip_state_past_limit(self):
        """A valve state past a limit is reported at the limit, and pulled back."""
        gov = TurbineGovernor(V_min=0.2, P_base=1.0, P_init=0.5)
        for x_v, limit in [(1.2, 1.0), (0.1, 0.2)]:
            with self.subTest(x_v=x_v):
                x, u = np.array([x_v, limit]), np.array([1.0, 0.5])
                np.testing.assert_allclose(gov.func_alg(x, u, 0.0), [limit, limit])

        # demand above the upper limit: the state relaxes back with T_v
        x, u = np.array([1.2, 1.0]), np.array([0.9, 0.5])
        self.assertAlmostEqual(gov.func_dyn(x, u, 0.0)[0], (1.0 - 1.2) / 0.5)

    def test_valve_leaves_limit_at_once(self):
        """When the speed error reverses, the valve closes without a windup delay."""
        gov = TurbineGovernor(P_base=1.0, P_init=0.9)
        _, valve = self._run_open_loop(
            gov, lambda t: 0.98 if t < 30.0 else 1.0, 0.9, 30.0 + 0.5, dt_max=0.01
        )

        # from the limit towards 0.9 with the valve time constant; the switch is
        # resolved to dt_max, a windup would delay it by far more
        expected = 0.9 + 0.1 * np.exp(-0.5 / 0.5)
        self.assertAlmostEqual(valve, expected, delta=1e-3)

    def test_frequency_response_worked_example(self):
        """42 MW lost on 1132 MW with 5 % droop settles 0.111 Hz low (Overbye 2023)."""
        S, H, P_0 = 1132e6, 4.0, 0.8 * 1132e6

        # minimal swing equation from core blocks: inputs P_m, P_e; output omega
        shaft = DynamicalSystem(
            func_dyn=lambda x, u, t: (u[0] - u[1]) / (2 * H * S),
            func_alg=lambda x, u, t: 1.0 + x,
            initial_value=0.0,
        )
        gov = TurbineGovernor(R=0.05, P_base=S, P_init=P_0)
        ref = Constant(P_0)
        load = Source(lambda t: P_0 + (42e6 if t >= 1.0 else 0.0))

        sim = Simulation(
            [gov, shaft, ref, load],
            [
                Connection(gov["P_m"], shaft[0]),
                Connection(load, shaft[1]),
                Connection(shaft, gov["omega"]),
                Connection(ref, gov["P_ref"]),
            ],
            Solver=ESDIRK43,
            dt=0.01,
            log=False,
        )
        sim.run(120.0)

        df = (shaft.outputs[0] - 1.0) * 60.0
        self.assertAlmostEqual(df, -0.111, places=3)
        self.assertAlmostEqual(df, -0.05 * 42 / 1132 * 60.0, places=6)
        # the mechanical power takes over the lost load, to the same relative
        # accuracy of 1e-5 as the frequency deviation above
        self.assertAlmostEqual(gov.outputs[0], P_0 + 42e6, delta=1e-5 * 42e6)


if __name__ == "__main__":
    unittest.main()
