########################################################################################
##
##                                     TESTS FOR
##        'tritium/fc_17_air_detritiation_system/l1_air_detritiation_room.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import AirDetritiationRoom

# HELPERS ==============================================================================


def run(blk, inputs, duration, dt=1.0):
    """Feed constant inputs into the block and return its outputs at the end."""
    sources = [Constant(value) for value in inputs]
    connections = [Connection(src, blk[i]) for i, src in enumerate(sources)]
    sim = Simulation([*sources, blk], connections, Solver=ESDIRK43, dt=dt, log=False)
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# a painted room with fast numbers, so the tests run in a few seconds
ROOM = {
    "volume": 100.0,
    "leak_rate": 0.01,
    "cleanup_efficiency": 0.99,
    "conversion_rate_constant": 0.8,
    "wall_area": 50.0,
    "wall_thickness": 1e-4,
    "diffusivity_ht": 4e-12,
    "diffusivity_hto": 1e-11,
    "partition_ht": 10.0,
    "partition_hto": 500.0,
    "decay_constant": 1.78e-9,
    "initial_ht": 1e-3,
    "initial_hto": 2e-4,
}

# closed room: no leak, no walls, no decay
CLOSED = {
    **ROOM,
    "leak_rate": 0.0,
    "wall_area": 0.0,
    "decay_constant": 0.0,
}

# TESTS ================================================================================


class TestAirDetritiationRoom(unittest.TestCase):
    """Test the 'AirDetritiationRoom' block."""

    def test_ports(self):
        """HT/HTO sources and the clean-up flow in; FC-16/FC-18 release names out."""
        self.assertEqual(
            AirDetritiationRoom.input_port_labels,
            {"source_ht": 0, "source_hto": 1, "cleanup_flow": 2},
        )
        self.assertEqual(
            AirDetritiationRoom.output_port_labels,
            {
                "inventory": 0,
                "outflow": 1,
                "release_ht": 2,
                "release_hto": 3,
                "loss": 4,
                "concentration_hto": 5,
            },
        )

    def test_passthrough(self):
        """The clean-up flow acts on the outputs at once, also from a clean room."""
        clean = {**ROOM, "initial_ht": 0.0, "initial_hto": 0.0}
        self.assertEqual(len(AirDetritiationRoom(**clean)), 1)

    def test_rates(self):
        """Wall rates are 3 D / l^2; the air-side rates scale with K A l / V."""
        blk = AirDetritiationRoom(**ROOM)
        k = 3 * np.array([4e-12, 1e-11]) / 1e-4**2
        e = k * np.array([10.0, 500.0]) * 50.0 * 1e-4 / 100.0
        np.testing.assert_allclose(blk.wall_rates, k)
        np.testing.assert_allclose(blk.air_wall_rates, e)

    def test_initial_outputs(self):
        """Every output by hand, with distinct values on each input."""
        blk = AirDetritiationRoom(**ROOM)
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 3e-6
        blk.inputs[1] = 5e-6
        blk.inputs[2] = 0.7
        blk.update(0.0)

        n_ht, n_hto = 1e-3, 2e-4
        eta, q, v = 0.99, 0.7, 100.0
        self.assertAlmostEqual(blk.outputs[0], n_ht + n_hto)
        self.assertAlmostEqual(blk.outputs[1], eta * q / v * (n_ht + n_hto))
        self.assertAlmostEqual(blk.outputs[2], (1 - eta) * q / v * n_ht)
        self.assertAlmostEqual(blk.outputs[3], (1 - eta) * q / v * n_hto)
        self.assertAlmostEqual(
            blk.outputs[4], 0.01 / v * (n_ht + n_hto) + 1.78e-9 * (n_ht + n_hto)
        )
        self.assertAlmostEqual(blk.outputs[5], n_hto / v)

    def test_no_cleanup(self):
        """With no clean-up flow nothing is recovered or sent to the stack."""
        blk = AirDetritiationRoom(**ROOM)
        y = blk.func_alg(np.array([1e-3, 2e-4, 1e-5, 1e-4]), np.zeros(3), 0.0)
        self.assertEqual(y[1], 0.0)
        self.assertEqual(y[2], 0.0)
        self.assertEqual(y[3], 0.0)

    def test_mass_balance(self):
        """d(inventory)/dt = sources - outflow - releases - loss, at any state."""
        blk = AirDetritiationRoom(**ROOM)
        rng = np.random.default_rng(0)
        for _ in range(5):
            x = rng.uniform(0, 1e-3, 4)
            u = np.array([rng.uniform(0, 1e-5), rng.uniform(0, 1e-5), 0.4])
            y = blk.func_alg(x, u, 0.0)
            rate = np.sum(blk.func_dyn(x, u, 0.0))
            expected = u[0] + u[1] - y[1] - y[2] - y[3] - y[4]
            self.assertAlmostEqual(rate, expected, places=15)

    def test_jacobian(self):
        """The analytic Jacobian matches central differences, also at negative contents."""
        blk = AirDetritiationRoom(**ROOM)
        u = np.array([1e-6, 2e-6, 0.5])
        h = 1e-10
        for x in (np.array([1e-3, 2e-4, 3e-5, 4e-4]), np.array([-1e-4, 2e-4, 0, 0])):
            with self.subTest(x=x):
                numeric = np.column_stack(
                    [
                        (
                            blk.func_dyn(x + h * e, u, 0.0)
                            - blk.func_dyn(x - h * e, u, 0.0)
                        )
                        / (2 * h)
                        for e in np.eye(4)
                    ]
                )
                np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), numeric, atol=1e-9)

    def test_conversion(self):
        """Closed room, HT only: HT decays as exp(-K0 N0 t / V), HTO takes the rest."""
        blk = AirDetritiationRoom(**{**CLOSED, "initial_hto": 0.0})
        run(blk, [0.0, 0.0, 0.0], 100.0, dt=0.5)
        n0, rate = 1e-3, 0.8 * 1e-3 / 100.0
        n_ht = blk.engine.state[0]
        n_hto = blk.engine.state[1]
        self.assertAlmostEqual(n_ht / n0, np.exp(-rate * 100.0), places=4)
        self.assertAlmostEqual(n_ht + n_hto, n0, places=12)

    def test_wall_relaxation(self):
        """Closed room, no conversion: HT soaks into the wall with rate e + k."""
        params = {
            **CLOSED,
            "conversion_rate_constant": 0.0,
            "wall_area": 50.0,
            "initial_hto": 0.0,
        }
        blk = AirDetritiationRoom(**params)
        k, e = blk.wall_rates[0], blk.air_wall_rates[0]
        duration = 0.5 / (e + k)
        run(blk, [0.0, 0.0, 0.0], duration, dt=duration / 200)

        n0 = 1e-3
        n_eq = n0 * k / (e + k)
        expected = n_eq + (n0 - n_eq) * np.exp(-(e + k) * duration)
        self.assertAlmostEqual(blk.engine.state[0] / n0, expected / n0, places=4)
        self.assertAlmostEqual(blk.outputs[0], n0, places=12)

    def test_steady_state(self):
        """No conversion or decay: air at S V / (Q + Q_leak), walls in equilibrium."""
        params = {
            **ROOM,
            "conversion_rate_constant": 0.0,
            "decay_constant": 0.0,
            "initial_ht": 0.0,
            "initial_hto": 0.0,
            "partition_hto": 10.0,
        }
        blk = AirDetritiationRoom(**params)
        s_ht, s_hto, q = 2e-6, 3e-6, 0.5
        out = run(blk, [s_ht, s_hto, q], 2e5, dt=100.0)

        n_ht = s_ht * 100.0 / (q + 0.01)
        n_hto = s_hto * 100.0 / (q + 0.01)
        wall = 10.0 * 50.0 * 1e-4 / 100.0
        np.testing.assert_allclose(
            out,
            [
                (n_ht + n_hto) * (1 + wall),
                0.99 * q / 100.0 * (n_ht + n_hto),
                0.01 * q / 100.0 * n_ht,
                0.01 * q / 100.0 * n_hto,
                0.01 / 100.0 * (n_ht + n_hto),
                n_hto / 100.0,
            ],
            rtol=1e-4,
        )
        self.assertAlmostEqual(np.sum(out[1:5]) / (s_ht + s_hto), 1.0, places=4)


if __name__ == "__main__":
    unittest.main()
