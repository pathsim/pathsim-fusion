########################################################################################
##
##                                     TESTS FOR
##                            'tritium/fc_01_plasma/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import PlasmaBurnRelations, TorusGasVolume

# HELPERS ==============================================================================

GAS_CONSTANT = 8.314462618


def run_with_inputs(blk, inputs, duration, dt=0.1):
    """Feed one constant per input port and return the outputs at the end."""
    sources = [Constant(value) for value in inputs]
    connections = [Connection(src, blk[i]) for i, src in enumerate(sources)]
    sim = Simulation([*sources, blk], connections, Solver=ESDIRK43, dt=dt, log=False)
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def numerical_jacobian(func, x, u, eps=1e-7):
    """Forward-difference jacobian of func(x, u, t) wrt x."""
    f0 = func(x, u, 0.0)
    jac = np.zeros((len(f0), len(x)))
    for j in range(len(x)):
        dx = np.zeros_like(x)
        dx[j] = eps
        jac[:, j] = (func(x + dx, u, 0.0) - f0) / eps
    return jac


# ITER-like torus gas of Schwenzer (2024): 6000 m3, 573 K, 20 s residence time
TGV = {
    "volume": 6000.0,
    "temperature": 573.0,
    "pumping_speed": 300.0,
    "burn_floor": 1e-3,
    "initial_value": [0.0, 0.0, 0.0, 0.0, 0.0],
}

# Meschini et al. (2023): TBE 2 %, 2e-4 implanted, split evenly FW / divertor
PBR = {
    "burn_efficiency": 0.02,
    "first_wall_fraction": 1e-4,
    "divertor_fraction": 1e-4,
}

# TESTS ================================================================================


class TestTorusGasVolume(unittest.TestCase):
    """Test the 'TorusGasVolume' block."""

    def test_ports(self):
        self.assertEqual(
            TorusGasVolume.input_port_labels,
            {
                "n_H_in": 0,
                "n_D_in": 1,
                "n_T_in": 2,
                "n_He_in": 3,
                "n_Z_in": 4,
                "burn_rate": 5,
            },
        )
        self.assertEqual(
            TorusGasVolume.output_port_labels,
            {
                "n_H_out": 0,
                "n_D_out": 1,
                "n_T_out": 2,
                "n_He_out": 3,
                "n_Z_out": 4,
                "p_div": 5,
                "inventory": 6,
            },
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so the block closes no algebraic loop."""
        self.assertEqual(len(TorusGasVolume(**TGV)), 0)

    def test_initial_outputs(self):
        """Pumped flows, ideal-gas pressure and tritium inventory from the state."""
        content = [0.1, 0.2, 0.3, 0.4, 0.5]
        blk = TorusGasVolume(**{**TGV, "initial_value": content})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        rate = 300.0 / 6000.0
        for i, n in enumerate(content):
            self.assertAlmostEqual(blk.outputs[i], rate * n)
        self.assertAlmostEqual(
            blk.outputs[5], GAS_CONSTANT * 573.0 / 6000.0 * sum(content)
        )
        self.assertAlmostEqual(blk.outputs[6], 0.3)

    def test_steady_state(self):
        """Steady content is the residence time times the net source per species."""
        blk = TorusGasVolume(**TGV)
        fuel = [0.01, 0.2, 0.18, 0.003, 0.002]
        burn = 0.05
        out = run_with_inputs(blk, [*fuel, burn], 400.0)
        tau = 6000.0 / 300.0
        expected = np.array(
            [fuel[0], fuel[1] - burn, fuel[2] - burn, fuel[3] + burn, fuel[4]]
        )
        np.testing.assert_allclose(out[:5], expected, rtol=1e-5)
        np.testing.assert_allclose(out[6], tau * expected[2], rtol=1e-5)
        np.testing.assert_allclose(
            out[5], GAS_CONSTANT * 573.0 / 6000.0 * tau * expected.sum(), rtol=1e-5
        )

    def test_burn_conserves_tritium_plus_helium(self):
        """Each reaction turns one T atom into one He atom, so T + He is conserved."""
        blk = TorusGasVolume(**{**TGV, "initial_value": [0.0, 2.0, 2.0, 0.0, 0.0]})
        out = run_with_inputs(blk, [0.0, 0.0, 0.0, 0.0, 0.0, 0.02], 10.0, dt=0.01)
        x = blk.engine.state
        tau = 6000.0 / 300.0
        # with no inflow, T + He decays with the pumping rate only
        self.assertAlmostEqual(x[2] + x[3], 2.0 * np.exp(-10.0 / tau), places=4)
        self.assertAlmostEqual(out[2] + out[3], (x[2] + x[3]) / tau, places=6)

    def test_burn_floor_keeps_fuel_positive(self):
        """An imposed burn with no fuelling ramps down instead of going negative."""
        blk = TorusGasVolume(**{**TGV, "initial_value": [0.0, 1.0, 0.5, 0.0, 0.0]})
        out = run_with_inputs(blk, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0], 20.0, dt=0.01)
        self.assertGreater(blk.engine.state[2], -1e-6)
        self.assertLess(blk.engine.state[2], 1e-3)
        self.assertGreater(out[6], -1e-6)

    def test_burn_factor(self):
        """Full burn above the floor, linear ramp on the scarcer species below it."""
        blk = TorusGasVolume(**TGV)
        self.assertEqual(blk._burn_factor(np.array([0, 1.0, 0.5, 0, 0])), 1.0)
        self.assertAlmostEqual(blk._burn_factor(np.array([0, 1.0, 2.5e-4, 0, 0])), 0.25)
        self.assertAlmostEqual(blk._burn_factor(np.array([0, 5e-4, 1.0, 0, 0])), 0.5)
        self.assertEqual(blk._burn_factor(np.array([0, 1.0, -1e-4, 0, 0])), 0.0)

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, in and above the ramp."""
        blk = TorusGasVolume(**TGV)
        u = np.array([0.01, 0.2, 0.18, 0.003, 0.002, 0.05])
        for x in (
            np.array([0.1, 2.0, 1.5, 0.2, 0.1]),
            np.array([0.1, 2.0, 4e-4, 0.2, 0.1]),
            np.array([0.1, 3e-4, 2.0, 0.2, 0.1]),
        ):
            with self.subTest(x=x):
                np.testing.assert_allclose(
                    blk.op_dyn.jac_x(x, u, 0.0),
                    numerical_jacobian(blk.op_dyn, x, u),
                    atol=1e-6,
                )


class TestPlasmaBurnRelations(unittest.TestCase):
    """Test the 'PlasmaBurnRelations' block."""

    def test_ports(self):
        self.assertEqual(PlasmaBurnRelations.input_port_labels, {"t_injected": 0})
        self.assertEqual(
            PlasmaBurnRelations.output_port_labels,
            {
                "burn_rate": 0,
                "exhaust_t": 1,
                "exhaust_he": 2,
                "first_wall": 3,
                "divertor": 4,
            },
        )

    def test_passthrough(self):
        """Algebraic block: outputs follow the input at once."""
        self.assertEqual(len(PlasmaBurnRelations(**PBR)), 1)

    def test_split(self):
        """Each output against the Meschini split, with distinct fractions."""
        blk = PlasmaBurnRelations(
            burn_efficiency=0.05, first_wall_fraction=0.01, divertor_fraction=0.002
        )
        blk.inputs[0] = 2.0
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 0.1)
        self.assertAlmostEqual(blk.outputs[1], 2.0 * (1 - 0.05 - 0.01 - 0.002))
        self.assertAlmostEqual(blk.outputs[2], 0.1)
        self.assertAlmostEqual(blk.outputs[3], 0.02)
        self.assertAlmostEqual(blk.outputs[4], 0.004)

    def test_tritium_balance(self):
        """Burned, exhausted and implanted tritium add up to the injected tritium."""
        blk = PlasmaBurnRelations(**PBR)
        blk.inputs[0] = 0.37
        blk.update(0.0)
        out = [blk.outputs[i] for i in range(5)]
        self.assertAlmostEqual(out[0] + out[1] + out[3] + out[4], 0.37)

    def test_in_simulation(self):
        """Inside a Simulation the burn follows a constant injection."""
        blk = PlasmaBurnRelations(**PBR)
        out = run_with_inputs(blk, [1.5], 1.0)
        self.assertAlmostEqual(out[0], 0.03)
        self.assertAlmostEqual(out[1], 1.5 * (1 - 0.02 - 2e-4))


if __name__ == "__main__":
    unittest.main()
