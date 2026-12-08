########################################################################################
##
##                                     TESTS FOR
##                'tritium/fc_08_storage_and_management/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import (
    HydrideBedDeliveryLag,
    UraniumHydrideBed,
    ZirconiumCobaltHydrideBed,
)

# HELPERS ==============================================================================


def run(blk, inputs, duration, dt=1.0, integrate=()):
    """Feed constant inputs into the block and run it.

    Returns the integrators of the outputs listed in ``integrate``.
    """
    sources = [Constant(value) for value in inputs]
    connections = [Connection(src, blk[i]) for i, src in enumerate(sources)]
    integrators = [Integrator() for _ in integrate]
    connections += [Connection(blk[i], itg) for i, itg in zip(integrate, integrators)]
    sim = Simulation(
        [*sources, blk, *integrators],
        connections,
        Solver=ESDIRK43,
        dt=dt,
        log=False,
        tolerance_lte_rel=1e-8,
        tolerance_lte_abs=1e-12,
    )
    sim.run(duration)
    return integrators


def outputs(blk):
    """Outputs of the block as an array."""
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def assert_jacobian(test, blk, x, u):
    """Compare the analytic jacobian of the block with central differences."""
    numeric = np.zeros((len(x), len(x)))
    for k in range(len(x)):
        h = 1e-6 * max(1.0, abs(x[k]))
        dx = np.zeros(len(x))
        dx[k] = h
        f_plus = blk.func_dyn(x + dx, u, 0.0)
        f_minus = blk.func_dyn(x - dx, u, 0.0)
        numeric[:, k] = (f_plus - f_minus) / (2 * h)
    np.testing.assert_allclose(
        blk.jac_dyn(x, u, 0.0), numeric, rtol=1e-5, atol=1e-12, err_msg=test.id()
    )


BED_INPUTS = {"inflow": 0, "heater_power": 1, "p_down": 2, "deliver": 3}
BED_OUTPUTS = {
    "inventory": 0,
    "loss": 1,
    "outflow": 2,
    "temperature": 3,
    "p_eq": 4,
    "helium3": 5,
}

DECAY = np.log(2) / (12.32 * 365.25 * 86400)

UHB = {
    "conductance": 1e-7,
    "plateau_end": 1.0,
    "heat_capacity": 5e4,
    "heat_transfer_coefficient": 10.0,
    "ambient_temperature": 300.0,
    "decay_constant": DECAY,
    "initial_value": 2.0,
    "initial_temperature": 650.0,
}

HBL = {
    "time_constant": 50.0,
    "gain": 1.0,
    "max_flow": 0.02,
    "low_inventory": 0.5,
    "decay_constant": 0.0,
    "initial_value": 10.0,
}

# TESTS ================================================================================


class TestUraniumHydrideBed(unittest.TestCase):
    """Test the 'UraniumHydrideBed' block."""

    def test_ports(self):
        self.assertEqual(UraniumHydrideBed.input_port_labels, BED_INPUTS)
        self.assertEqual(UraniumHydrideBed.output_port_labels, BED_OUTPUTS)

    def test_passthrough(self):
        """The delivered flow depends on the inputs p_down and deliver."""
        self.assertEqual(len(UraniumHydrideBed(**UHB)), 1)

    def test_material(self):
        """Shugard desorption plateau, heat of desorption and decay heat."""
        blk = UraniumHydrideBed(**UHB)
        self.assertAlmostEqual(blk.plateau_pressure(703.0), 10 ** (11.08 - 4216 / 703))
        self.assertAlmostEqual(blk.desorption_enthalpy / 1e3, 80.7, places=1)
        self.assertAlmostEqual(blk.decay_heat, 1.95, delta=0.01)

    def test_bed_pressure(self):
        """Plateau above the plateau end, proportional to the inventory below it."""
        blk = UraniumHydrideBed(**UHB)
        p = blk.plateau_pressure(650.0)
        self.assertAlmostEqual(blk.bed_pressure(5.0, 650.0), p)
        self.assertAlmostEqual(blk.bed_pressure(0.25, 650.0), 0.25 * p)
        self.assertEqual(blk.bed_pressure(0.0, 650.0), 0.0)
        self.assertEqual(blk.bed_pressure(-1.0, 650.0), 0.0)

    def test_initial_outputs(self):
        """Distinct values on every input catch a swapped port."""
        blk = UraniumHydrideBed(**UHB)
        blk.set_solver(EUF, parent=None)
        for i, value in enumerate([1e-3, 50.0, 1e4, 0.5]):
            blk.inputs[i] = value
        blk.update(0.0)
        p = blk.plateau_pressure(650.0)
        expected = [2.0, DECAY * 2.0, 0.5 * 1e-7 * (p - 1e4), 650.0, p, 0.0]
        np.testing.assert_allclose(outputs(blk), expected, rtol=1e-12)

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, also with no outflow."""
        blk = UraniumHydrideBed(**{**UHB, "decay_constant": 1e-3})
        for n, p_down in [(0.5, 1e3), (2.0, 1e3), (2.0, 1e6)]:
            with self.subTest(n=n, p_down=p_down):
                x = np.array([n, 650.0, 0.1])
                u = np.array([1e-3, 100.0, p_down, 0.7])
                assert_jacobian(self, blk, x, u)

    def test_no_backflow(self):
        """Nothing is delivered when the downstream pressure is above the bed."""
        blk = UraniumHydrideBed(**UHB)
        blk.set_solver(EUF, parent=None)
        blk.inputs[2] = 2 * blk.plateau_pressure(650.0)
        blk.inputs[3] = 1.0
        blk.update(0.0)
        self.assertEqual(blk.outputs[2], 0.0)

    def test_isothermal_delivery(self):
        """Constant flow on the plateau, then an exponential tail below its end."""
        params = {**UHB, "heat_capacity": 1e30, "decay_constant": 0.0}
        params["initial_value"] = 3.0
        rate = 1e-2  # C p* [mol/s]
        params["conductance"] = rate / 10 ** (11.08 - 4216 / 650.0)
        for duration, expected in [(150.0, 3.0 - 150.0 * rate), (300.0, np.exp(-1))]:
            with self.subTest(duration=duration):
                blk = UraniumHydrideBed(**params)
                run(blk, [0.0, 0.0, 0.0, 1.0], duration)
                self.assertAlmostEqual(blk.outputs[0], expected, places=5)

    def test_heat_of_absorption(self):
        """Loading an insulated bed heats it by dH per mol absorbed."""
        params = {**UHB, "heat_transfer_coefficient": 0.0, "decay_constant": 0.0}
        blk = UraniumHydrideBed(**params)
        run(blk, [1e-3, 0.0, 0.0, 0.0], 100.0)
        expected = 650.0 + blk.desorption_enthalpy * 1e-3 * 100.0 / 5e4
        self.assertAlmostEqual(blk.outputs[3], expected, places=6)
        self.assertAlmostEqual(blk.outputs[0], 2.1, places=9)

    def test_thermal_steady_state(self):
        """Closed bed: heater and decay heat balance the losses to the surroundings."""
        params = {**UHB, "heat_capacity": 1e3}
        blk = UraniumHydrideBed(**params)
        run(blk, [0.0, 100.0, 0.0, 0.0], 3000.0, dt=10.0)
        expected = 300.0 + (100.0 + blk.decay_heat * 2.0) / 10.0
        self.assertAlmostEqual(blk.outputs[3], expected, places=4)

    def test_decay_and_helium3(self):
        """Closed bed: tritium decays, each T2 molecule leaves two helium-3 atoms."""
        params = {**UHB, "decay_constant": 1e-3, "heat_capacity": 1e30}
        blk = UraniumHydrideBed(**params)
        run(blk, [0.0, 0.0, 0.0, 0.0], 1000.0)
        n = 2.0 * np.exp(-1.0)
        self.assertAlmostEqual(blk.outputs[0], n, places=6)
        self.assertAlmostEqual(blk.outputs[1], 1e-3 * n, places=9)
        self.assertAlmostEqual(blk.outputs[5], 2 * (2.0 - n), places=6)

    def test_mass_balance(self):
        """Inventory change equals loading minus delivery and decay."""
        params = {**UHB, "decay_constant": 1e-4, "initial_temperature": 700.0}
        blk = UraniumHydrideBed(**params)
        delivered, decayed = run(
            blk, [1e-4, 2000.0, 1e3, 1.0], 2000.0, integrate=(2, 1)
        )
        balance = 2.0 + 1e-4 * 2000.0 - delivered.outputs[0] - decayed.outputs[0]
        self.assertGreater(delivered.outputs[0], 0.5)
        self.assertAlmostEqual(blk.outputs[0], balance, places=6)


class TestZirconiumCobaltHydrideBed(unittest.TestCase):
    """Test the 'ZirconiumCobaltHydrideBed' block."""

    def test_ports(self):
        self.assertEqual(ZirconiumCobaltHydrideBed.input_port_labels, BED_INPUTS)
        self.assertEqual(ZirconiumCobaltHydrideBed.output_port_labels, BED_OUTPUTS)
        self.assertEqual(len(ZirconiumCobaltHydrideBed(**UHB)), 1)

    def test_material(self):
        """Jat plateau and the heat of desorption."""
        blk = ZirconiumCobaltHydrideBed(**UHB)
        p = 10 ** (11.39 - 4369.4 / 623.0)
        self.assertAlmostEqual(blk.plateau_pressure(623.0), p)
        self.assertAlmostEqual(blk.desorption_enthalpy / 1e3, 83.7, places=1)

    def test_initial_outputs(self):
        """The ZrCo plateau sets the delivered flow and p_eq."""
        blk = ZirconiumCobaltHydrideBed(**UHB)
        blk.set_solver(EUF, parent=None)
        for i, value in enumerate([1e-3, 50.0, 1e3, 0.5]):
            blk.inputs[i] = value
        blk.update(0.0)
        p = 10 ** (11.39 - 4369.4 / 650.0)
        expected = [2.0, DECAY * 2.0, 0.5 * 1e-7 * (p - 1e3), 650.0, p, 0.0]
        np.testing.assert_allclose(outputs(blk), expected, rtol=1e-12)

    def test_mass_balance(self):
        """Inventory change equals loading minus delivery and decay."""
        params = {**UHB, "decay_constant": 1e-4, "conductance": 1e-6}
        blk = ZirconiumCobaltHydrideBed(**params)
        delivered, decayed = run(
            blk, [1e-4, 2000.0, 1e3, 1.0], 2000.0, integrate=(2, 1)
        )
        balance = 2.0 + 1e-4 * 2000.0 - delivered.outputs[0] - decayed.outputs[0]
        self.assertGreater(delivered.outputs[0], 0.5)
        self.assertAlmostEqual(blk.outputs[0], balance, places=6)


class TestHydrideBedDeliveryLag(unittest.TestCase):
    """Test the 'HydrideBedDeliveryLag' block."""

    def test_ports(self):
        self.assertEqual(
            HydrideBedDeliveryLag.input_port_labels, {"inflow": 0, "demand": 1}
        )
        self.assertEqual(
            HydrideBedDeliveryLag.output_port_labels,
            {"inventory": 0, "loss": 1, "outflow": 2},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(HydrideBedDeliveryLag(**HBL)), 0)

    def test_initial_outputs(self):
        """The delivered flow starts at zero, whatever the demand."""
        blk = HydrideBedDeliveryLag(**{**HBL, "decay_constant": 1e-3})
        blk.set_solver(EUF, parent=None)
        blk.inputs[0] = 1e-3
        blk.inputs[1] = 0.01
        blk.update(0.0)
        np.testing.assert_allclose(outputs(blk), [10.0, 1e-2, 0.0])

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, full and nearly empty."""
        blk = HydrideBedDeliveryLag(**{**HBL, "decay_constant": 1e-3})
        u = np.array([1e-3, 0.01])
        for inventory in (0.2, 5.0):
            with self.subTest(inventory=inventory):
                assert_jacobian(self, blk, np.array([0.015, inventory]), u)

    def test_step_response(self):
        """First-order step of the delivered flow and the inventory it draws."""
        blk = HydrideBedDeliveryLag(**{**HBL, "gain": 2.0})
        run(blk, [0.0, 0.005], 100.0)
        target, tau, t = 0.01, 50.0, 100.0
        flow = target * (1 - np.exp(-t / tau))
        drawn = target * (t - tau * (1 - np.exp(-t / tau)))
        self.assertAlmostEqual(blk.outputs[2], flow, places=8)
        self.assertAlmostEqual(blk.outputs[0], 10.0 - drawn, places=6)

    def test_saturation(self):
        """The delivered flow is limited to max_flow, and a negative demand to 0."""
        for demand, expected in [(1.0, 0.02), (-1.0, 0.0)]:
            with self.subTest(demand=demand):
                blk = HydrideBedDeliveryLag(**{**HBL, "initial_value": 100.0})
                run(blk, [0.0, demand], 1000.0, dt=5.0)
                self.assertAlmostEqual(blk.outputs[2], expected, places=6)

    def test_empty_bed(self):
        """A bed drawn down at full flow never goes below empty."""
        blk = HydrideBedDeliveryLag(**{**HBL, "initial_value": 1.0})
        run(blk, [0.0, 1.0], 2000.0, dt=5.0)
        self.assertAlmostEqual(blk.outputs[0], 0.0, places=6)
        self.assertGreater(blk.outputs[0], -1e-9)
        self.assertLess(blk.outputs[2], 1e-7)

    def test_mass_balance(self):
        """Inventory change equals loading minus delivery and decay."""
        blk = HydrideBedDeliveryLag(**{**HBL, "decay_constant": 1e-4})
        delivered, decayed = run(blk, [2e-3, 0.015], 1000.0, integrate=(2, 1))
        balance = 10.0 + 2e-3 * 1000.0 - delivered.outputs[0] - decayed.outputs[0]
        self.assertGreater(delivered.outputs[0], 5.0)
        self.assertAlmostEqual(blk.outputs[0], balance, places=6)


if __name__ == "__main__":
    unittest.main()
