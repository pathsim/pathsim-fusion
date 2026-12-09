########################################################################################
##
##                                     TESTS FOR
##                    'tritium/fc_12_coolant_purification/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import BypassCoolantPurification, RegenerativeSorptionBed

# HELPERS ==============================================================================


def run_with_balance(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow, integrate outflow and loss, return the end state.

    Returns the outputs of the block and the cumulative outflow and loss.
    """
    src = Constant(inflow)
    int_out = Integrator()
    int_loss = Integrator()
    sim = Simulation(
        [src, blk, int_out, int_loss],
        [
            Connection(src, blk),
            Connection(blk[1], int_out),
            Connection(blk[2], int_loss),
        ],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    outputs = np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])
    return outputs, int_out.outputs[0], int_loss.outputs[0]


# helium-cooled loop of Franza (2013), Sec. 3
FRANZA = {
    "coolant_mass": 22600.0,
    "coolant_flow": 2400.0,
    "bypass_fraction": 0.001,
    "efficiency": 0.95,
    "leak_rate": 0.0,
    "coolant_pressure": 8.0e6,
    "coolant_molar_mass": 4.0026e-3,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# small loop with a short residence time, for fast simulations
BYPASS = {
    "coolant_mass": 100.0,
    "coolant_flow": 10.0,
    "bypass_fraction": 0.1,
    "efficiency": 0.5,
    "leak_rate": 1e-4,
    "coolant_pressure": 8.0e6,
    "coolant_molar_mass": 4.0026e-3,
    "decay_constant": 2e-4,
    "initial_value": 0.0,
}

# two staggered beds with a short cycle, for fast simulations
BEDS = {
    "coolant_mass": 100.0,
    "coolant_flow": 10.0,
    "bypass_fraction": 0.1,
    "bed_mass": 5.0,
    "n_beds": 2,
    "n_nodes": 5,
    "ldf_coefficient": 1e-2,
    "isotherm_constant": 50.0,
    "adsorption_time": 500.0,
    "regeneration_time": 500.0,
    "release_time": 50.0,
    "leak_rate": 1e-5,
    "decay_constant": 2e-5,
    "initial_value": 10.0,
}

# TESTS ================================================================================


class TestBypassCoolantPurification(unittest.TestCase):
    """Test the 'BypassCoolantPurification' block."""

    def test_ports(self):
        """L0 CoolantPurification ports plus the partial pressure, no passthrough."""
        self.assertIsNone(BypassCoolantPurification.input_port_labels)
        self.assertEqual(
            BypassCoolantPurification.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "partial_pressure": 3},
        )
        self.assertEqual(len(BypassCoolantPurification(**BYPASS)), 0)

    def test_franza_residence_time(self):
        """Franza (2013) loop: the tritium stays about 2.75 h in the coolant."""
        blk = BypassCoolantPurification(**FRANZA)
        self.assertAlmostEqual(1 / blk.removal_rate / 3600, 2.75, places=2)

    def test_full_bypass_transient(self):
        """Large alpha eta: removal 2 alpha eta / (2 - alpha eta) W C (Franza Eq. 3.6).

        At alpha eta = 0.8 this is 1.33 W C, against 0.8 W C for a single pass.
        """
        params = {**BYPASS, "bypass_fraction": 1.0, "efficiency": 0.8}
        blk = BypassCoolantPurification(**params)
        out, _, _ = run_with_balance(blk, 3.0, 20.0, dt=0.1)
        rate = 2 * 0.8 / (2 - 0.8) * 10.0 / 100.0 + 1e-4 + 2e-4
        expected = 3.0 / rate * (1 - np.exp(-rate * 20.0))
        self.assertAlmostEqual(out[0] / expected, 1.0, places=3)

    def test_no_purification(self):
        """With no bypass or no efficiency nothing is removed."""
        for key in ("bypass_fraction", "efficiency"):
            with self.subTest(key=key):
                blk = BypassCoolantPurification(**{**BYPASS, key: 0.0})
                dx = blk.func_dyn(np.array([2.0]), np.array([3.0]), 0.0)
                self.assertAlmostEqual(dx[0], 3.0 - (1e-4 + 2e-4) * 2.0)

    def test_initial_outputs(self):
        """Outputs follow from the initial inventory."""
        blk = BypassCoolantPurification(**{**BYPASS, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        moles_coolant = BYPASS["coolant_mass"] / BYPASS["coolant_molar_mass"]
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[1], 2.0 * 2 * 0.05 / 1.95 * 10.0 / 100.0)
        self.assertAlmostEqual(blk.outputs[2], (1e-4 + 2e-4) * 2.0)
        self.assertAlmostEqual(blk.outputs[3], 8.0e6 * 2.0 / moles_coolant)

    def test_steady_state(self):
        """At steady state the inflow leaves as outflow plus loss."""
        blk = BypassCoolantPurification(**BYPASS)
        out, _, _ = run_with_balance(blk, 3.0, 5000.0)
        rate = 2 * 0.05 / 1.95 * 10.0 / 100.0 + 1e-4 + 2e-4
        self.assertAlmostEqual(out[0] * rate / 3.0, 1.0, places=5)
        self.assertAlmostEqual((out[1] + out[2]) / 3.0, 1.0, places=5)

    def test_mass_balance(self):
        """During the transient, inventory plus what left equals what came in."""
        blk = BypassCoolantPurification(**{**BYPASS, "initial_value": 50.0})
        out, cum_out, cum_loss = run_with_balance(blk, 0.5, 300.0)
        self.assertAlmostEqual(out[0] + cum_out + cum_loss, 50.0 + 0.5 * 300.0, 4)


class TestRegenerativeSorptionBed(unittest.TestCase):
    """Test the 'RegenerativeSorptionBed' block."""

    def test_ports(self):
        """L0 CoolantPurification ports plus the bed inventory, no passthrough."""
        self.assertIsNone(RegenerativeSorptionBed.input_port_labels)
        self.assertEqual(
            RegenerativeSorptionBed.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "bed_inventory": 3},
        )
        self.assertEqual(len(RegenerativeSorptionBed(**BEDS)), 0)

    def test_staggered_phases(self):
        """Beds start staggered over the cycle; two events per bed switch them."""
        two = RegenerativeSorptionBed(**BEDS)
        self.assertEqual(list(two.adsorbing), [True, False])
        self.assertEqual(len(two.events), 4)

        four = RegenerativeSorptionBed(
            **{
                **BEDS,
                "n_beds": 4,
                "adsorption_time": 750.0,
                "regeneration_time": 250.0,
            }
        )
        self.assertEqual(list(four.adsorbing), [True, False, True, True])

    def test_initial_outputs(self):
        """Clean beds: all the inventory is in the coolant, nothing released."""
        blk = RegenerativeSorptionBed(**BEDS)
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 10.0)
        self.assertEqual(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], (1e-5 + 2e-5) * 10.0)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_clean_bed_removal(self):
        """A clean bed removes the share 1 - (1 + a)^-N of what flows through."""
        blk = RegenerativeSorptionBed(**{**BEDS, "leak_rate": 0.0})
        x = np.zeros(1 + 2 * 5)
        x[0] = 10.0
        dx = blk.func_dyn(x, np.array([0.0]), 0.0)
        flow = 0.1 * 10.0
        a = (5.0 / 5) * 1e-2 * 50.0 / flow
        expected = flow * 10.0 / 100.0 * (1 - (1 + a) ** -5)
        removal = -dx[0] - 2e-5 * 10.0
        self.assertAlmostEqual(removal, expected)
        self.assertAlmostEqual(np.sum(dx[1:]) * 5.0 / 5, removal)

    def test_node_balances(self):
        """The rhs matches the node recursion of a loaded bed in both phases."""
        blk = RegenerativeSorptionBed(**BEDS)
        rng = np.random.default_rng(0)
        x = rng.uniform(0.5, 2.0, 1 + 2 * 5)
        q = x[1:].reshape(2, 5)
        k, K, lam, m_n, F = 1e-2, 50.0, 2e-5, 1.0, 1.0

        # bed 0 adsorbs, bed 1 regenerates
        c = x[0] / 100.0
        dq_ads = np.zeros(5)
        for n in range(5):
            c = (F * c + m_n * k * q[0, n]) / (F + m_n * k * K)
            dq_ads[n] = k * (K * c - q[0, n]) - lam * q[0, n]
        dx_coolant = 0.3 - F * (x[0] / 100.0 - c) - (1e-5 + lam) * x[0]
        dq_reg = -(1 / 50.0 + lam) * q[1]

        expected = np.concatenate(([dx_coolant], dq_ads, dq_reg))
        dx = blk.func_dyn(x, np.array([0.1, 0.2]), 0.0)
        np.testing.assert_allclose(dx, expected, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(
            blk.jac_dyn(x, None, 0.0) @ x, dx - 0.3 * np.eye(11)[0]
        )

    def test_regenerating_bed_release(self):
        """A regenerating bed releases its loading with the release time."""
        blk = RegenerativeSorptionBed(**BEDS)
        x = np.zeros(1 + 2 * 5)
        x[6:] = 3.0
        dx = blk.func_dyn(x, np.array([0.0]), 0.0)
        np.testing.assert_allclose(dx[6:], -(1 / 50.0 + 2e-5) * 3.0)

    def test_no_bed_adsorbing(self):
        """With every bed regenerating, nothing is removed from the coolant."""
        blk = RegenerativeSorptionBed(**BEDS)
        blk._switch(0, False)(0.0)
        dx = blk.func_dyn(np.concatenate(([10.0], np.zeros(10))), np.zeros(1), 0.0)
        self.assertAlmostEqual(dx[0], -(1e-5 + 2e-5) * 10.0)

    def test_no_flow(self):
        """With no flow through the beds, nothing is removed and loaded nodes stay put."""
        for key in ("bypass_fraction", "coolant_flow"):
            with self.subTest(key=key):
                blk = RegenerativeSorptionBed(**{**BEDS, key: 0.0})
                x = np.concatenate(([10.0], np.full(10, 2.0)))
                dx = blk.func_dyn(x, np.zeros(1), 0.0)
                self.assertAlmostEqual(dx[0], -(1e-5 + 2e-5) * 10.0)
                np.testing.assert_allclose(dx[1:6], -2e-5 * 2.0)

    def test_saturation(self):
        """One bed that never regenerates ends at equilibrium with the coolant."""
        params = {
            **BEDS,
            "n_beds": 1,
            "adsorption_time": 1e9,
            "regeneration_time": 1.0,
            "leak_rate": 0.0,
            "decay_constant": 0.0,
        }
        blk = RegenerativeSorptionBed(**params)
        out, _, _ = run_with_balance(blk, 0.0, 20000.0, dt=10.0)
        c = 10.0 / (100.0 + 5.0 * 50.0)
        self.assertAlmostEqual(out[0], 10.0, places=6)
        self.assertAlmostEqual(out[3], 5.0 * 50.0 * c, places=5)

    def test_phase_switches(self):
        """Events swap the phases: at 750 s bed 0 regenerates and bed 1 adsorbs."""
        blk = RegenerativeSorptionBed(**BEDS)
        out, cum_out, _ = run_with_balance(blk, 0.0, 750.0)
        self.assertEqual(list(blk.adsorbing), [False, True])
        self.assertGreater(out[1], 0.0)
        self.assertGreater(cum_out, 0.0)

    def test_mass_balance(self):
        """Across several cycles, inventory plus what left equals what came in."""
        blk = RegenerativeSorptionBed(**BEDS)
        out, cum_out, cum_loss = run_with_balance(blk, 0.01, 3000.0)
        self.assertAlmostEqual(out[0] + cum_out + cum_loss, 10.0 + 0.01 * 3000.0, 6)

    def test_reset(self):
        """Reset sets the beds back to their phases at t = 0."""
        blk = RegenerativeSorptionBed(**BEDS)
        run_with_balance(blk, 0.0, 750.0)
        blk.reset()
        self.assertEqual(list(blk.adsorbing), [True, False])


if __name__ == "__main__":
    unittest.main()
