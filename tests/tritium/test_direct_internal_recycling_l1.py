########################################################################################
##
##                                     TESTS FOR
##                 'tritium/fc_04_direct_internal_recycling/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.constants import GAS_CONSTANT
from pathsim_fusion.tritium import DirectRecyclingSplit, MetalFoilPump

# HELPERS ==============================================================================

SPECIES_IN = {"n_H_in": 0, "n_D_in": 1, "n_T_in": 2, "n_He_in": 3, "n_Z_in": 4}

SPLIT_OUT = {
    "perm_H": 0,
    "perm_D": 1,
    "perm_T": 2,
    "ret_H": 3,
    "ret_D": 4,
    "ret_T": 5,
    "ret_He": 6,
    "ret_Z": 7,
}

# distinct decoy values on every species port, so a swapped port fails loudly
FEED = [1.0, 2.0, 3.0, 4.0, 5.0]

DRS = {"efficiency": 0.8, "cutoff_pressure": 1.0}

# Peters 2020 Fig. 4.8: equal surfaces with sticking 2e-5 at 700 C, absorbed
# upstream flux 0.1 Pa m3/(m2 s), volume-to-area ratio 1 m, closed volume
T_FOIL = 973.15
MFP = {
    "area": 1.0,
    "volume": 1.0,
    "temperature": T_FOIL,
    "molar_mass": 2.016e-3,
    "sticking_upstream": 2e-5,
    "sticking_downstream": 2e-5,
    "absorbed_flux": 0.1 / (GAS_CONSTANT * T_FOIL),
    "pumping_speed": 0.0,
    "cutoff_pressure": 1.0,
    "initial_value": np.zeros(3),
}

# impingement factor of H2 at the foil temperature (Peters Eq. 3.10) [mol/m2/s/Pa]
MU = 1 / np.sqrt(2 * np.pi * 2.016e-3 * GAS_CONSTANT * T_FOIL)

# feed well above the absorption capacity (2 j A = 2.5e-5 mol/s of atoms)
MFP_FEED = [1e-3, 2e-3, 3e-3, 4e-4, 5e-4]


def run_with_inputs(blk, inputs, duration, dt=1.0):
    """Feed constant values into each input port and run the block."""
    srcs = [Constant(v) for v in inputs]
    sim = Simulation(
        [*srcs, blk],
        [Connection(src, blk[i]) for i, src in enumerate(srcs)],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def outputs_of(blk, inputs):
    """Set the inputs of the bare block, update it and return its outputs."""
    blk.set_solver(EUF, parent=None)
    for i, value in enumerate(inputs):
        blk.inputs[i] = value
    blk.update(0.0)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# TESTS ================================================================================


class TestDirectRecyclingSplit(unittest.TestCase):
    """Test the 'DirectRecyclingSplit' block."""

    def test_ports(self):
        self.assertEqual(
            DirectRecyclingSplit.input_port_labels, {**SPECIES_IN, "p_in": 5}
        )
        self.assertEqual(DirectRecyclingSplit.output_port_labels, SPLIT_OUT)

    def test_passthrough(self):
        """The outputs follow the inputs directly, with no state in between."""
        self.assertEqual(len(DirectRecyclingSplit(**DRS)), 1)

    def test_split_above_cutoff(self):
        """Each hydrogen isotope is split by the efficiency; He and Z stay."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 2.0])
        expected = [0.8, 1.6, 2.4, 0.2, 0.4, 0.6, 4.0, 5.0]
        np.testing.assert_allclose(out, expected, rtol=1e-12)

    def test_cutoff(self):
        """Below the cut-off pressure everything goes to the retentate."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 0.5])
        np.testing.assert_allclose(out, [0, 0, 0, *FEED], rtol=1e-12)

    def test_at_cutoff(self):
        """The foil pump still works at exactly the cut-off pressure."""
        out = outputs_of(DirectRecyclingSplit(**DRS), [*FEED, 1.0])
        self.assertAlmostEqual(out[2], 0.8 * 3.0)

    def test_species_balance(self):
        """Permeate plus retentate equals the feed, species by species."""
        for eta in (0.0, 0.3, 1.0):
            with self.subTest(efficiency=eta):
                blk = DirectRecyclingSplit(efficiency=eta, cutoff_pressure=1.0)
                out = outputs_of(blk, [*FEED, 10.0])
                np.testing.assert_allclose(out[0:3] + out[3:6], FEED[0:3])
                np.testing.assert_allclose(out[6:8], FEED[3:5])


class TestMetalFoilPump(unittest.TestCase):
    """Test the 'MetalFoilPump' block."""

    def test_ports(self):
        self.assertEqual(MetalFoilPump.input_port_labels, {**SPECIES_IN, "p_in": 5})
        self.assertEqual(
            MetalFoilPump.output_port_labels,
            {**SPLIT_OUT, "p_d": 8, "inventory": 9},
        )

    def test_passthrough(self):
        """The retentate follows the feed directly."""
        self.assertEqual(len(MetalFoilPump(**MFP)), 1)

    def test_derived_quantities(self):
        """Permeation probability (Eq. 4.35) and re-absorption rate (Eq. 3.10)."""
        blk = MetalFoilPump(**{**MFP, "sticking_upstream": 6e-5})
        self.assertAlmostEqual(blk.permeation_probability, 0.25)
        self.assertAlmostEqual(blk.reabsorption_rate, MU * 2e-5 * GAS_CONSTANT * T_FOIL)

    def test_initial_value(self):
        """The downstream volume starts with the given content."""
        x0 = np.array([1e-3, 2e-3, 4e-3])
        blk = MetalFoilPump(**{**MFP, "initial_value": x0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        p_d = np.sum(x0) / 2 * GAS_CONSTANT * T_FOIL
        self.assertAlmostEqual(blk.outputs[8], p_d)
        self.assertAlmostEqual(blk.outputs[9], 4e-3)

    def test_initial_outputs(self):
        """The downstream volume starts empty, so nothing is pumped."""
        blk = MetalFoilPump(**MFP)
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        np.testing.assert_allclose(
            [blk.outputs[i] for i in (0, 1, 2, 8, 9)], 0.0, atol=0.0
        )

    def test_outputs_at_state(self):
        """Every output at a given downstream content, against hand algebra."""
        blk = MetalFoilPump(**{**MFP, "pumping_speed": 0.5})
        x = np.array([1e-3, 2e-3, 4e-3])
        u = np.array([*MFP_FEED, 5.0])
        out = blk.func_alg(x, u, 0.0)

        chi, k = 0.5, blk.reabsorption_rate
        share = 2 * MFP["absorbed_flux"] / np.sum(MFP_FEED[:3])
        absorbed = share * np.array(MFP_FEED[:3])
        p_d = np.sum(x) * GAS_CONSTANT * T_FOIL / 2

        np.testing.assert_allclose(out[0:3], 0.5 * x)
        np.testing.assert_allclose(out[3:6], u[:3] - chi * absorbed + (1 - chi) * k * x)
        np.testing.assert_allclose(out[6:8], MFP_FEED[3:5])
        self.assertAlmostEqual(out[8], p_d)
        self.assertAlmostEqual(out[9], 4e-3)

    def test_feed_limited(self):
        """A feed below the absorption capacity is absorbed completely."""
        blk = MetalFoilPump(**MFP)
        feed = np.array([1e-6, 2e-6, 3e-6, 4e-6, 5e-6, 5.0])
        rhs = blk.func_dyn(np.zeros(3), feed, 0.0)
        np.testing.assert_allclose(rhs, 0.5 * feed[:3])

    def test_cutoff(self):
        """Below the cut-off pressure nothing is absorbed upstream."""
        blk = MetalFoilPump(**MFP)
        u = np.array([*MFP_FEED, 0.5])
        np.testing.assert_allclose(blk.func_dyn(np.zeros(3), u, 0.0), 0.0)
        out = blk.func_alg(np.zeros(3), u, 0.0)
        np.testing.assert_allclose(out[3:8], MFP_FEED)

    def test_jacobian(self):
        """The analytic jacobian matches finite differences."""
        blk = MetalFoilPump(**{**MFP, "pumping_speed": 0.3})
        x = np.array([1e-3, 2e-3, 4e-3])
        u = np.array([*MFP_FEED, 5.0])
        eps = 1e-9
        numeric = np.column_stack(
            [
                (blk.func_dyn(x + eps * e, u, 0.0) - blk.func_dyn(x, u, 0.0)) / eps
                for e in np.eye(3)
            ]
        )
        np.testing.assert_allclose(blk.jac_dyn(x, u, 0.0), numeric, rtol=1e-6)

    def test_peters_pressure_rise(self):
        """Closed volume: Peters Fig. 4.8, about 6.2 Pa after 600 s.

        Peters (Sec. 4.2) also states that the hydrogen dissolved in the foil
        at t = 0 is equivalent to 3.13 Pa, which is Eq. 4.40 at p_d = 0.
        """
        blk = MetalFoilPump(**MFP)
        out = run_with_inputs(blk, [*MFP_FEED, 5.0], 600.0)

        # analytic first-order rise to chi j / ((1 - chi) mu R T sigma alpha)
        mu_rt = MU * GAS_CONSTANT * T_FOIL
        p_ss = 0.1 / (mu_rt * 2e-5)
        tau = 1 / (0.5 * mu_rt * 2e-5)
        self.assertAlmostEqual(p_ss, 6.26, places=2)
        # with V / A = 1 m, j / k_abs is j / (R T mu sigma alpha) in Pa
        p_c0 = blk.permeation_probability * 0.1 / blk.reabsorption_rate
        self.assertAlmostEqual(p_c0, 3.13, places=2)
        np.testing.assert_allclose(out[8], p_ss * (1 - np.exp(-600 / tau)), rtol=1e-4)
        self.assertAlmostEqual(out[8], 6.2, places=1)
        np.testing.assert_allclose(out[0:3], 0.0, atol=1e-15)

    def test_pumped_steady_state(self):
        """With pumping, the steady permeate is chi times the absorbed feed."""
        blk = MetalFoilPump(**{**MFP, "pumping_speed": 0.02})
        u = [*MFP_FEED, 5.0]
        out = run_with_inputs(blk, u, 3000.0, dt=5.0)

        share = 2 * MFP["absorbed_flux"] / np.sum(MFP_FEED[:3])
        absorbed = share * np.array(MFP_FEED[:3])
        k_abs = blk.reabsorption_rate
        held = 0.5 * absorbed / (0.5 * k_abs + 0.02)
        permeate = 0.02 * held

        np.testing.assert_allclose(out[0:3], permeate, rtol=1e-6)
        self.assertAlmostEqual(out[9], held[2], places=10)
        # composition of the permeate is that of the feed
        np.testing.assert_allclose(out[0:3] / out[2], [1 / 3, 2 / 3, 1.0])

    def test_species_balance(self):
        """At steady state the permeate plus retentate equals the feed."""
        blk = MetalFoilPump(**{**MFP, "pumping_speed": 0.02})
        out = run_with_inputs(blk, [*MFP_FEED, 5.0], 3000.0, dt=5.0)
        np.testing.assert_allclose(out[0:3] + out[3:6], MFP_FEED[:3], rtol=1e-8)
        np.testing.assert_allclose(out[6:8], MFP_FEED[3:5])


if __name__ == "__main__":
    unittest.main()
