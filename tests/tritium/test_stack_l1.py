########################################################################################
##
##                                     TESTS FOR
##                            'tritium/fc_18_stack/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.constants import AVOGADRO, TRITIUM_DECAY_CONSTANT
from pathsim_fusion.tritium import StackPlumeDose, StackReleaseDose

# HELPERS ==============================================================================


def run_releases(blk, release_ht, release_hto, duration, dt=0.1):
    """Feed constant HT and HTO releases into the block and return its outputs."""
    src_ht, src_hto = Constant(release_ht), Constant(release_hto)
    sim = Simulation(
        [src_ht, src_hto, blk],
        [Connection(src_ht, blk[0]), Connection(src_hto, blk[1])],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# specific activity of tritium [Bq/mol]
SPECIFIC_ACTIVITY = TRITIUM_DECAY_CONSTANT * AVOGADRO

# molar mass of tritium, atomic mass of 3H 3.01605 u (AME2020) [g/mol]
TRITIUM_MOLAR_MASS = 3.016

# Raskob et al., Fusion Eng. Des. 230, 115889 (2026), Table 10: effective dose with
# ingestion at 1 km for 1 g released over one year at 10 m with building wake [mSv/g]
DOSE_PER_GRAM_HT = 6.18e-4
DOSE_PER_GRAM_HTO = 1.49e-2

SRD = {
    "dose_factor_ht": 1e-3 * DOSE_PER_GRAM_HT * TRITIUM_MOLAR_MASS,
    "dose_factor_hto": 1e-3 * DOSE_PER_GRAM_HTO * TRITIUM_MOLAR_MASS,
    "accounting_period": 10.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

# receptor 1 km downwind of a 30 m stack
SPD = {
    "stack_height": 30.0,
    "distance": 1000.0,
    "wind_speed": 5.0,
    "wind_fraction": 0.25,
    "sigma_coefficient": 0.06,
    "sigma_exponent": 0.92,
    "breathing_rate": 2.66e-4,
    "dose_coefficient_ht": 1.8e-15,
    "dose_coefficient_hto": 1.8e-11,
}


def plume_concentration(activity_rate, p):
    """Gaussian plume averaged over one of 12 sectors, written out [Bq/m3]."""
    x = p["distance"]
    sigma_z = p["sigma_coefficient"] * x ** p["sigma_exponent"]
    sector_width = 2 * np.pi * x / 12
    vertical = (
        np.sqrt(2 / np.pi) / sigma_z * np.exp(-0.5 * (p["stack_height"] / sigma_z) ** 2)
    )
    return (
        p["wind_fraction"] * activity_rate * vertical / (sector_width * p["wind_speed"])
    )


# TESTS ================================================================================


class TestStackReleaseDose(unittest.TestCase):
    """Test the 'StackReleaseDose' block."""

    def test_ports(self):
        """L0 Stack outputs first, then the period releases and the dose."""
        self.assertEqual(
            StackReleaseDose.input_port_labels, {"release_ht": 0, "release_hto": 1}
        )
        self.assertEqual(
            StackReleaseDose.output_port_labels,
            {
                "inventory": 0,
                "loss": 1,
                "cumulative_ht": 2,
                "cumulative_hto": 3,
                "dose": 4,
            },
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(StackReleaseDose(**SRD)), 0)

    def test_initial_outputs(self):
        """Initial release is cumulative only; the period starts empty."""
        blk = StackReleaseDose(**{**SRD, "decay_constant": 0.1, "initial_value": 4.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        np.testing.assert_allclose(blk.outputs[0], 4.0)
        np.testing.assert_allclose(blk.outputs[1], 0.4)
        np.testing.assert_allclose(
            [blk.outputs[2], blk.outputs[3], blk.outputs[4]], 0.0
        )

    def test_period_release_and_dose(self):
        """Within one period the releases integrate and the dose sums the forms."""
        out = run_releases(
            StackReleaseDose(**{**SRD, "accounting_period": 100.0}), 1.0, 3.0, 5.0
        )
        np.testing.assert_allclose(out[0], 20.0, rtol=1e-8)
        np.testing.assert_allclose(out[1], 0.0)
        np.testing.assert_allclose(out[2], 5.0, rtol=1e-8)
        np.testing.assert_allclose(out[3], 15.0, rtol=1e-8)
        dose = SRD["dose_factor_ht"] * 5.0 + SRD["dose_factor_hto"] * 15.0
        np.testing.assert_allclose(out[4], dose, rtol=1e-8)

    def test_period_reset(self):
        """The period release restarts each period; the cumulative one does not."""
        out = run_releases(StackReleaseDose(**SRD), 1.0, 3.0, 25.0)
        np.testing.assert_allclose(out[0], 100.0, rtol=1e-8)
        np.testing.assert_allclose(out[2], 5.0, rtol=1e-6)
        np.testing.assert_allclose(out[3], 15.0, rtol=1e-6)
        dose = SRD["dose_factor_ht"] * 5.0 + SRD["dose_factor_hto"] * 15.0
        np.testing.assert_allclose(out[4], dose, rtol=1e-6)

    def test_decay(self):
        """Cumulative release with decay follows (u/lambda)(1 - exp(-lambda t))."""
        lam = 0.05
        out = run_releases(
            StackReleaseDose(
                **{**SRD, "decay_constant": lam, "accounting_period": 1000.0}
            ),
            1.0,
            3.0,
            40.0,
            dt=0.01,
        )
        expected = 4.0 / lam * (1 - np.exp(-lam * 40.0))
        np.testing.assert_allclose(out[0], expected, rtol=1e-4)
        np.testing.assert_allclose(out[1], lam * expected, rtol=1e-4)
        # the period release counts what left the stack, without decay
        np.testing.assert_allclose(out[2], 40.0, rtol=1e-8)
        np.testing.assert_allclose(out[3], 120.0, rtol=1e-8)


class TestStackPlumeDose(unittest.TestCase):
    """Test the 'StackPlumeDose' block."""

    def evaluate(self, blk, release_ht, release_hto):
        blk.inputs[0] = release_ht
        blk.inputs[1] = release_hto
        blk.update(0.0)
        return np.array([blk.outputs[i] for i in range(3)])

    def test_ports(self):
        self.assertEqual(
            StackPlumeDose.input_port_labels, {"release_ht": 0, "release_hto": 1}
        )
        self.assertEqual(
            StackPlumeDose.output_port_labels,
            {"dose_rate_ht": 0, "dose_rate_hto": 1, "air_concentration": 2},
        )

    def test_passthrough(self):
        """Algebraic block: the outputs follow the releases directly."""
        self.assertEqual(len(StackPlumeDose(**SPD)), 1)

    def test_specific_activity(self):
        """Activity per release rate is about 3.57e14 Bq per gram (Raskob, Table 13)."""
        blk = StackPlumeDose(**SPD)
        out = self.evaluate(blk, 0.0, 1.0)
        activity_rate = out[2] / blk.dilution_factor
        np.testing.assert_allclose(
            activity_rate, 3.57e14 * TRITIUM_MOLAR_MASS, rtol=1e-2
        )

    def test_dilution_factor(self):
        """Matches the sector-averaged plume, also at ground level."""
        for height in (30.0, 0.0):
            with self.subTest(stack_height=height):
                p = {**SPD, "stack_height": height}
                blk = StackPlumeDose(**p)
                np.testing.assert_allclose(
                    blk.dilution_factor, plume_concentration(1.0, p), rtol=1e-12
                )

    def test_iaea_dispersion_factor(self):
        """Reproduces F of IAEA SRS 19, Table I, for release heights above 80 m.

        With P_p = 1 and u_a = 1 the dilution factor is F. Table I gives F to
        one significant figure with E = 0.265 and G = 0.818 (its footnote b);
        the column is reproduced at H = 80 m beyond the screening plateau.
        """
        table = {
            1000: 1e-5,
            2000: 5e-6,
            4000: 2e-6,
            8000: 5e-7,
            10000: 3e-7,
            15000: 1e-7,
            20000: 9e-8,
        }
        for distance, f in table.items():
            with self.subTest(distance=distance):
                blk = StackPlumeDose(
                    **{
                        **SPD,
                        "stack_height": 80.0,
                        "distance": float(distance),
                        "wind_speed": 1.0,
                        "wind_fraction": 1.0,
                        "sigma_coefficient": 0.265,
                        "sigma_exponent": 0.818,
                    }
                )
                digit = 10 ** np.floor(np.log10(f))
                self.assertLessEqual(abs(blk.dilution_factor - f), 0.5 * digit)

    def test_outputs(self):
        """Each form gives its own dose rate; the concentration sums both."""
        blk = StackPlumeDose(**SPD)
        out = self.evaluate(blk, 2e-9, 5e-9)
        c_ht = plume_concentration(SPECIFIC_ACTIVITY * 2e-9, SPD)
        c_hto = plume_concentration(SPECIFIC_ACTIVITY * 5e-9, SPD)
        np.testing.assert_allclose(out[0], 2.66e-4 * 1.8e-15 * c_ht, rtol=1e-12)
        np.testing.assert_allclose(out[1], 2.66e-4 * 1.8e-11 * c_hto, rtol=1e-12)
        np.testing.assert_allclose(out[2], c_ht + c_hto, rtol=1e-12)

    def test_no_release(self):
        np.testing.assert_allclose(self.evaluate(StackPlumeDose(**SPD), 0.0, 0.0), 0.0)

    def test_simulation_by_port_name(self):
        """Runs in a Simulation wired by port name, same result as one update."""
        plume = StackPlumeDose(**SPD)
        src_ht, src_hto = Constant(2e-9), Constant(5e-9)
        sim = Simulation(
            [src_ht, src_hto, plume],
            [
                Connection(src_ht, plume["release_ht"]),
                Connection(src_hto, plume["release_hto"]),
            ],
            dt=1.0,
            log=False,
        )
        sim.run(3.0)
        expected = self.evaluate(StackPlumeDose(**SPD), 2e-9, 5e-9)
        np.testing.assert_allclose(
            [plume.outputs[i] for i in range(3)], expected, rtol=1e-12
        )


if __name__ == "__main__":
    unittest.main()
