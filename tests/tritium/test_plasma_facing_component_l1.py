########################################################################################
##
##                                     TESTS FOR
##                  'tritium/fc_14_plasma_facing_component/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Integrator
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.tritium import (
    PlasmaFacingDelayLag,
    PlasmaFacingImplantation,
    PlasmaFacingTrapping,
)

# HELPERS ==============================================================================


def outputs(blk):
    """Outputs of the block as an array, in port order."""
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def run(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow into the block and return its outputs at the end.

    Also integrates the outflow and the loss, so that the mass balance can be
    checked: the second return value is the cumulative outflow plus loss.
    """
    src = Constant(inflow)
    out_int = Integrator()
    loss_int = Integrator()
    sim = Simulation(
        [src, blk, out_int, loss_int],
        [
            Connection(src, blk),
            Connection(blk[1], out_int),
            Connection(blk[2], loss_int),
        ],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return outputs(blk), out_int.outputs[0] + loss_int.outputs[0]


PFC_PORTS = {"inventory": 0, "outflow": 1, "loss": 2}

PFDL = {
    "dead_time": 100.0,
    "lag_time": 50.0,
    "n_stages": 20,
    "steady_fraction": 1.0,
    "decay_constant": 0.0,
    "initial_value": 0.0,
}

AVOGADRO = 6.02214076e23  # [1/mol]

# 304 stainless steel, INTOR conditions: Brice and Doyle, J. Nucl. Mater. 120,
# 230 (1984), Table 1, in SI and mol (their K_a / sqrt(T) is k0 sqrt(500 / T))
PFI = {
    "area": 400.0,
    "thickness": 5e-3,
    "implantation_depth": 5e-9,
    "tritium_fraction": 0.5,
    "plasma_side_temperature": 373.0,
    "coolant_side_temperature": 373.0,
    "diffusivity_prefactor": 3.8e-7,
    "diffusion_energy": 0.56,
    "recombination_prefactor": 2.14e-26 * AVOGADRO / np.sqrt(500.0),
    "recombination_energy": 0.34,
    "heat_of_transport": -0.065,
    "release_order": 2,
}

# tritium implanted for the INTOR flux of 2.5e16 /cm2/s [mol/s]
PFI_INFLOW = 2.5e20 / AVOGADRO * PFI["area"] * PFI["tritium_fraction"]

# two trap types with different depths, at 600 K
PFT = {
    "tau": 100.0,
    "loss_fraction": 0.1,
    "decay_constant": 0.0,
    "temperature": 600.0,
    "trap_capacity": [50.0, 20.0],
    "trapping_prefactor": [0.1, 0.1],
    "trapping_energy": [0.2, 0.2],
    "detrapping_prefactor": [1e13, 1e13],
    "detrapping_energy": [1.5, 1.8],
    "initial_value": 0.0,
}

NO_TRAPS = {
    "trap_capacity": [],
    "trapping_prefactor": [],
    "trapping_energy": [],
    "detrapping_prefactor": [],
    "detrapping_energy": [],
}

# TESTS ================================================================================


class TestPlasmaFacingDelayLag(unittest.TestCase):
    """Test the 'PlasmaFacingDelayLag' block."""

    def test_ports(self):
        """Same ports as the L0 PlasmaFacingComponent, and no passthrough."""
        self.assertIsNone(PlasmaFacingDelayLag.input_port_labels)
        self.assertEqual(PlasmaFacingDelayLag.output_port_labels, PFC_PORTS)
        self.assertEqual(len(PlasmaFacingDelayLag(**PFDL)), 0)

    def test_initial_outputs(self):
        """The initial inventory sits in the wall and decays; nothing leaves yet."""
        blk = PlasmaFacingDelayLag(
            **{**PFDL, "initial_value": 3.0, "decay_constant": 1e-3}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertTrue(np.allclose(outputs(blk), [3.0, 0.0, 3e-3]))

    def test_steady_state(self):
        """Outflow f u and inventory u (tau0 + tau1), for any number of stages."""
        for n_stages, f in [(0, 1.0), (1, 1.0), (20, 1.0), (20, 0.5)]:
            with self.subTest(n_stages=n_stages, f=f):
                blk = PlasmaFacingDelayLag(
                    **{**PFDL, "n_stages": n_stages, "steady_fraction": f}
                )
                out, _ = run(blk, 2.0, 3000.0)
                self.assertAlmostEqual(out[1], 2.0 * f, places=5)
                if f == 1.0:
                    dead_time = PFDL["dead_time"] if n_stages else 0.0
                    expected = 2.0 * (dead_time + PFDL["lag_time"])
                    self.assertAlmostEqual(out[0], expected, places=3)

    def test_two_lags_in_series(self):
        """One stage: the step response is that of two first-order lags."""
        blk = PlasmaFacingDelayLag(**{**PFDL, "n_stages": 1})
        out, _ = run(blk, 2.0, 60.0, dt=0.1)
        t0, t1, t = PFDL["dead_time"], PFDL["lag_time"], 60.0
        expected = 2.0 * (1 - (t0 * np.exp(-t / t0) - t1 * np.exp(-t / t1)) / (t0 - t1))
        self.assertAlmostEqual(out[1], expected, places=4)

    def test_dead_time(self):
        """Many stages: almost nothing leaves before the dead time."""
        blk = PlasmaFacingDelayLag(**{**PFDL, "n_stages": 50})
        out, _ = run(blk, 2.0, 50.0)
        self.assertLess(out[1], 1e-4)
        self.assertAlmostEqual(out[0], 100.0, places=2)

    def test_mass_balance(self):
        """Inventory plus cumulative outflow and loss equals what came in."""
        blk = PlasmaFacingDelayLag(
            **{**PFDL, "decay_constant": 1e-3, "steady_fraction": 0.7}
        )
        out, removed = run(blk, 2.0, 400.0)
        self.assertAlmostEqual(out[0] + removed, 2.0 * 400.0, places=3)


class TestPlasmaFacingImplantation(unittest.TestCase):
    """Test the 'PlasmaFacingImplantation' block."""

    def evaluate(self, blk, *inflows):
        """Outputs of the block for the given inflows, one per port."""
        blk.set_solver(EUF, parent=None)
        for i, value in enumerate(inflows):
            blk.inputs[i] = value
        blk.update(0.0)
        return outputs(blk)

    def test_ports(self):
        """Algebraic, so the inflows pass through to the outputs."""
        self.assertIsNone(PlasmaFacingImplantation.input_port_labels)
        self.assertEqual(
            PlasmaFacingImplantation.output_port_labels,
            {"inventory": 0, "permeation": 1, "recycled": 2, "loss": 3},
        )
        self.assertEqual(len(PlasmaFacingImplantation(**PFI)), 1)

    def test_balance(self):
        """Inflows are summed and split into permeation and recycling."""
        blk = PlasmaFacingImplantation(**PFI)
        out = self.evaluate(blk, 0.3 * PFI_INFLOW, 0.7 * PFI_INFLOW)
        fraction = blk.permeated_fraction(PFI_INFLOW)
        self.assertGreater(out[0], 0.0)
        self.assertAlmostEqual(out[1] / PFI_INFLOW, fraction)
        self.assertAlmostEqual(out[2] / PFI_INFLOW, 1 - fraction)
        self.assertEqual(out[3], 0.0)

    def test_zero_inflow(self):
        """No implantation: nothing in the wall, nothing out."""
        out = self.evaluate(PlasmaFacingImplantation(**PFI), 0.0)
        self.assertTrue(np.allclose(out, 0.0))

    def test_brice_doyle_permeation(self):
        """Permeation of 304 SS matches Brice and Doyle 1984, Table 2 (analytical).

        The table gives three decimals in g T/day, hence the tolerance.
        """
        for t1, expected in [(373, 0.038), (473, 0.017), (573, 0.010), (673, 0.006)]:
            with self.subTest(t1=t1):
                blk = PlasmaFacingImplantation(
                    **{**PFI, "plasma_side_temperature": float(t1)}
                )
                out = self.evaluate(blk, PFI_INFLOW)
                grams_per_day = out[1] * 86400 * 3.016
                self.assertAlmostEqual(grams_per_day, expected, delta=6e-4)

    def test_transport_regimes(self):
        """Isothermal limits: v^r -> R / x0 for large W, 1/2 for small W."""
        diffusion = PlasmaFacingImplantation(**{**PFI, "recombination_prefactor": 1e9})
        self.assertGreater(diffusion.transport_parameter(PFI_INFLOW), 1e4)
        self.assertAlmostEqual(
            diffusion.permeated_fraction(PFI_INFLOW) / (5e-9 / 5e-3), 1.0, places=3
        )
        recombination = PlasmaFacingImplantation(
            **{**PFI, "recombination_prefactor": 1e-30}
        )
        self.assertLess(recombination.transport_parameter(PFI_INFLOW), 1e-9)
        self.assertAlmostEqual(recombination.permeated_fraction(PFI_INFLOW), 0.5, 3)

    def reference_mean_concentration(self, blk, inflow):
        """Average of the profile of Doyle and Brice Eq. 32, by quadrature."""
        r = blk.release_order
        t1, t2 = blk.plasma_side_temperature, blk.coolant_side_temperature
        phi = inflow / (blk.tritium_fraction * blk.area)
        k1 = blk.recombination_coefficient(t1)
        w = blk.transport_parameter(inflow)
        vr = blk.permeated_fraction(inflow)
        inv_t0 = (t1 - t2) / (8.617333262e-5 * t1 * t2)
        q = (blk.diffusion_energy - blk.heat_of_transport) * inv_t0
        s = -blk.heat_of_transport * inv_t0
        alpha = 5e-9 / 5e-3 * (q / np.expm1(q) if q else 1.0)
        gamma = np.exp(s) * (k1 / blk.recombination_coefficient(t2)) ** (1 / r)
        f = w / (w + alpha * (1 + gamma**r))
        c_r = (phi / k1) ** (1 / r) * (1 - vr) ** (1 / r) * (1 + w)
        x = np.linspace(0.0, 1.0, 20001)
        ratio = np.expm1(q * x) / np.expm1(q) if q else x
        profile = c_r * np.exp(-s * x) * (1 - f * ratio)
        return np.sum((profile[1:] + profile[:-1]) / 2) * (x[1] - x[0])

    def test_inventory(self):
        """Inventory is F_t A x0 times the average of Eq. 32, with or without gradient."""
        # last case: Q* = E_D, a gradient with x0 / delta = 0
        for t1, q_star in [(373.0, -0.065), (673.0, -0.065), (673.0, 0.56)]:
            with self.subTest(t1=t1, q_star=q_star):
                blk = PlasmaFacingImplantation(
                    **{
                        **PFI,
                        "plasma_side_temperature": t1,
                        "heat_of_transport": q_star,
                    }
                )
                out = self.evaluate(blk, PFI_INFLOW)
                mean = self.reference_mean_concentration(blk, PFI_INFLOW)
                expected = 0.5 * 400.0 * 5e-3 * mean
                self.assertAlmostEqual(out[0] / expected, 1.0, places=6)


class TestPlasmaFacingTrapping(unittest.TestCase):
    """Test the 'PlasmaFacingTrapping' block."""

    def test_ports(self):
        """L0 PlasmaFacingComponent ports first, then the two inventories."""
        self.assertIsNone(PlasmaFacingTrapping.input_port_labels)
        self.assertEqual(
            PlasmaFacingTrapping.output_port_labels,
            {**PFC_PORTS, "mobile_inventory": 3, "trapped_inventory": 4},
        )
        self.assertEqual(len(PlasmaFacingTrapping(**PFT)), 0)

    def test_rates(self):
        """Arrhenius trapping and detrapping rates at the wall temperature."""
        blk = PlasmaFacingTrapping(**PFT)
        kt = 8.617333262e-5 * 600.0
        np.testing.assert_allclose(blk.trapping_rate, 0.1 * np.exp(-0.2 / kt))
        np.testing.assert_allclose(
            blk.detrapping_rate, 1e13 * np.exp(-np.array([1.5, 1.8]) / kt)
        )

    def test_initial_outputs(self):
        """Initial inventory is mobile; the traps start empty."""
        blk = PlasmaFacingTrapping(**{**PFT, "initial_value": 5.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertTrue(np.allclose(outputs(blk), [5.0, 0.05, 0.005, 5.0, 0.0]))

    def test_jacobian(self):
        """Analytic jacobian matches finite differences."""
        blk = PlasmaFacingTrapping(**{**PFT, "decay_constant": 1e-3})
        x, u = np.array([30.0, 10.0, 5.0]), np.array([1.0])
        numeric = np.zeros((3, 3))
        for j in range(3):
            step = np.zeros(3)
            step[j] = 1e-4
            numeric[:, j] = (
                blk.op_dyn(x + step, u, 0.0) - blk.op_dyn(x - step, u, 0.0)
            ) / 2e-4
        np.testing.assert_allclose(blk.op_dyn.jac_x(x, u, 0.0), numeric, rtol=1e-6)

    def test_steady_state(self):
        """Mobile inventory as at L0; each trap fills to n k I_m / (k I_m + p)."""
        blk = PlasmaFacingTrapping(**PFT)
        out, _ = run(blk, 2.0, 20000.0)
        mobile = 2.0 * PFT["tau"] / (1 + PFT["loss_fraction"])
        k, p = blk.trapping_rate, blk.detrapping_rate
        trapped = np.sum(np.array(PFT["trap_capacity"]) * k * mobile / (k * mobile + p))
        self.assertAlmostEqual(out[3], mobile, places=4)
        self.assertAlmostEqual(out[4], trapped, places=4)
        self.assertAlmostEqual(out[0], mobile + trapped, places=4)
        self.assertAlmostEqual(out[1], 2.0 / 1.1, places=5)
        self.assertAlmostEqual(out[2], 0.2 / 1.1, places=5)

    def test_no_traps_is_l0(self):
        """Without traps, the inventory follows the L0 exponential approach."""
        blk = PlasmaFacingTrapping(**{**PFT, **NO_TRAPS})
        out, _ = run(blk, 2.0, 50.0, dt=0.1)
        steady = 2.0 * 100.0 / 1.1
        expected = steady * (1 - np.exp(-1.1 * 50.0 / 100.0))
        self.assertAlmostEqual(out[0], expected, places=3)
        self.assertEqual(out[4], 0.0)

    def test_mass_balance(self):
        """Inventory plus cumulative outflow and loss equals what came in."""
        blk = PlasmaFacingTrapping(**{**PFT, "decay_constant": 1e-3})
        out, removed = run(blk, 2.0, 500.0)
        self.assertAlmostEqual(out[0] + removed, 2.0 * 500.0, places=3)


if __name__ == "__main__":
    unittest.main()
