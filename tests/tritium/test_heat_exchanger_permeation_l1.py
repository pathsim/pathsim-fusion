########################################################################################
##
##                                     TESTS FOR
##                 'tritium/fc_13_heat_exchanger_permeation/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.special import lambertw

from pathsim_fusion.tritium import PermeatorAgainstVacuum, TubeBankPermeation

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration, dt=0.1):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=dt, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


HX_PORTS = {"inventory": 0, "permeated": 1, "returned": 2, "loss": 3}

# nickel tube of Rader et al. (2018), with a barrier
TBP = {
    "length": 50.0,
    "inner_diameter": 0.0254,
    "outer_diameter": 0.0259,
    "velocity": 2.5,
    "n_tubes": 1,
    "mass_transfer_coefficient": 1.71e-4,
    "permeability": 4.3e-10,
    "permeation_reduction_factor": 10.0,
    "solubility_law": "henry",
    "solubility": 5.3e-7,
    "n_cells": 20,
    "initial_value": 0.0,
}

# TESTS ================================================================================


class TestTubeBankPermeation(unittest.TestCase):
    """Test the 'TubeBankPermeation' block."""

    def test_ports(self):
        """Keeps the ports of the L0 HeatExchangerPermeation, no passthrough."""
        self.assertIsNone(TubeBankPermeation.input_port_labels)
        self.assertEqual(TubeBankPermeation.output_port_labels, HX_PORTS)
        self.assertEqual(len(TubeBankPermeation(**TBP)), 0)

    def test_effective_permeability(self):
        blk = TubeBankPermeation(**TBP)
        self.assertAlmostEqual(blk.effective_permeability, 4.3e-11)

    def test_initial_outputs(self):
        """Initial inventory is spread over the cells; nothing is lost."""
        blk = TubeBankPermeation(**{**TBP, "n_cells": 4, "initial_value": 2.0})
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertGreater(blk.outputs[1], 0.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_no_barrier_is_permeator(self):
        """With PRF = 1 the block is the permeator against vacuum."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                params = {**TBP, "solubility_law": law, "solubility": solubility}
                tbp = TubeBankPermeation(
                    **{**params, "permeation_reduction_factor": 1.0}
                )
                params.pop("permeation_reduction_factor")
                pav = PermeatorAgainstVacuum(**params)
                out_tbp = run_to_steady(tbp, 1e-3, 100.0)
                out_pav = run_to_steady(pav, 1e-3, 100.0)
                np.testing.assert_allclose(out_tbp, out_pav, rtol=1e-12)

    def test_sieverts_tanks_in_series(self):
        """Linear flux: steady fraction permeated is that of N tanks in series."""
        blk = TubeBankPermeation(
            **{**TBP, "solubility_law": "sieverts", "solubility": 1e-3}
        )
        out = run_to_steady(blk, 1.0, 200.0)
        zeta = blk.permeability / (
            blk.permeation_reduction_factor
            * blk.mass_transfer_coefficient
            * blk.solubility
            * blk.wall_thickness
        )
        tau = blk.volume / blk.flow_rate
        rate = blk.specific_area * blk.mass_transfer_coefficient * zeta / (1 + zeta)
        expected = 1 - (1 + rate * tau / blk.n_cells) ** (-blk.n_cells)
        self.assertAlmostEqual(out[1], expected, places=6)
        self.assertAlmostEqual(out[1] + out[2], 1.0, places=6)

    def test_henry_converges_to_rader(self):
        """Henry liquid: many cells approach Rader's closed form with P_m / PRF."""
        blk = TubeBankPermeation(**{**TBP, "n_cells": 200})
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 200.0)

        k = blk.mass_transfer_coefficient
        p_m = blk.permeability / blk.permeation_reduction_factor
        c_star = (p_m / (2 * k * blk.wall_thickness)) ** 2 / blk.solubility
        xi = c_star / (inflow / blk.flow_rate)
        ntu = blk.specific_area * k * blk.volume / blk.flow_rate
        root = np.sqrt(1 / xi + 1)
        w = np.real(lambertw(np.exp(root + np.log(root - 1) - ntu - 1)))
        expected = 1 - xi * (w**2 + 2 * w)

        self.assertAlmostEqual(out[1] / inflow, expected, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)

    def test_barrier_reduces_permeation(self):
        """A larger PRF lets less tritium through and raises the inventory."""
        low = run_to_steady(TubeBankPermeation(**TBP), 1e-3, 200.0)
        high = run_to_steady(
            TubeBankPermeation(**{**TBP, "permeation_reduction_factor": 100.0}),
            1e-3,
            200.0,
        )
        self.assertLess(high[1], low[1])
        self.assertGreater(high[0], low[0])

    def test_jacobian(self):
        """Analytic jacobian matches finite differences, for both laws."""
        for law, solubility in (("henry", 5.3e-7), ("sieverts", 1e-3)):
            with self.subTest(law=law):
                blk = TubeBankPermeation(
                    **{**TBP, "solubility_law": law, "solubility": solubility}
                )
                x = np.linspace(1e-4, 5e-3, blk.n_cells)
                u = np.array([1e-3])
                f = blk.func_dyn
                jac = blk.jac_dyn(x, u, 0.0)
                eps = 1e-9
                fd = np.column_stack(
                    [
                        (f(x + eps * e, u, 0.0) - f(x - eps * e, u, 0.0)) / (2 * eps)
                        for e in np.eye(blk.n_cells)
                    ]
                )
                np.testing.assert_allclose(jac, fd, rtol=1e-5, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
