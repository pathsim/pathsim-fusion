########################################################################################
##
##                                     TESTS FOR
##              'tritium/fc_05_tokamak_exhaust_processing/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.integrate import solve_ivp

from pathsim_fusion.tritium import (
    ExhaustDecontaminationChain,
    PalladiumSilverPermeator,
)

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration, dt=1.0):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=dt, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def run_species(blk, feed, duration, dt=0.01):
    """Feed constant flows into the species ports and return the outputs at the end."""
    srcs = [Constant(v) for v in feed]
    sim = Simulation(
        [*srcs, blk],
        [Connection(src, blk[i]) for i, src in enumerate(srcs)],
        Solver=ESDIRK43,
        dt=dt,
        log=False,
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


def plug_flow_efficiency(params, feed_molecules):
    """Steady plug-flow solution of the same model, marched along the tube."""
    permeability = np.array(
        [params["permeability_h"], params["permeability_d"], params["permeability_t"]]
    )
    perimeter = params["n_tubes"] * np.pi * params["diameter"] / params["thickness"]

    def rhs(z, flow):
        q2 = flow[:3]
        fraction_q2 = np.sum(q2) / np.sum(flow)
        drive = max(
            np.sqrt(params["feed_pressure"] * fraction_q2)
            - np.sqrt(params["permeate_pressure"]),
            0.0,
        )
        return np.append(-perimeter * permeability * q2 / np.sum(q2) * drive, 0.0)

    sol = solve_ivp(rhs, [0, params["length"]], feed_molecules, rtol=1e-10, atol=1e-14)
    return 1 - np.sum(sol.y[:3, -1]) / np.sum(feed_molecules[:3])


# ITER-like chain: permeator, impurity processing, PERMCAT
EDC = {
    "residence_times": [96.0, 2400.0, 600.0],
    "decontamination_factors": [150.0, 64.0, 10.0],
    "decay_constant": 0.0,
    "initial_value": [0.0, 0.0, 0.0],
}

# first stage of Horstensmeyer et al. (2020), Table I and II at 723.15 K
PSP = {
    "length": 0.5,
    "diameter": 0.01,
    "thickness": 125e-6,
    "n_tubes": 40,
    "temperature": 723.15,
    "feed_pressure": 2e5,
    "permeate_pressure": 1e3,
    "permeability_h": 7.73e-8 * np.exp(-6600 / (8.314 * 723.15)),
    "permeability_d": 3.37e-8 * np.exp(-3980 / (8.314 * 723.15)),
    "permeability_t": 6.6e-9,
    "n_cells": 20,
}

# feed of the first stage: 0.048 mol/s of molecules, Table III composition
FEED_MOLECULES = 0.048 * np.array([0.01, 0.412, 0.373, 0.205])
FEED_ATOMS = np.array([*(2 * FEED_MOLECULES[:3]), FEED_MOLECULES[3], 0.0])

# TESTS ================================================================================


class TestExhaustDecontaminationChain(unittest.TestCase):
    """Test the 'ExhaustDecontaminationChain' block."""

    def test_ports(self):
        """L0 ports first at their L0 indices, then the waste."""
        self.assertIsNone(ExhaustDecontaminationChain.input_port_labels)
        self.assertEqual(
            ExhaustDecontaminationChain.output_port_labels,
            {"inventory": 0, "outflow": 1, "loss": 2, "waste": 3},
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(ExhaustDecontaminationChain(**EDC)), 0)

    def test_initial_outputs(self):
        """Each step releases I_k / tau_k, split by 1 / DF_k."""
        blk = ExhaustDecontaminationChain(
            **{**EDC, "decay_constant": 1e-3, "initial_value": [1.0, 2.0, 3.0]}
        )
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        leaving = np.array([1.0 / 96.0, 2.0 / 2400.0, 3.0 / 600.0])
        onward = 1 / np.array([150.0, 64.0, 10.0])
        self.assertAlmostEqual(blk.outputs[0], 6.0)
        self.assertAlmostEqual(blk.outputs[1], np.sum((1 - onward) * leaving))
        self.assertAlmostEqual(blk.outputs[2], 6e-3)
        self.assertAlmostEqual(blk.outputs[3], leaving[2] / 10.0)

    def test_jacobian(self):
        """The analytic jacobian matches finite differences of the rhs."""
        blk = ExhaustDecontaminationChain(**{**EDC, "decay_constant": 1e-4})
        x = np.array([0.3, 1.2, 0.7])
        u = np.array([0.5, 0.25])
        f0 = blk.op_dyn(x, u, 0.0)
        eps = 1e-6
        numeric = np.column_stack(
            [(blk.op_dyn(x + eps * e, u, 0.0) - f0) / eps for e in np.eye(3)]
        )
        np.testing.assert_allclose(blk.op_dyn.jac_x(x, u, 0.0), numeric, atol=1e-8)

    def test_steady_state(self):
        """Steady inventory is sum of in_k tau_k, waste is inflow / prod(DF)."""
        blk = ExhaustDecontaminationChain(**EDC)
        out = run_to_steady(blk, 2.0, 40000.0)
        inventory = 2.0 * (96.0 + 2400.0 / 150.0 + 600.0 / (150.0 * 64.0))
        waste = 2.0 / (150.0 * 64.0 * 10.0)
        self.assertAlmostEqual(out[0] / inventory, 1.0, places=4)
        self.assertAlmostEqual(out[3] / waste, 1.0, places=4)
        self.assertAlmostEqual(out[1] + out[2] + out[3], 2.0, places=4)

    def test_steady_state_with_decay(self):
        """With decay, each step holds in_k / (1 / tau_k + lambda)."""
        lam = 1e-4
        blk = ExhaustDecontaminationChain(**{**EDC, "decay_constant": lam})
        out = run_to_steady(blk, 1.0, 40000.0)
        rates = 1 / np.array([96.0, 2400.0, 600.0])
        onward = 1 / np.array([150.0, 64.0, 10.0])
        inv = np.zeros(3)
        feed = 1.0
        for k in range(3):
            inv[k] = feed / (rates[k] + lam)
            feed = onward[k] * rates[k] * inv[k]
        self.assertAlmostEqual(out[0] / inv.sum(), 1.0, places=4)
        self.assertAlmostEqual(out[2], lam * inv.sum(), places=6)
        self.assertAlmostEqual(out[1] + out[2] + out[3], 1.0, places=4)

    def test_single_step(self):
        """One step with DF = 1 sends everything to the waste, as a plain tank."""
        blk = ExhaustDecontaminationChain(
            residence_times=[50.0],
            decontamination_factors=[1.0],
            decay_constant=0.0,
            initial_value=[0.0],
        )
        out = run_to_steady(blk, 1.0, 2000.0)
        self.assertAlmostEqual(out[0], 50.0, places=3)
        self.assertAlmostEqual(out[1], 0.0, places=8)
        self.assertAlmostEqual(out[3], 1.0, places=5)


class TestPalladiumSilverPermeator(unittest.TestCase):
    """Test the 'PalladiumSilverPermeator' block."""

    def test_ports(self):
        self.assertEqual(
            PalladiumSilverPermeator.input_port_labels,
            {"n_H": 0, "n_D": 1, "n_T": 2, "n_He": 3, "n_Z": 4},
        )
        self.assertEqual(
            list(PalladiumSilverPermeator.output_port_labels),
            [
                "perm_H",
                "perm_D",
                "perm_T",
                "ret_H",
                "ret_D",
                "ret_T",
                "ret_He",
                "ret_Z",
                "efficiency",
                "inventory",
            ],
        )
        self.assertEqual(
            list(PalladiumSilverPermeator.output_port_labels.values()), list(range(10))
        )

    def test_passthrough(self):
        """The retentate follows the feed at once (constant pressure closure)."""
        self.assertEqual(len(PalladiumSilverPermeator(**PSP)), 1)

    def test_geometry(self):
        blk = PalladiumSilverPermeator(**{**PSP, "n_cells": 4})
        self.assertAlmostEqual(blk.node_area, 40 * np.pi * 0.01 * 0.5 / 4)
        self.assertAlmostEqual(blk.node_volume, 40 * np.pi * 0.01**2 / 4 * 0.5 / 4)
        self.assertAlmostEqual(blk.node_moles, 2e5 * blk.node_volume / (8.314 * 723.15))

    def test_initial_outputs(self):
        """The lumen starts full of He: no permeation, the outflow is all He."""
        blk = PalladiumSilverPermeator(**{**PSP, "n_cells": 4})
        blk.set_solver(EUF, parent=None)
        for i, v in enumerate([0.1, 0.2, 0.3, 0.4, 0.5]):
            blk.inputs[i] = v
        blk.update(0.0)
        out = np.array([blk.outputs[i] for i in range(10)])
        np.testing.assert_allclose(out[:6], 0.0, atol=1e-15)
        # molecules in: 0.05 + 0.1 + 0.15 + 0.4 + 0.5
        self.assertAlmostEqual(out[6], 1.2)
        self.assertAlmostEqual(out[7], 0.0)
        self.assertEqual(out[8], 0.0)
        self.assertEqual(out[9], 0.0)

    def test_pure_hydrogen(self):
        """Pure D2 at constant pressure: every node permeates the same flux."""
        params = {**PSP, "n_tubes": 1, "n_cells": 5}
        blk = PalladiumSilverPermeator(**params)
        feed = 0.02  # [mol/s] of D atoms
        out = run_species(blk, [0.0, feed, 0.0, 0.0, 0.0], 5.0)
        area = np.pi * 0.01 * 0.5
        drive = np.sqrt(2e5) - np.sqrt(1e3)
        permeated = 2 * area / 125e-6 * params["permeability_d"] * drive
        self.assertAlmostEqual(out[1] / permeated, 1.0, places=5)
        self.assertAlmostEqual(out[4], feed - permeated, places=8)
        self.assertAlmostEqual(out[8], permeated / feed, places=5)

    def test_no_drive(self):
        """Below the permeate pressure nothing permeates."""
        blk = PalladiumSilverPermeator(**{**PSP, "permeate_pressure": 3e5})
        out = run_species(blk, FEED_ATOMS, 20.0, dt=0.1)
        np.testing.assert_allclose(out[:3], 0.0, atol=1e-15)
        np.testing.assert_allclose(out[3:8], FEED_ATOMS, rtol=1e-6)

    def test_equal_permeabilities(self):
        """Equal permeabilities: the isotopes permeate in their feed ratio."""
        p = PSP["permeability_d"]
        blk = PalladiumSilverPermeator(
            **{**PSP, "permeability_h": p, "permeability_t": p, "n_cells": 8}
        )
        out = run_species(blk, FEED_ATOMS, 5.0)
        np.testing.assert_allclose(
            out[:3] / np.sum(out[:3]),
            FEED_ATOMS[:3] / np.sum(FEED_ATOMS[:3]),
            rtol=1e-5,
        )

    def test_species_balance(self):
        """At steady state each species is conserved; He and Z leave as retentate."""
        feed = np.array([0.001, 0.04, 0.035, 0.01, 0.003])
        params = {**PSP, "n_cells": 8}
        out = run_species(PalladiumSilverPermeator(**params), feed, 10.0)
        np.testing.assert_allclose(out[:3] + out[3:6], feed[:3], rtol=1e-5)
        np.testing.assert_allclose(out[6:8], feed[3:], rtol=1e-5)
        efficiency = np.sum(out[:3]) / np.sum(feed[:3])
        self.assertAlmostEqual(out[8], efficiency, places=5)
        # tritium hold-up is positive and below the gas the lumen can hold
        blk_moles = PalladiumSilverPermeator(**params).node_moles * 8
        self.assertGreater(out[9], 0.0)
        self.assertLess(out[9], 2 * blk_moles)

    def test_horstensmeyer_stage_one(self):
        """First stage of Horstensmeyer et al.: matches the plug-flow solution.

        With Table II as printed this gives about 53 %, not the 95.06 % of
        Table III; the plug-flow march confirms that the gap comes from the
        parameters, not from the discretisation.
        """
        out = run_species(PalladiumSilverPermeator(**PSP), FEED_ATOMS, 5.0)
        expected = plug_flow_efficiency(PSP, FEED_MOLECULES)
        self.assertAlmostEqual(expected, 0.5327, places=3)
        self.assertAlmostEqual(out[8], expected, delta=5e-3)


if __name__ == "__main__":
    unittest.main()
