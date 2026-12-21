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
from scipy.optimize import brentq

from pathsim_fusion.constants import GAS_CONSTANT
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


# ITER-like chain: permeator, impurity processing, PERMCAT (illustrative values)
EDC = {
    "residence_times": [96.0, 2400.0, 600.0],
    "decontamination_factors": [150.0, 64.0, 10.0],
    "decay_constant": 0.0,
    "initial_value": [0.0, 0.0, 0.0],
}

# first stage of Horstensmeyer et al. (2020), Table I and II at 723.15 K (H2 and
# D2 permeabilities of Ackerman and Koskinas (1972), T2 of Glugla et al. (2006)
# at 673 K), with an outflow conductance that keeps the overpressure below 5 Pa, and the lumen
# filled with He at the feed pressure
LUMEN_HE = 2e5 * 40 * np.pi * 0.01**2 / 4 * 0.5 / (GAS_CONSTANT * 723.15)
PSP = {
    "length": 0.5,
    "diameter": 0.01,
    "thickness": 125e-6,
    "n_tubes": 40,
    "temperature": 723.15,
    "feed_pressure": 2e5,
    "permeate_pressure": 1e3,
    "permeability_h": 7.73e-8 * np.exp(-6600 / (GAS_CONSTANT * 723.15)),
    "permeability_d": 3.37e-8 * np.exp(-3980 / (GAS_CONSTANT * 723.15)),
    "permeability_t": 6.6e-9,
    "outflow_conductance": 1e-2,
    "n_cells": 20,
    "initial_value": [0.0, 0.0, 0.0, LUMEN_HE, 0.0],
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

    def test_runtime_edit(self):
        """Edited parameters enter the balance, the outputs and the loss alike."""
        blk = ExhaustDecontaminationChain(**{**EDC, "initial_value": [1.0, 2.0, 3.0]})
        blk.residence_times = [48.0, 2400.0, 600.0]
        blk.decontamination_factors = [150.0, 64.0, 5.0]
        blk.decay_constant = 1e-3
        x, u = np.array([1.0, 2.0, 3.0]), np.array([0.5])
        rhs = blk.func_dyn(x, u, 0.0)
        out = blk.func_alg(x, u, 0.0)
        self.assertAlmostEqual(rhs[0], 0.5 - 1.0 / 48.0 - 1e-3)
        self.assertAlmostEqual(rhs[1], 1.0 / (48.0 * 150.0) - 2.0 / 2400.0 - 2e-3)
        self.assertAlmostEqual(out[2], 6e-3)
        self.assertAlmostEqual(out[3], 3.0 / (600.0 * 5.0))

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

    def test_no_passthrough(self):
        """Outputs depend on the state only."""
        self.assertEqual(len(PalladiumSilverPermeator(**PSP)), 0)

    def test_geometry(self):
        blk = PalladiumSilverPermeator(**{**PSP, "n_cells": 4})
        self.assertAlmostEqual(blk.node_area, 40 * np.pi * 0.01 * 0.5 / 4)
        self.assertAlmostEqual(blk.node_volume, 40 * np.pi * 0.01**2 / 4 * 0.5 / 4)

    def test_initial_outputs(self):
        """The lumen starts full of He at the feed pressure: nothing leaves."""
        blk = PalladiumSilverPermeator(**{**PSP, "n_cells": 4})
        blk.set_solver(EUF, parent=None)
        for i, v in enumerate([0.1, 0.2, 0.3, 0.4, 0.5]):
            blk.inputs[i] = v
        blk.update(0.0)
        out = np.array([blk.outputs[i] for i in range(10)])
        np.testing.assert_allclose(out, 0.0, atol=1e-12)

    def test_jacobian(self):
        """The analytic jacobian matches central differences of the rhs.

        The states of a node are the partial pressures of H, D, T and Z and
        the overpressure, all over the feed pressure, in the order H, D, T,
        overpressure, Z. The overpressure is small against the partial
        pressures, so each state is perturbed relative to its value and each
        row is compared relative to its largest entry.
        """
        blk = PalladiumSilverPermeator(**{**PSP, "n_cells": 3})
        rng = np.random.default_rng(0)
        state = rng.uniform(0.05, 0.2, (3, 5))  # leaves He above zero
        # overpressure of a few Pa, one node below the feed pressure
        state[:, 3] = np.array([2.0, -50.0, 0.5]) / PSP["feed_pressure"]
        # hydrogen in the last node at twice the permeate pressure
        p_q2 = PSP["feed_pressure"] * np.sum(state[2, :3])
        state[2, :3] *= 2 * PSP["permeate_pressure"] / p_q2
        x = state.ravel()
        eps = 1e-6 * np.abs(x)
        numeric = np.column_stack(
            [
                (
                    blk.func_dyn(x + h * e, FEED_ATOMS, 0.0)
                    - blk.func_dyn(x - h * e, FEED_ATOMS, 0.0)
                )
                / (2 * h)
                for h, e in zip(eps, np.eye(15), strict=True)
            ]
        )
        scale = np.abs(numeric).max(axis=1, keepdims=True)
        np.testing.assert_allclose(
            blk.jac_dyn(x, FEED_ATOMS, 0.0) / scale, numeric / scale, atol=1e-6
        )

    def test_zero_feed(self):
        """Without feed the lumen empties by permeation; no flow can reverse.

        Four nodes filled with D2 at the feed pressure, the case in which the
        permeation capacity exceeds the feed.
        """
        blk = PalladiumSilverPermeator(
            **{**PSP, "n_cells": 4, "initial_value": [0.0, 2 * LUMEN_HE, 0, 0, 0]}
        )
        x, u = blk.initial_value, np.zeros(5)
        out = blk.func_alg(x, u, 0.0)
        self.assertGreater(out[1], 0.0)
        np.testing.assert_array_less(-1e-15, out[3:8])
        self.assertLessEqual(out[8], 1.0)
        # what the lumen loses is what permeates plus what leaves as retentate
        _, to_holdup = blk._state_maps()
        loss = blk.func_dyn(x, u, 0.0).reshape(4, 5) @ to_holdup.T
        self.assertAlmostEqual(np.sum(loss), -np.sum(out[:8]), places=12)

    def test_pure_hydrogen(self):
        """Pure D2: steady node fluxes against the node-by-node solution.

        Each node permeates k (sqrt(p_n) - sqrt(p_perm)) molecules, with the
        node pressure p_n = p_feed + G_n / C set by the molecular outflow
        G_n = G_(n-1) - J_n. The outflows stay at this solution long after
        the steady state is reached.
        """
        params = {**PSP, "n_tubes": 1, "n_cells": 5}
        feed = 0.02  # [mol/s] of D atoms

        k = np.pi * 0.01 * 0.5 / 5 / 125e-6 * params["permeability_d"]
        c = params["outflow_conductance"]
        flow, permeated = feed / 2, 0.0
        for _ in range(5):
            node = brentq(
                lambda g, g_in=flow: (
                    g_in - g - k * (np.sqrt(2e5 + g / c) - np.sqrt(1e3))
                ),
                0.0,
                flow,
            )
            permeated += flow - node
            flow = node
        for duration in [5.0, 20.0, 200.0]:
            with self.subTest(duration=duration):
                blk = PalladiumSilverPermeator(**params)
                out = run_species(blk, [0.0, feed, 0.0, 0.0, 0.0], duration)
                np.testing.assert_allclose(out[1], 2 * permeated, rtol=1e-6)
                np.testing.assert_allclose(out[4], 2 * flow, rtol=1e-6)
                np.testing.assert_allclose(out[8], 2 * permeated / feed, rtol=1e-6)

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
        # tritium hold-up is positive and below the gas the lumen holds as T2
        p_max = 2e5 + np.sum(feed) / params["outflow_conductance"]
        self.assertGreater(out[9], 0.0)
        self.assertLess(out[9], 2 * LUMEN_HE * p_max / 2e5)

    def test_horstensmeyer_stage_one(self):
        """First stage of Horstensmeyer et al.: converges to the plug-flow solution.

        The node chain converges at first order in the node count, so the
        Richardson extrapolation from 20 and 40 nodes lies much closer to the
        plug-flow march at constant pressure than 40 nodes alone. With Table II
        as printed this gives about 53 %, not the 95.06 % of Table III; the
        plug-flow march confirms that the gap comes from the parameters, not
        from the discretisation.
        """
        expected = plug_flow_efficiency(PSP, FEED_MOLECULES)
        coarse = run_species(PalladiumSilverPermeator(**PSP), FEED_ATOMS, 5.0)[8]
        fine = run_species(
            PalladiumSilverPermeator(**{**PSP, "n_cells": 40}), FEED_ATOMS, 5.0
        )[8]
        self.assertLess(abs(2 * fine - coarse - expected), 0.1 * abs(fine - expected))


if __name__ == "__main__":
    unittest.main()
