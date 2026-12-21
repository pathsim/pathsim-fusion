########################################################################################
##
##                                  TESTS FOR
##         'tritium/fc_11_tritium_extraction_system/l1_gas_liquid_contactor.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest
import warnings
from unittest import mock

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import BVP1D, Constant, Scope, Source
from scipy.integrate import solve_bvp, solve_ivp

from pathsim_fusion.constants import GAS_LIQUID_CONTACTOR_BO_G_MAX
from pathsim_fusion.tritium import GLC, GasLiquidContactor
from pathsim_fusion.tritium.fc_11_tritium_extraction_system import (
    l1_gas_liquid_contactor as glc,
)

# HELPERS =============================================================================

# fixed operating point and geometry used across the tests
_BASE = {"P_in": 2e5, "L": 1.0, "D": 0.1, "T": 623.0, "g": 9.81}

# per-evaluation boundary data (c_T_in, flow_l, y_T2_inlet, flow_g)
_INPUT = (1e-3, 1.0, 0.0, 1e-4)


def _reference(BCs):
    """Independent gold-standard solve of the Malara model with scipy.solve_bvp.

    Returns the dimensionless outlet liquid concentration ``x_T(0)`` and the
    dimensionless outlet gas fraction ``y_T2(1)``.
    """
    c_T_in, flow_l, y_T2_inlet, flow_g = _INPUT
    p = dict(_BASE)
    p.update(
        elements=20,
        BCs=BCs,
        c_T_in=c_T_in,
        flow_l=flow_l,
        flow_g=flow_g,
        y_T2_in=y_T2_inlet,
    )

    phys = glc._calculate_properties(p)
    dim = glc._calculate_dimensionless_groups(p, phys)
    y2in = max(p["y_T2_in"], 1e-20)

    Bo_l, phi_l, Bo_g, psi, nu = (
        dim["Bo_l"],
        dim["phi_l"],
        dim["Bo_g"],
        dim["psi"],
        dim["nu"],
    )
    # the block scales the gas by nu, the reference keeps the mole fraction
    phi_g = dim["k"] * nu

    def ode(xi, S):
        x_T, dx, y_T2, dy = S
        th = x_T - np.sqrt(np.maximum(0, (1 - psi * xi) * y_T2 / nu))
        return np.vstack(
            (
                dx,
                Bo_l * (phi_l * th - dx),
                dy,
                (Bo_g / (1 - psi * xi)) * ((1 + 2 * psi / Bo_g) * dy - phi_g * th),
            )
        )

    def bc(Sa, Sb):
        if BCs == "C-C":
            return np.array(
                [
                    Sa[1],
                    Sb[0] - (1 - (1 / Bo_l) * Sb[1]),
                    Sa[2] - y2in - (1 / Bo_g) * Sa[3],
                    Sb[3],
                ]
            )
        return np.array([Sa[1], Sb[0] - 1.0, Sa[2] - y2in, Sb[3]])

    xi = np.linspace(0, 1, 21)
    sol = solve_bvp(ode, bc, xi, np.zeros((4, 21)), tol=1e-5, max_nodes=10000)
    return sol.y[0, 0], sol.y[2, -1]


# TESTS ===============================================================================


class TestGasLiquidContactor(unittest.TestCase):
    """
    Test the implementation of the 'GasLiquidContactor' bubble-column gas-liquid contactor
    block from the fusion toolbox. The block inherits from the native `BVP1D`
    block and seeds it with the Malara (1995) tritium-extraction model.
    """

    def test_short_name_warns(self):
        """The old name 'GLC' warns that it is deprecated and names the new block."""
        with self.assertWarns(DeprecationWarning) as caught:
            GLC(BCs="C-C", **_BASE)
        self.assertIn("GasLiquidContactor", str(caught.warning))

    def test_new_name_does_not_warn(self):
        """GasLiquidContactor itself is not affected by the deprecation of GLC."""
        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            GasLiquidContactor(BCs="C-C", **_BASE)

    def test_short_name_same_block(self):
        """GLC is the same block: subclass, same ports, same solution."""
        self.assertTrue(issubclass(GLC, GasLiquidContactor))
        self.assertEqual(GLC.input_port_labels, GasLiquidContactor.input_port_labels)
        self.assertEqual(GLC.output_port_labels, GasLiquidContactor.output_port_labels)

        new = GasLiquidContactor(BCs="C-C", **_BASE)
        with self.assertWarns(DeprecationWarning):
            old = GLC(BCs="C-C", **_BASE)
        for blk in (new, old):
            blk.inputs.update_from_array(np.array(_INPUT))
            blk.update(0.0)
        np.testing.assert_allclose(old.outputs.to_array(), new.outputs.to_array())

    def test_init(self):
        """The block is a BVP1D subclass seeded with the gas-liquid contactor problem dimensions."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        self.assertIsInstance(blk, BVP1D)
        self.assertEqual(blk.n, 4)
        self.assertEqual(blk.domain, (0.0, 1.0))
        # four named input ports supply the boundary data
        self.assertEqual(len(blk.inputs), 4)
        for label in ("c_T_in", "flow_l", "y_T2_inlet", "flow_g"):
            self.assertIn(label, blk.input_port_labels)
        # eight named dimensional output ports
        for label in (
            "c_T_out",
            "y_T2_out",
            "eff",
            "P_out",
            "Q_l",
            "Q_g_out",
            "n_T_out_liquid",
            "n_T_out_gas",
        ):
            self.assertIn(label, blk.output_port_labels)
        # no successful solve yet, so no dimensional results
        self.assertIsNone(blk.results())

    def test_solve_matches_reference_cc(self):
        """The C-C solve matches an independent scipy.solve_bvp reference."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)

        self.assertTrue(blk.success)
        x_T_ref, y_T2_ref = _reference("C-C")
        res = blk.results()
        # both solves meet the collocation tolerance, on different variables
        np.testing.assert_allclose(
            res["extraction_efficiency [fraction]"], 1 - x_T_ref, rtol=1e-5
        )
        np.testing.assert_allclose(res["y_T2_outlet_gas"], y_T2_ref, rtol=1e-5)

    def test_solve_matches_reference_oc(self):
        """The O-C solve matches an independent scipy.solve_bvp reference."""
        blk = GasLiquidContactor(BCs="O-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)

        self.assertTrue(blk.success)
        x_T_ref, y_T2_ref = _reference("O-C")
        res = blk.results()
        # both solves meet the collocation tolerance, on different variables
        np.testing.assert_allclose(
            res["extraction_efficiency [fraction]"], 1 - x_T_ref, rtol=1e-5
        )
        np.testing.assert_allclose(res["y_T2_outlet_gas"], y_T2_ref, rtol=1e-5)

        # the open inlet condition neglects the dispersive flux, so O-C does not
        # close the mass balance exactly; the residual is small but non-trivial
        # (a few per mille) and is reported honestly rather than hidden
        rel = (
            abs(res["mass_balance_residual [mol/s]"]) / res["Total tritium in [mol/s]"]
        )
        self.assertGreater(rel, 1e-6)
        self.assertLess(rel, 1e-2)

    def test_results_physical(self):
        """The dimensional results are physically sensible."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)
        res = blk.results()

        # extraction efficiency in [0, 1] and outlet below inlet concentration
        self.assertGreaterEqual(res["extraction_efficiency [fraction]"], 0.0)
        self.assertLessEqual(res["extraction_efficiency [fraction]"], 1.0)
        self.assertLess(res["c_T_outlet [mol/m^3]"], _INPUT[0])

        # hydrostatic head drops the gas pressure below the inlet pressure
        self.assertLess(res["total_gas_P_outlet [Pa]"], _BASE["P_in"])

        # closed-closed boundary conditions conserve tritium to numerical noise;
        # the residual is reported, not redistributed back into the outputs
        rel = (
            abs(res["mass_balance_residual [mol/s]"]) / res["Total tritium in [mol/s]"]
        )
        self.assertLess(rel, 1e-6)

    def test_output_ports(self):
        """The eight dimensional output ports match the results dictionary."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)

        res = blk.results()
        for label, key in (
            ("c_T_out", "c_T_outlet [mol/m^3]"),
            ("y_T2_out", "y_T2_outlet_gas"),
            ("eff", "extraction_efficiency [fraction]"),
            ("P_out", "total_gas_P_outlet [Pa]"),
            ("Q_l", "liquid_vol_flow [m^3/s]"),
            ("Q_g_out", "gas_vol_flow_outlet [m^3/s]"),
            ("n_T_out_liquid", "tritium_out_liquid [mol/s]"),
            ("n_T_out_gas", "tritium_out_gas [mol/s]"),
        ):
            idx = blk.output_port_labels[label]
            self.assertAlmostEqual(blk.outputs[idx], res[key], places=12)

    def test_invalid_parameters_raise(self):
        """Parameters outside their valid range are rejected at construction."""
        for override in (
            {"BCs": "bogus"},
            {"L": 0.0},
            {"D": -0.1},
            {"T": 0.0},
            {"P_in": -1.0},
            {"g": 0.0},
            {"tol": 0.0},
            {"initial_nb_of_elements": 0},
            {"max_nodes": 10},
        ):
            with self.subTest(**override), self.assertRaises(ValueError):
                GasLiquidContactor(**{"BCs": "C-C", **_BASE, **override})

    def test_invalid_inputs_raise(self):
        """Physically impossible boundary data raises at evaluation."""
        for u in (
            (-1e-3, 1.0, 0.0, 1e-4),  # negative concentration
            (1e-3, 0.0, 0.0, 1e-4),  # no liquid flow
            (1e-3, 1.0, -0.1, 1e-4),  # negative mole fraction
            (1e-3, 1.0, 1.5, 1e-4),  # mole fraction above one
            (1e-3, 1.0, 0.0, 0.0),  # no purge gas
            (0.0, 1.0, 1e-6, 1e-4),  # clean liquid, tritiated gas
        ):
            blk = GasLiquidContactor(BCs="C-C", **_BASE)
            blk.inputs.update_from_array(np.array(u))
            with self.subTest(u=u), self.assertRaises(ValueError):
                blk.update(0.0)

    def test_nan_input_passes_through(self):
        """A NaN input gives NaN outputs instead of an error."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array((np.nan, 1.0, 0.0, 1e-4)))
        blk.update(0.0)
        self.assertTrue(np.isnan(blk.outputs.to_array()).all())

    def test_zero_inlet_gives_zero(self):
        """A tritium-free inlet gives zero tritium flows, for both BCs."""
        for BCs in ("C-C", "O-C"):
            blk = GasLiquidContactor(BCs=BCs, **_BASE)
            blk.inputs.update_from_array(np.array((0.0, 1.0, 0.0, 1e-4)))
            blk.update(0.0)
            for label in (
                "c_T_out",
                "y_T2_out",
                "eff",
                "n_T_out_liquid",
                "n_T_out_gas",
            ):
                self.assertEqual(blk.outputs[label], 0.0)

    def test_low_inlet_concentration(self):
        """At low inlet concentration the efficiency goes to zero linearly.

        Sieverts' law caps what the purge gas can take up, so ``eff / c_T_in``
        tends to a constant, continuous across the switch from the solve to the
        gas-limited limit, and C-C still closes the tritium balance.
        """
        for BCs in ("C-C", "O-C"):
            ratios = []
            for c in (1e-4, 1e-5, 1e-6, 1e-7, 1e-9, 1e-12):
                blk = GasLiquidContactor(BCs=BCs, **_BASE)
                blk.inputs.update_from_array(np.array((c, 1.0, 0.0, 1e-4)))
                blk.update(0.0)
                res = blk.results()
                ratios.append(res["extraction_efficiency [fraction]"] / c)
                if BCs == "C-C":
                    rel = (
                        abs(res["mass_balance_residual [mol/s]"])
                        / res["Total tritium in [mol/s]"]
                    )
                    self.assertLess(rel, 1e-6)
            with self.subTest(BCs=BCs):
                # converging towards the limit, with the last steps unchanged
                np.testing.assert_allclose(ratios[2:], ratios[-1], rtol=1e-2)
                np.testing.assert_allclose(ratios[-2], ratios[-1], rtol=1e-6)

    def test_high_inlet_concentration(self):
        """Both BCs converge at high inlet concentration."""
        for BCs in ("C-C", "O-C"):
            for c in (1.0, 1e-1, 1e-2):
                blk = GasLiquidContactor(BCs=BCs, **_BASE)
                blk.inputs.update_from_array(np.array((c, 1.0, 0.0, 1e-4)))
                with self.subTest(BCs=BCs, c=c):
                    blk.update(0.0)
                    self.assertGreater(blk.outputs["eff"], 0.0)

    def test_low_purge_flow(self):
        """Both BCs converge at low purge flow and match the plug-flow limit.

        The gas hold-up scales with the purge flow, so the gas Bodenstein number
        grows without bound as ``flow_g`` goes to zero. Gas dispersion is then
        negligible and the gas is in plug flow. With the liquid at its inlet
        concentration to leading order (small transfer number ``phi_l``) the gas
        balance is an initial value problem, ``w' = k (1 - sqrt((1 - psi xi) w))``,
        and the C-C tritium balance gives ``eff = phi_l (w(1) - w(0)) / k``.
        """
        c_T_in = 1e-3
        for flow_g in (1e-6, 1e-7, 1e-9, 1e-12):
            eff = {}
            for BCs in ("C-C", "O-C"):
                blk = GasLiquidContactor(BCs=BCs, **_BASE)
                blk.inputs.update_from_array(np.array((c_T_in, 1.0, 0.0, flow_g)))
                with self.subTest(BCs=BCs, flow_g=flow_g):
                    blk.update(0.0)
                    eff[BCs] = blk.outputs["eff"]
                    self.assertGreater(eff[BCs], 0.0)
            p = dict(_BASE)
            p.update(c_T_in=c_T_in, flow_l=1.0, flow_g=flow_g, y_T2_in=0.0)
            dim = glc._calculate_dimensionless_groups(p, glc._calculate_properties(p))
            k, psi = dim["k"], dim["psi"]
            sol = solve_ivp(
                lambda xi, w, k=k, psi=psi: [k * (1 - np.sqrt((1 - psi * xi) * w[0]))],
                (0.0, 1.0),
                [0.0],
                method="Radau",
                rtol=1e-10,
                atol=1e-30,
            )
            eff_plug = dim["phi_l"] * sol.y[0, -1] / k
            with self.subTest(flow_g=flow_g):
                np.testing.assert_allclose(eff["C-C"], eff_plug, rtol=1e-3)
                # the open liquid inlet passes part of the transfer back out
                self.assertLess(eff["O-C"], eff["C-C"])

    def test_bodenstein_cap_against_uncapped(self):
        """The cap on Bo_g changes the efficiency by less than (1 + k) / cap, both BCs.

        At flow_g = 1e-5 the uncapped solve still converges (Bo_g = 3.2e6), so the
        capped result is compared with it directly. k = 182 is the O-C case that
        moves most (8.6e-5 relative).
        """
        cap = GAS_LIQUID_CONTACTOR_BO_G_MAX
        for c_T_in in (1e-5, 1e-4, 1e-3, 1e-1):
            p = dict(_BASE)
            p.update(c_T_in=c_T_in, flow_l=1.0, flow_g=1e-5, y_T2_in=0.0)
            dim = glc._calculate_dimensionless_groups(p, glc._calculate_properties(p))
            for BCs in ("C-C", "O-C"):
                eff = {}
                for label, bo_max in (("capped", cap), ("uncapped", np.inf)):
                    with mock.patch.object(
                        glc, "GAS_LIQUID_CONTACTOR_BO_G_MAX", bo_max
                    ):
                        blk = GasLiquidContactor(BCs=BCs, **_BASE)
                        blk.inputs.update_from_array(np.array((c_T_in, 1.0, 0.0, 1e-5)))
                        blk.update(0.0)
                        eff[label] = blk.outputs["eff"]
                with self.subTest(BCs=BCs, c_T_in=c_T_in):
                    self.assertEqual(dim["Bo_g"], cap)
                    rel = abs(eff["capped"] - eff["uncapped"]) / eff["uncapped"]
                    self.assertLess(rel, (1 + dim["k"]) / cap)

    def test_efficiency_vanishes_with_purge_flow(self):
        """The efficiency decreases monotonically to zero as the purge flow does."""
        effs = []
        for flow_g in (1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
            blk = GasLiquidContactor(BCs="C-C", **_BASE)
            blk.inputs.update_from_array(np.array((1e-3, 1.0, 0.0, flow_g)))
            blk.update(0.0)
            effs.append(blk.outputs["eff"])
        self.assertTrue(np.all(np.diff(effs) < 0.0))
        self.assertLess(effs[-1], 1e-9)

    def test_gas_holdup_at_tiny_purge_flow(self):
        """The gas hold-up solves its correlation down to a vanishing purge flow."""
        for flow_g in (1e-9, 1e-14, 1e-18):
            p = dict(_BASE)
            p.update(c_T_in=1e-3, flow_l=1.0, flow_g=flow_g, y_T2_in=0.0)
            with self.subTest(flow_g=flow_g):
                phys = glc._calculate_properties(p)
                eps = phys["epsilon_g"]
                # eps_g / (1 - eps_g)^4 = C is linear in the purge flow
                C = eps / (1 - eps) ** 4
                p2 = dict(p, flow_g=10 * flow_g)
                eps2 = glc._calculate_properties(p2)["epsilon_g"]
                np.testing.assert_allclose(eps2 / (1 - eps2) ** 4, 10 * C, rtol=1e-9)
                blk = GasLiquidContactor(BCs="C-C", **_BASE)
                blk.inputs.update_from_array(np.array((1e-3, 1.0, 0.0, flow_g)))
                blk.update(0.0)
                self.assertGreaterEqual(blk.outputs["eff"], 0.0)
                self.assertLess(blk.outputs["eff"], 1e-7)

    def test_result_independent_of_history(self):
        """A step change of the input gives the same result as a fresh block."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        for c in (1e-3, 1e-4, 1e-3, 1e-5, 1e-3):
            blk.inputs.update_from_array(np.array((c, 1.0, 0.0, 1e-4)))
            blk.update(0.0)
            fresh = GasLiquidContactor(BCs="C-C", **_BASE)
            fresh.inputs.update_from_array(np.array((c, 1.0, 0.0, 1e-4)))
            fresh.update(0.0)
            np.testing.assert_allclose(
                blk.outputs["eff"], fresh.outputs["eff"], rtol=1e-6
            )

    def test_input_unchanged_skips_resolve(self):
        """A re-evaluation with unchanged input does not re-solve the BVP."""
        import pathsim.blocks.bvp as bvpmod

        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))

        calls = [0]
        orig = bvpmod.solve_bvp

        def _counting(*a, **k):
            calls[0] += 1
            return orig(*a, **k)

        bvpmod.solve_bvp = _counting
        try:
            blk.update(0.0)  # first solve
            blk.update(0.0)  # unchanged input -> skipped
            self.assertEqual(calls[0], 1)

            blk.inputs[3] = 2e-4  # flow_g
            blk.update(0.0)  # changed input -> solve again
            self.assertEqual(calls[0], 2)
        finally:
            bvpmod.solve_bvp = orig

    def test_non_physical_pressure_raises(self):
        """A column tall enough to drive the outlet pressure non-positive fails."""
        # very tall column at low inlet pressure -> hydrostatic head exceeds P_in
        blk = GasLiquidContactor(P_in=1e4, L=10.0, D=0.1, T=623.0, BCs="C-C")
        blk.inputs.update_from_array(np.array(_INPUT))
        with self.assertRaises(ValueError):
            blk.update(0.0)

    def test_solver_failure_raises(self):
        """A BVP solve that does not converge raises and leaves no results.

        A tolerance of 1e-12 cannot be met within 100 mesh nodes, so
        ``solve_bvp`` stops at the node limit.
        """
        blk = GasLiquidContactor(BCs="C-C", **_BASE, tol=1e-12, max_nodes=100)
        blk.inputs.update_from_array(np.array(_INPUT))
        with self.assertRaisesRegex(RuntimeError, "failed to converge"):
            blk.update(0.0)
        self.assertFalse(blk.success)
        self.assertIsNone(blk.results())

    def test_reset(self):
        """reset() clears the results; the next update solves again to the same."""
        blk = GasLiquidContactor(BCs="C-C", **_BASE)
        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)
        before = blk.outputs.to_array().copy()

        blk.reset()
        self.assertIsNone(blk.results())
        self.assertFalse(blk.success)

        blk.inputs.update_from_array(np.array(_INPUT))
        blk.update(0.0)
        self.assertTrue(blk.success)
        self.assertIsNotNone(blk.results())
        np.testing.assert_allclose(blk.outputs.to_array(), before, rtol=1e-10)

    def test_gravity_argument(self):
        """The `g` argument sets the gravitational acceleration of the model."""
        base = {k: v for k, v in _BASE.items() if k != "g"}

        def solve(**kwargs):
            blk = GasLiquidContactor(BCs="C-C", **base, **kwargs)
            blk.inputs.update_from_array(np.array(_INPUT))
            blk.update(0.0)
            self.assertTrue(blk.success)
            return blk.outputs["P_out"], blk.outputs["eff"]

        # Moon, Earth, a heavier planet: the hydrostatic head and the hold-up change
        (p_moon, e_moon), (p_earth, e_earth), (p_high, e_high) = (
            solve(g=g) for g in (1.62, 9.8, 15.0)
        )
        self.assertGreater(p_moon, p_earth)
        self.assertGreater(p_earth, p_high)
        self.assertNotAlmostEqual(e_moon, e_earth, places=6)
        self.assertNotAlmostEqual(e_earth, e_high, places=6)

        # the default is standard gravity
        self.assertEqual(solve(), solve(g=9.80665))

    def test_simulation_decaying_feed(self):
        """A feed decaying towards zero runs through the gas-limited regime."""
        srcs = [Source(lambda t: 1e-3 * np.exp(-t)), *(Constant(v) for v in _INPUT[1:])]
        block = GasLiquidContactor(BCs="C-C", **_BASE)
        sco = Scope()
        sim = Simulation(
            blocks=[*srcs, block, sco],
            connections=[Connection(srcs[i], block[i]) for i in range(4)]
            + [Connection(block["eff"], sco[0])],
            dt=0.5,
            log=False,
        )
        sim.run(20.0)

        _, (eff,) = sco.read()
        self.assertTrue(np.isfinite(eff).all())
        self.assertLess(eff[-1], 1e-9)

    def test_simulation(self):
        """The block runs inside a Simulation driven by constant sources."""
        srcs = [Constant(v) for v in _INPUT]
        block = GasLiquidContactor(BCs="C-C", **_BASE)
        sco = Scope()

        sim = Simulation(
            blocks=[*srcs, block, sco],
            connections=(
                [Connection(srcs[i], block[i]) for i in range(4)]
                # connect the named efficiency output port, as a downstream
                # consumer would
                + [Connection(block["eff"], sco[0])]
            ),
            log=False,
        )
        sim.run(0.05)

        self.assertTrue(block.success)
        res = block.results()
        np.testing.assert_allclose(
            block.outputs[block.output_port_labels["eff"]],
            res["extraction_efficiency [fraction]"],
            atol=1e-12,
        )


# RUN TESTS LOCALLY ====================================================================

if __name__ == "__main__":
    unittest.main(verbosity=2)
