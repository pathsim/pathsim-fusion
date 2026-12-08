########################################################################################
##
##                                     TESTS FOR
##                         'tritium/tritium_extraction_l1.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant
from pathsim.solvers import ESDIRK43, EUF
from scipy.special import lambertw

from pathsim_fusion.tritium import (
    BubbleColumnExtractor,
    BubbleColumnStaged,
    PermeatorAgainstVacuum,
    VacuumSieveTray,
)

# HELPERS ==============================================================================


def run_to_steady(blk, inflow, duration):
    """Feed a constant inflow into the block and return its outputs at the end."""
    src = Constant(inflow)
    sim = Simulation(
        [src, blk], [Connection(src, blk)], Solver=ESDIRK43, dt=0.1, log=False
    )
    sim.run(duration)
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


TES_PORTS = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

# TESTS ================================================================================


class TestPorts(unittest.TestCase):
    """The L1 extraction blocks keep the ports of the L0 TritiumExtractionSystem."""

    def test_ports(self):
        for cls in (PermeatorAgainstVacuum, VacuumSieveTray, BubbleColumnExtractor):
            with self.subTest(cls=cls.__name__):
                self.assertIsNone(cls.input_port_labels)
                self.assertEqual(cls.output_port_labels, TES_PORTS)
        self.assertIsNone(BubbleColumnStaged.input_port_labels)
        self.assertEqual(
            BubbleColumnStaged.output_port_labels, {**TES_PORTS, "y_T2_out": 4}
        )

    def test_no_passthrough(self):
        """Outputs depend on the state only, so no block closes an algebraic loop."""
        for cls in (PermeatorAgainstVacuum, VacuumSieveTray, BubbleColumnExtractor):
            with self.subTest(cls=cls.__name__):
                self.assertEqual(len(cls()), 0)


class TestPermeatorAgainstVacuum(unittest.TestCase):
    """Test the 'PermeatorAgainstVacuum' block."""

    def test_defaults(self):
        blk = PermeatorAgainstVacuum()
        self.assertEqual(blk.solubility_law, "henry")
        self.assertEqual(blk.n_cells, 20)
        self.assertAlmostEqual(blk.flow_rate, 2.5 * np.pi * 0.0254**2 / 4)
        self.assertAlmostEqual(blk.volume, 50.0 * np.pi * 0.0254**2 / 4)

    def test_validation(self):
        for kwargs in [
            {"length": 0.0},
            {"velocity": -1.0},
            {"outer_diameter": 0.02},
            {"n_tubes": 0},
            {"solubility_law": "raoult"},
            {"n_cells": 0},
            {"initial_value": -1.0},
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                PermeatorAgainstVacuum(**kwargs)

    def test_initial_outputs(self):
        """Initial inventory is spread over the cells; nothing leaves at zero."""
        blk = PermeatorAgainstVacuum(n_cells=4, initial_value=2.0)
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[0], 2.0)
        self.assertAlmostEqual(blk.outputs[2], blk.flow_rate * 2.0 / blk.volume)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_sieverts_tanks_in_series(self):
        """Linear flux: steady efficiency is that of N tanks in series exactly."""
        for n_cells in (1, 10):
            with self.subTest(n_cells=n_cells):
                blk = PermeatorAgainstVacuum(
                    solubility_law="sieverts", solubility=1e-3, n_cells=n_cells
                )
                out = run_to_steady(blk, 1.0, 200.0)
                zeta = blk.permeability / (
                    blk.mass_transfer_coefficient * blk.solubility * blk.wall_thickness
                )
                tau = blk.volume / blk.flow_rate
                rate = blk.specific_area * blk.mass_transfer_coefficient * zeta
                expected = 1 - (1 + rate / (1 + zeta) * tau / n_cells) ** (-n_cells)
                self.assertAlmostEqual(out[1], expected, places=5)
                self.assertAlmostEqual(out[1] + out[2], 1.0, places=5)

    def test_henry_converges_to_rader(self):
        """Henry liquid: many cells approach the closed form of Rader et al."""
        blk = PermeatorAgainstVacuum(n_cells=200)
        inflow = 1e-3
        out = run_to_steady(blk, inflow, 200.0)

        k = blk.mass_transfer_coefficient
        c_star = (blk.permeability / (2 * k * blk.wall_thickness)) ** 2 / blk.solubility
        xi = c_star / (inflow / blk.flow_rate)
        ntu = blk.specific_area * k * blk.volume / blk.flow_rate
        root = np.sqrt(1 / xi + 1)
        w = np.real(lambertw(np.exp(root + np.log(root - 1) - ntu - 1)))
        expected = 1 - xi * (w**2 + 2 * w)

        self.assertAlmostEqual(out[1] / inflow, expected, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)


class TestVacuumSieveTray(unittest.TestCase):
    """Test the 'VacuumSieveTray' block."""

    def test_fall_time(self):
        """Fall time solves h = v0 t + g t^2 / 2."""
        blk = VacuumSieveTray(fall_height=0.5, nozzle_velocity=4.0)
        t = blk.fall_time
        self.assertAlmostEqual(4.0 * t + 9.81 * t**2 / 2, 0.5)

    def test_efficiency_limits(self):
        """A large droplet releases almost nothing, a tiny one almost everything."""
        self.assertLess(VacuumSieveTray(droplet_diameter=1.0).efficiency, 1e-2)
        self.assertGreater(VacuumSieveTray(droplet_diameter=1e-5).efficiency, 0.999)

    def test_validation(self):
        for kwargs in [
            {"droplet_diameter": 0.0},
            {"fall_height": -1.0},
            {"nozzle_velocity": -1.0},
            {"diffusivity": 0.0},
            {"n_terms": 0},
            {"initial_value": -1.0},
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                VacuumSieveTray(**kwargs)

    def test_outputs(self):
        blk = VacuumSieveTray(initial_value=3.0)
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        outflow = 3.0 / blk.fall_time
        self.assertAlmostEqual(blk.outputs[0], 3.0)
        self.assertAlmostEqual(blk.outputs[1], blk.efficiency * outflow)
        self.assertAlmostEqual(blk.outputs[2], (1 - blk.efficiency) * outflow)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_steady_state(self):
        out = run_to_steady(VacuumSieveTray(), 2.0, 5.0)
        blk = VacuumSieveTray()
        self.assertAlmostEqual(out[0], 2.0 * blk.fall_time, places=5)
        self.assertAlmostEqual(out[1], 2.0 * blk.efficiency, places=5)


class TestBubbleColumnExtractor(unittest.TestCase):
    """Test the 'BubbleColumnExtractor' block."""

    def test_plug_flow(self):
        blk = BubbleColumnExtractor()
        ntu = blk.volumetric_transfer_coefficient * blk.tau
        self.assertAlmostEqual(blk.efficiency, 1 - np.exp(-ntu))

    def test_dispersion_limits(self):
        """Small dispersion tends to plug flow; dispersion lowers the efficiency."""
        plug = BubbleColumnExtractor().efficiency
        small = BubbleColumnExtractor(dispersion_coefficient=1e-6).efficiency
        large = BubbleColumnExtractor(dispersion_coefficient=1.0).efficiency
        self.assertAlmostEqual(small, plug, places=4)
        self.assertLess(large, plug)

    def test_validation(self):
        for kwargs in [
            {"height": 0.0},
            {"flow_rate": -1.0},
            {"gas_holdup": 1.0},
            {"volumetric_transfer_coefficient": 0.0},
            {"dispersion_coefficient": -1.0},
            {"initial_value": -1.0},
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                BubbleColumnExtractor(**kwargs)

    def test_outputs(self):
        blk = BubbleColumnExtractor(initial_value=3.0)
        blk.set_solver(EUF, parent=None)
        blk.update(0.0)
        outflow = 3.0 / blk.tau
        self.assertAlmostEqual(blk.outputs[0], 3.0)
        self.assertAlmostEqual(blk.outputs[1], blk.efficiency * outflow)
        self.assertAlmostEqual(blk.outputs[2], (1 - blk.efficiency) * outflow)
        self.assertEqual(blk.outputs[3], 0.0)

    def test_steady_state(self):
        blk = BubbleColumnExtractor()
        out = run_to_steady(blk, 2.0, 200.0)
        self.assertAlmostEqual(out[0] / (2.0 * blk.tau), 1.0, places=4)
        self.assertAlmostEqual(out[1] / (2.0 * blk.efficiency), 1.0, places=4)


class TestBubbleColumnStaged(unittest.TestCase):
    """Test the 'BubbleColumnStaged' block."""

    def test_validation(self):
        for kwargs in [
            {"height": 0.0},
            {"gas_flow_rate": 0.0},
            {"gas_pressure": -1.0},
            {"solubility": 0.0},
            {"gas_holdup": -0.1},
            {"n_cells": 0},
            {"initial_value": -1.0},
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                BubbleColumnStaged(**kwargs)

    def test_dilute_limit(self):
        """A large gas flow removes the back-pressure: N tanks in series."""
        blk = BubbleColumnStaged(gas_flow_rate=1e6, n_cells=10)
        out = run_to_steady(blk, 1e-3, 1000.0)
        tau = blk.volume_cell * blk.n_cells / blk.flow_rate
        ntu = blk.volumetric_transfer_coefficient * tau
        expected = 1 - (1 + ntu / 10) ** -10
        self.assertAlmostEqual(out[1] / 1e-3, expected, places=4)

    def test_back_pressure(self):
        """Low gas flow lowers the efficiency from 0.112 to 0.078 (Malara flows)."""
        blk = BubbleColumnStaged(gas_flow_rate=0.19)
        inflow = 3.09e-2 * blk.flow_rate
        out = run_to_steady(blk, inflow, 1000.0)
        self.assertAlmostEqual(out[1] / inflow, 0.078, places=3)
        self.assertAlmostEqual((out[1] + out[2]) / inflow, 1.0, places=5)
        self.assertAlmostEqual(out[1], 2 * blk.gas_flow_rate * out[4], places=10)


# RUN TESTS LOCALLY ====================================================================

if __name__ == "__main__":
    unittest.main(verbosity=2)
