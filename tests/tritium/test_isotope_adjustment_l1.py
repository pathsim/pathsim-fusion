########################################################################################
##
##                                     TESTS FOR
##                 'tritium/fc_07_isotope_adjustment_system/l1_*.py'
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope, Source
from pathsim.solvers import ESDIRK43, EUF

from pathsim_fusion.constants import GAS_CONSTANT as R
from pathsim_fusion.tritium import FuelBufferVessel, IsotopeRebalancingUnit

# HELPERS ==============================================================================

SPECIES_IN = {"n_H_in": 0, "n_D_in": 1, "n_T_in": 2, "n_He_in": 3, "n_Z_in": 4}


def atoms_at(pressure, volume, temperature, fractions):
    """Atoms of H, D, T, He, Z for a pressure and molecular fractions H2, DT, ..."""
    molecules = pressure * volume / (R * temperature)
    h2, d2, dt, t2 = fractions
    return [
        2 * h2 * molecules,
        (2 * d2 + dt) * molecules,
        (dt + 2 * t2) * molecules,
        0.0,
        0.0,
    ]


def outputs(blk):
    return np.array([blk.outputs[i] for i in range(len(blk.output_port_labels))])


# vessel and initial state of the stand-alone test of Schwenzer 2024 Sec. 5.2.1:
# 1 m3 at 300 K, 900 mbar of 99 % DT, 1 % H2; band and flows illustrative
FBV = {
    "volume": 1.0,
    "temperature": 300.0,
    "pressure_low": 0.7e5,
    "pressure_high": 1.0e5,
    "pressure_max": 1.5e5,
    "makeup_flow": 0.05,
    "discharge_flow": 0.1,
    "isotope_ratio_setpoint": 1.0,
    "ratio_gain": 10.0,
    "decay_constant": 0.0,
    "initial_value": atoms_at(0.9e5, 1.0, 300.0, (0.01, 0.0, 0.99, 0.0)),
}

# illustrative cycle: 2380 s, 8 % exchanged per cycle
IRU = {
    "cycle_time": 2380.0,
    "exchange_fraction": 0.08,
    "light_fractions": [0.6, 0.2, 0.1],
    "decay_constant": 0.0,
    "initial_value": [0.0, 0.0, 0.0],
}


# TESTS ================================================================================


class TestFuelBufferVessel(unittest.TestCase):
    """Test the 'FuelBufferVessel' block."""

    def make(self, **kwargs):
        blk = FuelBufferVessel(**{**FBV, **kwargs})
        blk.set_solver(EUF, parent=None)
        return blk

    def run_case(self, inflow, demand, duration, **kwargs):
        """Feed constant species inflows and demand; return time, pressure, ratio."""
        blk = FuelBufferVessel(**{**FBV, **kwargs})
        srcs = [Source(lambda t, i=i: inflow(t)[i]) for i in range(5)]
        dem = Constant(demand)
        sco = Scope()
        conns = [Connection(s, blk[i]) for i, s in enumerate(srcs)]
        conns += [
            Connection(dem, blk[5]),
            Connection(blk[12], sco[0]),
            Connection(blk[13], sco[1]),
        ]
        sim = Simulation(
            [*srcs, dem, blk, sco],
            conns,
            Solver=ESDIRK43,
            dt=1.0,
            dt_max=10.0,
            log=False,
        )
        sim.run(duration)
        t, (p, r) = sco.read()
        return blk, sim, np.array(t), np.array(p), np.array(r)

    def test_ports(self):
        self.assertEqual(
            FuelBufferVessel.input_port_labels, {**SPECIES_IN, "demand": 5}
        )
        labels = FuelBufferVessel.output_port_labels
        self.assertEqual(list(labels.values()), list(range(16)))
        self.assertEqual(labels["pressure"], 12)
        self.assertEqual(labels["inventory"], 14)
        self.assertEqual(labels["loss"], 15)

    def test_passthrough(self):
        """The fuel drawn follows the demand input directly, also from empty."""
        self.assertEqual(len(FuelBufferVessel(**FBV)), 1)
        self.assertEqual(
            len(FuelBufferVessel(**{**FBV, "initial_value": [0.0] * 5})), 1
        )

    def test_initial_pressure(self):
        blk = self.make()
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[12] / 0.9e5, 1.0)
        self.assertAlmostEqual(blk.outputs[13], 1.0)

    def test_outputs(self):
        """Fuel and discharge leave with the vessel composition; decoys per port."""
        x0 = [1.0, 2.0, 3.0, 0.5, 0.25]
        blk = self.make(initial_value=x0, decay_constant=1e-3, ratio_gain=0.0)
        blk.discharging = 1.0
        blk.makeup_on = 1.0
        for i, val in enumerate([11.0, 12.0, 13.0, 14.0, 15.0, 0.4]):
            blk.inputs[i] = val
        blk.update(0.0)
        out = outputs(blk)

        fractions = np.array(x0) / sum(x0)
        np.testing.assert_allclose(out[0:5], 0.4 * fractions)
        np.testing.assert_allclose(out[5:7], [0.025, 0.025])  # set-point split
        np.testing.assert_allclose(out[7:12], 0.1 * fractions)
        molecules = (1.0 + 2.0 + 3.0) / 2 + 0.5 + 0.25
        self.assertAlmostEqual(out[12], molecules * R * 300.0 / 1.0)
        self.assertAlmostEqual(out[13], 1.5)
        self.assertAlmostEqual(out[14], 3.0)
        self.assertAlmostEqual(out[15], 3e-3)

    def test_makeup_steers_ratio(self):
        """Make-up is richer in T when the vessel is short of T, clipped to [0, 1]."""
        blk = self.make(initial_value=[0.0, 2.0, 1.0, 0.0, 0.0], ratio_gain=1.0)
        blk.makeup_on = 1.0
        blk.update(0.0)
        # phi* = 0.5, phi = 1/3, f_T = 0.5 + (0.5 - 1/3) = 2/3
        self.assertAlmostEqual(blk.outputs[6], 0.05 * 2 / 3)
        self.assertAlmostEqual(blk.outputs[5], 0.05 / 3)

        blk = self.make(initial_value=[0.0, 1.0, 0.0, 0.0, 0.0], ratio_gain=10.0)
        blk.makeup_on = 1.0
        blk.update(0.0)
        self.assertAlmostEqual(blk.outputs[6], 0.05)
        self.assertAlmostEqual(blk.outputs[5], 0.0)

    def test_empty_vessel(self):
        """An empty vessel delivers nothing and makes up at the set-point split."""
        blk = self.make(initial_value=[0.0] * 5)
        self.assertEqual((blk.makeup_on, blk.discharging), (1.0, 0.0))
        blk.inputs[5] = 0.4
        blk.update(0.0)
        out = outputs(blk)
        np.testing.assert_allclose(out[0:5], 0.0)
        np.testing.assert_allclose(out[5:7], [0.025, 0.025])
        self.assertEqual(out[12], 0.0)
        self.assertEqual(out[13], 0.0)

    def test_makeup_off(self):
        blk = self.make()
        blk.update(0.0)
        self.assertEqual(blk.outputs[5], 0.0)
        self.assertEqual(blk.outputs[6], 0.0)
        self.assertTrue(np.all(outputs(blk)[7:12] == 0.0))

    def test_species_balance(self):
        """Each species: rate of change = in - fuel - discharge + make-up -+ decay."""
        x = np.array([1.0, 2.0, 3.0, 0.5, 0.25])
        blk = self.make(initial_value=list(x), decay_constant=1e-3, ratio_gain=3.0)
        blk.discharging = 1.0
        blk.makeup_on = 1.0
        u = np.array([11.0, 12.0, 13.0, 14.0, 15.0, 0.4])
        for i, val in enumerate(u):
            blk.inputs[i] = val
        blk.update(0.0)
        out = outputs(blk)
        dx = blk.op_dyn(x, u, 0.0)

        makeup = np.array([0.0, out[5], out[6], 0.0, 0.0])
        decay = np.array([0.0, 0.0, -out[15], out[15], 0.0])
        expected = u[:5] - out[0:5] - out[7:12] + makeup + decay
        np.testing.assert_allclose(dx, expected)

    def test_initial_modes(self):
        """The controller starts in the mode set by the initial pressure."""
        low = self.make(initial_value=atoms_at(0.5e5, 1.0, 300.0, (0, 0, 1, 0)))
        high = self.make(initial_value=atoms_at(2.0e5, 1.0, 300.0, (0, 0, 1, 0)))
        mid = self.make()
        self.assertEqual((low.makeup_on, low.discharging), (1.0, 0.0))
        self.assertEqual((high.makeup_on, high.discharging), (0.0, 1.0))
        self.assertEqual((mid.makeup_on, mid.discharging), (0.0, 0.0))

    def test_pressure_band_makeup(self):
        """Demand above the inflow: make-up holds the pressure in [p_low, p_high]."""
        _, _, t, p, _ = self.run_case(
            lambda t: [0.0002, 0.0198, 0.0198, 0.0, 0.0], 0.06, 4000.0
        )
        self.assertGreater(p.min(), 0.7e5 * 0.999)
        self.assertLess(p.max(), 1.0e5 * 1.001)
        # it has cycled: reached both ends of the band
        self.assertLess(p[t > 500].min(), 0.71e5)
        self.assertGreater(p[t > 500].max(), 0.99e5)

    def test_pressure_band_discharge(self):
        """Inflow above the demand: discharge caps the pressure at p_max."""
        _, _, t, p, _ = self.run_case(
            lambda t: [0.0004, 0.0396, 0.0396, 0.0, 0.0], 0.06, 6000.0
        )
        self.assertLess(p.max(), 1.5e5 * 1.001)
        self.assertGreater(p[t > 4000].min(), 1.0e5 * 0.999)
        self.assertGreater(p.max(), 1.49e5)

    def test_ratio_control(self):
        """After a D-rich feed step, the make-up brings the ratio back to set-point."""

        def feed(t):
            if t < 1000:
                return [0.0002, 0.0198, 0.0198, 0.0, 0.0]
            return [0.0002, 0.0198 * 0.89 + 0.002, 0.0198 * 0.89, 0.0, 0.0]

        # mean deviation from the set-point once the cycles have settled
        _, _, t, _, r = self.run_case(feed, 0.06, 6000.0)
        error = np.mean(np.abs(r[t > 3000] - 1.0))
        _, _, t, _, r = self.run_case(feed, 0.06, 6000.0, ratio_gain=0.0)
        error_off = np.mean(np.abs(r[t > 3000] - 1.0))
        self.assertLess(error, error_off / 2)

    def test_runs_dry(self):
        """Demand above the supply empties the vessel; then the fuel is the make-up.

        From 0.9 bar the 0.05 mol/s make-up starts at 0.7 bar, so the vessel
        empties at t = (N_0 - N_low) / 1 + N_low / 0.95. When the demand drops
        to 0.02 mol/s at 100 s, the vessel refills at 0.03 mol/s of D and T.
        """
        blk = FuelBufferVessel(**FBV)
        srcs = [Constant(0.0) for _ in range(5)]
        dem = Source(lambda t: 1.0 if t < 100.0 else 0.02)
        sco = Scope()
        conns = [Connection(s, blk[i]) for i, s in enumerate(srcs)]
        conns += [Connection(dem, blk[5]), Connection(blk[12], sco[0])]
        conns += [Connection(blk[i], sco[i]) for i in (1, 2)]
        sim = Simulation(
            [*srcs, dem, blk, sco],
            conns,
            Solver=ESDIRK43,
            dt=1.0,
            dt_max=10.0,
            log=False,
        )
        sim.run(99.0)

        n_0 = 2 * 0.9e5 / (R * 300.0)
        n_low = 2 * 0.7e5 / (R * 300.0)
        (t_empty,) = list(blk.events[4])
        # both events are located to the event tolerance of 1e-4 Pa, which is
        # below 1e-7 s at the pressure drop of more than 1 kPa/s
        self.assertAlmostEqual(t_empty, n_0 - n_low + n_low / 0.95, delta=1e-6)
        np.testing.assert_array_equal(blk.engine.state, 0.0)
        np.testing.assert_allclose([blk.outputs[1], blk.outputs[2]], [0.025, 0.025])

        sim.run(51.0, reset=False)
        refilled = 0.03 * (sim.time - 100.0)
        # the refill is located by bisection to the event tolerance of 1e-4 s
        np.testing.assert_allclose(
            blk.outputs[12], refilled / 2 * R * 300.0, rtol=1e-4 / (sim.time - 100.0)
        )
        self.assertAlmostEqual(blk.outputs[13], 1.0)

    def test_reset(self):
        """reset() puts the controller back in its initial modes."""
        blk, sim, *_ = self.run_case(
            lambda t: [0.0002, 0.0198, 0.0198, 0.0, 0.0], 0.06, 1500.0
        )
        blk.makeup_on, blk.discharging = 1.0, 1.0
        sim.reset()
        self.assertEqual((blk.makeup_on, blk.discharging), (0.0, 0.0))


class TestIsotopeRebalancingUnit(unittest.TestCase):
    """Test the 'IsotopeRebalancingUnit' block."""

    def run_constant(self, feed, duration, **kwargs):
        """Feed constant H, D, T flows and return the block at the end."""
        blk = IsotopeRebalancingUnit(**{**IRU, **kwargs})
        srcs = [Constant(f) for f in feed]
        sim = Simulation(
            [*srcs, blk],
            [Connection(s, blk[i]) for i, s in enumerate(srcs)],
            Solver=ESDIRK43,
            dt=100.0,
            log=False,
        )
        sim.run(duration)
        return blk

    def test_ports(self):
        self.assertEqual(
            IsotopeRebalancingUnit.input_port_labels,
            {"n_H_in": 0, "n_D_in": 1, "n_T_in": 2},
        )
        labels = IsotopeRebalancingUnit.output_port_labels
        self.assertEqual(list(labels.values()), list(range(8)))
        self.assertEqual(labels["inventory"], 6)
        self.assertEqual(labels["loss"], 7)

    def test_no_passthrough(self):
        self.assertEqual(len(IsotopeRebalancingUnit(**IRU)), 0)

    def test_residence_time(self):
        """t_cycle / f_exch = 2380 s / 0.08 = 29 750 s."""
        self.assertAlmostEqual(IsotopeRebalancingUnit(**IRU).residence_time, 29750.0)

    def test_outputs(self):
        """Each species' outflow is split by its light fraction; decoys per port."""
        x0 = [1.0, 2.0, 3.0]
        blk = IsotopeRebalancingUnit(**{**IRU, "initial_value": x0})
        blk.set_solver(EUF, parent=None)
        for i, val in enumerate([7.0, 8.0, 9.0]):
            blk.inputs[i] = val
        blk.update(0.0)
        out = np.array([blk.outputs[i] for i in range(8)])
        outflow = np.array(x0) / 29750.0
        light = np.array([0.6, 0.2, 0.1]) * outflow
        np.testing.assert_allclose(out[0:3], outflow - light)
        np.testing.assert_allclose(out[3:6], light)
        self.assertAlmostEqual(out[6], 3.0)
        self.assertEqual(out[7], 0.0)

    def test_balance_and_jacobian(self):
        """Rate of change = in - heavy - light - decay; analytic jacobian is exact."""
        x = np.array([1.0, 2.0, 3.0])
        u = np.array([7.0, 8.0, 9.0])
        blk = IsotopeRebalancingUnit(
            **{**IRU, "initial_value": list(x), "decay_constant": 1e-4}
        )
        blk.set_solver(EUF, parent=None)
        for i, val in enumerate(u):
            blk.inputs[i] = val
        blk.update(0.0)
        out = np.array([blk.outputs[i] for i in range(8)])
        dx = blk.op_dyn(x, u, 0.0)
        expected = u - out[0:3] - out[3:6] - np.array([0.0, 0.0, out[7]])
        np.testing.assert_allclose(dx, expected)

        eps = 1e-6
        numeric = np.column_stack(
            [
                (blk.op_dyn(x + eps * e, u, 0.0) - blk.op_dyn(x - eps * e, u, 0.0))
                / (2 * eps)
                for e in np.eye(3)
            ]
        )
        np.testing.assert_allclose(blk.op_dyn.jac_x(x, u, 0.0), numeric, atol=1e-9)

    def test_step_response(self):
        """From empty, I_T(t) = F tau (1 - exp(-t / tau)) with decay in tau."""
        lam = 1e-5
        blk = self.run_constant([0.0, 0.0, 2e-3], 29750.0, decay_constant=lam)
        tau = 1 / (1 / 29750.0 + lam)
        expected = 2e-3 * tau * (1 - np.exp(-29750.0 / tau))
        self.assertAlmostEqual(blk.outputs[6] / expected, 1.0, places=4)

    def test_horstensmeyer_holdup(self):
        """One TSA unit of Horstensmeyer (2022) Sec. 6.2 holds 24.28 mol of Q2.

        5 % of the content is exchanged once per 5 x 1100 s + 1280 s, and the
        cycle-averaged feed of one unit is 0.41 Pa m3/s (Eq. 6.33, at
        273.15 K). The bound is the rounding of 0.41 to two digits.
        """
        feed = 2 * 0.41 / (R * 273.15)  # Q2 molecules -> atoms [mol/s]
        tau = (5 * 1100.0 + 1280.0) / 0.05
        blk = self.run_constant(
            [0.0, feed, 0.0],
            20 * tau,
            cycle_time=5 * 1100.0 + 1280.0,
            exchange_fraction=0.05,
        )
        held = blk.engine.state[1] / 2  # atoms -> Q2 molecules
        self.assertAlmostEqual(held / 24.28, 1.0, delta=0.005 / 0.41)
        # steady state: all that enters leaves, split into heavy and light
        self.assertAlmostEqual((blk.outputs[1] + blk.outputs[4]) / feed, 1.0, places=5)
        self.assertAlmostEqual(blk.outputs[4] / feed, 0.2, places=5)


if __name__ == "__main__":
    unittest.main()
