########################################################################################
##
##                                  TESTS FOR
##                 the L0 plant power balance from core blocks
##
########################################################################################

# IMPORTS ==============================================================================

import unittest

import numpy as np
from pathsim import Connection, Simulation
from pathsim.blocks import PT1, Adder, Amplifier, Constant, Integrator, Scope
from pathsim.solvers import RKCK54

from pathsim_fusion.power import PulsedPowerSource

# CONSTANTS ============================================================================

# ARC Rankine cycle (Colliva et al. 2024, Table 7)
Q_DESIGN = 645e6
ETA_CYCLE = 311.8 / 645.0
ETA_GEN = 0.985
W_PUMP = 10.1e6

# ARC-like pulse period: ramps, dwell and burn [s]
PERIOD = 100.0 + 120.0 + 100.0 + 1800.0

# TESTS ================================================================================


class TestPowerBalanceL0(unittest.TestCase):
    """Test the L0 power balance of the example notebook, source to net electric."""

    def _run(self, duration, tau_store=None):
        """Pulsed ARC plant with an optional lossless store; returns energies and net."""
        src = PulsedPowerSource(P_pulse=Q_DESIGN, t_start=500.0)
        if tau_store:
            store = PT1(K=1.0, T=tau_store)
            store.initial_value = np.array([Q_DESIGN])
        else:
            store = Amplifier(1.0)
        cycle = Amplifier(ETA_CYCLE * ETA_GEN)
        pumps = Constant(W_PUMP)
        net = Adder("+-")
        E_heat, E_cycle, E_net = Integrator(), Integrator(), Integrator()
        sco = Scope()

        sim = Simulation(
            [src, store, cycle, pumps, net, E_heat, E_cycle, E_net, sco],
            [
                Connection(src["P"], store, E_heat),
                Connection(store, cycle, E_cycle),
                Connection(cycle, net[0]),
                Connection(pumps, net[1]),
                Connection(net, E_net, sco),
            ],
            Solver=RKCK54,
            dt=10.0,
            log=False,
        )
        sim.run(duration)
        t, [W_net] = sco.read()
        energies = (E_heat.outputs[0], E_cycle.outputs[0], E_net.outputs[0])
        return energies, store.outputs[0], t, W_net

    def test_design_point(self):
        """In the burn the plant gives Colliva's 307.1 MW gross and 297 MW net."""
        _, _, _, W_net = self._run(400.0)
        self.assertAlmostEqual(W_net[-1] / 1e6, 297.0, places=1)
        self.assertAlmostEqual(ETA_GEN * ETA_CYCLE * Q_DESIGN / 1e6, 307.1, places=1)

    def test_dwell_imports_power(self):
        """With direct coupling the dwell decay heat cannot cover the pumps."""
        _, _, _, W_net = self._run(500.0 + PERIOD)
        expected = ETA_GEN * ETA_CYCLE * 0.01 * Q_DESIGN - W_PUMP
        self.assertAlmostEqual(np.min(W_net) / 1e6, expected / 1e6, places=3)
        self.assertLess(np.min(W_net), 0.0)

    def test_energy_closure(self):
        """Integrated heat and net energy match the pulse closed form over five cycles."""
        duration = 500.0 + 5 * PERIOD
        (E_heat, _, E_net), _, _, _ = self._run(duration)

        E_cycle = Q_DESIGN * (1800.0 + 0.01 * 120.0 + 0.5 * 1.01 * 200.0)
        E_heat_expected = Q_DESIGN * 500.0 + 5 * E_cycle
        E_net_expected = ETA_GEN * ETA_CYCLE * E_heat_expected - W_PUMP * duration
        self.assertAlmostEqual(E_heat / E_heat_expected, 1.0, places=7)
        self.assertAlmostEqual(E_net / E_net_expected, 1.0, places=7)

    def test_store_conserves_energy(self):
        """The store passes on all heat it receives, less the change of its content."""
        tau = 3000.0
        (E_heat, E_to_cycle, _), content, _, _ = self._run(500.0 + 5 * PERIOD, tau)

        # stored energy of the lossless buffer is tau times its output
        stored = tau * (content - Q_DESIGN)
        self.assertAlmostEqual((E_heat - E_to_cycle - stored) / E_heat, 0.0, places=6)
        self.assertGreater(abs(stored), 1e9)

    def test_store_smooths_net_power(self):
        """A longer store time constant gives a smaller net swing in the last cycle."""
        duration = 500.0 + 5 * PERIOD
        swings = []
        for tau in [None, 600.0, 3000.0]:
            _, _, t, W_net = self._run(duration, tau)
            swings.append(np.ptp(W_net[t > duration - PERIOD]))
        self.assertGreater(swings[0], swings[1])
        self.assertGreater(swings[1], swings[2])
        self.assertAlmostEqual(swings[0] / 1e6, 297.0 - (-7.0), delta=0.5)


if __name__ == "__main__":
    unittest.main()
