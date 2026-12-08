#########################################################################################
##
##                          L1 Cryo-Viscous Compressor Block
##           (tritium/fc_09_secondary_pump/l1_cryo_viscous_compressor.py)
##
##        Level 1 secondary pump (FC-9), with the ports of the L0 SecondaryPump
##                      so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from collections.abc import Callable
from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import Schedule

# BLOCKS ================================================================================


class CryoViscousCompressor(DynamicalSystem):
    """Cryo-viscous compressor: staggered units that freeze the gas, then release it.

    The compressor is ``n_units`` cryogenic units that take turns. A unit
    that accumulates freezes all the gas sent to it; the inflow is split
    equally between the accumulating units. After :math:`t_{acc}` the unit
    is warmed for :math:`t_{reg}` and releases its content at the higher
    pressure with the time constant :math:`\\tau_{rel}`. The state is the
    tritium :math:`I_k` held by each unit:

    .. math::

        \\frac{dI_k}{dt} = \\frac{a_k}{n_{acc}} \\sum_i u_i
        - (1 - a_k) \\frac{I_k}{\\tau_{rel}} - \\lambda I_k

    with :math:`a_k = 1` while unit :math:`k` accumulates and 0 while it
    regenerates, and :math:`n_{acc} = \\sum_k a_k`. If no unit accumulates,
    the inflow is split between all units. The units are staggered: unit
    :math:`k` starts accumulating at :math:`k T / n_{units}` of each cycle
    :math:`T = t_{acc} + t_{reg}`, and scheduled events switch the phases.
    The fraction released in one regeneration is
    :math:`1 - e^{-t_{reg} / \\tau_{rel}}`.

    The block has the same structure as a batch cryopump and is our own
    construction. The only published numbers are a cycle of about 1000 s
    holding about 200 g (Day 2013) and a batch compression from 3 kPa to
    10 Pa (Hauer 2007).

    Parameters
    ----------
    n_units : int
        Number of cryogenic units [-].
    accumulation_time : float
        Duration of the accumulation phase of a unit [s].
    regeneration_time : float
        Duration of the regeneration phase of a unit [s].
    release_time : float
        Time constant of the release during regeneration [s].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory, spread evenly over the units [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering the compressor, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held by all units [mol]
    outflow (1) : tritium released by the regenerating units [mol/s]
    loss (2) : tritium decayed [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
    }

    def __init__(
        self,
        n_units: int,
        accumulation_time: float,
        regeneration_time: float,
        release_time: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.n_units = n_units
        self.accumulation_time = accumulation_time
        self.regeneration_time = regeneration_time
        self.release_time = release_time
        self.decay_constant = decay_constant

        # phase of each unit, switched by the events
        self.accumulating = self._phases_at_start()

        # rhs of the unit balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            regenerating = ~self.accumulating
            return (
                self._split() * np.sum(u)
                - regenerating * x / self.release_time
                - self.decay_constant * x
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            regenerating = (~self.accumulating).astype(float)
            return np.diag(-regenerating / self.release_time - self.decay_constant)

        # output function: inventory, outflow and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            regenerating = ~self.accumulating
            inventory = np.sum(x)
            outflow = np.sum(x[regenerating]) / self.release_time
            return np.array([inventory, outflow, self.decay_constant * inventory])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_units, initial_value / self.n_units),
        )

        # scheduled phase switches of each unit
        cycle = self.accumulation_time + self.regeneration_time
        self.events = []
        for k in range(self.n_units):
            offset = k * cycle / self.n_units
            for start, phase in [
                (offset, True),
                ((offset + self.accumulation_time) % cycle, False),
            ]:
                self.events.append(
                    Schedule(
                        t_start=start,
                        t_period=cycle,
                        func_act=self._switch(k, phase),
                    )
                )

    def _phases_at_start(self) -> np.ndarray:
        """Phase of each unit at t = 0, True when accumulating."""
        cycle = self.accumulation_time + self.regeneration_time
        offsets = np.arange(self.n_units) * cycle / self.n_units
        return np.mod(-offsets, cycle) < self.accumulation_time

    def _split(self) -> np.ndarray:
        """Share of the inflow sent to each unit [-]."""
        n_accumulating = int(np.sum(self.accumulating))
        if n_accumulating == 0:
            return np.full(self.n_units, 1 / self.n_units)
        return self.accumulating / n_accumulating

    def _switch(self, unit: int, accumulating: bool) -> Callable[[float], None]:
        """Event action that sets the phase of one unit."""

        def _act(t: float) -> None:
            self.accumulating[unit] = accumulating

        return _act

    def reset(self) -> None:
        """Reset the state and set the units back to their phases at t = 0."""
        super().reset()
        self.accumulating = self._phases_at_start()
