#########################################################################################
##
##                               L1 Batch Cryopump Block
##            (tritium/fc_03_fusion_chamber_pump/l1_batch_cryopump.py)
##
##        Level 1 fusion chamber pump (FC-3), with the ports of the L0
##              FusionChamberPump so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import Schedule

# BLOCKS ================================================================================


class BatchCryopump(DynamicalSystem):
    """Batch cryopumps: staggered pumps that alternately pump and regenerate.

    ``n_pumps`` cryopumps run the same cycle of period
    :math:`P = t_{pump} + t_{regen}`, each shifted by :math:`P / n` from the
    previous one. A pump is pumping during the first :math:`t_{pump}` of its
    cycle and regenerating for the rest. The inflow is shared equally by the
    :math:`n_{open}(t)` pumps that are pumping, and a regenerating pump
    releases what it holds with a time constant :math:`\\tau_{rel}`. The
    state is the tritium :math:`I_k` held by each pump:

    .. math::

        \\frac{dI_k}{dt} =
        \\begin{cases}
            \\dfrac{\\sum_i u_i}{n_{open}} - \\lambda I_k & \\text{pumping} \\\\
            -\\dfrac{I_k}{\\tau_{rel}} - \\lambda I_k & \\text{regenerating}
        \\end{cases}

    The released tritium :math:`R = \\sum_{regen} I_k / \\tau_{rel}` is split
    by the direct internal recycling fraction into ``recycled`` and
    ``exhaust``, as in the L0 block. The phase switches are scheduled events,
    so the solver steps exactly onto them. The cycle follows Hauer et al.,
    Fusion Eng. Des. 82, 2194 (2007); the release law is own construction.
    ``pumping_time`` must be at least :math:`P / n` so that a pump is always
    open.

    Parameters
    ----------
    n_pumps : int
        Number of installed pumps [-].
    pumping_time : float
        Duration of the pumping phase of each pump [s].
    regeneration_time : float
        Duration of the regeneration phase of each pump [s].
    release_time : float
        Time constant of the release during regeneration [s].
    dir_fraction : float
        Fraction of the released tritium that is recycled directly [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory, spread evenly over the pumps [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium pumped from the chamber, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held by all pumps [mol]
    recycled (1) : released tritium recycled directly [mol/s]
    exhaust (2) : released tritium sent to the exhaust processing [mol/s]
    loss (3) : decay [mol/s]
    max_pump_inventory (4) : largest inventory of a single pump [mol]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "recycled": 1,
        "exhaust": 2,
        "loss": 3,
        "max_pump_inventory": 4,
    }

    def __init__(
        self,
        n_pumps: int,
        pumping_time: float,
        regeneration_time: float,
        release_time: float,
        dir_fraction: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.n_pumps = n_pumps
        self.pumping_time = pumping_time
        self.regeneration_time = regeneration_time
        self.release_time = release_time
        self.dir_fraction = dir_fraction
        self.decay_constant = decay_constant

        # cycle of the pumps
        self.period = pumping_time + regeneration_time  # [s]
        self.offsets = np.arange(n_pumps) * self.period / n_pumps  # [s]

        # rhs of the pump balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            pumping = self.pumping(t)
            share = np.sum(u) / np.count_nonzero(pumping)
            return (
                np.where(pumping, share, -x / self.release_time)
                - self.decay_constant * x
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            release = np.where(self.pumping(t), 0.0, 1 / self.release_time)
            return np.diag(-release - self.decay_constant)

        # output function: inventory, recycled, exhaust, loss, max pump inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            released = np.sum(np.where(self.pumping(t), 0.0, x)) / self.release_time
            return np.array(
                [
                    np.sum(x),
                    self.dir_fraction * released,
                    (1 - self.dir_fraction) * released,
                    self.decay_constant * np.sum(x),
                    np.max(x),
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(n_pumps, initial_value / n_pumps),
        )

        # event action: nothing to do, the phases are computed from the time
        def _switch(t: float) -> None:
            pass

        # scheduled events at every phase switch, so the solver steps onto them
        starts = np.concatenate([self.offsets, self.offsets + pumping_time])
        self.events = [
            Schedule(t_start=float(s), t_period=self.period, func_act=_switch)
            for s in np.unique(np.mod(starts, self.period))
        ]

    def pumping(self, t: float) -> np.ndarray:
        """Which pumps are in their pumping phase at the time ``t`` [-]."""
        # small shift so that a switch time falls in the phase that starts there
        phase = np.mod(t - self.offsets + 1e-9 * self.period, self.period)
        return phase < self.pumping_time
