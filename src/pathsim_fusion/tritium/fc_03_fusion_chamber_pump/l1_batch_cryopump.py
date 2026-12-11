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
    by the direct internal recycling fraction [3]_ into ``recycled`` and
    ``exhaust``, as in the L0 block. The phase of each pump is block state
    that scheduled events switch, so the solver steps exactly onto the
    switches and a step that ends at a switch is computed in the phase before
    it. ``pumping_time`` must be at least :math:`P / n` so that a pump is
    always open. Otherwise there are intervals without an open pump, in which
    the inflow has no destination and :math:`n_{open} = 0`.

    The staggered operation is that of the eight ITER torus cryopumps, four
    pumping while four regenerate, with a pumping time of 600 s (Sec. 5 of
    [1]_). The multi-stage
    cryopump studied for DEMO [2]_ is operated in the same way, with a ratio
    of pumping to regeneration time of 1/1 to 1/3 (Sec. 3.3.2 of [2]_), and
    its tritium inventory is limited by safety rather than by saturation
    (Sec. 3.3.6 of [2]_). The equal share of the inflow among the open pumps
    is that of the CFTSIM-ITER model (Sec. 3.4 of [4]_). The first-order
    release during regeneration is own construction.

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
    inflows
        Tritium pumped from the chamber, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held by all pumps [mol].
    recycled
        Released tritium recycled directly [mol/s].
    exhaust
        Released tritium sent to the exhaust processing [mol/s].
    loss
        Decay [mol/s].
    max_pump_inventory
        Largest inventory of a single pump [mol].

    References
    ----------
    .. [1] Hauer, V., et al. (2007). "Design of the ITER torus prototype
           cryopump". Fusion Engineering and Design, 82(15-24), 2113-2119.
           :doi:`10.1016/j.fusengdes.2007.07.039`
    .. [2] Haertl, T., et al. (2022). "Design and feasibility of a pumping
           concept based on tritium direct recycling". Fusion Engineering and
           Design, 174, 112969. :doi:`10.1016/j.fusengdes.2021.112969`
    .. [3] Day, C., & Giegerich, T. (2013). "The Direct Internal Recycling
           concept to simplify the fuel cycle of a fusion power plant". Fusion
           Engineering and Design, 88(6-8), 616-620.
           :doi:`10.1016/j.fusengdes.2013.05.026`
    .. [4] Busigin, A., and Gierszewski, P. (1998). "CFTSIM-ITER dynamic fuel
           cycle model". Fusion Engineering and Design, 39-40, 909-914.
           :doi:`10.1016/S0920-3796(98)00222-1`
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

        # cycle of the pumps: pump k pumps from its offset for pumping_time
        self.period = pumping_time + regeneration_time  # [s]
        offsets = np.arange(n_pumps) * self.period / n_pumps  # [s]
        stops = offsets + pumping_time  # [s]

        # phase at t = 0: pumps whose pumping phase started at or before 0
        wrapped = stops > self.period
        self.initial_pumping = (offsets == 0) | wrapped
        self.pumping = self.initial_pumping.copy()

        # rhs of the pump balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventories, inflows = x, u
            share = np.sum(inflows) / np.count_nonzero(self.pumping)
            transfer = np.where(self.pumping, share, -inventories / self.release_time)
            return transfer - self.decay_constant * inventories

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            release_rate = np.where(self.pumping, 0.0, 1 / self.release_time)
            return np.diag(-release_rate - self.decay_constant)

        # output function: inventory, recycled, exhaust, loss, max pump inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventories = x
            inventory = np.sum(inventories)
            released = np.sum(inventories[~self.pumping]) / self.release_time
            return np.array(
                [
                    inventory,
                    self.dir_fraction * released,
                    (1 - self.dir_fraction) * released,
                    self.decay_constant * inventory,
                    np.max(inventories),
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(n_pumps, initial_value / n_pumps),
        )

        # event actions: pump k starts or stops pumping
        def _set(k: int, pumping: bool):
            def _act(t: float) -> None:
                self.pumping[k] = pumping

            return _act

        # periodic switches of every pump, first occurrence after t = 0
        first_starts = np.where(offsets > 0, offsets, self.period)
        first_stops = np.where(wrapped, stops - self.period, stops)
        self.events = [
            Schedule(t_start=float(t0), t_period=self.period, func_act=_set(k, state))
            for k in range(n_pumps)
            for t0, state in ((first_starts[k], True), (first_stops[k], False))
        ]

    def reset(self):
        """Reset the block and return the pumps to their phases at t = 0."""
        super().reset()
        self.pumping = self.initial_pumping.copy()
