#########################################################################################
##
##                          L1 Isotope Rebalancing Unit Block
##     (tritium/fc_07_isotope_adjustment_system/l1_isotope_rebalancing_unit.py)
##
##       Level 1 isotope adjustment technology (FC-7): a cyclic absorption (TCAP)
##        isotope rebalancing unit, cycle-averaged as a linear hold-up per species.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class IsotopeRebalancingUnit(DynamicalSystem):
    """Isotope rebalancing unit: cycle-averaged TCAP columns that split light from heavy.

    The columns of a thermal cycling absorption process (TCAP) exchange only
    a fraction :math:`f_{exch}` of their content per cycle of length
    :math:`t_{cycle}`. Averaged over the cycles, each hydrogen isotope
    :math:`i` (H, D, T) is a linear hold-up :math:`I_i` [mol] with the
    residence time :math:`\\tau = t_{cycle} / f_{exch}` (Schwenzer 2024,
    Table 6.2; the dynamic form is own construction):

    .. math::

        \\frac{dI_i}{dt} = u_i - \\frac{I_i}{\\tau} - \\lambda I_i \\delta_{iT}

    At steady state the tritium hold-up is
    :math:`I_T = F_T \\, t_{cycle} / f_{exch}`. The outflow of each species
    is split into a light product, a fraction :math:`s_i` that goes to the
    isotope separation system, and a heavy product, the rest, that goes
    back to the fuel (own construction). Protium is enriched in the light
    product, so :math:`s_H > s_D > s_T`.

    Parameters
    ----------
    cycle_time : float
        Length of one TCAP cycle [s].
    exchange_fraction : float
        Fraction of the column content exchanged per cycle [-].
    light_fractions : list
        Fraction of the outflow of H, D and T that goes to the light
        product [-].
    decay_constant : float
        Tritium decay constant [1/s].
    initial_value : list
        Initial hold-up of H, D and T [mol].

    Inputs
    ------
    n_H_in
        Protium atoms entering [mol/s].
    n_D_in
        Deuterium atoms entering [mol/s].
    n_T_in
        Tritium atoms entering [mol/s].

    Outputs
    -------
    heavy_H
        Protium in the heavy product [mol/s].
    heavy_D
        Deuterium in the heavy product [mol/s].
    heavy_T
        Tritium in the heavy product [mol/s].
    light_H
        Protium in the light product [mol/s].
    light_D
        Deuterium in the light product [mol/s].
    light_T
        Tritium in the light product [mol/s].
    inventory
        Tritium held in the columns [mol].
    loss
        Tritium lost to decay [mol/s].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "heavy_H": 0,
        "heavy_D": 1,
        "heavy_T": 2,
        "light_H": 3,
        "light_D": 4,
        "light_T": 5,
        "inventory": 6,
        "loss": 7,
    }

    def __init__(
        self,
        cycle_time: float,
        exchange_fraction: float,
        light_fractions: list,
        decay_constant: float,
        initial_value: list,
    ):

        # store parameters
        self.cycle_time = cycle_time
        self.exchange_fraction = exchange_fraction
        self.light_fractions = light_fractions
        self.decay_constant = decay_constant

        # rhs of the hold-up balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup, feed = x, u
            return feed - self._rates() * holdup

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -np.diag(self._rates())

        # output function: heavy and light products, inventory and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup = x
            _, _, n_T = holdup
            outflow = holdup / self.residence_time
            light = np.array(self.light_fractions) * outflow
            loss = self.decay_constant * n_T
            return np.concatenate((outflow - light, light, [n_T, loss]))

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array(initial_value, dtype=float),
        )

    @property
    def residence_time(self) -> float:
        """Cycle-averaged residence time in the columns [s]."""
        return self.cycle_time / self.exchange_fraction

    def _rates(self) -> np.ndarray:
        """Removal rate of each species, outflow plus decay [1/s]."""
        return np.array([0.0, 0.0, self.decay_constant]) + 1 / self.residence_time
