#########################################################################################
##
##                        L1 Gas Detritiation Wet Scrubber Block
##     (tritium/fc_16_gas_detritiation_system/l1_gas_detritiation_wet_scrubber.py)
##
##        Level 1 gas detritiation technology (FC-16): counter-current scrubber
##             column with water, with HT and HTO as separate ports.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...utils import kremser_factor

# BLOCKS ================================================================================


class GasDetritiationWetScrubber(DynamicalSystem):
    """Gas detritiation by isotope exchange between humid gas and water in a column.

    Tritiated water vapour in the gas exchanges with tritium-free water fed at
    the top of a packed column of :math:`N` equilibrium stages (Eq. 1 of
    [1]_). With the separation factor :math:`\\alpha` and the flow ratio
    :math:`\\lambda = G_V / L` of vapour to liquid, the column removes HTO
    from the gas with the Kremser decontamination factor
    :math:`DF = Y_B / Y_T`, which follows from the number of theoretical
    plates of Eq. 2 of [1]_ for a tritium-free water feed (see
    ``kremser_factor``):

    .. math::

        DF = \\frac{(\\alpha / \\lambda)^{N+1} - 1}{\\alpha / \\lambda - 1}

    HT does not exchange and passes straight to the stack; it has to be
    oxidised upstream to be removed (Sec. I of [1]_). The tritium caught
    from the gas collects in the liquid hold-up :math:`I`, taken as well
    mixed, which drains with the water flow:

    .. math::

        \\frac{dI}{dt} = u_{HTO} \\left( 1 - \\frac{1}{DF} \\right)
        - \\frac{L}{M_L} I - \\lambda_d I

    The column is quasi-steady; the transient balance and the well-mixed
    hold-up (outlet fraction equal to the mean fraction) are own
    construction.

    Parameters
    ----------
    n_stages : int
        Number of equilibrium stages, column height over HETP [-].
    separation_factor : float
        Liquid-vapour separation factor of HTO in water [-].
    vapour_flow : float
        Water vapour flow carried by the gas [mol/s].
    water_flow : float
        Liquid water flow fed at the top [mol/s].
    liquid_holdup : float
        Water held in the column and its sump [mol].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial tritium in the liquid hold-up [mol].

    Inputs
    ------
    inflow_ht
        Tritium entering as HT [mol/s].
    inflow_hto
        Tritium entering as HTO [mol/s].

    Outputs
    -------
    inventory
        Tritium in the liquid hold-up [mol].
    outflow
        Tritium leaving with the water, to WDS [mol/s].
    release_ht
        Tritium leaving as HT, to the stack [mol/s].
    release_hto
        Tritium leaving as HTO, to the stack [mol/s].
    loss
        Radioactive decay [mol/s].

    References
    ----------
    .. [1] Perevezentsev, A. N., Bell, A. C., Andreev, B. M., Rozenkevich,
           M. B., Pak, Yu. S., and Ovcharov, A. V. (2009). "Wet Scrubber
           Column for Air Detritiation". Fusion Science and Technology,
           56(4), 1455-1461. :doi:`10.13182/fst56-1455`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "inflow_ht": 0,
        "inflow_hto": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "release_ht": 2,
        "release_hto": 3,
        "loss": 4,
    }

    def __init__(
        self,
        n_stages: int,
        separation_factor: float,
        vapour_flow: float,
        water_flow: float,
        liquid_holdup: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.n_stages = n_stages
        self.separation_factor = separation_factor
        self.vapour_flow = vapour_flow
        self.water_flow = water_flow
        self.liquid_holdup = liquid_holdup
        self.decay_constant = decay_constant

        # rhs of the hold-up ode
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            _, inflow_hto = u
            captured = inflow_hto * (1 - 1 / self.decontamination_factor)
            drain = self.water_flow / self.liquid_holdup
            return np.array([captured - (drain + self.decay_constant) * inventory])

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            drain = self.water_flow / self.liquid_holdup
            return np.array([[-drain - self.decay_constant]])

        # output function: inventory, outflow, releases and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            inflow_ht, inflow_hto = u
            drain = self.water_flow / self.liquid_holdup
            return np.array(
                [
                    inventory,
                    drain * inventory,
                    inflow_ht,
                    inflow_hto / self.decontamination_factor,
                    self.decay_constant * inventory,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def decontamination_factor(self) -> float:
        """Kremser decontamination factor of the column for HTO [-]."""
        absorption = self.separation_factor * self.water_flow / self.vapour_flow
        return kremser_factor(absorption, self.n_stages)
