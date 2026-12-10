#########################################################################################
##
##                       L1 Gas Detritiation Oxidiser Dryer Block
##   (tritium/fc_16_gas_detritiation_system/l1_gas_detritiation_oxidiser_dryer.py)
##
##          Level 1 gas detritiation technology (FC-16): catalytic oxidiser and
##              molecular sieve dryers, with HT and HTO as separate ports.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import Schedule

# BLOCKS ================================================================================


class GasDetritiationOxidiserDryer(DynamicalSystem):
    """Gas detritiation by catalytic oxidation and adsorption on swapping dryer beds.

    The catalyst converts HT to HTO with the conversion factor :math:`CF`,
    the ratio of the unoxidised tritium entering the catalyst bed to that
    leaving it, as defined in [1]_. The water is then adsorbed on a
    molecular sieve dryer with the decontamination factor :math:`DF`, HTO
    in over HTO out (the removal factor of [1]_). What passes goes to the
    stack:

    .. math::

        \\dot{n}_{HT,out} = \\frac{u_{HT}}{CF}, \\qquad
        \\dot{n}_{HTO,out} = \\frac{u_{HTO} + u_{HT} (1 - 1/CF)}{DF}

    Two dryer beds take turns. The active bed holds tritium :math:`I_a`; the
    other bed is regenerated and releases its tritium :math:`I_r` to the
    water detritiation system with the time constant :math:`\\tau_r`:

    .. math::

        \\frac{dI_a}{dt} = \\left( u_{HTO} + u_{HT} (1 - 1/CF) \\right)
        (1 - 1/DF) - \\lambda I_a, \\qquad
        \\frac{dI_r}{dt} = -\\frac{I_r}{\\tau_r} - \\lambda I_r

    The water inflow :math:`\\dot{n}_{H_2O}` fills the active bed up to its
    capacity :math:`W_{max}` in :math:`t_s = W_{max} / \\dot{n}_{H_2O}`, and
    the beds swap every :math:`t_s`, starting at :math:`t = t_s`: the loaded
    bed starts regenerating, and the regenerated bed, dry and holding what is
    left of :math:`I_r`, becomes the active bed. The balance and the
    regeneration release are own construction; regeneration should be much
    shorter than the time to fill a bed.

    :math:`CF` is a constant parameter. Eq. 1 of [1]_ gives its dependence on
    the residence time :math:`V/Q` in the catalyst bed and the bed
    temperature :math:`T`, :math:`CF = \\exp[K_1 (V/Q) \\exp(K_2 T)]`, with
    constants fitted to the catalyst, from which it can be computed.

    Parameters
    ----------
    conversion_factor : float
        Conversion factor of the catalyst, HT in over HT out [-].
    decontamination_factor : float
        Decontamination factor of the dryer for water, HTO in over HTO out [-].
    water_inflow : float
        Water carried into the dryer by the gas [mol/s].
    bed_capacity : float
        Water a dryer bed holds before it is swapped [mol].
    regeneration_time : float
        Time constant of the tritium release from the regenerating bed [s].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial tritium on the active bed [mol].

    Inputs
    ------
    inflow_ht
        Tritium entering as HT [mol/s].
    inflow_hto
        Tritium entering as HTO [mol/s].

    Outputs
    -------
    inventory
        Tritium held on both dryer beds [mol].
    outflow
        Tritium released by the regenerating bed, to WDS [mol/s].
    release_ht
        Tritium leaving as HT, to the stack [mol/s].
    release_hto
        Tritium leaving as HTO, to the stack [mol/s].
    loss
        Radioactive decay [mol/s].

    References
    ----------
    .. [1] Longhurst, G. R., Jalbert, R. A., and Rossmassler, R. L. (1989).
           "Atmospheric Detritiation System Performance". Fusion Technology,
           15(2P2B), 1331-1336. :doi:`10.13182/fst89-a39873`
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
        conversion_factor: float,
        decontamination_factor: float,
        water_inflow: float,
        bed_capacity: float,
        regeneration_time: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.conversion_factor = conversion_factor
        self.decontamination_factor = decontamination_factor
        self.water_inflow = water_inflow
        self.bed_capacity = bed_capacity
        self.regeneration_time = regeneration_time
        self.decay_constant = decay_constant

        # rhs of the bed balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            active, regenerating = x
            inflow_ht, inflow_hto = u
            lam = self.decay_constant
            hto = self._hto_to_dryer(inflow_ht, inflow_hto)
            captured = hto * (1 - 1 / self.decontamination_factor)
            return np.array(
                [
                    captured - lam * active,
                    -regenerating / self.regeneration_time - lam * regenerating,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            lam = self.decay_constant
            return np.diag([-lam, -1 / self.regeneration_time - lam])

        # output function: inventory, outflow, releases and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            active, regenerating = x
            inflow_ht, inflow_hto = u
            inventory = active + regenerating
            hto = self._hto_to_dryer(inflow_ht, inflow_hto)
            return np.array(
                [
                    inventory,
                    regenerating / self.regeneration_time,
                    inflow_ht / self.conversion_factor,
                    hto / self.decontamination_factor,
                    self.decay_constant * inventory,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value, 0.0]),
        )

        # swap the beds each time the active one is full of water,
        # without water inflow the active bed never fills
        def _act(t: float) -> None:
            active, regenerating = self.engine.get()
            self.engine.set(np.array([regenerating, active]))

        if water_inflow > 0:
            swap_period = bed_capacity / water_inflow
            self.events = [
                Schedule(t_start=swap_period, t_period=swap_period, func_act=_act)
            ]

    def _hto_to_dryer(self, inflow_ht: float, inflow_hto: float) -> float:
        """Tritium reaching the dryer as HTO, after the catalyst [mol/s]."""
        return inflow_hto + inflow_ht * (1 - 1 / self.conversion_factor)
