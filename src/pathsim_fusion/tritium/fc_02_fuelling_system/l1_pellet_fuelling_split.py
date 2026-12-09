#########################################################################################
##
##                             L1 Pellet Fuelling Split Block
##          (tritium/fc_02_fuelling_system/l1_pellet_fuelling_split.py)
##
##        Level 1 fuelling system (FC-2), with the ports of the L0 FuellingSystem
##       first so that it can replace it in a fuel cycle, plus the two loss routes.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class PelletFuellingSplit(DynamicalSystem):
    """Pellet fuelling: a freezing delay, then a split between plasma, vessel and pumps.

    Tritium fed to the pellet injectors is frozen into pellets, which takes
    the freezing time :math:`t_f`. Of the pellets that leave, a fraction
    :math:`\\eta_f` (the fuelling efficiency) enters the plasma. Of the rest,
    the fuel line pumps recover a fraction :math:`f_p` back to the matter
    injection system, and the remainder enters the vacuum vessel as gas
    (flows 1 to 4 of [1]_). The table numbers below are those of the
    preprint [2]_, the accessible version of [1]_.

    Coleman et al. use a pure time delay (Table 1 of [2]_). A delay is not an
    ODE, so here it is approximated by a chain of :math:`N` well-mixed tanks,
    each with the residence time :math:`t_f / N`, which is own construction.
    The state is the tritium :math:`I_k` in each tank:

    .. math::

        \\frac{dI_k}{dt} = \\frac{N}{t_f} (I_{k-1} - I_k) - \\lambda I_k

    with the inflow :math:`N I_0 / t_f = \\sum_i u_i`. The chain has the mean
    delay :math:`t_f` for any :math:`N` and tends to the pure delay as
    :math:`N` grows. With :math:`m_1 = N I_N / t_f` the flow that leaves the
    chain, the outputs are

    .. math::

        \\dot m_{\\mathrm{plasma}} = \\eta_f m_1, \\qquad
        \\dot m_{\\mathrm{recovered}} = f_p (1 - \\eta_f) m_1, \\qquad
        \\dot m_{\\mathrm{vessel}} = (1 - f_p) (1 - \\eta_f) m_1

    The fuelling efficiency here is that of the pellet line, the fraction of
    the pellets leaving the injector that enters the plasma, with the losses
    in the fuel line included. The fuelling efficiency of Abdou et al.
    (Eq. 3.4 of [3]_) is the fraction of the tritium injected into the
    vacuum chamber that enters and penetrates the plasma and excludes the
    losses in the pellet guide tubes (Sec. 7.2 of [3]_). The tritium burn
    efficiency of Meschini et al. [4]_ contains the plasma-side fuelling
    efficiency; neither of the two must be applied on top of this block.

    Parameters
    ----------
    freeze_time : float
        Freezing time of the pellets, the mean delay of the line [s].
        Value of [2]_: 0.5 h (Table 2).
    n_tanks : int
        Number of tanks in the chain that approximates the delay [-].
    fuelling_efficiency : float
        Fraction of the pellets that enters the plasma [-]. Value of
        [2]_: 0.7 (Table 2).
    pump_efficiency : float
        Fraction of the lost pellets recovered by the fuel line pumps [-].
        Value of [2]_: 0.6 (Table 2).
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory, spread evenly over the tanks [mol].

    Inputs
    ------
    inflows
        Tritium fed to the pellet injectors, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the line [mol].
    outflow
        Tritium in the pellets that enter the plasma [mol/s].
    loss
        Radioactive decay [mol/s].
    vessel_gas
        Lost pellets that enter the vacuum vessel as gas [mol/s].
    recovered
        Lost pellets recovered by the fuel line pumps [mol/s].

    References
    ----------
    .. [1] Coleman, M., Hoerstensmeyer, Y., and Cismondi, F. (2019). "DEMO
           tritium fuel cycle: performance, parameter explorations, and
           design space constraints". Fusion Engineering and Design, 141,
           79-90. :doi:`10.1016/j.fusengdes.2019.01.150`
    .. [2] Coleman, M., et al. (2018). "DEMO tritium fuel cycle model and
           plant high level requirements". Preprint WPPMI-PR(18) 21168,
           EUROfusion. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPPMIPR18_21168_submitted.pdf
    .. [3] Abdou, M., et al. (2021). "Physics and technology considerations
           for the deuterium-tritium fuel cycle and conditions for tritium
           fuel self sufficiency". Nuclear Fusion, 61(1), 013001.
           :doi:`10.1088/1741-4326/abbf35`
    .. [4] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "vessel_gas": 3,
        "recovered": 4,
    }

    def __init__(
        self,
        freeze_time: float,
        n_tanks: int,
        fuelling_efficiency: float,
        pump_efficiency: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.freeze_time = freeze_time
        self.n_tanks = n_tanks
        self.fuelling_efficiency = fuelling_efficiency
        self.pump_efficiency = pump_efficiency
        self.decay_constant = decay_constant

        # rhs of the tank balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            tanks, inflows = x, u
            rate = self.n_tanks / self.freeze_time
            upstream = np.concatenate(([np.sum(inflows) / rate], tanks[:-1]))
            return rate * (upstream - tanks) - self.decay_constant * tanks

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            rate = self.n_tanks / self.freeze_time
            diagonal = np.full(self.n_tanks, -rate - self.decay_constant)
            return np.diag(diagonal) + np.diag(np.full(self.n_tanks - 1, rate), k=-1)

        # output function: inventory, outflow, loss, vessel gas and recovered
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            tanks = x
            inventory = np.sum(tanks)
            released = self.n_tanks / self.freeze_time * tanks[-1]
            lost = (1 - self.fuelling_efficiency) * released
            return np.array(
                [
                    inventory,
                    self.fuelling_efficiency * released,
                    self.decay_constant * inventory,
                    (1 - self.pump_efficiency) * lost,
                    self.pump_efficiency * lost,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_tanks, initial_value / self.n_tanks),
        )
