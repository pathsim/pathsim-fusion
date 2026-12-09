#########################################################################################
##
##                        L1 Bypass Coolant Purification Block
##     (tritium/fc_12_coolant_purification/l1_bypass_coolant_purification.py)
##
##        Level 1 coolant purification (FC-12), with the ports of the L0
##              CoolantPurification so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class BypassCoolantPurification(DynamicalSystem):
    """Coolant purification on a bypass: a fraction of the coolant flow is cleaned.

    The tritium that permeates into the primary coolant is held in the
    coolant inventory :math:`I = m_c C`. A fraction :math:`\\alpha` of the
    coolant mass flow :math:`W` goes through the purification system, which
    removes a fraction :math:`\\eta` of the tritium it sees. With the loop
    concentration :math:`C` taken as the mean of the blanket inlet and outlet
    (Eq. 3.5 of [1]_), the removal rate is Eq. 3.6 of [1]_:

    .. math::

        \\Phi = W \\frac{2 \\alpha \\eta}{2 - \\alpha \\eta} C

    with :math:`C = I / m_c`, which is the L0 residence time model with the
    removal rate :math:`k_{rem} = 2 \\alpha \\eta W / ((2 - \\alpha \\eta) m_c)`.
    With a leak of the coolant, :math:`k_{leak} m_c C` as Eq. 3.25 of [1]_,
    and decay, which [1]_ neglects:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - k_{rem} I - (k_{leak} + \\lambda) I

    The on-line strategy of Sec. 3 of [2]_ is characterised by the same two
    parameters, the bypass fraction and the efficiency, and is sized from the
    steady tritium balance for a target concentration. Here, without leak and
    decay, that balance is
    :math:`\\sum_i u_i = 2 \\alpha \\eta W C / (2 - \\alpha \\eta)`. The partial
    pressure of the tritium (as HT) in the coolant follows from Dalton's law,
    :math:`p_{HT} = p_c I M_c / m_c` (Eq. 3.20 of [1]_). It drives the
    permeation in the steam generator.

    Parameters
    ----------
    coolant_mass : float
        Mass of coolant in the primary loop [kg].
    coolant_flow : float
        Mass flow of coolant in the primary loop [kg/s].
    bypass_fraction : float
        Fraction of the coolant flow sent to the purification system [-].
    efficiency : float
        Fraction of the tritium removed in one pass through the purification
        system [-].
    leak_rate : float
        Fraction of the coolant inventory leaking out per second [1/s].
    coolant_pressure : float
        Pressure of the coolant [Pa].
    coolant_molar_mass : float
        Molar mass of the coolant [kg/mol].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflows
        Tritium entering the coolant, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the coolant [mol].
    outflow
        Tritium recovered by the purification system [mol/s].
    loss
        Tritium leaked plus decayed [mol/s].
    partial_pressure
        Partial pressure of HT in the coolant [Pa].

    References
    ----------
    .. [1] Franza, F. (2013). "Tritium transport analysis in HCPB DEMO blanket
           with the FUS-TPC code". KIT Scientific Reports 7642, KIT Scientific
           Publishing. :doi:`10.5445/KSP/1000034375`
    .. [2] Narcisi, V., et al. (2023). "Analysis of coolant purification
           strategies for tritium control in DEMO water primary coolant".
           Energies, 16(2), 617. :doi:`10.3390/en16020617`
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "partial_pressure": 3,
    }

    def __init__(
        self,
        coolant_mass: float,
        coolant_flow: float,
        bypass_fraction: float,
        efficiency: float,
        leak_rate: float,
        coolant_pressure: float,
        coolant_molar_mass: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.coolant_mass = coolant_mass
        self.coolant_flow = coolant_flow
        self.bypass_fraction = bypass_fraction
        self.efficiency = efficiency
        self.leak_rate = leak_rate
        self.coolant_pressure = coolant_pressure
        self.coolant_molar_mass = coolant_molar_mass
        self.decay_constant = decay_constant

        # rhs of the inventory ode
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,), inflows = x, u
            rate = self.removal_rate + self.leak_rate + self.decay_constant
            return np.array([np.sum(inflows) - rate * inventory])

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            rate = self.removal_rate + self.leak_rate + self.decay_constant
            return np.array([[-rate]])

        # output function: inventory, outflow, loss and partial pressure
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            outflow = self.removal_rate * inventory
            loss = (self.leak_rate + self.decay_constant) * inventory
            moles_coolant = self.coolant_mass / self.coolant_molar_mass
            pressure = self.coolant_pressure * inventory / moles_coolant
            return np.array([inventory, outflow, loss, pressure])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def removal_rate(self) -> float:
        """Rate at which the purification removes the tritium in the coolant [1/s]."""
        alpha_eta = self.bypass_fraction * self.efficiency
        return 2 * alpha_eta * self.coolant_flow / ((2 - alpha_eta) * self.coolant_mass)
