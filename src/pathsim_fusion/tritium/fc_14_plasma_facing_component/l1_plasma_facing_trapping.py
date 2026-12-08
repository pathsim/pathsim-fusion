#########################################################################################
##
##                            L1 Plasma Facing Trapping Block
##        (tritium/fc_14_plasma_facing_component/l1_plasma_facing_trapping.py)
##
##       Level 1 plasma facing component (FC-14), with the ports of the L0
##           PlasmaFacingComponent so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# CONSTANTS =============================================================================

K_BOLTZMANN = 8.617333262e-5  # Boltzmann constant [eV/K]

# BLOCKS ================================================================================


class PlasmaFacingTrapping(DynamicalSystem):
    """Plasma facing component with mobile tritium and tritium held in traps.

    The L0 residence time model with the wall inventory split into a mobile
    part :math:`I_m`, which leaves after the residence time :math:`\\tau`,
    and a trapped part :math:`I_{t,k}` per trap type, which does not move
    (Meschini et al., Nucl. Fusion 65, 036010 (2025), Eqs. 4-7):

    .. math::

        \\frac{dI_m}{dt} = \\sum_i u_i - (1 + \\varepsilon) \\frac{I_m}{\\tau}
        - \\lambda I_m - \\sum_k r_k

    .. math::

        \\frac{dI_{t,k}}{dt} = r_k - \\lambda I_{t,k}, \\qquad
        r_k = \\kappa_k I_m (n_k - I_{t,k}) - \\rho_k I_{t,k}

    with the capacity :math:`n_k` of each trap type and the trapping and
    detrapping rates

    .. math::

        \\kappa_k = \\kappa_{0,k} e^{-E_{\\kappa,k} / k_B T}, \\qquad
        \\rho_k = \\rho_{0,k} e^{-E_{\\rho,k} / k_B T}

    At steady state without decay the mobile inventory is that of L0,
    :math:`u \\tau / (1 + \\varepsilon)`, and each trap holds
    :math:`n_k \\kappa_k I_m / (\\kappa_k I_m + \\rho_k)`: traps add inventory
    and delay the response, but do not change the steady outflow. The trap
    parameters are lists with one entry per trap type; empty lists give the
    L0 model.

    Parameters
    ----------
    tau : float
        Residence time of the mobile tritium [s].
    loss_fraction : float
        Non-radioactive loss as a fraction of the outflow [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    temperature : float
        Wall temperature [K].
    trap_capacity : list[float]
        Tritium each trap type can hold when full [mol].
    trapping_prefactor : list[float]
        Pre-exponential factor of the trapping rate [1/mol/s].
    trapping_energy : list[float]
        Activation energy of trapping [eV].
    detrapping_prefactor : list[float]
        Pre-exponential factor of the detrapping rate [1/s].
    detrapping_energy : list[float]
        Activation energy of detrapping, the trap depth [eV].
    initial_value : float
        Initial mobile inventory; the traps start empty [mol].

    Inputs
    ------
    inflows (0, 1, ...) : any number of inflows, summed [mol/s]

    Outputs
    -------
    inventory (0) : mobile plus trapped tritium [mol]
    outflow (1) : flow leaving the component, ``mobile_inventory / tau`` [mol/s]
    loss (2) : non-radioactive loss plus decay [mol/s]
    mobile_inventory (3) : mobile tritium [mol]
    trapped_inventory (4) : tritium in all the traps [mol]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "mobile_inventory": 3,
        "trapped_inventory": 4,
    }

    def __init__(
        self,
        tau: float,
        loss_fraction: float,
        decay_constant: float,
        temperature: float,
        trap_capacity: list[float],
        trapping_prefactor: list[float],
        trapping_energy: list[float],
        detrapping_prefactor: list[float],
        detrapping_energy: list[float],
        initial_value: float,
    ):

        # store parameters
        self.tau = tau
        self.loss_fraction = loss_fraction
        self.decay_constant = decay_constant
        self.temperature = temperature
        self.trap_capacity = trap_capacity
        self.trapping_prefactor = trapping_prefactor
        self.trapping_energy = trapping_energy
        self.detrapping_prefactor = detrapping_prefactor
        self.detrapping_energy = detrapping_energy

        # state: mobile inventory, then one trapped inventory per trap type
        n_traps = len(trap_capacity)

        # rhs of the mobile and trapped inventories
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            mobile, trapped = x[0], x[1:]
            kappa, rho = self.trapping_rate, self.detrapping_rate
            capacity = np.asarray(self.trap_capacity, dtype=float)
            rate = kappa * mobile * (capacity - trapped) - rho * trapped
            removal = (1 + self.loss_fraction) / self.tau + self.decay_constant
            d_mobile = np.sum(u) - removal * mobile - np.sum(rate)
            d_trapped = rate - self.decay_constant * trapped
            return np.concatenate(([d_mobile], d_trapped))

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            mobile, trapped = x[0], x[1:]
            kappa, rho = self.trapping_rate, self.detrapping_rate
            capacity = np.asarray(self.trap_capacity, dtype=float)
            d_rate_d_mobile = kappa * (capacity - trapped)
            d_rate_d_trapped = -kappa * mobile - rho
            removal = (1 + self.loss_fraction) / self.tau + self.decay_constant
            jac = np.zeros((n_traps + 1, n_traps + 1))
            jac[0, 0] = -removal - np.sum(d_rate_d_mobile)
            jac[0, 1:] = -d_rate_d_trapped
            jac[1:, 0] = d_rate_d_mobile
            jac[1:, 1:] = np.diag(d_rate_d_trapped - self.decay_constant)
            return jac

        # output function: inventory, outflow, loss, mobile and trapped
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            mobile, trapped = x[0], np.sum(x[1:])
            inventory = mobile + trapped
            outflow = mobile / self.tau
            loss = self.loss_fraction * outflow + self.decay_constant * inventory
            return np.array([inventory, outflow, loss, mobile, trapped])

        initial = np.zeros(n_traps + 1)
        initial[0] = initial_value

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=initial,
        )

    @property
    def trapping_rate(self) -> np.ndarray:
        """Trapping rate constant of each trap type at the wall temperature [1/mol/s]."""
        energy = np.asarray(self.trapping_energy, dtype=float)
        return np.asarray(self.trapping_prefactor, dtype=float) * np.exp(
            -energy / (K_BOLTZMANN * self.temperature)
        )

    @property
    def detrapping_rate(self) -> np.ndarray:
        """Detrapping rate of each trap type at the wall temperature [1/s]."""
        energy = np.asarray(self.detrapping_energy, dtype=float)
        return np.asarray(self.detrapping_prefactor, dtype=float) * np.exp(
            -energy / (K_BOLTZMANN * self.temperature)
        )
