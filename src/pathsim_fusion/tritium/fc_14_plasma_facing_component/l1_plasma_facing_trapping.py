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

from ...constants import BOLTZMANN_EV

# BLOCKS ================================================================================


class PlasmaFacingTrapping(DynamicalSystem):
    """Plasma facing component with mobile tritium and tritium held in traps.

    The L0 residence time model with the wall inventory split into a mobile
    part :math:`I_m`, which leaves after the residence time :math:`\\tau`,
    and a trapped part :math:`I_{t,k}` per trap type, which does not move
    (Eqs. 4 to 7 of [1]_, with one trap balance per trap type as in Eqs. 12
    and 13 of [1]_):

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

    The trap capacity is in mol here, so :math:`n_k` is the trap density
    :math:`n_{i,t}` of [1]_ divided by its factor :math:`\\alpha`, and
    :math:`\\kappa_k = \\alpha k`. The source of tritium implanted directly
    into the traps (:math:`S_{i,t}` of Eq. 5 of [1]_) and the creation and
    annealing of traps by irradiation (Eq. 14 of [1]_) are not included; all
    inflows enter the mobile inventory.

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
    inflows
        Any number of inflows, summed [mol/s].

    Outputs
    -------
    inventory
        Mobile plus trapped tritium [mol].
    outflow
        Flow leaving the component, ``mobile_inventory / tau`` [mol/s].
    loss
        Non-radioactive loss plus decay [mol/s].
    mobile_inventory
        Mobile tritium [mol].
    trapped_inventory
        Tritium in all the traps [mol].

    References
    ----------
    .. [1] Meschini, S., et al. (2025). "Impact of trapping on tritium
           self-sufficiency and tritium inventories in fusion power plant fuel
           cycles". Nuclear Fusion, 65(3), 036010.
           :doi:`10.1088/1741-4326/adacfa`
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
            inflows = u
            kappa, rho = self.trapping_rate, self.detrapping_rate
            capacity = np.asarray(self.trap_capacity, dtype=float)
            rate = kappa * mobile * (capacity - trapped) - rho * trapped
            removal = (1 + self.loss_fraction) / self.tau + self.decay_constant
            d_mobile = np.sum(inflows) - removal * mobile - np.sum(rate)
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
            -energy / (BOLTZMANN_EV * self.temperature)
        )

    @property
    def detrapping_rate(self) -> np.ndarray:
        """Detrapping rate of each trap type at the wall temperature [1/s]."""
        energy = np.asarray(self.detrapping_energy, dtype=float)
        return np.asarray(self.detrapping_prefactor, dtype=float) * np.exp(
            -energy / (BOLTZMANN_EV * self.temperature)
        )
