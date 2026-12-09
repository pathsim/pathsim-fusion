#########################################################################################
##
##                            L1 Core Particle Balance Block
##                 (tritium/fc_01_plasma/l1_core_particle_balance.py)
##
##          Level 1 plasma (FC-1): particle balance of the core plasma per species,
##               with the D-T burn from the Bosch-Hale reactivity.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import AVOGADRO, DT_FUSION_ENERGY

# CONSTANTS =============================================================================

# Bosch and Hale, Nucl. Fusion 32, 611 (1992), Table IV, T(d,n)4He
BH_GAMOW = 34.3827  # Gamow constant B_G [keV^0.5]
BH_MASS = 1124656.0  # reduced mass m_r c^2 [keV]
BH_C = (
    1.17302e-9,
    1.51361e-2,
    7.51886e-2,
    4.60643e-3,
    1.35000e-2,
    -1.06750e-4,
    1.36600e-5,
)

# BLOCKS ================================================================================


class CoreParticleBalance(DynamicalSystem):
    """Core particle balance: fuel, helium ash and impurities in the burning plasma.

    The core plasma of volume :math:`V_p` holds :math:`N_i` atoms of each
    species :math:`i \\in (H, D, T, He, Z)` [mol]. The fuel that reaches the
    core enters as :math:`u_i`, each species leaves towards the divertor
    after its effective confinement time :math:`\\tau_i` (recycling
    included), and the D-T burn turns one D and one T atom into one He atom:

    .. math::

        \\frac{dN_i}{dt} = u_i + \\nu_i R - \\frac{N_i}{\\tau_i}, \\qquad
        R = \\frac{N_A \\langle \\sigma v \\rangle}{V_p} N_D N_T

    with :math:`\\nu_D = \\nu_T = -1`, :math:`\\nu_{He} = +1`. The burn term
    is :math:`n_D n_T \\langle \\sigma v \\rangle V_p` (Whyte et al. 2023,
    Eq. 20) with the D-T reactivity of Bosch and Hale (Nucl. Fusion 32, 611
    (1992)) at the ion temperature :math:`T_i`, valid for 0.2 to 100 keV.
    H, D and T share the particle confinement time; helium ash has its own
    :math:`\\tau_{He}^*` (Reiter et al. 1990) and impurities a third one.
    The fuel balance is own construction. Its exhaust flows carry the burn
    into the chamber gas, ChamberPumpingVolume (FC-3).

    The fusion power is :math:`P_{fus} = R N_A E_{DT}` with
    :math:`E_{DT} = 17.589` MeV (AME2020), and the ash dilution is
    :math:`f_{dil} = n_{He} / n_e` (Meschini et al. 2023, Eq. 7), with
    :math:`n_e = n_H + n_D + n_T + 2 n_{He} + Z n_Z`.

    Parameters
    ----------
    plasma_volume : float
        Volume of the core plasma [m3].
    ion_temperature : float
        Ion temperature of the core plasma [keV].
    particle_confinement_time : float
        Effective confinement time of H, D and T, recycling included [s].
    helium_confinement_time : float
        Effective confinement time of the helium ash [s].
    impurity_confinement_time : float
        Effective confinement time of the impurities [s].
    impurity_charge : float
        Charge number of the impurity ions [-].
    initial_value : list[float]
        Initial content of H, D, T, He and Z in the core [mol].

    Inputs
    ------
    n_H_in
        Protium reaching the core [mol/s].
    n_D_in
        Deuterium reaching the core [mol/s].
    n_T_in
        Tritium reaching the core [mol/s].
    n_He_in
        Helium reaching the core [mol/s].
    n_Z_in
        Impurities reaching the core [mol/s].

    Outputs
    -------
    n_H_out
        Protium leaving the core [mol/s].
    n_D_out
        Deuterium leaving the core [mol/s].
    n_T_out
        Tritium leaving the core [mol/s].
    n_He_out
        Helium leaving the core [mol/s].
    n_Z_out
        Impurities leaving the core [mol/s].
    burn_rate
        Fusion reactions per second [mol/s].
    p_fus
        Fusion power [W].
    f_dil
        Helium ash dilution, n_He / n_e [-].
    inventory
        Tritium in the core plasma [mol].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_out": 0,
        "n_D_out": 1,
        "n_T_out": 2,
        "n_He_out": 3,
        "n_Z_out": 4,
        "burn_rate": 5,
        "p_fus": 6,
        "f_dil": 7,
        "inventory": 8,
    }

    def __init__(
        self,
        plasma_volume: float,
        ion_temperature: float,
        particle_confinement_time: float,
        helium_confinement_time: float,
        impurity_confinement_time: float,
        impurity_charge: float,
        initial_value: list[float],
    ):

        # store parameters
        self.plasma_volume = plasma_volume
        self.ion_temperature = ion_temperature
        self.particle_confinement_time = particle_confinement_time
        self.helium_confinement_time = helium_confinement_time
        self.impurity_confinement_time = impurity_confinement_time
        self.impurity_charge = impurity_charge

        # atoms gained per reaction: -1 D, -1 T, +1 He
        self.stoichiometry = np.array([0.0, -1.0, -1.0, 1.0, 0.0])

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            content, inflows = x, u
            burn = self._burn(content)
            return (
                inflows + self.stoichiometry * burn - content / self.confinement_times
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            _, n_D, n_T, _, _ = x
            k = self.burn_coefficient
            burn_gradient = np.array([0.0, k * n_T, k * n_D, 0.0, 0.0])
            jac = np.outer(self.stoichiometry, burn_gradient)
            return jac - np.diag(1 / self.confinement_times)

        # output function: exhaust, burn, power, dilution and tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            content = x
            n_H, n_D, n_T, n_He, n_Z = content
            burn = self._burn(content)
            electrons = n_H + n_D + n_T + 2 * n_He + self.impurity_charge * n_Z
            dilution = n_He / electrons if electrons > 0 else 0.0
            power = burn * AVOGADRO * DT_FUSION_ENERGY
            return np.concatenate(
                (content / self.confinement_times, [burn, power, dilution, n_T])
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array(initial_value, dtype=float),
        )

    @property
    def confinement_times(self) -> np.ndarray:
        """Effective confinement time of H, D, T, He and Z [s]."""
        tau_p = self.particle_confinement_time
        return np.array(
            [
                tau_p,
                tau_p,
                tau_p,
                self.helium_confinement_time,
                self.impurity_confinement_time,
            ]
        )

    @property
    def reactivity(self) -> float:
        """D-T reactivity at the ion temperature, Bosch-Hale fit [m3/s]."""
        T = self.ion_temperature
        c1, c2, c3, c4, c5, c6, c7 = BH_C
        theta = T / (
            1 - T * (c2 + T * (c4 + T * c6)) / (1 + T * (c3 + T * (c5 + T * c7)))
        )
        xi = (BH_GAMOW**2 / (4 * theta)) ** (1 / 3)
        sigma_v = c1 * theta * np.sqrt(xi / (BH_MASS * T**3)) * np.exp(-3 * xi)
        return float(sigma_v) * 1e-6

    @property
    def burn_coefficient(self) -> float:
        """Burn rate per D and T content, ``N_A <sigma v> / V_p`` [1/mol/s]."""
        return AVOGADRO * self.reactivity / self.plasma_volume

    def _burn(self, content: np.ndarray) -> float:
        """Fusion reaction rate for the core content of H, D, T, He and Z [mol/s]."""
        _, n_D, n_T, _, _ = content
        return self.burn_coefficient * n_D * n_T
