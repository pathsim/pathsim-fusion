#########################################################################################
##
##                              L1 Torus Gas Volume Block
##                   (tritium/fc_01_plasma/l1_torus_gas_volume.py)
##
##          Level 1 plasma chamber (FC-1): the gas in the torus, per species, with
##            the burn as an input and the pumped exhaust as the outflow.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# CONSTANTS =============================================================================

GAS_CONSTANT = 8.314462618  # molar gas constant [J/mol/K]

SPECIES = ("H", "D", "T", "He", "Z")

# BLOCKS ================================================================================


class TorusGasVolume(DynamicalSystem):
    """Torus gas volume: the molar content of each species in the vacuum vessel.

    The gas in the torus is one well-mixed volume :math:`V` at the divertor
    temperature :math:`T_{div}`, pumped with the effective speed
    :math:`S_{eff}`. The state is the content :math:`N_i` of each species
    :math:`i \\in (H, D, T, He, Z)`, counted as atoms [mol]. The burn takes
    one D and one T atom per reaction and makes one He atom:

    .. math::

        \\frac{dN_i}{dt} = u_i + \\nu_i \\, \\phi \\, R - \\frac{S_{eff}}{V} N_i

    with the fuel inflows :math:`u_i`, the burn rate :math:`R` [mol/s],
    :math:`\\nu_D = \\nu_T = -1`, :math:`\\nu_{He} = +1` and zero otherwise.
    The pressure is the ideal-gas law and each species is pumped by its mole
    fraction (Schwenzer 2024 Sec. 5.2.2):

    .. math::

        p_{div} = \\frac{R_g T_{div}}{V} \\sum_i N_i, \\qquad
        \\dot n_{i,out} = \\frac{S_{eff} \\, p_{div}}{R_g T_{div}}
        \\frac{N_i}{\\sum_j N_j} = \\frac{S_{eff}}{V} N_i

    An imposed burn rate can drive :math:`N_D` or :math:`N_T` below zero when
    the fuelling stops. The factor
    :math:`\\phi = \\min(1, \\min(N_D, N_T) / N_{floor})` (own construction)
    ramps the burn down linearly once the scarcer fuel species falls below
    ``burn_floor``. Above it the burn is exactly the input.

    Parameters
    ----------
    volume : float
        Gas volume of the torus [m3].
    temperature : float
        Gas temperature at the divertor [K].
    pumping_speed : float
        Effective pumping speed of the torus exhaust [m3/s].
    burn_floor : float
        Fuel content below which the burn is ramped down to zero [mol].
    initial_value : list[float]
        Initial content of H, D, T, He and Z [mol].

    Inputs
    ------
    n_H_in (0) : protium fuelled [mol/s]
    n_D_in (1) : deuterium fuelled [mol/s]
    n_T_in (2) : tritium fuelled [mol/s]
    n_He_in (3) : helium fed in [mol/s]
    n_Z_in (4) : impurities fed in [mol/s]
    burn_rate (5) : fusion reactions per second [mol/s]

    Outputs
    -------
    n_H_out (0) : protium pumped out [mol/s]
    n_D_out (1) : deuterium pumped out [mol/s]
    n_T_out (2) : tritium pumped out [mol/s]
    n_He_out (3) : helium pumped out [mol/s]
    n_Z_out (4) : impurities pumped out [mol/s]
    p_div (5) : gas pressure at the divertor [Pa]
    inventory (6) : tritium in the torus gas [mol]
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
        "burn_rate": 5,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_out": 0,
        "n_D_out": 1,
        "n_T_out": 2,
        "n_He_out": 3,
        "n_Z_out": 4,
        "p_div": 5,
        "inventory": 6,
    }

    def __init__(
        self,
        volume: float,
        temperature: float,
        pumping_speed: float,
        burn_floor: float,
        initial_value: list[float],
    ):

        # store parameters
        self.volume = volume
        self.temperature = temperature
        self.pumping_speed = pumping_speed
        self.burn_floor = burn_floor

        # atoms gained per reaction: -1 D, -1 T, +1 He
        self.stoichiometry = np.array([0.0, -1.0, -1.0, 1.0, 0.0])

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            burn = u[5] * self._burn_factor(x)
            return u[:5] + self.stoichiometry * burn - self.pump_rate * x

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            jac = -self.pump_rate * np.eye(5)
            jac += np.outer(self.stoichiometry, u[5] * self._burn_factor_gradient(x))
            return jac

        # output function: pumped flows, pressure and tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            pressure = GAS_CONSTANT * self.temperature / self.volume * np.sum(x)
            return np.concatenate((self.pump_rate * x, [pressure, x[2]]))

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array(initial_value, dtype=float),
        )

    @property
    def pump_rate(self) -> float:
        """Inverse gas residence time, ``pumping_speed / volume`` [1/s]."""
        return self.pumping_speed / self.volume

    def _burn_factor(self, x: np.ndarray) -> float:
        """Share of the imposed burn the fuel content can supply [-]."""
        return float(np.clip(min(x[1], x[2]) / self.burn_floor, 0.0, 1.0))

    def _burn_factor_gradient(self, x: np.ndarray) -> np.ndarray:
        """Gradient of the burn factor with respect to the state [1/mol]."""
        gradient = np.zeros(5)
        scarce = 1 if x[1] < x[2] else 2
        if 0.0 < x[scarce] < self.burn_floor:
            gradient[scarce] = 1 / self.burn_floor
        return gradient
