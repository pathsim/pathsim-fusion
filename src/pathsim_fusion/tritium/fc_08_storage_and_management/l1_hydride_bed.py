#########################################################################################
##
##                          L1 Metal Hydride Storage Bed Base
##           (tritium/fc_08_storage_and_management/l1_hydride_bed.py)
##
##        Shared equations of the level 1 hydride storage beds (FC-8). The beds
##          differ only in the equilibrium pressure of the hydride material.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# CONSTANTS =============================================================================

R_GAS = 8.314462618  # universal gas constant [J/(mol K)]
AVOGADRO = 6.02214076e23  # Avogadro constant [1/mol]
MEAN_BETA_ENERGY = 5.69e3 * 1.602176634e-19  # mean beta energy of tritium [J]

# BLOCKS ================================================================================


class _HydrideBed(DynamicalSystem):
    """Metal hydride storage bed with an energy balance and conductance-limited delivery.

    Private base class, see ``UraniumHydrideBed`` and
    ``ZirconiumCobaltHydrideBed``. A subclass sets the plateau of the
    equilibrium pressure, :math:`\\log_{10} p^* = B - A / T` with
    :math:`p^*` in Pa, and :math:`\\Delta H = A R \\ln 10`.

    The inventory is counted in mol of T2 molecules.
    """

    # plateau constants of the hydride, log10 p (Pa) = B - A / T
    plateau_slope: ClassVar[float]
    plateau_intercept: ClassVar[float]

    input_port_labels: ClassVar[dict[str, int]] = {
        "inflow": 0,
        "heater_power": 1,
        "p_down": 2,
        "deliver": 3,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "loss": 1,
        "outflow": 2,
        "temperature": 3,
        "p_eq": 4,
        "helium3": 5,
    }

    def __init__(
        self,
        conductance: float,
        plateau_end: float,
        heat_capacity: float,
        heat_transfer_coefficient: float,
        ambient_temperature: float,
        decay_constant: float,
        initial_value: float,
        initial_temperature: float,
    ):

        # store parameters
        self.conductance = conductance
        self.plateau_end = plateau_end
        self.heat_capacity = heat_capacity
        self.heat_transfer_coefficient = heat_transfer_coefficient
        self.ambient_temperature = ambient_temperature
        self.decay_constant = decay_constant

        # heat of desorption [J/mol T2] and decay heat [W/mol T2]
        self.desorption_enthalpy = self.plateau_slope * R_GAS * np.log(10)
        self.decay_heat = 2 * decay_constant * AVOGADRO * MEAN_BETA_ENERGY

        # rhs: solid tritium, bed temperature, helium-3
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n, T, _ = x
            inflow, heater_power, _, _ = u
            outflow = self._outflow(x, u)
            heat = (
                heater_power
                - self.desorption_enthalpy * (outflow - inflow)
                + self.decay_heat * n
                - self.heat_transfer_coefficient * (T - self.ambient_temperature)
            )
            return np.array(
                [
                    inflow - outflow - self.decay_constant * n,
                    heat / self.heat_capacity,
                    2 * self.decay_constant * n,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            df_dn, df_dT = self._outflow_gradient(x, u)
            dH = self.desorption_enthalpy
            C = self.heat_capacity
            lam = self.decay_constant
            return np.array(
                [
                    [-df_dn - lam, -df_dT, 0.0],
                    [
                        (self.decay_heat - dH * df_dn) / C,
                        (-dH * df_dT - self.heat_transfer_coefficient) / C,
                        0.0,
                    ],
                    [2 * lam, 0.0, 0.0],
                ]
            )

        # output function
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n, T, helium3 = x
            return np.array(
                [
                    n,
                    self.decay_constant * n,
                    self._outflow(x, u),
                    T,
                    self.bed_pressure(n, T),
                    helium3,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value, initial_temperature, 0.0]),
        )

    def __len__(self) -> int:
        """The delivered flow depends on ``p_down`` and ``deliver``: passthrough."""
        return 1

    def plateau_pressure(self, T: float) -> float:
        """Plateau pressure of the hydride at the temperature ``T`` [Pa]."""
        return 10 ** (self.plateau_intercept - self.plateau_slope / T)

    def bed_pressure(self, n: float, T: float) -> float:
        """Equilibrium pressure over the bed, falling below the plateau end [Pa]."""
        return self.plateau_pressure(T) * np.clip(n / self.plateau_end, 0.0, 1.0)

    def _outflow(self, x: np.ndarray, u: np.ndarray) -> float:
        """Flow delivered through the outlet [mol/s]."""
        n, T, _ = x
        _, _, p_down, deliver = u
        drive = self.bed_pressure(n, T) - p_down
        return deliver * self.conductance * max(drive, 0.0)

    def _outflow_gradient(self, x: np.ndarray, u: np.ndarray) -> tuple[float, float]:
        """Derivatives of the delivered flow wrt inventory and temperature."""
        n, T, _ = x
        _, _, p_down, deliver = u
        if self.bed_pressure(n, T) <= p_down:
            return 0.0, 0.0
        p_plateau = self.plateau_pressure(T)
        fraction = np.clip(n / self.plateau_end, 0.0, 1.0)
        on_slope = 0.0 < n < self.plateau_end
        gain = deliver * self.conductance
        df_dn = gain * p_plateau / self.plateau_end if on_slope else 0.0
        df_dT = gain * fraction * p_plateau * self.plateau_slope * np.log(10) / T**2
        return df_dn, df_dT
