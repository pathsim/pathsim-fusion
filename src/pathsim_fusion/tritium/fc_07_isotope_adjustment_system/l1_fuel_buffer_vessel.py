#########################################################################################
##
##                              L1 Fuel Buffer Vessel Block
##        (tritium/fc_07_isotope_adjustment_system/l1_fuel_buffer_vessel.py)
##
##       Level 1 isotope adjustment technology (FC-7): a fuel buffer vessel with an
##            on-off pressure controller and isotope-ratio control of the make-up.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import ZeroCrossingDown, ZeroCrossingUp

# CONSTANTS =============================================================================

GAS_CONSTANT = 8.314462618  # molar gas constant [J/mol/K]

SPECIES = ("H", "D", "T", "He", "Z")

# BLOCKS ================================================================================


class FuelBufferVessel(DynamicalSystem):
    """Fuel buffer vessel: blends recycled fuel and holds its pressure and D/T ratio.

    The vessel holds a well-mixed gas. The states are the amounts of each
    species :math:`N_i` (atoms of H, D and T, and He and impurities Z)
    [mol]. The fuel drawn by the fuelling, the demand :math:`F_d`, leaves
    with the vessel composition :math:`x_i = N_i / \\sum_j N_j`:

    .. math::

        \\frac{dN_i}{dt} = u_i - (F_d + d \\, F_{dis}) x_i
        + m \\, F_{mk} \\, (\\delta_{iD} (1 - f_T) + \\delta_{iT} f_T)
        - \\lambda N_T (\\delta_{iT} - \\delta_{iHe})

    The pressure is :math:`p = n R T / V`, with
    :math:`n = (N_H + N_D + N_T) / 2 + N_{He} + N_Z` molecules. An on-off
    controller with hysteresis holds it in a band (Schwenzer 2024,
    Sec. 5.2.1): make-up (:math:`m = 1`) starts when :math:`p` falls to
    :math:`p_{low}` and stops when it rises to :math:`p_{high}`; discharge
    (:math:`d = 1`) starts when :math:`p` rises to :math:`p_{max}` and stops
    when it falls back to :math:`p_{high}`. The switches are zero-crossing
    events inside the block.

    The make-up is D and T only. Its tritium fraction :math:`f_T` steers
    the vessel back to the isotope ratio set-point :math:`r^* = N_T / N_D`
    (own construction):

    .. math::

        f_T = \\mathrm{clip}\\left( \\phi^* + k (\\phi^* - \\phi), 0, 1 \\right),
        \\qquad \\phi = \\frac{N_T}{N_D + N_T}, \\qquad
        \\phi^* = \\frac{r^*}{1 + r^*}

    Tritium that decays becomes helium-3 and stays in the vessel.

    Parameters
    ----------
    volume : float
        Vessel volume [m3].
    temperature : float
        Gas temperature [K].
    pressure_low : float
        Pressure at which the make-up starts [Pa].
    pressure_high : float
        Pressure at which the make-up stops, and the discharge stops [Pa].
    pressure_max : float
        Pressure at which the discharge starts [Pa].
    makeup_flow : float
        Make-up flow of D and T atoms while the make-up is on [mol/s].
    discharge_flow : float
        Discharge flow of atoms while the discharge is on [mol/s].
    isotope_ratio_setpoint : float
        Set-point of the T/D atom ratio [-].
    ratio_gain : float
        Gain of the isotope ratio control of the make-up [-].
    decay_constant : float
        Tritium decay constant [1/s].
    initial_value : list
        Initial amount of each species, H, D, T, He, Z [mol].

    Inputs
    ------
    n_H_in (0) : protium atoms entering [mol/s]
    n_D_in (1) : deuterium atoms entering [mol/s]
    n_T_in (2) : tritium atoms entering [mol/s]
    n_He_in (3) : helium entering [mol/s]
    n_Z_in (4) : impurities entering [mol/s]
    demand (5) : total flow of atoms drawn as fuel [mol/s]

    Outputs
    -------
    n_H_out (0) : protium in the fuel drawn [mol/s]
    n_D_out (1) : deuterium in the fuel drawn [mol/s]
    n_T_out (2) : tritium in the fuel drawn [mol/s]
    n_He_out (3) : helium in the fuel drawn [mol/s]
    n_Z_out (4) : impurities in the fuel drawn [mol/s]
    makeup_D (5) : deuterium drawn from storage [mol/s]
    makeup_T (6) : tritium drawn from storage [mol/s]
    discharge_H (7) : protium discharged [mol/s]
    discharge_D (8) : deuterium discharged [mol/s]
    discharge_T (9) : tritium discharged [mol/s]
    discharge_He (10) : helium discharged [mol/s]
    discharge_Z (11) : impurities discharged [mol/s]
    pressure (12) : vessel pressure [Pa]
    isotope_ratio (13) : T/D atom ratio in the vessel [-]
    inventory (14) : tritium in the vessel [mol]
    loss (15) : tritium lost to decay [mol/s]
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
        "demand": 5,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_out": 0,
        "n_D_out": 1,
        "n_T_out": 2,
        "n_He_out": 3,
        "n_Z_out": 4,
        "makeup_D": 5,
        "makeup_T": 6,
        "discharge_H": 7,
        "discharge_D": 8,
        "discharge_T": 9,
        "discharge_He": 10,
        "discharge_Z": 11,
        "pressure": 12,
        "isotope_ratio": 13,
        "inventory": 14,
        "loss": 15,
    }

    def __init__(
        self,
        volume: float,
        temperature: float,
        pressure_low: float,
        pressure_high: float,
        pressure_max: float,
        makeup_flow: float,
        discharge_flow: float,
        isotope_ratio_setpoint: float,
        ratio_gain: float,
        decay_constant: float,
        initial_value: list,
    ):

        # store parameters
        self.volume = volume
        self.temperature = temperature
        self.pressure_low = pressure_low
        self.pressure_high = pressure_high
        self.pressure_max = pressure_max
        self.makeup_flow = makeup_flow
        self.discharge_flow = discharge_flow
        self.isotope_ratio_setpoint = isotope_ratio_setpoint
        self.ratio_gain = ratio_gain
        self.decay_constant = decay_constant

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            fractions = self._fractions(x)
            draw = u[5] + self.discharging * self.discharge_flow
            makeup = self._makeup(x)
            decay = self.decay_constant * x[2]
            dx = u[:5] - draw * fractions
            dx[1] += makeup[0]
            dx[2] += makeup[1] - decay
            dx[3] += decay
            return dx

        # output function: fuel, make-up, discharge, pressure, ratio, inventory, loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            fractions = self._fractions(x)
            fuel = u[5] * fractions
            discharge = self.discharging * self.discharge_flow * fractions
            ratio = x[2] / x[1] if x[1] > 0 else 0.0
            return np.concatenate(
                (
                    fuel,
                    self._makeup(x),
                    discharge,
                    [self._pressure(x), ratio, x[2], self.decay_constant * x[2]],
                )
            )

        super().__init__(
            func_dyn=_fn_d,
            func_alg=_fn_a,
            initial_value=np.array(initial_value, dtype=float),
        )

        # controller modes, set from the initial pressure
        self._set_initial_modes()

        # pressure of the current state, for the event functions
        def _p(t: float) -> float:
            x = self.engine.state if self.engine else self.initial_value
            return self._pressure(x)

        def _set_makeup(value: float):
            def _act(t: float) -> None:
                self.makeup_on = value

            return _act

        def _set_discharge(value: float):
            def _act(t: float) -> None:
                self.discharging = value

            return _act

        # on-off controller with hysteresis
        self.events = [
            ZeroCrossingDown(
                func_evt=lambda t: _p(t) - self.pressure_low,
                func_act=_set_makeup(1.0),
            ),
            ZeroCrossingUp(
                func_evt=lambda t: _p(t) - self.pressure_high,
                func_act=_set_makeup(0.0),
            ),
            ZeroCrossingUp(
                func_evt=lambda t: _p(t) - self.pressure_max,
                func_act=_set_discharge(1.0),
            ),
            ZeroCrossingDown(
                func_evt=lambda t: _p(t) - self.pressure_high,
                func_act=_set_discharge(0.0),
            ),
        ]

    def reset(self) -> None:
        """Reset the block and set the controller modes from the initial pressure."""
        super().reset()
        self._set_initial_modes()

    def _set_initial_modes(self) -> None:
        """Make-up on below the low pressure, discharge on above the maximum."""
        p0 = self._pressure(self.initial_value)
        self.makeup_on = 1.0 if p0 < self.pressure_low else 0.0
        self.discharging = 1.0 if p0 > self.pressure_max else 0.0

    def _pressure(self, x: np.ndarray) -> float:
        """Vessel pressure from the amounts of each species [Pa]."""
        molecules = (x[0] + x[1] + x[2]) / 2 + x[3] + x[4]
        return molecules * GAS_CONSTANT * self.temperature / self.volume

    def _fractions(self, x: np.ndarray) -> np.ndarray:
        """Atom fraction of each species in the vessel [-]."""
        total = np.sum(x)
        if total <= 0:
            return np.zeros(len(SPECIES))
        return x / total

    def _makeup(self, x: np.ndarray) -> np.ndarray:
        """Make-up flows of D and T atoms [mol/s]."""
        if not self.makeup_on:
            return np.zeros(2)
        target = self.isotope_ratio_setpoint / (1 + self.isotope_ratio_setpoint)
        hydrogen = x[1] + x[2]
        current = x[2] / hydrogen if hydrogen > 0 else target
        fraction_t = np.clip(target + self.ratio_gain * (target - current), 0.0, 1.0)
        return self.makeup_flow * np.array([1 - fraction_t, fraction_t])
