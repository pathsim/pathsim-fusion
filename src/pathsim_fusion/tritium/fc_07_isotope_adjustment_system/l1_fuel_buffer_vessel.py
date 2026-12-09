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
from pathsim.events import Condition, ZeroCrossingDown, ZeroCrossingUp

from ...constants import GAS_CONSTANT, MOLECULES_PER_ATOM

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
    controller with hysteresis holds it in a band (Sec. 5.2.1 of [1]_):
    make-up (:math:`m = 1`) starts when :math:`p` falls to :math:`p_{low}`
    and stops when it rises to :math:`p_{high}`; discharge (:math:`d = 1`)
    starts when :math:`p` rises to :math:`p_{max}` and stops when it falls
    back to :math:`p_{high}`. The switches are zero-crossing events inside
    the block. The upper threshold that starts the discharge is called
    :math:`p_{high}` in [1]_ (1 bar in the text and Fig. 5.2, 1500 mbar in
    Table A.1) and is :math:`p_{max}` here. [1]_ does not state where the
    make-up and the discharge stop; in Fig. 5.2 of [1]_ both stop near
    0.8 bar, so a common stop pressure :math:`p_{high}` is own
    construction. The make-up and discharge flows of Table A.1 of [1]_,
    0.05 and 0.1 mol/s, appear in Fig. 5.2 as about 100 and 200 Pa m3/s,
    so they count molecules; in atoms they are 0.1 and 0.2 mol/s.

    The make-up is D and T only. In [1]_ it is 50/50 D/T, and the D/T ratio
    of the fuel is held by mixing vessels downstream of the buffer vessel,
    which are not part of this block. Here the tritium fraction :math:`f_T`
    of the make-up steers the vessel back to the isotope ratio set-point
    :math:`r^* = N_T / N_D` (own construction); :math:`k = 0` and
    :math:`r^* = 1` give the 50/50 make-up of [1]_:

    .. math::

        f_T = \\mathrm{clip}\\left( \\phi^* + k (\\phi^* - \\phi), 0, 1 \\right),
        \\qquad \\phi = \\frac{N_T}{N_D + N_T}, \\qquad
        \\phi^* = \\frac{r^*}{1 + r^*}

    Tritium that decays becomes helium-3 and stays in the vessel.

    When the draw exceeds the supply long enough, the vessel runs dry. A
    zero-crossing event at zero pressure then switches the block to the
    empty mode, in which the fuel drawn is what arrives, the inflows plus
    the make-up, and the amounts stay at zero. A condition event returns
    the block to the normal mode when the supply exceeds the demand again,
    so that the vessel refills (own construction). Without it the draw at
    the vessel composition would continue at full demand through
    :math:`\\sum_j N_j = 0` and the amounts would turn negative.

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
    n_H_in
        Protium atoms entering [mol/s].
    n_D_in
        Deuterium atoms entering [mol/s].
    n_T_in
        Tritium atoms entering [mol/s].
    n_He_in
        Helium entering [mol/s].
    n_Z_in
        Impurities entering [mol/s].
    demand
        Total flow of atoms drawn as fuel [mol/s].

    Outputs
    -------
    n_H_out
        Protium in the fuel drawn [mol/s].
    n_D_out
        Deuterium in the fuel drawn [mol/s].
    n_T_out
        Tritium in the fuel drawn [mol/s].
    n_He_out
        Helium in the fuel drawn [mol/s].
    n_Z_out
        Impurities in the fuel drawn [mol/s].
    makeup_D
        Deuterium drawn from storage [mol/s].
    makeup_T
        Tritium drawn from storage [mol/s].
    discharge_H
        Protium discharged [mol/s].
    discharge_D
        Deuterium discharged [mol/s].
    discharge_T
        Tritium discharged [mol/s].
    discharge_He
        Helium discharged [mol/s].
    discharge_Z
        Impurities discharged [mol/s].
    pressure
        Vessel pressure [Pa].
    isotope_ratio
        T/D atom ratio in the vessel [-].
    inventory
        Tritium in the vessel [mol].
    loss
        Tritium lost to decay [mol/s].

    References
    ----------
    .. [1] Schwenzer, J. C. (2024). "A Process Simulator for the Prediction
           and Optimization of the Operation of the Fuel Cycle of a Fusion
           Power Plant". PhD thesis, Karlsruhe Institute of Technology.
           :doi:`10.5445/IR/1000175224`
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
            amounts = x
            n_H_in, n_D_in, n_T_in, n_He_in, n_Z_in, demand = u
            _, _, n_T, _, _ = amounts

            # an empty vessel passes on what arrives and stays empty
            if self.empty:
                return np.zeros_like(amounts)

            makeup_D, makeup_T = self._makeup(amounts)
            draw = demand + self.discharging * self.discharge_flow
            decay = self.decay_constant * n_T
            sources = np.array(
                [
                    n_H_in,
                    n_D_in + makeup_D,
                    n_T_in + makeup_T - decay,
                    n_He_in + decay,
                    n_Z_in,
                ]
            )
            return sources - draw * self._fractions(amounts)

        # output function: fuel, make-up, discharge, pressure, ratio, inventory, loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            amounts = x
            n_H_in, n_D_in, n_T_in, n_He_in, n_Z_in, demand = u
            _, n_D, n_T, _, _ = amounts
            fractions = self._fractions(amounts)
            makeup_D, makeup_T = self._makeup(amounts)
            if self.empty:
                fuel = np.array(
                    [n_H_in, n_D_in + makeup_D, n_T_in + makeup_T, n_He_in, n_Z_in]
                )
            else:
                fuel = demand * fractions
            discharge = self.discharging * self.discharge_flow * fractions
            ratio = n_T / n_D if n_D > 0 else 0.0
            pressure = self._pressure(amounts)
            loss = self.decay_constant * n_T
            return np.concatenate(
                (
                    fuel,
                    [makeup_D, makeup_T],
                    discharge,
                    [pressure, ratio, n_T, loss],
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

        # empty vessel whose supply exceeds the demand, from the current inputs
        def _refills(t: float) -> bool:
            x = self.engine.state if self.engine else self.initial_value
            n_H_in, n_D_in, n_T_in, n_He_in, n_Z_in, demand = self.inputs.to_array()
            makeup_D, makeup_T = self._makeup(x)
            inflow = n_H_in + n_D_in + n_T_in + n_He_in + n_Z_in
            return self.empty and inflow + makeup_D + makeup_T > demand

        def _run_dry(t: float) -> None:
            self.empty = True
            self.engine.set(np.zeros_like(self.initial_value))
            refill.on()

        def _refill(t: float) -> None:
            self.empty = False

        # the demand can jump, so the refill is a condition, located by bisection
        refill = Condition(func_evt=_refills, func_act=_refill)

        # on-off controller with hysteresis, then the empty mode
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
            ZeroCrossingDown(func_evt=_p, func_act=_run_dry),
            refill,
        ]

    def __len__(self) -> int:
        """The fuel drawn depends on ``demand``, and when empty on the inflows."""
        return 1

    def reset(self) -> None:
        """Reset the block and set the controller modes from the initial pressure."""
        super().reset()
        self._set_initial_modes()

    def _set_initial_modes(self) -> None:
        """Make-up on below the low pressure, discharge on above the maximum.

        An empty vessel starts in the normal mode: it draws nothing until it
        holds gas, and the event at zero pressure catches it if it runs dry.
        """
        p0 = self._pressure(self.initial_value)
        self.makeup_on = 1.0 if p0 < self.pressure_low else 0.0
        self.discharging = 1.0 if p0 > self.pressure_max else 0.0
        self.empty = False

    def _pressure(self, amounts: np.ndarray) -> float:
        """Vessel pressure from the amounts of each species [Pa]."""
        molecules = MOLECULES_PER_ATOM @ amounts
        return molecules * GAS_CONSTANT * self.temperature / self.volume

    def _fractions(self, amounts: np.ndarray) -> np.ndarray:
        """Atom fraction of each species in the vessel [-]."""
        total = np.sum(amounts)
        if total <= 0:
            return np.zeros_like(amounts)
        return amounts / total

    def _makeup(self, amounts: np.ndarray) -> np.ndarray:
        """Make-up flows of D and T atoms [mol/s]."""
        if not self.makeup_on:
            return np.zeros(2)
        _, n_D, n_T, _, _ = amounts
        target = self.isotope_ratio_setpoint / (1 + self.isotope_ratio_setpoint)
        hydrogen = n_D + n_T
        current = n_T / hydrogen if hydrogen > 0 else target
        fraction_t = np.clip(target + self.ratio_gain * (target - current), 0.0, 1.0)
        return self.makeup_flow * np.array([1 - fraction_t, fraction_t])
