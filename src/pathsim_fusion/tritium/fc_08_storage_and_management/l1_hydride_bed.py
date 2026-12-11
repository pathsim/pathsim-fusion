#########################################################################################
##
##                          L1 Metal Hydride Storage Bed Block
##           (tritium/fc_08_storage_and_management/l1_hydride_bed.py)
##
##        Level 1 tritium storage (FC-8): a metal hydride bed with an energy
##              balance and delivery through an outlet conductance.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import AVOGADRO, GAS_CONSTANT, TRITIUM_MEAN_BETA_ENERGY

# BLOCKS ================================================================================


class HydrideBed(DynamicalSystem):
    """Metal hydride storage bed: tritium held in the solid, delivered by heating the bed.

    The states are the tritium in the solid :math:`n` [mol T2], the bed
    temperature :math:`T` and the retained helium-3 :math:`n_{He}`. The gas
    over the hydride sits at the equilibrium pressure, and the bed delivers
    through a linear outlet conductance :math:`C` to the downstream pressure
    (own construction):

    .. math::

        F_{out} = d \\, C \\, \\max(p^* - p_{down}, 0)

    with the command :math:`d` (0 closed, 1 open). The plateau pressure of
    the hydride is a van 't Hoff fit,
    :math:`\\log_{10} p_{plateau} \\mathrm{[Pa]} = B - A / T`, flat in the
    loading. Below the end of the plateau :math:`n_{end}` the pressure falls
    in proportion to the inventory, so the bed empties smoothly (own
    construction):

    .. math::

        p^* = p_{plateau}(T) \\, \\min(1, n / n_{end})

    The balances are (energy balance own construction):

    .. math::

        \\frac{dn}{dt} = F_{in} - F_{out} - \\lambda n

    .. math::

        C_{bed} \\frac{dT}{dt} = Q_h - \\Delta H (F_{out} - F_{in})
        + q_{decay} n - UA (T - T_{amb})

    .. math::

        \\frac{dn_{He}}{dt} = 2 \\lambda n

    with the heat of desorption :math:`\\Delta H = A R \\ln 10` from the
    plateau fit and the decay heat
    :math:`q_{decay} = 2 \\lambda N_A \\bar{E}_\\beta`, about
    1.96 W/mol T2. All helium-3 stays in the bed, which holds for tritide
    younger than about 280 days: for uranium less than 2 % is released in
    that time, and later the release approaches the generation rate (Sec.
    IV.B of [2]_). Loading and
    delivery modes come from the ``heater_power`` and ``deliver`` inputs, for
    example from a ``Schedule``. Delivery with the heater off cools the bed
    at the rate :math:`\\Delta H F_{out} / C_{bed}`. [4]_ compares the
    desorption of uranium and ZrCo beds with a detailed bed model.

    Plateau constants of two storage materials:

    - Uranium, the least-squares desorption fit of [2]_ (Sec. III, Fig. 1b):
      :math:`B = 11.08`, :math:`A = 4216` K,
      :math:`\\Delta H \\approx 80.7` kJ/mol T2. The UT3 fit of Flotow and
      Abraham in Table 2-3 of [5]_, :math:`\\log_{10} p = 9.461 - 4471 / T`
      with :math:`p` in mmHg, is :math:`11.586 - 4471 / T` in Pa and gives
      88 kPa at 673 K where the fit of [2]_ gives 65 kPa.
    - ZrCo, as in the ITER storage and delivery system [1]_, fit of [3]_ to
      desorption isotherms between 524 and 624 K: :math:`B = 11.39`,
      :math:`A = 4369.4` K, which is the desorption enthalpy
      :math:`\\Delta H \\approx 83.7` kJ/mol H2 of [3]_. The fit was measured
      with protium and is used for T2 without an isotope correction. A
      loading below :math:`x = 0.5` is not deliverable at reasonable rates,
      so :math:`n_{end} \\approx 0.25 \\, n_{ZrCo}`. The slope of the plateau
      with loading (the sloped isotherm of ZrCo noted in Sec. II.A of [1]_,
      where the loading is limited to Q/ZrCo = 1.8), the hysteresis below
      673 K and the disproportionation are not modelled. Disproportionation
      limits supply to 623 K in [1]_; [6]_ finds it extremely slow below
      673 K and reversed by vacuum above 773 K. Keep the bed below 623 K.

    Loading is unconditional: the bed absorbs the inflow even when
    :math:`p^*` is above the supply pressure, and it has no upper capacity
    (own construction).

    Parameters
    ----------
    plateau_intercept : float
        Intercept :math:`B` of the plateau fit [log10 Pa].
    plateau_slope : float
        Slope :math:`A` of the plateau fit [K].
    conductance : float
        Outlet conductance [mol/s/Pa].
    plateau_end : float
        Inventory below which the pressure falls under the plateau [mol].
    heat_capacity : float
        Heat capacity of the bed [J/K].
    heat_transfer_coefficient : float
        Heat transfer coefficient times area to the surroundings [W/K].
    ambient_temperature : float
        Temperature of the surroundings [K].
    decay_constant : float
        Radioactive decay constant of tritium [1/s].
    initial_value : float
        Initial inventory [mol].
    initial_temperature : float
        Initial bed temperature [K].

    Inputs
    ------
    inflow
        Tritium loaded into the bed [mol/s].
    heater_power
        Heater power [W].
    p_down
        Pressure downstream of the outlet [Pa].
    deliver
        Outlet command, 0 closed to 1 open [-].

    Outputs
    -------
    inventory
        Tritium in the bed [mol].
    loss
        Decay [mol/s].
    outflow
        Tritium delivered [mol/s].
    temperature
        Bed temperature [K].
    p_eq
        Equilibrium pressure over the bed [Pa].
    helium3
        Helium-3 retained in the bed [mol].

    References
    ----------
    .. [1] Beloglazov, S., et al. (2008). "Performance of a Full-Scale ITER
           Metal Hydride Storage Bed in Comparison with Requirements". Fusion
           Science and Technology, 54(1), 22-26. :doi:`10.13182/FST08-A1757`
    .. [2] Kolasinski, R. D., Shugard, A. D., Tewell, C. R., and Cowgill,
           D. F. (2010). "Uranium for hydrogen storage applications: A
           materials science perspective". Sandia National Laboratories,
           SAND2010-5195. :doi:`10.2172/993617`
    .. [3] Jat, R. A., et al. (2013). "Hydrogen sorption-desorption studies
           on ZrCo-hydrogen system". Journal of Thermal Analysis and
           Calorimetry, 112(1), 37-43. :doi:`10.1007/s10973-012-2783-7`
    .. [4] Kyoung, S., Yoo, H., and Ju, H. (2015). "Numerical Comparison of
           Hydrogen Desorption Behaviors of Metal Hydride Beds Based on
           Uranium and on Zirconium-Cobalt". Fusion Science and Technology,
           67(2), 394-399. :doi:`10.13182/FST14-T37`
    .. [5] U.S. Department of Energy (1999). "Tritium Handling and Safe
           Storage". DOE-HDBK-1129-99, Sec. 2.5.2.
           https://www.energy.gov/documents/doe-hdbk-1129-99pdf
    .. [6] Konishi, S., Nagasaki, T., Hayashi, T., and Okuno, K. (1994).
           "Improvements in ZrCo Based Tritium Storage Media". Fusion
           Technology, 26(3P2), 668-672. :doi:`10.13182/FST94-A40234`
    """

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
        plateau_intercept: float,
        plateau_slope: float,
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
        self.plateau_intercept = plateau_intercept
        self.plateau_slope = plateau_slope
        self.conductance = conductance
        self.plateau_end = plateau_end
        self.heat_capacity = heat_capacity
        self.heat_transfer_coefficient = heat_transfer_coefficient
        self.ambient_temperature = ambient_temperature
        self.decay_constant = decay_constant

        # heat of desorption [J/mol T2] and decay heat [W/mol T2]
        self.desorption_enthalpy = plateau_slope * GAS_CONSTANT * np.log(10)
        self.decay_heat = 2 * decay_constant * AVOGADRO * TRITIUM_MEAN_BETA_ENERGY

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
