#########################################################################################
##
##                             L1 Uranium Hydride Bed Block
##        (tritium/fc_08_storage_and_management/l1_uranium_hydride_bed.py)
##
##          Level 1 tritium storage (FC-8): a uranium bed with an energy balance
##                         and delivery through an outlet conductance.
##
#########################################################################################

# IMPORTS ===============================================================================

from .l1_hydride_bed import _HydrideBed

# BLOCKS ================================================================================


class UraniumHydrideBed(_HydrideBed):
    """Uranium hydride storage bed: tritium held as UT3, delivered by heating the bed.

    The states are the tritium in the solid :math:`n` [mol T2], the bed
    temperature :math:`T` and the retained helium-3 :math:`n_{He}`. The gas
    over the hydride sits at the equilibrium pressure, and the bed delivers
    through an outlet conductance :math:`C` to the downstream pressure
    (Beloglazov et al. 2008):

    .. math::

        F_{out} = d \\, C \\, \\max(p^* - p_{down}, 0)

    with the command :math:`d` (0 closed, 1 open). The plateau pressure is
    the Shugard et al. (2010) desorption fit,
    :math:`\\log_{10} p^* \\mathrm{[Pa]} = 11.08 - 4216 / T`, which is
    flat in the loading. Below the end of the plateau :math:`n_{end}` the
    pressure falls in proportion to the inventory, so the bed empties
    smoothly (own construction):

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

    with :math:`\\Delta H = 4216 R \\ln 10 \\approx 80.7` kJ/mol T2 and the
    decay heat :math:`q_{decay} = 2 \\lambda N_A \\bar{E}_\\beta`, about
    1.95 W/mol T2. All helium-3 stays in the bed (less than 2 % is released
    in the first 280 days). Loading and delivery modes come from the
    ``heater_power`` and ``deliver`` inputs, for example from a ``Schedule``.

    Parameters
    ----------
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
    inflow (0) : tritium loaded into the bed [mol/s]
    heater_power (1) : heater power [W]
    p_down (2) : pressure downstream of the outlet [Pa]
    deliver (3) : outlet command, 0 closed to 1 open [-]

    Outputs
    -------
    inventory (0) : tritium in the bed [mol]
    loss (1) : decay [mol/s]
    outflow (2) : tritium delivered [mol/s]
    temperature (3) : bed temperature [K]
    p_eq (4) : equilibrium pressure over the bed [Pa]
    helium3 (5) : helium-3 retained in the bed [mol]
    """

    plateau_slope = 4216.0
    plateau_intercept = 11.08
