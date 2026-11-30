#########################################################################################
##
##            Equilibrium Two-Phase Vessel (power/_two_phase_vessel.py)
##
#########################################################################################

"""Physics of a water vessel in liquid-vapour equilibrium, as pure functions.

A deaerator, a condenser shell with its hotwell, a drum or a heater shell
holds water and steam at saturation. With the whole inventory at the
saturation state of one pressure, total mass and energy balances give the
pressure and the liquid volume. These are the equations of the ThermoPower
``DrumEquilibrium`` model, the L1-A model of BoP-11 and BoP-13:

.. math::

    \\frac{dM}{dt} = \\sum \\dot m_{in} - \\dot m_l - \\dot m_v, \\qquad
    \\frac{dE}{dt} = \\sum \\dot m_{in} h_{in} - \\dot m_l h_l - \\dot m_v h_v + Q

.. math::

    M = \\rho_l V_l + \\rho_v (V - V_l), \\qquad
    E = \\rho_l V_l h_l + \\rho_v (V - V_l) h_v - p V + C_m T_s

where the saturation properties are functions of :math:`p` and :math:`C_m` is
the heat capacity of the metal, which follows the saturation temperature.

Mass and energy are the natural states: they are conserved exactly by the
balances, and :func:`vessel_pressure_level` recovers pressure and level
from them. The model assumes the whole inventory at saturation, so it does
not describe subcooled storage or the lag of suction-pipe water during a
pressure decay.

This module is a provisional home: where shared physics functions live is
decided at the hackathon. It needs the ``water`` extra.
"""

# IMPORTS ===============================================================================

import numpy as np
from scipy.optimize import brentq

from ..properties._water import P_SAT_13, P_TRIPLE, _sat_props

# FUNCTIONS =============================================================================


def saturation(p):
    """Saturation temperature and the liquid and vapour density and enthalpy at a pressure.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be between 611.213 Pa and 16.529 MPa.

    Returns
    -------
    T_s : float
        Saturation temperature [K]
    rho_l : float
        Saturated liquid density [kg/m³]
    rho_v : float
        Saturated vapour density [kg/m³]
    h_l : float
        Saturated liquid enthalpy [J/kg]
    h_v : float
        Saturated vapour enthalpy [J/kg]
    """
    T_s, liq, vap = _sat_props(p)
    return T_s, liq[0], vap[0], liq[1], vap[1]


def vessel_mass_energy(p, V_l, V, C_m=0.0):
    """Mass and internal energy of a saturated vessel at a pressure and liquid volume.

    .. math::

        M = \\rho_l V_l + \\rho_v (V - V_l), \\qquad
        E = \\rho_l V_l h_l + \\rho_v (V - V_l) h_v - p V + C_m T_s

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be between 611.213 Pa and 16.529 MPa.
    V_l : float
        Liquid volume [m³]. Must be between 0 and ``V``.
    V : float
        Vessel volume [m³]. Must be positive.
    C_m : float
        Heat capacity of the metal in equilibrium with the water [J/K]. Must
        be non-negative.

    Returns
    -------
    M : float
        Water mass [kg]
    E : float
        Internal energy of water and metal [J]
    """
    if not V > 0:
        raise ValueError(f"'V' must be positive but is {V}")
    if not 0 <= V_l <= V:
        raise ValueError(f"'V_l' must be between 0 and 'V' but is {V_l}")
    if not C_m >= 0:
        raise ValueError(f"'C_m' must be non-negative but is {C_m}")
    T_s, rho_l, rho_v, h_l, h_v = saturation(p)
    V_v = V - V_l
    M = rho_l * V_l + rho_v * V_v
    E = rho_l * V_l * h_l + rho_v * V_v * h_v - p * V + C_m * T_s
    return M, E


def _liquid_volume(p, M, V):
    """Liquid volume that holds mass 'M' in volume 'V' at saturation pressure 'p'."""
    _, rho_l, rho_v, _, _ = saturation(p)
    return (M - rho_v * V) / (rho_l - rho_v)


def vessel_pressure_level(M, E, V, C_m=0.0):
    """Pressure and liquid volume of a saturated vessel from its mass and energy.

    Inverts :func:`vessel_mass_energy`: for a trial pressure the mass fixes
    the liquid volume, and the pressure is the root of the energy balance,
    found by bracketing between the triple point and 16.529 MPa.

    Parameters
    ----------
    M : float
        Water mass [kg]. Must be positive.
    E : float
        Internal energy of water and metal [J].
    V : float
        Vessel volume [m³]. Must be positive.
    C_m : float
        Heat capacity of the metal [J/K]. Must be non-negative.

    Returns
    -------
    p : float
        Pressure [Pa]
    V_l : float
        Liquid volume [m³]
    """
    if not M > 0:
        raise ValueError(f"'M' must be positive but is {M}")
    if not V > 0:
        raise ValueError(f"'V' must be positive but is {V}")
    if not C_m >= 0:
        raise ValueError(f"'C_m' must be non-negative but is {C_m}")

    def resid(p):
        V_l = _liquid_volume(p, M, V)
        T_s, rho_l, rho_v, h_l, h_v = saturation(p)
        E_p = rho_l * V_l * h_l + rho_v * (V - V_l) * h_v - p * V + C_m * T_s
        return E_p - E

    lo, hi = P_TRIPLE, P_SAT_13
    if not resid(lo) <= 0 <= resid(hi):
        raise ValueError(
            f"no saturated state holds M = {M} kg and E = {E} J in V = {V} m³ "
            "between the triple point and 16.529 MPa"
        )
    p = brentq(resid, lo, hi, xtol=1e-6, rtol=1e-13)
    V_l = _liquid_volume(p, M, V)
    if not 0 <= V_l <= V:
        raise ValueError(
            f"the vessel is not two-phase: liquid volume {V_l} m³ outside [0, {V}]"
        )
    return p, V_l


def vessel_rates(m_in, h_in, m_l, m_v, p, Q=0.0):
    """Rates of change of mass and energy of a saturated vessel.

    .. math::

        \\frac{dM}{dt} = \\sum \\dot m_{in} - \\dot m_l - \\dot m_v, \\qquad
        \\frac{dE}{dt} = \\sum \\dot m_{in} h_{in} - \\dot m_l h_l(p)
            - \\dot m_v h_v(p) + Q

    Liquid leaves as saturated liquid and vapour as saturated vapour at the
    vessel pressure. A condenser has a negative ``Q``.

    Parameters
    ----------
    m_in : float | array
        Inflows [kg/s].
    h_in : float | array
        Specific enthalpy of each inflow [J/kg].
    m_l : float
        Saturated liquid outflow [kg/s].
    m_v : float
        Saturated vapour outflow, a vent or a steam line [kg/s].
    p : float
        Vessel pressure [Pa].
    Q : float
        Heat into the vessel [W].

    Returns
    -------
    dM_dt : float
        Rate of change of mass [kg/s]
    dE_dt : float
        Rate of change of internal energy [W]
    """
    m_in, h_in = np.atleast_1d(m_in), np.atleast_1d(h_in)
    if m_in.shape != h_in.shape:
        raise ValueError(
            f"'m_in' and 'h_in' must have the same length but have "
            f"{m_in.size} and {h_in.size}"
        )
    _, _, _, h_l, h_v = saturation(p)
    dM = float(np.sum(m_in)) - m_l - m_v
    dE = float(np.sum(m_in * h_in)) - m_l * h_l - m_v * h_v + Q
    return dM, dE
