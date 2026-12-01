#########################################################################################
##
##                Water and Steam Properties, IAPWS-IF97 (properties/_water.py)
##
#########################################################################################

"""Water and steam properties from the IAPWS-IF97 industrial formulation.

The steam-cycle blocks carry pressure and specific enthalpy, so the natural
calls are functions of :math:`(p, h)`, and an isentropic expansion needs
:math:`(p, s)`. This module gives them on top of the IF97 region equations of
the ``chemicals`` package (MIT, pure Python), which provides the Gibbs and
Helmholtz functions and their derivatives for regions 1, 2, 3 and 5. The
saturation line (region 4) is coded here from the release.

========  ===================================================================
Source    IAPWS R7-97(2012), Revised Release on the IAPWS Industrial
          Formulation 1997 for the Thermodynamic Properties of Water and
          Steam (eqs. 7, 15, 28, 30, 31 and the property relations of
          Tables 3, 12, 31)
Validity  273.15 K to 1073.15 K at pressures up to 100 MPa. Two-phase states
          up to 16.529 MPa (623.15 K), where the saturation line leaves
          regions 1 and 2. Region 5 (above 1073.15 K) is not used.
Accuracy  IF97 against IAPWS-95: within 0.0001 % (v) and 0.001 % (h, s)
          in most of regions 1 and 2, larger near the critical point, where
          :math:`c_p` diverges.
========  ===================================================================

The backward calls :math:`T(p, h)` and :math:`T(p, s)` solve the forward
equations with a bracketing root finder, so they are exact to the solver
tolerance rather than to the IF97 backward-equation accuracy. Between
16.529 MPa and the critical pressure the two-phase dome lies in region 3;
there a state inside the dome returns the saturation temperature without a
quality.

``chemicals`` is an optional dependency: ``pip install pathsim-fusion[water]``.

This module is a provisional home: how property sets are selected is decided
at the hackathon.
"""

# IMPORTS ===============================================================================

import numpy as np
from scipy.optimize import brentq

# CONSTANTS =============================================================================

R = 461.526  # specific gas constant of water, IF97 eq. 1 [J/(kg K)]

T_C = 647.096  # critical temperature, IF97 eq. 2 [K]
P_C = 22.064e6  # critical pressure, IF97 eq. 3 [Pa]
RHO_C = 322.0  # critical density, IF97 eq. 4 [kg/m³]

T_MIN = 273.15  # lower temperature limit [K]
T_MAX = 1073.15  # upper temperature limit used here [K]
P_MAX = 100e6  # upper pressure limit [Pa]

T_13 = 623.15  # region 1 to 3 boundary isotherm [K]

P_TRIPLE = 611.212677  # triple-point pressure, lowest saturation pressure [Pa]

# region 4 coefficients n1 to n10, IF97 Table 34
_N4 = (
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
)

# FUNCTIONS =============================================================================


def _iapws():
    """The IF97 module of 'chemicals', or a clear error when it is missing."""
    try:
        from chemicals import iapws
    except ImportError as err:
        raise ImportError(
            "water and steam properties need the 'chemicals' package: "
            "pip install pathsim-fusion[water]"
        ) from err
    return iapws


def p_sat(T):
    """Saturation pressure of water, IF97 region 4.

    .. math::

        \\frac{p_s}{1\\,\\mathrm{MPa}} = \\left[ \\frac{2C}{-B + (B^2 - 4AC)^{1/2}}
            \\right]^4

    with :math:`A, B, C` quadratics in :math:`\\vartheta = T + n_9 / (T - n_{10})`
    (IF97 eq. 30).

    Parameters
    ----------
    T : float | array
        Temperature [K]. Must be between 273.15 K and the critical
        temperature.

    Returns
    -------
    p_s : float | array
        Saturation pressure [Pa]
    """
    T = np.asarray(T, dtype=float)
    if not np.all((T >= T_MIN) & (T <= T_C)):
        raise ValueError(f"'T' must be between {T_MIN} and {T_C} K but is {T}")
    n1, n2, n3, n4, n5, n6, n7, n8, n9, n10 = _N4
    th = T + n9 / (T - n10)
    A = th**2 + n1 * th + n2
    B = n3 * th**2 + n4 * th + n5
    C = n6 * th**2 + n7 * th + n8
    return 1e6 * (2.0 * C / (-B + np.sqrt(B**2 - 4.0 * A * C))) ** 4


def T_sat(p):
    """Saturation temperature of water, IF97 region 4.

    The backward form of :func:`p_sat` in :math:`\\beta = (p / 1\\,\\mathrm{MPa})^{1/4}`
    (IF97 eq. 31), consistent with it to round-off.

    Parameters
    ----------
    p : float | array
        Pressure [Pa]. Must be between 611.213 Pa and the critical pressure.

    Returns
    -------
    T_s : float | array
        Saturation temperature [K]
    """
    p = np.asarray(p, dtype=float)
    if not np.all((p >= P_TRIPLE) & (p <= P_C)):
        raise ValueError(f"'p' must be between 611.213 Pa and {P_C} Pa but is {p}")
    n1, n2, n3, n4, n5, n6, n7, n8, n9, n10 = _N4
    beta = (p / 1e6) ** 0.25
    E = beta**2 + n3 * beta + n6
    F = n1 * beta**2 + n4 * beta + n7
    G = n2 * beta**2 + n5 * beta + n8
    D = 2.0 * G / (-F - np.sqrt(F**2 - 4.0 * E * G))
    return 0.5 * (n10 + D - np.sqrt((n10 + D) ** 2 - 4.0 * (n9 + n10 * D)))


# saturation pressure where the saturation line leaves regions 1 and 2 [Pa]
P_SAT_13 = float(p_sat(T_13))


def _check_pT(p, T):
    """Raise if (p, T) is outside the range covered here."""
    if not 0 < p <= P_MAX:
        raise ValueError(f"'p' must be in (0, {P_MAX}] Pa but is {p}")
    if not T_MIN <= T <= T_MAX:
        raise ValueError(f"'T' must be between {T_MIN} and {T_MAX} K but is {T}")


def _region_props(region, p, T, rho=None):
    """Density, enthalpy, entropy and heat capacity in one IF97 region."""
    w = _iapws()
    if region == 1:
        tau, pi = 1386.0 / T, p / 16.53e6
        g = w.iapws97_G_region1(tau, pi)
        g_p = w.iapws97_dG_dpi_region1(tau, pi)
        g_t = w.iapws97_dG_dtau_region1(tau, pi)
        g_tt = w.iapws97_d2G_dtau2_region1(tau, pi)
        rho = p / (R * T * pi * g_p)
        h = R * T * tau * g_t
        s = R * (tau * g_t - g)
        cp = -R * tau**2 * g_tt
    elif region == 2:
        tau, pi = 540.0 / T, p / 1e6
        g = w.iapws97_G0_region2(tau, pi) + w.iapws97_Gr_region2(tau, pi)
        g_p = 1.0 / pi + w.iapws97_dGr_dpi_region2(tau, pi)
        g_t = w.iapws97_dG0_dtau_region2(tau, pi) + w.iapws97_dGr_dtau_region2(tau, pi)
        g_tt = w.iapws97_d2G0_dtau2_region2(tau, pi) + w.iapws97_d2Gr_dtau2_region2(
            tau, pi
        )
        rho = p / (R * T * pi * g_p)
        h = R * T * tau * g_t
        s = R * (tau * g_t - g)
        cp = -R * tau**2 * g_tt
    else:
        # region 3, written in density and temperature
        if rho is None:
            rho = w.iapws97_rho(T, p)
        tau, delta = T_C / T, rho / RHO_C
        f = w.iapws97_A_region3(tau, delta)
        f_d = w.iapws97_dA_ddelta_region3(tau, delta)
        f_t = w.iapws97_dA_dtau_region3(tau, delta)
        f_dd = w.iapws97_d2A_ddelta2_region3(tau, delta)
        f_tt = w.iapws97_d2A_dtau2_region3(tau, delta)
        f_dt = w.iapws97_d2A_ddeltadtau_region3(tau, delta)
        h = R * T * (tau * f_t + delta * f_d)
        s = R * (tau * f_t - f)
        cp = R * (
            -(tau**2) * f_tt
            + (delta * f_d - delta * tau * f_dt) ** 2
            / (2 * delta * f_d + delta**2 * f_dd)
        )
    return rho, h, s, cp


def props_pT(p, T):
    """Density, enthalpy, entropy and isobaric heat capacity at pressure and temperature.

    Single-phase states of IF97 regions 1, 2 and 3. Region 1 and 2 use the
    Gibbs function :math:`g(p, T)`, region 3 the Helmholtz function
    :math:`f(\\rho, T)` at the density of the ``chemicals`` region 3 backward
    equations. On the saturation line the liquid is returned below the
    saturation temperature and the vapour above it.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be in (0, 100 MPa].
    T : float
        Temperature [K]. Must be between 273.15 K and 1073.15 K.

    Returns
    -------
    rho : float
        Density [kg/m³]
    h : float
        Specific enthalpy [J/kg]
    s : float
        Specific entropy [J/(kg K)]
    cp : float
        Isobaric specific heat capacity [J/(kg K)]
    """
    _check_pT(p, T)
    region = _iapws().iapws97_identify_region_TP(T, p)
    return _region_props(region, p, T)


def _sat_props(p):
    """Saturated liquid and vapour (rho, h, s) at pressure 'p' up to 16.529 MPa."""
    if not P_TRIPLE <= p <= P_SAT_13:
        raise ValueError(
            f"two-phase states are covered from 611.213 Pa to {P_SAT_13:.0f} Pa "
            f"but 'p' is {p}"
        )
    T_s = float(T_sat(p))
    liq = _region_props(1, p, T_s)
    vap = _region_props(2, p, T_s)
    return T_s, liq, vap


def _solve_T(p, value, index):
    """Temperature at which property 'index' of props_pT equals 'value'."""

    def resid(T):
        return props_pT(p, T)[index] - value

    lo, hi = T_MIN, T_MAX
    r_lo, r_hi = resid(lo), resid(hi)
    if not r_lo <= 0 <= r_hi:
        name = "h" if index == 1 else "s"
        raise ValueError(
            f"'{name}' = {value} is outside the range covered at p = {p} Pa"
        )
    return brentq(resid, lo, hi, xtol=1e-9, rtol=1e-13)


def _phase_split(p, value, index):
    """Temperature and quality for a state given by (p, h) or (p, s)."""
    if P_TRIPLE <= p <= P_SAT_13:
        T_s, liq, vap = _sat_props(p)
        y_l, y_v = liq[index], vap[index]
        if y_l <= value <= y_v:
            return T_s, (value - y_l) / (y_v - y_l), liq, vap
    return _solve_T(p, value, index), None, None, None


def T_ph(p, h):
    """Temperature at pressure and specific enthalpy.

    Inside the two-phase dome (up to 16.529 MPa) this is the saturation
    temperature; elsewhere it solves :func:`props_pT` for the enthalpy.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be in (0, 100 MPa].
    h : float
        Specific enthalpy [J/kg].

    Returns
    -------
    T : float
        Temperature [K]
    """
    _check_pT(p, T_MIN)
    return _phase_split(p, h, 1)[0]


def quality_ph(p, h):
    """Vapour mass fraction at pressure and specific enthalpy.

    .. math::

        x = \\frac{h - h_l}{h_v - h_l}

    clipped to 0 for subcooled liquid and 1 for superheated vapour.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be between 611.213 Pa and 16.529 MPa.
    h : float
        Specific enthalpy [J/kg].

    Returns
    -------
    x : float
        Vapour quality [-]
    """
    _, liq, vap = _sat_props(p)
    return float(np.clip((h - liq[1]) / (vap[1] - liq[1]), 0.0, 1.0))


def rho_ph(p, h):
    """Density at pressure and specific enthalpy, two-phase mixtures included.

    In the dome the specific volumes of the phases add by mass fraction,
    :math:`1/\\rho = x / \\rho_v + (1 - x) / \\rho_l`.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be in (0, 100 MPa].
    h : float
        Specific enthalpy [J/kg].

    Returns
    -------
    rho : float
        Density [kg/m³]
    """
    _check_pT(p, T_MIN)
    T, x, liq, vap = _phase_split(p, h, 1)
    if x is None:
        return props_pT(p, T)[0]
    return 1.0 / (x / vap[0] + (1.0 - x) / liq[0])


def s_ph(p, h):
    """Specific entropy at pressure and specific enthalpy, two-phase mixtures included.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be in (0, 100 MPa].
    h : float
        Specific enthalpy [J/kg].

    Returns
    -------
    s : float
        Specific entropy [J/(kg K)]
    """
    _check_pT(p, T_MIN)
    T, x, liq, vap = _phase_split(p, h, 1)
    if x is None:
        return props_pT(p, T)[2]
    return liq[2] + x * (vap[2] - liq[2])


def h_ps(p, s):
    """Specific enthalpy at pressure and specific entropy, two-phase mixtures included.

    The call an isentropic expansion needs: :math:`h_{is} = h(p_{out}, s_{in})`.

    Parameters
    ----------
    p : float
        Pressure [Pa]. Must be in (0, 100 MPa].
    s : float
        Specific entropy [J/(kg K)].

    Returns
    -------
    h : float
        Specific enthalpy [J/kg]
    """
    _check_pT(p, T_MIN)
    T, x, liq, vap = _phase_split(p, s, 2)
    if x is None:
        return props_pT(p, T)[1]
    return liq[1] + x * (vap[1] - liq[1])
