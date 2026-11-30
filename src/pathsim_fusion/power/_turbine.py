#########################################################################################
##
##              Steam Turbine Section, Stodola Flow Law and Part Load (power/_turbine.py)
##
#########################################################################################

"""Physics of a steam turbine stage group, as pure functions.

A stage group (the blading between two extraction points) has two laws that a
plant model needs. The Stodola ellipse, or cone law, ties the steam flow to
the inlet and outlet pressures, so a turbine does not set its own flow. The
isentropic efficiency, which falls at part load, says how much of the ideal
enthalpy drop becomes work. This is the L1-A model of BoP-9.

The functions take and return SI values and accept NumPy arrays. They have no
steam property dependency: the inlet density or temperature and the
isentropic outlet enthalpy are inputs. A turbine block with steam ports wraps
them once the thermal-fluid stream convention is decided.

This module is a provisional home: where shared physics functions live is
decided at the hackathon.
"""

# IMPORTS ===============================================================================

import numpy as np

# CONSTANTS =============================================================================

# ThermoSysPro StodolaTurbine default efficiency curve, eta = a q^2 + b q + c
ETA_A = -1.3889
ETA_B = 2.6944
ETA_C = -0.5056

# ThermoSysPro StodolaTurbine default efficiency floor
ETA_MIN = 0.35

# ThermoPower SteamTurbineUnit default mechanical efficiency
ETA_MECH = 0.98

# FUNCTIONS =============================================================================


def _check_pressures(p_in, p_out):
    """Raise if a pressure is not positive or the outlet exceeds the inlet."""
    p_in, p_out = np.asarray(p_in, dtype=float), np.asarray(p_out, dtype=float)
    if not np.all(p_in > 0):
        raise ValueError(f"'p_in' must be positive but is {p_in}")
    if not np.all(p_out > 0):
        raise ValueError(f"'p_out' must be positive but is {p_out}")
    if not np.all(p_out <= p_in):
        raise ValueError(
            f"'p_out' must not exceed 'p_in' but is {p_out} for 'p_in' {p_in}"
        )
    return p_in, p_out


def stodola_coefficient(m_n, p_in_n, p_out_n, rho_in_n):
    """Stodola coefficient fitted to a design point.

    Solves the cone law of :func:`stodola_flow` for :math:`K_t` at the
    nominal flow and pressures, with the admission fully open:

    .. math::

        K_t = \\frac{\\dot m_n}{\\sqrt{p_{in,n}\\, \\rho_{in,n}}
            \\sqrt{1 - (p_{out,n} / p_{in,n})^2}}

    as in ThermoPower ``SteamTurbineStodola``. :math:`K_t` has the units of an
    area and is read as the effective flow area of the stage group.

    Parameters
    ----------
    m_n : float
        Nominal mass flow [kg/s]. Must be positive.
    p_in_n : float
        Nominal inlet pressure [Pa]. Must be positive.
    p_out_n : float
        Nominal outlet pressure [Pa]. Must be positive and below ``p_in_n``.
    rho_in_n : float
        Nominal inlet density [kg/m³]. Must be positive.

    Returns
    -------
    K_t : float
        Stodola coefficient [m²]
    """
    if not m_n > 0:
        raise ValueError(f"'m_n' must be positive but is {m_n}")
    if not rho_in_n > 0:
        raise ValueError(f"'rho_in_n' must be positive but is {rho_in_n}")
    p_in_n, p_out_n = _check_pressures(p_in_n, p_out_n)
    if not p_out_n < p_in_n:
        raise ValueError(f"'p_out_n' must be below 'p_in_n' but is {p_out_n}")
    return m_n / (np.sqrt(p_in_n * rho_in_n) * np.sqrt(1.0 - (p_out_n / p_in_n) ** 2))


def stodola_flow(p_in, p_out, rho_in, K_t, theta=1.0):
    """Mass flow through a stage group from the Stodola cone law.

    The flow through a multistage group with unchoked blading follows

    .. math::

        \\dot m = K_t\\, \\theta\\, \\sqrt{p_{in}\\, \\rho_{in}}
            \\sqrt{1 - \\left( \\frac{p_{out}}{p_{in}} \\right)^2}

    as coded in ThermoPower ``SteamTurbineStodola``. For a condensing section,
    where :math:`p_{out} \\ll p_{in}`, the flow becomes proportional to
    :math:`\\sqrt{p_{in} \\rho_{in}}`, so to the inlet pressure at constant
    inlet temperature. A choked or nozzle-controlled first stage is outside
    the law.

    Parameters
    ----------
    p_in : float | array
        Inlet pressure [Pa]. Must be positive.
    p_out : float | array
        Outlet pressure [Pa]. Must be positive and not above ``p_in``.
    rho_in : float | array
        Inlet steam density [kg/m³]. Must be positive.
    K_t : float
        Stodola coefficient [m²], see :func:`stodola_coefficient`. Must be
        positive.
    theta : float | array
        Partial arc admission, the open fraction of the first stage [-]. Must
        be between 0 and 1.

    Returns
    -------
    m : float | array
        Mass flow [kg/s]
    """
    p_in, p_out = _check_pressures(p_in, p_out)
    if not np.all(np.asarray(rho_in) > 0):
        raise ValueError(f"'rho_in' must be positive but is {rho_in}")
    if not K_t > 0:
        raise ValueError(f"'K_t' must be positive but is {K_t}")
    if not np.all((np.asarray(theta) >= 0) & (np.asarray(theta) <= 1)):
        raise ValueError(f"'theta' must be between 0 and 1 but is {theta}")
    return K_t * theta * np.sqrt(p_in * rho_in) * np.sqrt(1.0 - (p_out / p_in) ** 2)


def stodola_flow_ratio(p_in, p_out, T_in, m_n, p_in_n, p_out_n, T_in_n):
    """Mass flow from the Stodola law referenced to a design point.

    Flügel's form of the cone law needs no flow area, only a design point
    (subscript :math:`n`):

    .. math::

        \\frac{\\dot m}{\\dot m_n} = \\sqrt{\\frac{T_{in,n}}{T_{in}}}
            \\sqrt{\\frac{p_{in}^2 - p_{out}^2}{p_{in,n}^2 - p_{out,n}^2}}

    as used per stage group by Kulkowski et al. (2015, eq. 4). It equals
    :func:`stodola_flow` for steam that behaves as an ideal gas,
    :math:`\\rho = p / (R T)`.

    Parameters
    ----------
    p_in : float | array
        Inlet pressure [Pa]. Must be positive.
    p_out : float | array
        Outlet pressure [Pa]. Must be positive and not above ``p_in``.
    T_in : float | array
        Inlet temperature [K]. Must be positive.
    m_n : float
        Nominal mass flow [kg/s].
    p_in_n : float
        Nominal inlet pressure [Pa]. Must be positive.
    p_out_n : float
        Nominal outlet pressure [Pa]. Must be positive and below ``p_in_n``.
    T_in_n : float
        Nominal inlet temperature [K]. Must be positive.

    Returns
    -------
    m : float | array
        Mass flow [kg/s]
    """
    p_in, p_out = _check_pressures(p_in, p_out)
    p_in_n, p_out_n = _check_pressures(p_in_n, p_out_n)
    if not p_out_n < p_in_n:
        raise ValueError(f"'p_out_n' must be below 'p_in_n' but is {p_out_n}")
    if not np.all(np.asarray(T_in) > 0):
        raise ValueError(f"'T_in' must be positive but is {T_in}")
    if not T_in_n > 0:
        raise ValueError(f"'T_in_n' must be positive but is {T_in_n}")
    return (
        m_n
        * np.sqrt(T_in_n / T_in)
        * np.sqrt((p_in**2 - p_out**2) / (p_in_n**2 - p_out_n**2))
    )


def isentropic_efficiency(q, a=ETA_A, b=ETA_B, c=ETA_C, eta_min=ETA_MIN):
    """Isentropic efficiency of a stage group at part load.

    A quadratic characteristic in the relative flow
    :math:`q = \\dot m / \\dot m_{max}`, limited below by a floor:

    .. math::

        \\eta_{is} = \\max\\left( a q^2 + b q + c,\\; \\eta_{min} \\right)

    as in ThermoSysPro ``StodolaTurbine``. Its defaults give 0.80 at
    :math:`q = 1` with a flat peak near :math:`q = 0.97`: a generic shape, to
    be refitted to a heat balance for a given machine.

    Parameters
    ----------
    q : float | array
        Relative mass flow [-]. Must be non-negative.
    a : float
        Quadratic coefficient [-].
    b : float
        Linear coefficient [-].
    c : float
        Constant coefficient [-].
    eta_min : float
        Lower limit of the efficiency [-].

    Returns
    -------
    eta_is : float | array
        Isentropic efficiency [-]
    """
    q = np.asarray(q, dtype=float)
    if not np.all(q >= 0):
        raise ValueError(f"'q' must be non-negative but is {q}")
    return np.maximum(a * q**2 + b * q + c, eta_min)


def expansion(m, h_in, h_is, eta_is, eta_mech=ETA_MECH):
    """Outlet enthalpy and shaft power of a stage group.

    The real enthalpy drop is a fraction :math:`\\eta_{is}` of the isentropic
    one, and the shaft receives that drop times the flow, less mechanical
    losses:

    .. math::

        h_{out} = h_{in} - \\eta_{is} (h_{in} - h_{is})

    .. math::

        P_m = \\eta_{mech}\\, \\dot m\\, (h_{in} - h_{out})

    as in ThermoPower ``SteamTurbineUnit``. :math:`h_{is}` is the enthalpy at
    the outlet pressure and the inlet entropy, from a steam table.

    Parameters
    ----------
    m : float | array
        Mass flow [kg/s].
    h_in : float | array
        Inlet specific enthalpy [J/kg].
    h_is : float | array
        Isentropic outlet specific enthalpy [J/kg]. Must not exceed ``h_in``.
    eta_is : float | array
        Isentropic efficiency [-]. Must be between 0 and 1.
    eta_mech : float
        Mechanical efficiency [-]. Must be between 0 and 1.

    Returns
    -------
    h_out : float | array
        Outlet specific enthalpy [J/kg]
    P_m : float | array
        Mechanical power to the shaft [W]
    """
    if not np.all(np.asarray(h_is) <= np.asarray(h_in)):
        raise ValueError(f"'h_is' must not exceed 'h_in' but is {h_is}")
    if not np.all((np.asarray(eta_is) >= 0) & (np.asarray(eta_is) <= 1)):
        raise ValueError(f"'eta_is' must be between 0 and 1 but is {eta_is}")
    if not 0 <= eta_mech <= 1:
        raise ValueError(f"'eta_mech' must be between 0 and 1 but is {eta_mech}")
    h_out = h_in - eta_is * (h_in - h_is)
    return h_out, eta_mech * m * (h_in - h_out)
