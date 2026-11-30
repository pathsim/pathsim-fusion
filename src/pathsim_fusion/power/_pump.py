#########################################################################################
##
##            Centrifugal Pump, Characteristic Curve and Rotor Inertia (power/_pump.py)
##
#########################################################################################

"""Physics of a centrifugal pump with rotor inertia, as pure functions.

A centrifugal pump delivers a head that falls as the flow rises, along a curve
fixed by the impeller. A change of shaft speed shifts that curve by the
affinity laws: flow scales with speed and head with speed squared. With the
rotor inertia as one state, the same functions describe start-up and the
coastdown after a pump trip, the loss-of-flow transient. This is the L1-B
model of BoP-3, forward flow only.

The functions take and return SI values (speed in rad/s, flow in m³/s, head
in m) and accept NumPy arrays. A pump block with fluid ports wraps them once
the thermal-fluid stream convention is decided.

This module is a provisional home: where shared physics functions live is
decided at the hackathon.
"""

# IMPORTS ===============================================================================

import numpy as np

# CONSTANTS =============================================================================

G = 9.80665  # standard gravity [m/s²]

# FUNCTIONS =============================================================================


def pump_head(Q, omega_rel, h_0, r, n=2.0):
    """Head of a centrifugal pump from its characteristic and the affinity laws.

    The head-flow curve at nominal speed is :math:`h_0 - r Q^n` (the EPANET
    pump curve, with shutoff head :math:`h_0`). At a relative speed
    :math:`\\omega = N / N_0` the affinity laws map flow by :math:`\\omega` and
    head by :math:`\\omega^2`:

    .. math::

        H = \\omega^2 \\left( h_0 - r \\left( \\frac{Q}{\\omega} \\right)^n \\right)
          = h_0 \\omega^2 - r Q^n \\omega^{2 - n}

    This is the head relation of Modelica ``PartialPump`` and ThermoPower
    ``PumpBase`` with a power-law curve. The right-hand form is evaluated, so
    a stopped pump is allowed for :math:`n \\le 2`. A negative head means the
    flow exceeds what the pump can deliver at that speed.

    Parameters
    ----------
    Q : float | array
        Volumetric flow [m³/s]. Must be non-negative.
    omega_rel : float | array
        Shaft speed relative to the nominal speed of the curve [-]. Must be
        non-negative, and positive if ``n > 2``.
    h_0 : float
        Shutoff head at nominal speed [m]. Must be positive.
    r : float
        Curve coefficient [m / (m³/s)^n]. Must be non-negative.
    n : float
        Curve exponent [-]. Must be positive.

    Returns
    -------
    H : float | array
        Pump head [m]
    """
    Q = np.asarray(Q, dtype=float)
    omega_rel = np.asarray(omega_rel, dtype=float)
    if not np.all(Q >= 0):
        raise ValueError(f"'Q' must be non-negative but is {Q}")
    if not np.all(omega_rel >= 0):
        raise ValueError(f"'omega_rel' must be non-negative but is {omega_rel}")
    if not h_0 > 0:
        raise ValueError(f"'h_0' must be positive but is {h_0}")
    if not r >= 0:
        raise ValueError(f"'r' must be non-negative but is {r}")
    if not n > 0:
        raise ValueError(f"'n' must be positive but is {n}")
    if n > 2 and not np.all(omega_rel > 0):
        raise ValueError(
            f"'omega_rel' must be positive for 'n' above 2 but is {omega_rel}"
        )
    return h_0 * omega_rel**2 - r * Q**n * omega_rel ** (2.0 - n)


def shaft_power(Q, H, rho, eta=0.8):
    """Shaft power that a pump needs to deliver a flow against a head.

    .. math::

        W = \\frac{\\rho\\, g\\, H\\, Q}{\\eta}

    with the efficiency as hydraulic over shaft power, as in Modelica
    ``PartialPump``, whose default efficiency 0.8 is used here.

    Parameters
    ----------
    Q : float | array
        Volumetric flow [m³/s].
    H : float | array
        Pump head [m].
    rho : float | array
        Fluid density [kg/m³]. Must be positive.
    eta : float | array
        Pump efficiency [-]. Must be in (0, 1].

    Returns
    -------
    W : float | array
        Shaft power [W]
    """
    if not np.all(np.asarray(rho) > 0):
        raise ValueError(f"'rho' must be positive but is {rho}")
    if not np.all((np.asarray(eta) > 0) & (np.asarray(eta) <= 1)):
        raise ValueError(f"'eta' must be in (0, 1] but is {eta}")
    return rho * G * H * Q / eta


def rotor_acceleration(omega, T_motor, W, I, T_f=0.0):
    """Angular acceleration of the pump rotor.

    The motor torque drives the rotor, the hydraulic torque :math:`W / \\omega`
    and friction brake it:

    .. math::

        I \\frac{d\\omega}{dt} = T_{motor} - \\frac{W}{\\omega} - T_f

    (Wang et al. 2020, eq. 1, with the motor torque added). After a trip
    :math:`T_{motor} = 0` and the rotor coasts down.

    Parameters
    ----------
    omega : float | array
        Shaft speed [rad/s]. Must be positive.
    T_motor : float | array
        Motor torque [N m].
    W : float | array
        Shaft power absorbed by the impeller [W].
    I : float
        Rotor plus flywheel moment of inertia [kg m²]. Must be positive.
    T_f : float | array
        Friction torque [N m].

    Returns
    -------
    domega_dt : float | array
        Angular acceleration [rad/s²]
    """
    if not np.all(np.asarray(omega) > 0):
        raise ValueError(f"'omega' must be positive but is {omega}")
    if not I > 0:
        raise ValueError(f"'I' must be positive but is {I}")
    return (T_motor - W / omega - T_f) / I


def coastdown_speed(t, omega_0, W_0, I):
    """Shaft speed after a pump trip, without friction.

    With the motor off, no friction, and an impeller power that scales with
    the cube of the speed (flow proportional to speed against a quadratic
    loop resistance), :func:`rotor_acceleration` integrates to a hyperbolic
    decay:

    .. math::

        \\frac{\\omega(t)}{\\omega_0} = \\frac{1}{1 + t / t_{1/2}}, \\qquad
        t_{1/2} = \\frac{I \\omega_0^2}{W_0}

    where :math:`t_{1/2}` is the time to half speed: twice the kinetic energy
    of the rotor over the shaft power before the trip.

    Parameters
    ----------
    t : float | array
        Time since the trip [s]. Must be non-negative.
    omega_0 : float
        Shaft speed before the trip [rad/s]. Must be positive.
    W_0 : float
        Shaft power before the trip [W]. Must be positive.
    I : float
        Rotor plus flywheel moment of inertia [kg m²]. Must be positive.

    Returns
    -------
    omega : float | array
        Shaft speed [rad/s]
    """
    if not np.all(np.asarray(t) >= 0):
        raise ValueError(f"'t' must be non-negative but is {t}")
    if not omega_0 > 0:
        raise ValueError(f"'omega_0' must be positive but is {omega_0}")
    if not W_0 > 0:
        raise ValueError(f"'W_0' must be positive but is {W_0}")
    if not I > 0:
        raise ValueError(f"'I' must be positive but is {I}")
    t_half = I * omega_0**2 / W_0
    return omega_0 / (1.0 + t / t_half)
