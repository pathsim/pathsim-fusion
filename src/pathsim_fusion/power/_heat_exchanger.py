#########################################################################################
##
##          Counterflow Heat Exchanger, Effectiveness-NTU (power/_heat_exchanger.py)
##
#########################################################################################

"""Physics of a counterflow heat exchanger with wall heat capacity, as pure functions.

The duty of a counterflow exchanger follows from its conductance and the two
capacity rates by the effectiveness-NTU method, so part-load behaviour comes
out right when either flow changes. The heat capacity of the tube wall delays
the duty; a first-order lag with the time constant of the wall between its
two films adds that delay. This is the L1-A model of BoP-4. The lag is an
approximation: one time constant cannot give the two outlets different delays.

A single isothermal wall node is not used: it cannot reproduce a temperature
cross, where the cold stream leaves hotter than the hot stream, which the
ARC intermediate exchanger has (water out at 853 K, FLiBe out at 800 K).

The functions take and return SI values, assume constant heat capacities, and
accept NumPy arrays. An exchanger block with fluid ports wraps them once the
thermal-fluid stream convention is decided. pathsim-chem's ``HeatExchanger``
is the n-cell alternative for resolved profiles.

This module is a provisional home: where shared physics functions live is
decided at the hackathon.
"""

# IMPORTS ===============================================================================

import numpy as np

# FUNCTIONS =============================================================================


def effectiveness_counterflow(NTU, C_r):
    """Effectiveness of a counterflow heat exchanger.

    .. math::

        \\varepsilon = \\frac{1 - \\exp[-(1 - C_r) NTU]}
            {1 - C_r \\exp[-(1 - C_r) NTU]}

    with :math:`NTU = UA / C_{min}` and :math:`C_r = C_{min} / C_{max}`
    (Lienhard and Lienhard, A Heat Transfer Textbook, 6th ed., 2024, eqs. 3.18
    and 3.21). For balanced streams, :math:`C_r = 1`, the limit
    :math:`\\varepsilon = NTU / (1 + NTU)` is used.

    Parameters
    ----------
    NTU : float | array
        Number of transfer units [-]. Must be non-negative.
    C_r : float | array
        Capacity rate ratio, smaller over larger [-]. Must be between 0 and 1.

    Returns
    -------
    eps : float | array
        Effectiveness [-]
    """
    NTU = np.asarray(NTU, dtype=float)
    C_r = np.asarray(C_r, dtype=float)
    if not np.all(NTU >= 0):
        raise ValueError(f"'NTU' must be non-negative but is {NTU}")
    if not np.all((C_r >= 0) & (C_r <= 1)):
        raise ValueError(f"'C_r' must be between 0 and 1 but is {C_r}")

    # written with d = 1 - C_r and a = 1 - exp(-d NTU) to avoid cancellation
    # at small NTU and near-balanced streams; d = 0 is the balanced limit
    d = 1.0 - C_r
    a = -np.expm1(-d * NTU)
    with np.errstate(invalid="ignore", divide="ignore"):
        eps = a / (d + (1.0 - d) * a)
    return np.where(d == 0.0, NTU / (1.0 + NTU), np.where(NTU == 0.0, 0.0, eps))


def overall_conductance(hA_h, hA_c, R_wall=0.0, R_gap=0.0):
    """Overall conductance of an exchanger from its thermal resistances in series.

    .. math::

        \\frac{1}{UA} = \\frac{1}{h_h A_h} + R_{wall} + R_{gap}
            + \\frac{1}{h_c A_c}

    The gap resistance covers a double-walled tube with a swept gap, as in the
    ARC design with a helium gap as tritium barrier.

    Parameters
    ----------
    hA_h : float | array
        Hot-side film conductance [W/K]. Must be positive.
    hA_c : float | array
        Cold-side film conductance [W/K]. Must be positive.
    R_wall : float | array
        Wall conduction resistance [K/W]. Must be non-negative.
    R_gap : float | array
        Gap resistance of a double wall [K/W]. Must be non-negative.

    Returns
    -------
    UA : float | array
        Overall conductance [W/K]
    """
    if not np.all(np.asarray(hA_h) > 0):
        raise ValueError(f"'hA_h' must be positive but is {hA_h}")
    if not np.all(np.asarray(hA_c) > 0):
        raise ValueError(f"'hA_c' must be positive but is {hA_c}")
    if not np.all(np.asarray(R_wall) >= 0):
        raise ValueError(f"'R_wall' must be non-negative but is {R_wall}")
    if not np.all(np.asarray(R_gap) >= 0):
        raise ValueError(f"'R_gap' must be non-negative but is {R_gap}")
    return 1.0 / (1.0 / hA_h + R_wall + R_gap + 1.0 / hA_c)


def counterflow_duty(T_h_in, T_c_in, C_h, C_c, UA):
    """Duty and outlet temperatures of a counterflow exchanger.

    .. math::

        Q = \\varepsilon\\, C_{min} (T_{h,in} - T_{c,in}), \\qquad
        T_{h,out} = T_{h,in} - \\frac{Q}{C_h}, \\qquad
        T_{c,out} = T_{c,in} + \\frac{Q}{C_c}

    with :math:`\\varepsilon` from :func:`effectiveness_counterflow`
    (Lienhard 2024, eqs. 3.16 and 3.17). A cold stream hotter than the hot
    stream gives a negative duty: heat then flows the other way.

    Parameters
    ----------
    T_h_in : float | array
        Hot-stream inlet temperature [K].
    T_c_in : float | array
        Cold-stream inlet temperature [K].
    C_h : float | array
        Hot-stream capacity rate, mass flow times heat capacity [W/K]. Must be
        positive.
    C_c : float | array
        Cold-stream capacity rate [W/K]. Must be positive.
    UA : float | array
        Overall conductance [W/K]. Must be non-negative.

    Returns
    -------
    Q : float | array
        Duty, heat from the hot to the cold stream [W]
    T_h_out : float | array
        Hot-stream outlet temperature [K]
    T_c_out : float | array
        Cold-stream outlet temperature [K]
    """
    C_h, C_c = np.asarray(C_h, dtype=float), np.asarray(C_c, dtype=float)
    if not np.all(C_h > 0):
        raise ValueError(f"'C_h' must be positive but is {C_h}")
    if not np.all(C_c > 0):
        raise ValueError(f"'C_c' must be positive but is {C_c}")
    if not np.all(np.asarray(UA) >= 0):
        raise ValueError(f"'UA' must be non-negative but is {UA}")

    C_min, C_max = np.minimum(C_h, C_c), np.maximum(C_h, C_c)
    eps = effectiveness_counterflow(UA / C_min, C_min / C_max)
    Q = eps * C_min * (T_h_in - T_c_in)
    return Q, T_h_in - Q / C_h, T_c_in + Q / C_c


def ntu_counterflow(eps, C_r):
    """Number of transfer units that a counterflow exchanger needs for an effectiveness.

    Inverts :func:`effectiveness_counterflow`:

    .. math::

        NTU = \\frac{1}{1 - C_r}
            \\ln\\left( \\frac{1 - C_r \\varepsilon}{1 - \\varepsilon} \\right)

    with the balanced limit :math:`NTU = \\varepsilon / (1 - \\varepsilon)`.
    Used to size the conductance from a design point.

    Parameters
    ----------
    eps : float | array
        Effectiveness [-]. Must be in [0, 1).
    C_r : float | array
        Capacity rate ratio, smaller over larger [-]. Must be between 0 and 1.

    Returns
    -------
    NTU : float | array
        Number of transfer units [-]
    """
    eps = np.asarray(eps, dtype=float)
    C_r = np.asarray(C_r, dtype=float)
    if not np.all((eps >= 0) & (eps < 1)):
        raise ValueError(f"'eps' must be in [0, 1) but is {eps}")
    if not np.all((C_r >= 0) & (C_r <= 1)):
        raise ValueError(f"'C_r' must be between 0 and 1 but is {C_r}")

    # log((1 - C_r eps) / (1 - eps)) = log1p(d eps / (1 - eps)) with d = 1 - C_r
    d = 1.0 - C_r
    x = eps / (1.0 - eps)
    with np.errstate(invalid="ignore", divide="ignore"):
        ntu = np.log1p(d * x) / d
    return np.where(d == 0.0, x, ntu)


def log_mean_temperature_difference(dT_a, dT_b):
    """Log mean temperature difference between the two ends of an exchanger.

    .. math::

        \\Delta T_{lm} = \\frac{\\Delta T_a - \\Delta T_b}
            {\\ln(\\Delta T_a / \\Delta T_b)}

    (Lienhard 2024, eq. 3.13), with the limit :math:`\\Delta T_a` when both
    ends are equal. For counterflow, :math:`Q = UA\\, \\Delta T_{lm}` with the
    hot-inlet and hot-outlet end differences.

    Parameters
    ----------
    dT_a : float | array
        Temperature difference at one end [K]. Must be positive.
    dT_b : float | array
        Temperature difference at the other end [K]. Must be positive.

    Returns
    -------
    dT_lm : float | array
        Log mean temperature difference [K]
    """
    dT_a, dT_b = np.asarray(dT_a, dtype=float), np.asarray(dT_b, dtype=float)
    if not np.all(dT_a > 0):
        raise ValueError(f"'dT_a' must be positive but is {dT_a}")
    if not np.all(dT_b > 0):
        raise ValueError(f"'dT_b' must be positive but is {dT_b}")

    # log(dT_a / dT_b) as log1p of the relative difference, exact near equal ends
    diff = dT_a - dT_b
    with np.errstate(invalid="ignore", divide="ignore"):
        dT_lm = diff / np.log1p(diff / dT_b)
    return np.where(diff == 0.0, dT_a, dT_lm)


def wall_time_constant(M_w, c_w, hA_h, hA_c):
    """Time constant of a lumped tube wall between its two films.

    A wall of heat capacity :math:`M_w c_w` between two fluids at fixed
    temperatures relaxes as

    .. math::

        M_w c_w \\frac{dT_w}{dt} = h_h A_h (T_h - T_w) - h_c A_c (T_w - T_c)

    with the time constant

    .. math::

        \\tau_w = \\frac{M_w c_w}{h_h A_h + h_c A_c}

    which is the lag :func:`duty_rate` applies to the exchanger duty.

    Parameters
    ----------
    M_w : float
        Wall mass [kg]. Must be positive.
    c_w : float
        Wall specific heat capacity [J/(kg K)]. Must be positive.
    hA_h : float
        Hot-side film conductance [W/K]. Must be positive.
    hA_c : float
        Cold-side film conductance [W/K]. Must be positive.

    Returns
    -------
    tau_w : float
        Wall time constant [s]
    """
    for name, value in [("M_w", M_w), ("c_w", c_w), ("hA_h", hA_h), ("hA_c", hA_c)]:
        if not value > 0:
            raise ValueError(f"'{name}' must be positive but is {value}")
    return M_w * c_w / (hA_h + hA_c)


def duty_rate(Q_lag, Q, tau_w):
    """Rate of change of the exchanger duty delayed by the wall heat capacity.

    .. math::

        \\tau_w \\frac{dQ_{lag}}{dt} = Q - Q_{lag}

    where :math:`Q` is the quasi-static duty of :func:`counterflow_duty` and
    :math:`\\tau_w` the wall time constant of :func:`wall_time_constant`.

    Parameters
    ----------
    Q_lag : float | array
        Delayed duty, the state [W].
    Q : float | array
        Quasi-static duty [W].
    tau_w : float
        Wall time constant [s]. Must be positive.

    Returns
    -------
    dQ_lag_dt : float | array
        Rate of change of the delayed duty [W/s]
    """
    if not tau_w > 0:
        raise ValueError(f"'tau_w' must be positive but is {tau_w}")
    return (Q - Q_lag) / tau_w
