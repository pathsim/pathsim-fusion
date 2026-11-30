#########################################################################################
##
##             Steady Reheat-Regenerative Rankine Cycle (power/_rankine.py)
##
#########################################################################################

"""Design-point heat balance of a reheat, regenerative steam Rankine cycle.

A plain function that closes mass and energy over the cycle at one operating
point, with IAPWS-IF97 water properties. The structure follows the ARC
Rankine cycle of Colliva et al. (Sustainability 16, 7480, 2024, Fig. 5):

- steam generator to live steam at :math:`(p_1, T_1)`;
- HP turbine to the reheat pressure, reheat to :math:`T_{rh}`, IP turbine,
  LP turbine to the exhaust pressure;
- condenser to saturated liquid, condensate pump, low-pressure feedwater
  heaters, feed pump, high-pressure feedwater heaters, back to the steam
  generator.

Each turbine section expands stage by stage between its extraction
pressures with the same isentropic efficiency. Each feedwater heater brings
the feedwater to the saturation temperature of its extraction steam, less a
terminal temperature difference, and its drain joins the feedwater: a closed
heater whose drain is pumped forward, which is thermodynamically an open
heater. The extraction flows follow from the heater energy balances, so the
section flows and powers come out of the calculation. Drain pump work is
neglected.

Simplifications against the ARC flowsheet: reheat heat comes from outside
the cycle (in ARC, live steam heats the reheater and then the top preheater),
and the condensate pump delivers above the highest low-pressure extraction
pressure so that every heater outlet stays liquid.

This module is a provisional home: where shared physics functions live is
decided at the hackathon. It needs the ``water`` extra.
"""

# IMPORTS ===============================================================================

from ..properties._water import T_ph, T_sat, h_ps, props_pT, s_ph

# FUNCTIONS =============================================================================


def _expand(p_in, h_in, p_out, eta):
    """Outlet enthalpy of an expansion from (p_in, h_in) to p_out with efficiency eta."""
    h_is = h_ps(p_out, s_ph(p_in, h_in))
    return h_in - eta * (h_in - h_is)


def _pump(p_in, h_in, p_out, eta):
    """Outlet enthalpy of a liquid pump from (p_in, h_in) to p_out with efficiency eta."""
    h_is = h_ps(p_out, s_ph(p_in, h_in))
    return h_in + (h_is - h_in) / eta


def reheat_rankine(
    m_steam=344.0,
    p_live=250e5,
    T_live=813.15,
    p_reheat=60e5,
    T_reheat=773.15,
    p_lp_in=5e5,
    p_exhaust=0.0495e5,
    p_cond=0.045e5,
    eta_hp=0.874,
    eta_ip=0.869,
    eta_lp=0.85,
    extractions=(1.5e5, 2.2e5, 4.3e5, 6e5, 7.5e5, 100e5),
    n_lp_heaters=4,
    p_condensate=10e5,
    dT_heater=0.0,
    eta_pump=0.85,
    eta_gen=0.985,
):
    """Heat balance of a reheat, regenerative Rankine cycle at its design point.

    Solves the cycle described in the module docstring and returns its state
    points, flows, powers and efficiencies. The cycle closes energy exactly:

    .. math::

        Q_{sg} + Q_{rh} + W_{pump} = W_{turbine} + Q_{cond}

    and the electrical powers follow Colliva et al. (2024, eqs. 1 to 4):

    .. math::

        W_{gross} = \\eta_{gen} W_{turbine}, \\qquad
        W_{net} = W_{gross} - W_{pump}, \\qquad
        \\eta_{net} = \\frac{W_{net}}{Q_{sg} + Q_{rh}}

    The defaults are the ARC Rankine cycle of Colliva et al. (2024, Tables 2
    to 4 and 7): 344 kg/s of live steam at 250 bar and 540 °C, reheat at
    60 bar to 500 °C, sections ending at 60, 5 and 0.0495 bar with the
    reported mean efficiencies 87.4, 86.9 and 85 %, condenser outlet at
    0.045 bar, the six extraction pressures of Table 3, pump efficiency 0.85
    and generator efficiency 0.985.

    Parameters
    ----------
    m_steam : float
        Live steam (and feedwater) mass flow [kg/s]. Must be positive.
    p_live : float
        Live steam pressure, also the feedwater pressure after the feed pump
        [Pa].
    T_live : float
        Live steam temperature [K].
    p_reheat : float
        HP outlet and reheat pressure [Pa]. Must be below ``p_live``.
    T_reheat : float
        Reheat outlet temperature [K].
    p_lp_in : float
        IP outlet and LP inlet pressure [Pa]. Must be below ``p_reheat``.
    p_exhaust : float
        LP exhaust pressure [Pa]. Must be below ``p_lp_in``.
    p_cond : float
        Condenser outlet pressure, saturated liquid [Pa]. Must not exceed
        ``p_exhaust``.
    eta_hp : float
        HP section isentropic efficiency [-]. Must be in (0, 1].
    eta_ip : float
        IP section isentropic efficiency [-]. Must be in (0, 1].
    eta_lp : float
        LP section isentropic efficiency [-]. Must be in (0, 1].
    extractions : list[float]
        Extraction pressures, one feedwater heater each [Pa]. Each must lie
        strictly between ``p_exhaust`` and ``p_live`` and differ from the
        section end pressures.
    n_lp_heaters : int
        Number of heaters, counted from the lowest pressure, ahead of the feed
        pump.
    p_condensate : float
        Condensate pump outlet pressure, the feedwater pressure in the
        low-pressure heaters [Pa].
    dT_heater : float
        Terminal temperature difference of every heater [K]. Must be
        non-negative.
    eta_pump : float
        Pump isentropic efficiency [-]. Must be in (0, 1].
    eta_gen : float
        Generator efficiency [-]. Must be in (0, 1].

    Returns
    -------
    result : dict
        ``h_live``, ``h_hp_out``, ``h_reheat``, ``h_exhaust``, ``h_cond``,
        ``h_feed`` [J/kg] (``h_feed`` is the steam generator inlet);
        ``T_feed`` [K]; ``m_extraction`` (list, by rising pressure),
        ``m_reheat``, ``m_exhaust`` [kg/s]; ``W_hp``, ``W_ip``, ``W_lp``,
        ``W_turbine``, ``W_pump``, ``W_gross``, ``W_net``, ``Q_sg``, ``Q_rh``,
        ``Q_cond`` [W]; ``eta_gross``, ``eta_net`` [-].
    """

    # input validation
    if not m_steam > 0:
        raise ValueError(f"'m_steam' must be positive but is {m_steam}")
    if not p_live > p_reheat > p_lp_in > p_exhaust >= p_cond > 0:
        raise ValueError(
            "pressures must fall 'p_live' > 'p_reheat' > 'p_lp_in' > 'p_exhaust' "
            f">= 'p_cond' > 0 but are {p_live}, {p_reheat}, {p_lp_in}, "
            f"{p_exhaust}, {p_cond}"
        )
    for name, value in [
        ("eta_hp", eta_hp),
        ("eta_ip", eta_ip),
        ("eta_lp", eta_lp),
        ("eta_pump", eta_pump),
        ("eta_gen", eta_gen),
    ]:
        if not 0 < value <= 1:
            raise ValueError(f"'{name}' must be in (0, 1] but is {value}")
    if not dT_heater >= 0:
        raise ValueError(f"'dT_heater' must be non-negative but is {dT_heater}")

    p_ext = sorted(extractions)
    if len(set(p_ext)) != len(p_ext):
        raise ValueError(f"'extractions' must be distinct but are {extractions}")
    for p in p_ext:
        if not p_exhaust < p < p_live or p in (p_reheat, p_lp_in):
            raise ValueError(
                f"extraction pressure {p} must lie between 'p_exhaust' and "
                "'p_live' and differ from the section end pressures"
            )
    if not 0 <= n_lp_heaters <= len(p_ext):
        raise ValueError(
            f"'n_lp_heaters' must be between 0 and {len(p_ext)} but is {n_lp_heaters}"
        )
    for p in p_ext[:n_lp_heaters]:
        if not p < p_condensate:
            raise ValueError(
                f"low-pressure extraction {p} must be below 'p_condensate' "
                f"{p_condensate}, or its heater outlet would boil"
            )

    # turbine expansion line: (pressure, enthalpy) at every node, by section
    h_live = props_pT(p_live, T_live)[1]
    h_reheat = props_pT(p_reheat, T_reheat)[1]
    sections = [
        (p_live, h_live, p_reheat, eta_hp),
        (p_reheat, h_reheat, p_lp_in, eta_ip),
        (p_lp_in, None, p_exhaust, eta_lp),
    ]
    h_ext = {}
    segments = []  # (section index, p_in, h_in, p_out, h_out)
    h_out = h_live
    for k, (p_in, h_in, p_out, eta) in enumerate(sections):
        h_in = h_out if h_in is None else h_in
        nodes = [p for p in reversed(p_ext) if p_out < p < p_in] + [p_out]
        p_a, h_a = p_in, h_in
        for p_b in nodes:
            h_b = _expand(p_a, h_a, p_b, eta)
            segments.append((k, p_a, h_a, p_b, h_b))
            if p_b in p_ext:
                h_ext[p_b] = h_b
            p_a, h_a = p_b, h_b
        h_out = h_a
        if k == 0:
            h_hp_out = h_out
    h_exhaust = h_out

    # feedwater train from the condenser up, enthalpies only
    h_cond = props_pT(p_cond, float(T_sat(p_cond)) - 1e-6)[1]
    h_fw_in, h_fw_out = [], []  # feedwater enthalpy entering and leaving each heater
    h = _pump(p_cond, h_cond, p_condensate, eta_pump)
    dh_condensate_pump = h - h_cond
    dh_feed_pump = 0.0
    p_fw = p_condensate
    for i, p in enumerate(p_ext + [None]):
        if i == n_lp_heaters:
            h_new = _pump(p_fw, h, p_live, eta_pump)
            dh_feed_pump = h_new - h
            h, p_fw = h_new, p_live
        if p is None:
            break
        h_fw_in.append(h)
        h_new = props_pT(p_fw, float(T_sat(p)) - dT_heater)[1]
        if not h_new > h:
            raise ValueError(
                f"the heater on extraction {p} Pa would not heat the feedwater: "
                "its saturation temperature less 'dT_heater' is below the inlet"
            )
        h = h_new
        h_fw_out.append(h)
    h_feed = h

    # extraction flows from the heater balances, top heater down
    m_ext = [0.0] * len(p_ext)
    m_fw = m_steam
    for i in reversed(range(len(p_ext))):
        h_s = h_ext[p_ext[i]]
        m_ext[i] = m_fw * (h_fw_out[i] - h_fw_in[i]) / (h_s - h_fw_in[i])
        m_fw -= m_ext[i]
    m_exhaust = m_fw

    # pump power: condensate pump carries the exhaust flow, feed pump also the
    # drains of the low-pressure heaters
    m_feed_pump = m_exhaust + sum(m_ext[:n_lp_heaters])
    W_pump = m_exhaust * dh_condensate_pump + m_feed_pump * dh_feed_pump

    # turbine powers, flow falling at every extraction
    W = [0.0, 0.0, 0.0]
    m = m_steam
    for k, _, h_a, p_b, h_b in segments:
        W[k] += m * (h_a - h_b)
        if p_b in p_ext:
            m -= m_ext[p_ext.index(p_b)]
        if k == 0 and p_b == p_reheat:
            m_reheat = m

    # heat flows and efficiencies
    Q_sg = m_steam * (h_live - h_feed)
    Q_rh = m_reheat * (h_reheat - h_hp_out)
    Q_cond = m_exhaust * (h_exhaust - h_cond)
    W_turbine = sum(W)
    W_gross = eta_gen * W_turbine
    W_net = W_gross - W_pump
    Q_in = Q_sg + Q_rh

    return {
        "h_live": h_live,
        "h_hp_out": h_hp_out,
        "h_reheat": h_reheat,
        "h_exhaust": h_exhaust,
        "h_cond": h_cond,
        "h_feed": h_feed,
        "T_feed": T_ph(p_live, h_feed),
        "m_extraction": m_ext,
        "m_reheat": m_reheat,
        "m_exhaust": m_exhaust,
        "W_hp": W[0],
        "W_ip": W[1],
        "W_lp": W[2],
        "W_turbine": W_turbine,
        "W_pump": W_pump,
        "W_gross": W_gross,
        "W_net": W_net,
        "Q_sg": Q_sg,
        "Q_rh": Q_rh,
        "Q_cond": Q_cond,
        "eta_gross": W_gross / Q_in,
        "eta_net": W_net / Q_in,
    }
