"""
Helpers that several blocks of the toolbox share, so that each concept has one
implementation.
"""

import numpy as np


def wall_flux(
    concentration: np.ndarray,
    mass_transfer_coefficient: float,
    permeability: float,
    wall_thickness: float,
    solubility_law: str,
    solubility: float,
    back_pressure: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Flux of tritium from a liquid through its boundary film and a wall into a gas.

    The film carries :math:`k (c - c_i)` to the wall surface, where the liquid
    is at :math:`c_i`, and the diffusion-limited wall carries
    :math:`\\beta (\\sqrt{p_i} - \\sqrt{p})` with :math:`\\beta = P_m / \\delta`
    into the gas at the partial pressure :math:`p` behind it, zero for vacuum.
    For a tube, the effective thickness is :math:`\\delta = r_i \\ln(r_o / r_i)`
    (Eqs. 4 and 5 of [1]_). For a Sieverts liquid such as PbLi,
    :math:`c_i = K_S \\sqrt{p_i}` and the flux is linear, which is Eq. 8 of
    [1]_ with :math:`\\zeta = \\beta / (k K_S)` for vacuum:

    .. math::

        J = \\frac{k \\beta}{k K_S + \\beta} \\left( c - K_S \\sqrt{p} \\right)

    For a Henry liquid such as FLiBe, :math:`c_i = K_H p_i` (Eq. 8 of [2]_),
    and the flux is the positive root of the quadratic in :math:`\\sqrt{p_i}`
    of Eq. 9 of [2]_, written without cancellation at small :math:`c`:

    .. math::

        J = \\frac{2 k \\beta (c - K_H p)}{\\beta + 2 k K_H \\sqrt{p}
        + \\sqrt{\\beta^2 + 4 k K_H (\\beta \\sqrt{p} + k c)}}

    Both are smooth through :math:`c = 0`. An impermeable wall,
    :math:`P_m = 0`, gives no flux. The derivative with respect to :math:`p`
    holds the slope of :math:`\\sqrt{p}`, which is unbounded at :math:`p = 0`
    and left out there. The sources treat a vacuum behind the wall; the back
    pressure :math:`p` is own construction.

    Parameters
    ----------
    concentration : array[float]
        Tritium concentration in the bulk liquid [mol/m3].
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s].
    permeability : float
        Permeability of the wall [mol/m/s/Pa^0.5].
    wall_thickness : float
        Effective wall thickness [m].
    solubility_law : str
        Solubility law of the liquid, ``"henry"`` or ``"sieverts"``.
    solubility : float
        Henry constant [mol/m3/Pa] or Sieverts constant [mol/m3/Pa^0.5].
    back_pressure : float
        Tritium partial pressure behind the wall [Pa], 0 for vacuum.

    Returns
    -------
    flux : array[float]
        Flux through the wall [mol/m2/s].
    derivative : array[float]
        Derivative of the flux with respect to the concentration [m/s].
    pressure_derivative : array[float]
        Derivative of the flux with respect to the back pressure [mol/m2/s/Pa].

    References
    ----------
    .. [1] Humrickhouse, P. W., and Merrill, B. J. (2015). "Vacuum Permeator
           Analysis for Extraction of Tritium from DCLL Blankets". Fusion
           Science and Technology, 68(2), 295-302. :doi:`10.13182/fst14-941`
    .. [2] Rader, J. D., Greenwood, M. S., and Humrickhouse, P. W. (2018).
           "Verification of Modelica-Based Models with Analytical Solutions
           for Tritium Diffusion". Nuclear Technology, 203(1), 58-65.
           :doi:`10.1080/00295450.2018.1431505`
    """
    c = np.asarray(concentration, dtype=float)
    k = mass_transfer_coefficient
    beta = permeability / wall_thickness
    s = np.sqrt(max(back_pressure, 0.0))
    ds_dp = 1 / (2 * s) if s > 0 else 0.0

    if solubility_law == "sieverts":
        conductance = k * beta / (k * solubility + beta)
        flux = conductance * (c - solubility * s)
        derivative = np.full_like(c, conductance)
        return flux, derivative, np.full_like(c, -conductance * solubility * ds_dp)

    k_h = solubility
    root = np.sqrt(beta**2 + 4 * k * k_h * (beta * s + k * c))
    denominator = beta + 2 * k * k_h * s + root
    # 0/0 only for an impermeable wall at zero concentration, where the flux is 0
    zero = np.zeros_like(c)
    flux = np.divide(
        2 * k * beta * (c - k_h * s**2),
        denominator,
        out=zero.copy(),
        where=denominator > 0,
    )
    derivative = np.divide(k * beta, root, out=zero.copy(), where=root > 0)
    pressure_derivative = np.divide(
        -k * k_h * (beta + 2 * flux * ds_dp), root, out=zero.copy(), where=root > 0
    )
    return flux, derivative, pressure_derivative


def kremser_factor(absorption_factor: float, n_stages: int) -> float:
    """Decontamination factor of a countercurrent column with a clean liquid feed.

    For ``n_stages`` equilibrium stages with the absorption factor
    :math:`A = \\alpha L / G` and a tritium-free liquid at the top, the
    Kremser equation gives the ratio of the tritium entering with the gas to
    the tritium leaving with it:

    .. math::

        DF = \\sum_{j=0}^{N} A^j = \\frac{A^{N+1} - 1}{A - 1}

    Here :math:`\\alpha` is the equilibrium separation factor, liquid over
    gas, and :math:`A = \\alpha / \\lambda` with the flow ratio
    :math:`\\lambda = G / L` of [1]_. The closed form follows from the number
    of theoretical plates of Eq. 2 of [1]_ with the mass balance of Eq. 3 of
    [1]_ and a tritium-free liquid feed. The sum is exact at :math:`A = 1`,
    where it is :math:`N + 1`.

    Parameters
    ----------
    absorption_factor : float
        Absorption factor of a stage [-].
    n_stages : int
        Number of equilibrium stages [-].

    Returns
    -------
    float
        Decontamination factor [-].

    References
    ----------
    .. [1] Perevezentsev, A. N., Bell, A. C., Andreev, B. M., Rozenkevich,
           M. B., Pak, Yu. S., and Ovcharov, A. V. (2009). "Wet Scrubber
           Column for Air Detritiation". Fusion Science and Technology,
           56(4), 1455-1461. :doi:`10.13182/fst56-1455`
    """
    return float(np.sum(absorption_factor ** np.arange(n_stages + 1)))


def surface_wall_flux(
    partial_pressure: float,
    permeability: float,
    wall_thickness: float,
    solubility: float,
    recombination_coefficient: float,
    permeation_reduction_factor: float,
) -> tuple[float, float]:
    """Flux of tritium from a gas through a metal wall into a gas at zero partial pressure.

    The wall has dissociation and recombination at both surfaces and
    diffusion in between ([1]_, [2]_). With the dimensionless downstream
    concentration :math:`v`, the flux is (Eqs. 3 and 6 of [2]_)

    .. math::

        J = k_r K_S^2 \\, v^2 p

    where :math:`v` is the root in :math:`(0, 1/\\sqrt{2}]` of the quartic of
    Eq. 8 of [2]_, with the permeation parameter :math:`W` of [2]_:

    .. math::

        W^2 v^4 + 2 W v^3 + 2 v^2 = 1, \\qquad
        W = \\frac{\\mathrm{PRF} \\, k_r K_S^2 \\sqrt{p} \\, \\Delta x}{P_m}

    The quartic is increasing and convex in :math:`v > 0`, so Newton's method
    from :math:`v_0 = 1 / \\sqrt{\\max(2, W)}`, where it is not negative,
    decreases monotonically to the root and stops when it no longer
    decreases. For :math:`W \\gg 1` the flux is the diffusion-limited
    :math:`P_m \\sqrt{p} / (\\mathrm{PRF} \\, \\Delta x)`, and for
    :math:`W \\ll 1` the surface-limited :math:`k_r K_S^2 p / 2` (Eqs. 3.15
    and 3.16 of [1]_, Eqs. 9 and 10 of [2]_). As in [1]_, the permeation
    reduction factor divides the diffusion term only; carrying it into
    :math:`W` is own construction. The flux is smooth through :math:`p = 0`
    with the slope :math:`k_r K_S^2 / 2` and continues linearly below it.

    Parameters
    ----------
    partial_pressure : float
        Tritium partial pressure upstream of the wall [Pa].
    permeability : float
        Permeability of the wall [mol/m/s/Pa^0.5].
    wall_thickness : float
        Wall thickness [m].
    solubility : float
        Sieverts constant of the wall [mol/m3/Pa^0.5].
    recombination_coefficient : float
        Surface recombination coefficient of the wall [m4/mol/s].
    permeation_reduction_factor : float
        Permeation reduction factor of a barrier on the bulk, 1 for a bare wall [-].

    Returns
    -------
    flux : float
        Flux through the wall [mol/m2/s].
    derivative : float
        Derivative of the flux with respect to the partial pressure [mol/m2/s/Pa].

    References
    ----------
    .. [1] Franza, F. (2013). "Tritium transport analysis in HCPB DEMO blanket
           with the FUS-TPC Code". KIT Scientific Reports 7642, KIT Scientific
           Publishing, Karlsruhe. :doi:`10.5445/KSP/1000034375`
    .. [2] Alberghi, C., Candido, L., Utili, M., and Zucchetti, M. (2022).
           "Development of new analytical tools for tritium transport
           modelling". Fusion Engineering and Design, 177, 113083.
           :doi:`10.1016/j.fusengdes.2022.113083`
    """
    p = partial_pressure
    k_d = recombination_coefficient * solubility**2
    w = (
        permeation_reduction_factor
        * k_d
        * np.sqrt(max(p, 0.0))
        * wall_thickness
        / permeability
    )

    # monotone Newton iteration from above on the quartic
    v = 1 / np.sqrt(max(2.0, w))
    while True:
        residual = ((w * v + 2) * w * v + 2) * v**2 - 1
        slope = ((4 * w * v + 6) * w * v + 4) * v
        v_next = v - residual / slope
        if v_next >= v:
            break
        v = v_next

    a = w * v
    flux = k_d * v**2 * p
    derivative = k_d * v**2 * (a**2 + 2 * a + 2) / (2 * a**2 + 3 * a + 2)
    return float(flux), float(derivative)
