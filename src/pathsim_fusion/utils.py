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
) -> tuple[np.ndarray, np.ndarray]:
    """Flux of tritium from a liquid through its boundary film and a wall into vacuum.

    The film carries :math:`k (c - c_i)` to the wall surface, where the liquid
    is at :math:`c_i`, and the diffusion-limited wall carries
    :math:`(P_m / \\delta) \\sqrt{p_i}` into vacuum. For a Sieverts liquid
    such as PbLi, :math:`c_i = K_S \\sqrt{p_i}` and the flux is linear
    (Humrickhouse and Merrill, Fusion Sci. Technol. 68, 295 (2015)):

    .. math::

        J = \\frac{k P_m}{k K_S \\delta + P_m} c

    For a Henry liquid such as FLiBe, :math:`c_i = K_H p_i` (Rader et al.,
    Nucl. Technol. 203, 58 (2018)). With :math:`b = P_m / (\\delta \\sqrt{K_H})`
    the flux is the positive root of the series resistance, written without
    cancellation at small :math:`c`:

    .. math::

        J = \\frac{2 k b c}{b + \\sqrt{b^2 + 4 k^2 c}}

    It is smooth through :math:`c = 0` and defined for
    :math:`c > -b^2 / (4 k^2)`. An impermeable wall, :math:`P_m = 0`, gives no
    flux.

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

    Returns
    -------
    flux : array[float]
        Flux into vacuum [mol/m2/s].
    derivative : array[float]
        Derivative of the flux with respect to the concentration [m/s].
    """
    c = np.asarray(concentration, dtype=float)
    k = mass_transfer_coefficient

    if solubility_law == "sieverts":
        conductance = (
            k * permeability / (k * solubility * wall_thickness + permeability)
        )
        return conductance * c, np.full_like(c, conductance)

    b = permeability / (wall_thickness * np.sqrt(solubility))
    root = np.sqrt(b**2 + 4 * k**2 * c)
    # 0/0 only for an impermeable wall at zero concentration, where the flux is 0
    flux = np.divide(2 * k * b * c, b + root, out=np.zeros_like(c), where=b + root > 0)
    derivative = np.divide(k * b, root, out=np.zeros_like(c), where=root > 0)
    return flux, derivative


def kremser_factor(absorption_factor: float, n_stages: int) -> float:
    """Decontamination factor of a countercurrent column with a clean liquid feed.

    For ``n_stages`` equilibrium stages with the absorption factor
    :math:`A = \\alpha L / G` and a tritium-free liquid at the top, the
    Kremser equation gives the ratio of the tritium entering with the gas to
    the tritium leaving with it:

    .. math::

        DF = \\sum_{j=0}^{N} A^j = \\frac{A^{N+1} - 1}{A - 1}

    The sum is exact at :math:`A = 1`, where it is :math:`N + 1`.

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
    """
    return float(np.sum(absorption_factor ** np.arange(n_stages + 1)))
