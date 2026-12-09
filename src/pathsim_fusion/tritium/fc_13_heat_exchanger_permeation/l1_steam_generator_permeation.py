#########################################################################################
##
##                          L1 Steam Generator Permeation Block
##     (tritium/fc_13_heat_exchanger_permeation/l1_steam_generator_permeation.py)
##
##        Level 1 heat exchanger permeation model (FC-13) for a gas-cooled plant:
##           tritium permeating from the coolant gas into the steam, no hold-up.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import Function

# FUNCTIONS =============================================================================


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
    diffusion in between (Franza 2013). With the dimensionless downstream
    concentration :math:`v`, the flux is

    .. math::

        J = k_r K_S^2 \\, v^2 p

    where :math:`v` is the root in :math:`(0, 1/\\sqrt{2}]` of the quartic of
    Alberghi et al. (2022):

    .. math::

        W^2 v^4 + 2 W v^3 + 2 v^2 = 1, \\qquad
        W = \\frac{\\mathrm{PRF} \\, k_r K_S^2 \\sqrt{p} \\, \\Delta x}{P_m}

    The quartic is increasing and convex in :math:`v > 0`, so Newton's method
    from :math:`v_0 = 1 / \\sqrt{\\max(2, W)}`, where it is not negative,
    decreases monotonically to the root and stops when it no longer
    decreases. For :math:`W \\gg 1` the flux is the diffusion-limited
    :math:`P_m \\sqrt{p} / (\\mathrm{PRF} \\, \\Delta x)`, and for
    :math:`W \\ll 1` the surface-limited :math:`k_r K_S^2 p / 2` (Franza 2013
    Eqs. 3.15 and 3.16). The flux is smooth through :math:`p = 0` with the
    slope :math:`k_r K_S^2 / 2` and continues linearly below it.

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


# BLOCKS ================================================================================


class SteamGeneratorPermeation(Function):
    """Steam generator: tritium permeating from the coolant gas into the steam.

    Quasi-steady permeation through the steam generator wall, from the tritium
    partial pressure :math:`p` of the coolant gas into the steam, held at zero
    partial pressure (Franza 2013). The wall has dissociation and
    recombination at both surfaces and diffusion in between, and the flux
    :math:`J(p)` is that of :func:`surface_wall_flux`: smooth from the
    surface-limited :math:`k_r K_S^2 p / 2` to the diffusion-limited
    :math:`P_m \\sqrt{p} / (\\mathrm{PRF} \\, \\Delta x)`, so no hard regime
    switch is needed. The permeation reduction factor applies to the
    diffusion branch only. A rough or oxidised surface is folded into
    :math:`k_r`.

    The block has no hold-up, so it does not keep the ports of the L0
    HeatExchangerPermeation. The partial pressure comes from the coolant, for
    example the ``partial_pressure`` output of a coolant purification block.

    Parameters
    ----------
    area : float
        Permeation area of the steam generator [m2].
    wall_thickness : float
        Wall thickness [m].
    permeability : float
        Permeability of the wall [mol/m/s/Pa^0.5].
    solubility : float
        Sieverts constant of the wall [mol/m3/Pa^0.5].
    recombination_coefficient : float
        Surface recombination coefficient of the wall [m4/mol/s].
    permeation_reduction_factor : float
        Permeation reduction factor of a wall barrier, 1 for a bare wall [-].

    Inputs
    ------
    partial_pressure
        Tritium partial pressure in the coolant gas [Pa].

    Outputs
    -------
    permeated
        Tritium permeating into the steam [mol/s].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "partial_pressure": 0,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "permeated": 0,
    }

    def __init__(
        self,
        area: float,
        wall_thickness: float,
        permeability: float,
        solubility: float,
        recombination_coefficient: float,
        permeation_reduction_factor: float,
    ):

        # store parameters
        self.area = area
        self.wall_thickness = wall_thickness
        self.permeability = permeability
        self.solubility = solubility
        self.recombination_coefficient = recombination_coefficient
        self.permeation_reduction_factor = permeation_reduction_factor

        # permeation rate through the whole wall
        def _fn(partial_pressure: float) -> float:
            flux, _ = self._flux(partial_pressure)
            return self.area * flux

        super().__init__(func=_fn)

    def _flux(self, partial_pressure: float) -> tuple[float, float]:
        """Flux into the steam [mol/m2/s] and its derivative [mol/m2/s/Pa]."""
        return surface_wall_flux(
            partial_pressure,
            self.permeability,
            self.wall_thickness,
            self.solubility,
            self.recombination_coefficient,
            self.permeation_reduction_factor,
        )
