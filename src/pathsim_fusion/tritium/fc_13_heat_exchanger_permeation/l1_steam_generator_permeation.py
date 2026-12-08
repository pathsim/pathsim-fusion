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

# BLOCKS ================================================================================


class SteamGeneratorPermeation(Function):
    """Steam generator: tritium permeating from the coolant gas into the steam.

    Quasi-steady permeation through the steam generator wall, from the tritium
    partial pressure :math:`p` of the coolant gas into the steam, held at zero
    partial pressure (Franza 2013). The wall has dissociation and
    recombination at both surfaces and diffusion in between. The flux
    follows from the dimensionless downstream concentration :math:`v`, the
    positive root of the quartic of Alberghi et al. (2022):

    .. math::

        W^2 v^4 + 2 W v^3 + 2 v^2 = 1, \\qquad
        W = \\frac{\\mathrm{PRF} \\, k_r K_S^2 \\sqrt{p} \\, \\Delta x}{P_m}

    with the flux

    .. math::

        J = W v^2 \\, \\frac{P_m}{\\mathrm{PRF} \\, \\Delta x} \\sqrt{p}

    For :math:`W \\gg 1` this is the diffusion-limited flux
    :math:`P_m \\sqrt{p} / (\\mathrm{PRF} \\, \\Delta x)`, and for
    :math:`W \\ll 1` the surface-limited flux :math:`k_r K_S^2 p / 2`
    (Franza 2013 Eqs. 3.15 and 3.16), so no hard regime switch is needed. The
    permeation reduction factor applies to the diffusion branch only. A rough
    or oxidised surface is folded into :math:`k_r`.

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
    partial_pressure (0) : tritium partial pressure in the coolant gas [Pa]

    Outputs
    -------
    permeated (0) : tritium permeating into the steam [mol/s]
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
            return self.area * self.flux(partial_pressure)

        super().__init__(func=_fn)

    def transport_parameter(self, partial_pressure: float) -> float:
        """Permeation number W: surface-limited below 1, diffusion-limited above [-]."""
        return (
            self.permeation_reduction_factor
            * self.recombination_coefficient
            * self.solubility**2
            * np.sqrt(max(partial_pressure, 0.0))
            * self.wall_thickness
            / self.permeability
        )

    def flux(self, partial_pressure: float) -> float:
        """Flux through the wall at the partial pressure ``partial_pressure`` [mol/m2/s]."""
        p = max(partial_pressure, 0.0)
        if p == 0.0:
            return 0.0
        w = self.transport_parameter(p)
        roots = np.roots([w**2, 2 * w, 2.0, 0.0, -1.0])
        v = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
        flux_diffusion = (
            self.permeability
            / (self.permeation_reduction_factor * self.wall_thickness)
            * np.sqrt(p)
        )
        return float(w * v**2 * flux_diffusion)
