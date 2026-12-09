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

from pathsim.blocks import Function

from ...utils import surface_wall_flux

# BLOCKS ================================================================================


class SteamGeneratorPermeation(Function):
    """Steam generator: tritium permeating from the coolant gas into the steam.

    Quasi-steady permeation through the steam generator wall, from the tritium
    partial pressure :math:`p` of the coolant gas into the steam, held at zero
    partial pressure as in Sec. 3.3.4 of [1]_. The wall has dissociation and
    recombination at both surfaces and diffusion in between, and the flux
    :math:`J(p)` is that of :func:`pathsim_fusion.utils.surface_wall_flux`,
    the root of the quartic of Eq. 8 of [2]_. Its limits are the two models
    of [1]_, the diffusion-limited
    :math:`P_m \\sqrt{p} / (\\mathrm{PRF} \\, \\Delta x)` (Eq. 3.23) and the
    surface-limited :math:`k_r K_S^2 p / 2` (Eq. 3.24). [1]_ uses one of the two
    at a time; the flux of the block is smooth between them, so no regime
    switch is needed. As in [1]_, the permeation reduction factor applies to the
    diffusion branch only, and a rough or oxidised surface is folded into
    :math:`k_r`, which is :math:`\\sigma k_2` of Eq. 3.17 of [1]_.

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

    References
    ----------
    .. [1] Franza, F. (2013). "Tritium transport analysis in HCPB DEMO blanket
           with the FUS-TPC code". KIT Scientific Reports 7642, KIT Scientific
           Publishing. :doi:`10.5445/KSP/1000034375`
    .. [2] Alberghi, C., et al. (2022). "Development of new analytical tools for
           tritium transport modelling". Fusion Engineering and Design, 177,
           113083. :doi:`10.1016/j.fusengdes.2022.113083`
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
