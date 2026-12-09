#########################################################################################
##
##                            L1 Plasma Burn Relations Block
##                 (tritium/fc_01_plasma/l1_plasma_burn_relations.py)
##
##          Level 1 plasma (FC-1): steady burn and exhaust split of the injected
##                         tritium through the tritium burn efficiency.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from pathsim.blocks import Function

# BLOCKS ================================================================================


class PlasmaBurnRelations(Function):
    """Plasma burn relations: injected tritium split into burn, exhaust and implantation.

    The core and divertor plasma are taken in steady state. Of the tritium
    injected into the vacuum chamber, the share burned is the tritium burn
    efficiency (Eq. 4 of [1]_, Eq. 7 of [2]_):

    .. math::

        \\mathrm{TBE} = \\frac{\\dot N_{T,burn}}{\\dot N_{T,in}}

    which equals the product :math:`\\eta_f f_b` of the plasma fuelling
    efficiency and the burn fraction (Sec. 1.1 of [1]_). It is not the
    pellet-line efficiency of the fuelling system (FC-2). The fractions
    :math:`f_{FW}` and :math:`f_{div}` implant in the first wall and the
    divertor, and the rest leaves with the divertor exhaust (Eq. A.8 of
    [1]_):

    .. math::

        \\dot N_{T,exh} = (1 - \\mathrm{TBE} - f_{FW} - f_{div}) \\dot N_{T,in}

    Each burned T atom makes one He atom, which leaves with the exhaust
    (Eq. 2 of [2]_). The block has no inventory and outputs follow the input
    at once. TBE is a parameter here; its dependence on the divertor helium
    fraction and the pumping speeds (Eq. 13 of [2]_) is not part of the
    block. The corrigendum [3]_ corrects Eq. 31 of [2]_, which the block
    does not use.

    Parameters
    ----------
    burn_efficiency : float
        Tritium burn efficiency, TBE [-]. ARC case: 0.02 (Table 3 of [1]_).
    first_wall_fraction : float
        Fraction of the injected tritium that implants in the first wall [-].
        ARC case: :math:`f_{p \\to 3} = 10^{-4}` (Table A.13 of [1]_).
    divertor_fraction : float
        Fraction of the injected tritium that implants in the divertor [-].
        ARC case: :math:`f_{p \\to 4} = 10^{-4}` (Table A.13 of [1]_).

    Inputs
    ------
    t_injected
        Tritium injected into the vacuum chamber [mol/s].

    Outputs
    -------
    burn_rate
        Tritium burned, equal to the fusion reaction rate [mol/s].
    exhaust_t
        Unburned tritium leaving with the divertor exhaust [mol/s].
    exhaust_he
        Helium ash leaving with the divertor exhaust [mol/s].
    first_wall
        Tritium implanted in the first wall [mol/s].
    divertor
        Tritium implanted in the divertor [mol/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    .. [2] Whyte, D. G., et al. (2023). "Tritium burn efficiency in
           deuterium-tritium magnetic fusion". Nuclear Fusion, 63(12),
           126019. :doi:`10.1088/1741-4326/acf3fb`
    .. [3] Whyte, D. G., et al. (2024). "Corrigendum: Tritium burn efficiency
           in deuterium-tritium magnetic fusion (2023 Nucl. Fusion 63
           126019)". Nuclear Fusion, 64(9), 099501.
           :doi:`10.1088/1741-4326/ad6337`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "t_injected": 0,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "burn_rate": 0,
        "exhaust_t": 1,
        "exhaust_he": 2,
        "first_wall": 3,
        "divertor": 4,
    }

    def __init__(
        self,
        burn_efficiency: float,
        first_wall_fraction: float,
        divertor_fraction: float,
    ):

        # store parameters
        self.burn_efficiency = burn_efficiency
        self.first_wall_fraction = first_wall_fraction
        self.divertor_fraction = divertor_fraction

        # split of the injected tritium
        def _fn(t_injected: float) -> tuple[float, float, float, float, float]:
            burn = self.burn_efficiency * t_injected
            to_first_wall = self.first_wall_fraction * t_injected
            to_divertor = self.divertor_fraction * t_injected
            exhaust = t_injected - burn - to_first_wall - to_divertor
            return burn, exhaust, burn, to_first_wall, to_divertor

        super().__init__(func=_fn)
