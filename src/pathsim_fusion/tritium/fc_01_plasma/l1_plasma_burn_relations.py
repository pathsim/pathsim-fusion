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
    efficiency (Meschini et al., Nucl. Fusion 63, 126005 (2023), Eq. 6):

    .. math::

        \\mathrm{TBE} = \\frac{\\dot N_{T,burn}}{\\dot N_{T,in}}

    which is the product :math:`\\eta_f f_b` of the plasma fuelling efficiency
    and the burn fraction. It is not the pellet-line efficiency of the
    fuelling system (FC-2). The fractions :math:`f_{FW}` and :math:`f_{div}`
    implant in the first wall and the divertor, and the rest leaves with the
    divertor exhaust (Meschini 2023, Eq. A.8):

    .. math::

        \\dot N_{T,exh} = (1 - \\mathrm{TBE} - f_{FW} - f_{div}) \\dot N_{T,in}

    Each burned T atom makes one He atom, which leaves with the exhaust. The
    block has no inventory and outputs follow the input at once.

    Parameters
    ----------
    burn_efficiency : float
        Tritium burn efficiency, TBE [-].
    first_wall_fraction : float
        Fraction of the injected tritium that implants in the first wall [-].
    divertor_fraction : float
        Fraction of the injected tritium that implants in the divertor [-].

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
