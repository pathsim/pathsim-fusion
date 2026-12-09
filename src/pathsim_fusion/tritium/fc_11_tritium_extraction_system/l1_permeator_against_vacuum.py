#########################################################################################
##
##                           L1 Permeator Against Vacuum Block
##        (tritium/fc_11_tritium_extraction_system/l1_permeator_against_vacuum.py)
##
##        Level 1 tritium extraction technology (FC-11), with the ports of the L0
##           TritiumExtractionSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

import numpy as np

from ...utils import wall_flux
from .cell_chain import CellChain

# BLOCKS ================================================================================


class PermeatorAgainstVacuum(CellChain):
    """Permeator against vacuum: breeder flowing through tubes that tritium permeates.

    The liquid flows through ``n_tubes`` parallel tubes, split along their
    length into ``n_cells`` well-mixed cells. Tritium crosses the liquid film
    and the tube wall into vacuum. The state is the tritium concentration
    :math:`c_k` in each cell:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau} (c_{k-1} - c_k) - \\frac{4}{d_i} J(c_k)

    with :math:`\\tau = L / v`, the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q` and the flux :math:`J` through the wall. For
    a Sieverts liquid such as PbLi with a diffusion-limited wall (Eqs. 8 and
    9 of [1]_):

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{k_l K_S \\delta}

    and for a Henry liquid such as FLiBe (Eqs. 9 to 11 of [2]_):

    .. math::

        J = \\frac{2 k_l b c}{b + \\sqrt{b^2 + 4 k_l^2 c}}, \\qquad
        b = \\frac{P_m}{\\delta \\sqrt{K_H}}

    with the effective wall thickness
    :math:`\\delta = (d_i / 2) \\ln(d_o / d_i)`. The chain of cells is own
    construction. As ``n_cells`` grows, the steady efficiency tends to the
    closed forms of the axial balance, Eq. 19 of [1]_ and Eq. 17 of [2]_.

    Parameters
    ----------
    length : float
        Tube length [m].
    inner_diameter : float
        Tube inner diameter [m].
    outer_diameter : float
        Tube outer diameter [m].
    velocity : float
        Liquid velocity in the tubes [m/s].
    n_tubes : int
        Number of tubes in parallel [-].
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s].
    permeability : float
        Permeability of the tube wall [mol/m/s/Pa^0.5].
    solubility_law : str
        Solubility law of the liquid, ``"henry"`` or ``"sieverts"``.
    solubility : float
        Solubility of the liquid: the Henry constant [mol/m3/Pa] or the
        Sieverts constant [mol/m3/Pa^0.5], depending on ``solubility_law``.
    n_cells : int
        Number of cells along the tubes [-].
    initial_value : float
        Initial inventory, spread evenly over the cells [mol].

    Inputs
    ------
    inflows
        Tritium entering with the breeder, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the liquid [mol].
    extracted
        Tritium permeated into vacuum [mol/s].
    residual
        Tritium that leaves with the breeder [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].

    References
    ----------
    .. [1] Humrickhouse, P. W., and Merrill, B. J. (2015). "Vacuum Permeator
           Analysis for Extraction of Tritium from DCLL Blankets". Fusion
           Science and Technology, 68(2), 295-302. :doi:`10.13182/FST14-941`
    .. [2] Rader, J. D., Greenwood, M. S., and Humrickhouse, P. W. (2018).
           "Verification of Modelica-Based Models with Analytical Solutions for
           Tritium Diffusion". Nuclear Technology, 203(1), 58-65.
           :doi:`10.1080/00295450.2018.1431505`
    """

    def __init__(
        self,
        length: float,
        inner_diameter: float,
        outer_diameter: float,
        velocity: float,
        n_tubes: int,
        mass_transfer_coefficient: float,
        permeability: float,
        solubility_law: str,
        solubility: float,
        n_cells: int,
        initial_value: float,
    ):

        # store parameters
        self.length = length
        self.inner_diameter = inner_diameter
        self.outer_diameter = outer_diameter
        self.velocity = velocity
        self.n_tubes = n_tubes
        self.mass_transfer_coefficient = mass_transfer_coefficient
        self.permeability = permeability
        self.solubility_law = solubility_law
        self.solubility = solubility
        self.wall_thickness = (
            inner_diameter / 2 * np.log(outer_diameter / inner_diameter)
        )

        # geometry of the tube bank, wall area per liquid volume 4 / d_i
        flow_area = n_tubes * np.pi * inner_diameter**2 / 4
        super().__init__(
            flow_rate=velocity * flow_area,
            volume=length * flow_area,
            specific_area=4 / inner_diameter,
            n_cells=n_cells,
            initial_value=initial_value,
        )

    def _flux(self, concentration: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Flux into vacuum [mol/m2/s] and its derivative [m/s] at the concentrations."""
        flux, derivative, _ = wall_flux(
            concentration,
            self.mass_transfer_coefficient,
            self.permeability,
            self.wall_thickness,
            self.solubility_law,
            self.solubility,
        )
        return flux, derivative
