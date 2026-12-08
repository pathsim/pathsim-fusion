#########################################################################################
##
##                             L1 Tube Bank Permeation Block
##       (tritium/fc_13_heat_exchanger_permeation/l1_tube_bank_permeation.py)
##
##        Level 1 heat exchanger permeation model (FC-13), with the ports of the L0
##           HeatExchangerPermeation so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class TubeBankPermeation(DynamicalSystem):
    """Tube bank heat exchanger: liquid primary in tubes, tritium permeating the wall.

    The primary liquid flows through ``n_tubes`` parallel tubes, split along
    their length into ``n_cells`` well-mixed cells. Tritium crosses the liquid
    film and the tube wall into the secondary side, held at zero tritium
    partial pressure. The state is the tritium concentration :math:`c_k` in
    each cell:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau} (c_{k-1} - c_k) - \\frac{4}{d_i} J(c_k)

    with :math:`\\tau = L / v` and the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q`. The flux :math:`J` is that of the permeator
    against vacuum (Humrickhouse and Merrill 2015 for a Sieverts liquid, Rader
    et al. 2018 for a Henry liquid), with the wall permeability divided by
    the permeation reduction factor of a barrier, :math:`P_m / \\mathrm{PRF}`.
    For a Sieverts liquid such as PbLi:

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{\\mathrm{PRF} \\, k_l K_S \\delta}

    and for a Henry liquid such as FLiBe:

    .. math::

        J = 2 k_l c^* \\left( \\sqrt{1 + \\frac{c}{c^*}} - 1 \\right), \\qquad
        c^* = \\frac{1}{K_H} \\left( \\frac{P_m}{2 \\mathrm{PRF} \\, k_l \\delta}
        \\right)^2

    with the effective wall thickness
    :math:`\\delta = (d_i / 2) \\ln(d_o / d_i)`. Dividing the permeability by
    the PRF is an own construction (Stempien divides the diffusivity instead).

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
        Permeability of the bare tube wall [mol/m/s/Pa^0.5].
    permeation_reduction_factor : float
        Permeation reduction factor of a wall barrier, 1 for a bare wall [-].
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
    inflows (0, 1, ...) : tritium entering with the primary liquid, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the primary liquid [mol]
    permeated (1) : tritium permeated into the secondary side [mol/s]
    returned (2) : tritium that leaves with the primary liquid [mol/s]
    loss (3) : tritium lost, zero in this model [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "permeated": 1,
        "returned": 2,
        "loss": 3,
    }

    def __init__(
        self,
        length: float,
        inner_diameter: float,
        outer_diameter: float,
        velocity: float,
        n_tubes: int,
        mass_transfer_coefficient: float,
        permeability: float,
        permeation_reduction_factor: float,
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
        self.permeation_reduction_factor = permeation_reduction_factor
        self.solubility_law = solubility_law
        self.solubility = solubility
        self.n_cells = n_cells

        # geometry of the tube bank
        flow_area = n_tubes * np.pi * inner_diameter**2 / 4
        self.flow_rate = velocity * flow_area  # [m3/s]
        self.volume = length * flow_area  # [m3]
        self.specific_area = 4 / inner_diameter  # wall area per liquid volume [1/m]
        self.wall_thickness = (
            inner_diameter / 2 * np.log(outer_diameter / inner_diameter)
        )

        # rhs of the cell balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            c_in = np.sum(u) / self.flow_rate
            c_upstream = np.concatenate(([c_in], x[:-1]))
            transport = self.n_cells * self.flow_rate / self.volume * (c_upstream - x)
            return transport - self.specific_area * self._flux(x)

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            rate = self.n_cells * self.flow_rate / self.volume
            diagonal = -rate - self.specific_area * self._flux_derivative(x)
            return np.diag(diagonal) + np.diag(np.full(self.n_cells - 1, rate), k=-1)

        # output function: inventory, permeated, returned and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            volume_cell = self.volume / self.n_cells
            inventory = volume_cell * np.sum(x)
            permeated = volume_cell * self.specific_area * np.sum(self._flux(x))
            returned = self.flow_rate * x[-1]
            return np.array([inventory, permeated, returned, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_cells, initial_value / self.volume),
        )

    @property
    def effective_permeability(self) -> float:
        """Wall permeability reduced by the barrier [mol/m/s/Pa^0.5]."""
        return self.permeability / self.permeation_reduction_factor

    def _flux(self, c: np.ndarray) -> np.ndarray:
        """Flux from the liquid into the secondary side at ``c`` [mol/m2/s]."""
        k = self.mass_transfer_coefficient
        p_m = self.effective_permeability
        if self.solubility_law == "sieverts":
            zeta = p_m / (k * self.solubility * self.wall_thickness)
            return k * c * zeta / (1 + zeta)
        c_star = (p_m / (2 * k * self.wall_thickness)) ** 2 / self.solubility
        return 2 * k * c_star * (np.sqrt(1 + np.maximum(c, 0.0) / c_star) - 1)

    def _flux_derivative(self, c: np.ndarray) -> np.ndarray:
        """Derivative of the flux with respect to the concentrations ``c`` [m/s]."""
        k = self.mass_transfer_coefficient
        p_m = self.effective_permeability
        if self.solubility_law == "sieverts":
            zeta = p_m / (k * self.solubility * self.wall_thickness)
            return np.full_like(c, k * zeta / (1 + zeta))
        c_star = (p_m / (2 * k * self.wall_thickness)) ** 2 / self.solubility
        return k / np.sqrt(1 + np.maximum(c, 0.0) / c_star)
