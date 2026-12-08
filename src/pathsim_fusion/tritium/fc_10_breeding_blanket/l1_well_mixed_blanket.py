#########################################################################################
##
##                              L1 Well-Mixed Blanket Block
##             (tritium/fc_10_breeding_blanket/l1_well_mixed_blanket.py)
##
##          Level 1 breeding blanket (FC-10), with the ports of the L0
##          BreedingBlanket so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class WellMixedBlanket(DynamicalSystem):
    """Well-mixed liquid blanket that loses tritium through its wall to the coolant.

    The breeder in the blanket is one well-mixed volume :math:`V` with the
    tritium concentration :math:`c`. Bred and returned tritium are the
    inflows. The breeder leaves towards the tritium extraction with the flow
    rate :math:`Q`, and tritium permeates through the wall of area
    :math:`A` into the coolant:

    .. math::

        V \\frac{dc}{dt} = \\sum_i u_i - Q c - A J(c) - \\lambda V c

    The wall flux :math:`J` crosses the liquid film and the wall into a
    coolant at zero partial pressure. For a Sieverts liquid such as PbLi with
    a diffusion-limited wall (Humrickhouse and Merrill, Fusion Sci. Technol.
    68, 295 (2015)):

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{k_l K_S \\delta}

    and for a Henry liquid such as FLiBe (Rader et al., Nucl. Technol. 203, 58
    (2018)):

    .. math::

        J = 2 k_l c^* \\left( \\sqrt{1 + \\frac{c}{c^*}} - 1 \\right), \\qquad
        c^* = \\frac{1}{K_H} \\left( \\frac{P_m}{2 k_l \\delta} \\right)^2

    with the wall thickness :math:`\\delta`. The balance follows
    Delaporte-Mathurin et al. (2025), Eqs. 5-8. With a very large wall
    permeability the flux is limited by the liquid film only, which is the
    BABY model.

    Parameters
    ----------
    volume : float
        Breeder volume in the blanket [m3].
    flow_rate : float
        Breeder flow rate to the tritium extraction [m3/s].
    wall_area : float
        Area of the wall between breeder and coolant [m2].
    wall_thickness : float
        Thickness of the wall [m].
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s].
    permeability : float
        Permeability of the wall [mol/m/s/Pa^0.5].
    solubility_law : str
        Solubility law of the liquid, ``"henry"`` or ``"sieverts"``.
    solubility : float
        Solubility of the liquid: the Henry constant [mol/m3/Pa] or the
        Sieverts constant [mol/m3/Pa^0.5], depending on ``solubility_law``.
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium bred in or returned to the blanket, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium in the breeder [mol]
    outflow (1) : tritium that leaves with the breeder to the extraction [mol/s]
    loss (2) : radioactive decay [mol/s]
    permeated (3) : tritium that permeates through the wall to the coolant [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "permeated": 3,
    }

    def __init__(
        self,
        volume: float,
        flow_rate: float,
        wall_area: float,
        wall_thickness: float,
        mass_transfer_coefficient: float,
        permeability: float,
        solubility_law: str,
        solubility: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.volume = volume
        self.flow_rate = flow_rate
        self.wall_area = wall_area
        self.wall_thickness = wall_thickness
        self.mass_transfer_coefficient = mass_transfer_coefficient
        self.permeability = permeability
        self.solubility_law = solubility_law
        self.solubility = solubility
        self.decay_constant = decay_constant

        # rhs of the concentration balance
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            removal = (self.flow_rate / self.volume + self.decay_constant) * x
            permeation = self.wall_area / self.volume * self._flux(x)
            return np.sum(u) / self.volume - removal - permeation

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            rate = self.flow_rate / self.volume + self.decay_constant
            slope = self.wall_area / self.volume * self._flux_derivative(x)
            return np.array([[-rate - slope[0]]])

        # output function: inventory, outflow, loss and permeated
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventory = self.volume * x[0]
            outflow = self.flow_rate * x[0]
            loss = self.decay_constant * inventory
            permeated = self.wall_area * self._flux(x)[0]
            return np.array([inventory, outflow, loss, permeated])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value / self.volume]),
        )

    def _flux(self, c: np.ndarray) -> np.ndarray:
        """Flux from the breeder through the wall at the concentration ``c`` [mol/m2/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return k * c * zeta / (1 + zeta)
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return 2 * k * c_star * (np.sqrt(1 + np.maximum(c, 0.0) / c_star) - 1)

    def _flux_derivative(self, c: np.ndarray) -> np.ndarray:
        """Derivative of the flux with respect to the concentration ``c`` [m/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return np.full_like(c, k * zeta / (1 + zeta))
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return k / np.sqrt(1 + np.maximum(c, 0.0) / c_star)
