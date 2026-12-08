#########################################################################################
##
##                             L1 Multi-Region Blanket Block
##            (tritium/fc_10_breeding_blanket/l1_multi_region_blanket.py)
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


class MultiRegionBlanket(DynamicalSystem):
    """Liquid blanket in three regions: breeder, structure and coolant.

    The blanket holds tritium in three well-mixed regions, each with its own
    inventory: the liquid breeder :math:`I_b`, the structure (the wall
    between breeder and coolant) :math:`I_s` and the coolant :math:`I_c`.
    Tritium permeates from the breeder into the wall with the same flux
    :math:`J` as in :class:`WellMixedBlanket`, is held in the wall for a
    residence time :math:`\\tau_s`, and is then removed from the coolant by
    its purification after a residence time :math:`\\tau_c`:

    .. math::

        \\frac{dI_b}{dt} = \\sum_i u_i - \\frac{Q}{V} I_b
        - A J\\left(\\frac{I_b}{V}\\right) - \\lambda I_b

    .. math::

        \\frac{dI_s}{dt} = A J\\left(\\frac{I_b}{V}\\right)
        - \\frac{I_s}{\\tau_s} - \\lambda I_s

    .. math::

        \\frac{dI_c}{dt} = \\frac{I_s}{\\tau_s} - \\frac{I_c}{\\tau_c}
        - \\lambda I_c

    For a Sieverts liquid such as PbLi with a diffusion-limited wall
    (Humrickhouse and Merrill, Fusion Sci. Technol. 68, 295 (2015)):

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{k_l K_S \\delta}

    and for a Henry liquid such as FLiBe (Rader et al., Nucl. Technol. 203, 58
    (2018)):

    .. math::

        J = 2 k_l c^* \\left( \\sqrt{1 + \\frac{c}{c^*}} - 1 \\right), \\qquad
        c^* = \\frac{1}{K_H} \\left( \\frac{P_m}{2 k_l \\delta} \\right)^2

    The three-region structure follows Franza (2013), Eq. 3.1, for a liquid
    breeder; the residence-time form of the wall and coolant regions is own
    construction. The wall time constant can be estimated as
    :math:`\\tau_s \\approx \\delta^2 / (\\pi^2 D)`, and the coolant one from
    the purification bypass (Franza Eq. 3.6).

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
    structure_residence_time : float
        Residence time of tritium in the wall before it reaches the coolant [s].
    coolant_residence_time : float
        Residence time of tritium in the coolant before its purification
        removes it [s].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory of the breeder [mol]. The structure and coolant
        start empty.

    Inputs
    ------
    inflows (0, 1, ...) : tritium bred in or returned to the blanket, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium in the three regions [mol]
    outflow (1) : tritium that leaves with the breeder to the extraction [mol/s]
    loss (2) : radioactive decay in the three regions [mol/s]
    coolant_outflow (3) : tritium removed from the coolant by its purification [mol/s]
    breeder_inventory (4) : tritium in the breeder [mol]
    structure_inventory (5) : tritium in the wall [mol]
    coolant_inventory (6) : tritium in the coolant [mol]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "coolant_outflow": 3,
        "breeder_inventory": 4,
        "structure_inventory": 5,
        "coolant_inventory": 6,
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
        structure_residence_time: float,
        coolant_residence_time: float,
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
        self.structure_residence_time = structure_residence_time
        self.coolant_residence_time = coolant_residence_time
        self.decay_constant = decay_constant

        # rhs of the three inventory balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            breeder, structure, coolant = x
            lam = self.decay_constant
            permeated = self.wall_area * self._flux(breeder / self.volume)
            released = structure / self.structure_residence_time
            removed = coolant / self.coolant_residence_time
            return np.array(
                [
                    np.sum(u)
                    - self.flow_rate / self.volume * breeder
                    - permeated
                    - lam * breeder,
                    permeated - released - lam * structure,
                    released - removed - lam * coolant,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            lam = self.decay_constant
            slope = (
                self.wall_area / self.volume * self._flux_derivative(x[0] / self.volume)
            )
            rate_s = 1 / self.structure_residence_time
            rate_c = 1 / self.coolant_residence_time
            return np.array(
                [
                    [-self.flow_rate / self.volume - slope - lam, 0.0, 0.0],
                    [slope, -rate_s - lam, 0.0],
                    [0.0, rate_s, -rate_c - lam],
                ]
            )

        # output function: totals, coolant removal and region inventories
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            breeder, structure, coolant = x
            inventory = breeder + structure + coolant
            return np.array(
                [
                    inventory,
                    self.flow_rate / self.volume * breeder,
                    self.decay_constant * inventory,
                    coolant / self.coolant_residence_time,
                    breeder,
                    structure,
                    coolant,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value, 0.0, 0.0]),
        )

    def _flux(self, c: float) -> float:
        """Flux from the breeder through the wall at the concentration ``c`` [mol/m2/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return k * c * zeta / (1 + zeta)
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return 2 * k * c_star * (np.sqrt(1 + max(c, 0.0) / c_star) - 1)

    def _flux_derivative(self, c: float) -> float:
        """Derivative of the flux with respect to the concentration ``c`` [m/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return k * zeta / (1 + zeta)
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return k / np.sqrt(1 + max(c, 0.0) / c_star)
