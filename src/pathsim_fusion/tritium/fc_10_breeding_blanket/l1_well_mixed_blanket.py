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

from ...utils import wall_flux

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
    a diffusion-limited wall (Eqs. 8 and 9 of [1]_):

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{k_l K_S \\delta}

    and for a Henry liquid such as FLiBe (Eqs. 9 to 11 of [2]_; Henry's law
    in the salt and Sieverts' law in the wall, with equal T2 pressure and
    equal flux at the interface, as in Eqs. 11 and 27 to 30 of [3]_):

    .. math::

        J = \\frac{2 k_l b c}{b + \\sqrt{b^2 + 4 k_l^2 c}}, \\qquad
        b = \\frac{P_m}{\\delta \\sqrt{K_H}}

    with the wall thickness :math:`\\delta`, for a tube the effective
    thickness :math:`(d_i / 2) \\ln(d_o / d_i)` of [1]_. The balance is
    Eqs. 5 to 8 of [4]_ with the outflow to the extraction, the decay and the
    wall resistance added (own construction). With a very large wall
    permeability the flux is limited by the liquid film only,
    :math:`J = k_l c`, which is Eq. 8 of [4]_ (the BABY model).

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
    inflows
        Tritium bred in or returned to the blanket, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the breeder [mol].
    outflow
        Tritium that leaves with the breeder to the extraction [mol/s].
    loss
        Radioactive decay [mol/s].
    permeated
        Tritium that permeates through the wall to the coolant [mol/s].

    References
    ----------
    .. [1] Humrickhouse, P. W., and Merrill, B. J. (2015). "Vacuum Permeator
           Analysis for Extraction of Tritium from DCLL Blankets". Fusion
           Science and Technology, 68(2), 295-302. :doi:`10.13182/FST14-941`
    .. [2] Rader, J. D., Greenwood, M. S., and Humrickhouse, P. W. (2018).
           "Verification of Modelica-Based Models with Analytical Solutions for
           Tritium Diffusion". Nuclear Technology, 203(1), 58-65.
           :doi:`10.1080/00295450.2018.1431505`
    .. [3] Stempien, J. D., Ballinger, R. G., and Forsberg, C. W. (2016). "An
           integrated model of tritium transport and corrosion in Fluoride
           Salt-Cooled High-Temperature Reactors (FHRs) - Part I: Theory and
           benchmarking". Nuclear Engineering and Design, 310, 258-272.
           :doi:`10.1016/j.nucengdes.2016.10.051`
    .. [4] Delaporte-Mathurin, R., et al. (2025). "Advancing tritium
           self-sufficiency in fusion power plants: insights from the BABY
           experiment". Nuclear Fusion, 65(2), 026037.
           :doi:`10.1088/1741-4326/ada2ab`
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
            concentration, inflows = x, u
            removal = (
                self.flow_rate / self.volume + self.decay_constant
            ) * concentration
            flux, _ = self._flux(concentration)
            permeation = self.wall_area / self.volume * flux
            return np.sum(inflows) / self.volume - removal - permeation

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration = x
            _, flux_derivative = self._flux(concentration)
            rate = self.flow_rate / self.volume + self.decay_constant
            slope = self.wall_area / self.volume * flux_derivative
            return np.diag(-rate - slope)

        # output function: inventory, outflow, loss and permeated
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (concentration,) = x
            flux, _ = self._flux(concentration)
            inventory = self.volume * concentration
            outflow = self.flow_rate * concentration
            loss = self.decay_constant * inventory
            permeated = self.wall_area * flux
            return np.array([inventory, outflow, loss, permeated])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value / self.volume]),
        )

    def _flux(self, concentration: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Flux to the coolant [mol/m2/s] and its derivative [m/s] at the concentration."""
        flux, derivative, _ = wall_flux(
            concentration,
            self.mass_transfer_coefficient,
            self.permeability,
            self.wall_thickness,
            self.solubility_law,
            self.solubility,
        )
        return flux, derivative
