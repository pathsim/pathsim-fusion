#########################################################################################
##
##                            L1 Bubble Column Extractor Block
##        (tritium/fc_11_tritium_extraction_system/l1_bubble_column_extractor.py)
##
##        Level 1 tritium extraction technology (FC-11), with the ports of the L0
##           TritiumExtractionSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class BubbleColumnExtractor(DynamicalSystem):
    """Bubble column: purge gas bubbled through the breeder, closed-form efficiency.

    Gas rises through a column of liquid breeder and carries the tritium
    away. With tritium dilute in the gas, the flux into the gas is
    :math:`k_l c` (Eq. 5 of [2]_ at zero T2 pressure), the liquid balance of
    [1]_ (Eq. 2 of [2]_) is linear, and the efficiency of a column with axial
    dispersion in the liquid and closed ends is (Eq. 34 of [1]_):

    .. math::

        \\eta = 1 - \\frac{4 q}{(1 + q)^2 e^{Bo (q - 1)/2}
        - (1 - q)^2 e^{-Bo (q + 1)/2}}, \\qquad
        q = \\sqrt{1 + \\frac{4 N_{TU}}{Bo}}

    with :math:`N_{TU} = a k_l \\tau` and the Bodenstein number
    :math:`Bo = u_l H / ((1 - \\varepsilon_g) D_l)`. Without dispersion
    (plug flow, Eq. 26 of [1]_) it is :math:`\\eta = 1 - e^{-N_{TU}}`. The
    efficiency does not depend on the concentration. The state is the tritium
    held in the liquid, :math:`I`, with residence time
    :math:`\\tau = (1 - \\varepsilon_g) A H / Q` (own construction):

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - \\frac{I}{\\tau}

    The extracted tritium is :math:`\\eta I / \\tau` and the residual
    :math:`(1 - \\eta) I / \\tau`.

    Parameters
    ----------
    height : float
        Height of the column [m].
    diameter : float
        Diameter of the column [m].
    flow_rate : float
        Volumetric flow rate of the liquid [m3/s].
    gas_holdup : float
        Gas volume fraction [-].
    volumetric_transfer_coefficient : float
        Specific area times liquid mass-transfer coefficient, per liquid
        volume [1/s]. The :math:`a h_l` of Eq. 22 of [1]_ is per column
        volume; divide it by :math:`1 - \\varepsilon_g`.
    dispersion_coefficient : float
        Axial dispersion coefficient of the liquid, zero for plug flow
        [m2/s].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflows
        Tritium entering with the breeder, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the liquid [mol].
    extracted
        Tritium carried away by the purge gas [mol/s].
    residual
        Tritium that leaves with the breeder [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].

    References
    ----------
    .. [1] Malara, C. (1995). "Tritium Extraction from Pb-17Li by Bubble
           Columns". Fusion Technology, 28(3P1), 693-699.
           :doi:`10.13182/FST95-A30485`
    .. [2] Delaporte-Mathurin, R., et al. (2026). "Physics-informed tritium
           fuel cycle modelling workflow for fusion reactors". arXiv preprint.
           https://arxiv.org/abs/2603.25751
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "extracted": 1,
        "residual": 2,
        "loss": 3,
    }

    def __init__(
        self,
        height: float,
        diameter: float,
        flow_rate: float,
        gas_holdup: float,
        volumetric_transfer_coefficient: float,
        dispersion_coefficient: float,
        initial_value: float,
    ):

        # store parameters
        self.height = height
        self.diameter = diameter
        self.flow_rate = flow_rate
        self.gas_holdup = gas_holdup
        self.volumetric_transfer_coefficient = volumetric_transfer_coefficient
        self.dispersion_coefficient = dispersion_coefficient

        # rhs of the inventory ode
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,), inflows = x, u
            return np.array([np.sum(inflows) - inventory / self.tau])

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return np.array([[-1 / self.tau]])

        # output function: inventory, extracted, residual and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            outflow = inventory / self.tau
            eta = self.efficiency
            return np.array([inventory, eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def tau(self) -> float:
        """Residence time of the liquid in the column [s]."""
        cross_section = np.pi * self.diameter**2 / 4
        return (1 - self.gas_holdup) * cross_section * self.height / self.flow_rate

    @property
    def efficiency(self) -> float:
        """Fraction of the tritium carried away by the purge gas [-]."""
        ntu = self.volumetric_transfer_coefficient * self.tau

        # plug flow, Malara Eq. 26
        if self.dispersion_coefficient == 0:
            return 1 - np.exp(-ntu)

        # axial dispersion, Malara Eq. 34
        superficial_velocity = self.flow_rate / (np.pi * self.diameter**2 / 4)
        bodenstein = (
            superficial_velocity
            * self.height
            / ((1 - self.gas_holdup) * self.dispersion_coefficient)
        )
        q = np.sqrt(1 + 4 * ntu / bodenstein)
        q_minus_1 = 4 * ntu / bodenstein / (q + 1)  # q - 1 without cancellation
        growing = (1 + q) ** 2 * np.exp(bodenstein * q_minus_1 / 2)
        decaying = (1 - q) ** 2 * np.exp(-bodenstein * (q + 1) / 2)
        return 1 - 4 * q / (growing - decaying)
