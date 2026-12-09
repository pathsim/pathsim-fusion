#########################################################################################
##
##                             L1 Staged Bubble Column Block
##          (tritium/fc_11_tritium_extraction_system/l1_bubble_column_staged.py)
##
##        Level 1 tritium extraction technology (FC-11), with the ports of the L0
##           TritiumExtractionSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import SemiExplicitDAE

# BLOCKS ================================================================================


class BubbleColumnStaged(SemiExplicitDAE):
    """Bubble column in stages, with the back-pressure of tritium in the purge gas.

    The liquid flows down through ``n_cells`` well-mixed stages and the purge
    gas flows up, entering the bottom free of tritium. The liquid
    concentrations :math:`c_k` are differential states. The gas holds little
    tritium and crosses the column quickly, so its balances are algebraic, in
    the unknowns :math:`w_k = \\sqrt{p_g y_k}`. The balances are Eqs. 1, 2
    and 8 of [1]_ (Eqs. 2, 3 and 5 of [2]_) without axial dispersion and
    without the hydrostatic head, at the constant gas pressure :math:`p_g`
    and in stages (own construction):

    .. math::

        V_k \\frac{dc_k}{dt} = Q (c_{k-1} - c_k) - R_k

    .. math::

        0 = \\frac{G}{p_g} (w_{k+1}^2 - w_k^2) + \\frac{R_k}{2}

    with the transfer :math:`R_k = V_k \\, a k_l (c_k - K_S w_k)` from liquid
    to gas, the liquid volume :math:`V_k` of a stage and the inlet
    concentration :math:`c_0 = \\sum_i u_i / Q`. Stage 1 is at the top. The
    extracted tritium is what the gas carries out of the top,
    :math:`2 G w_1^2 / p_g`. In the dilute limit the result is that of
    :class:`BubbleColumnExtractor` with stages in series.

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
        volume [1/s].
    gas_flow_rate : float
        Molar flow rate of the purge gas [mol/s].
    gas_pressure : float
        Pressure of the purge gas [Pa].
    solubility : float
        Sieverts constant of the liquid [mol/m3/Pa^0.5].
    n_cells : int
        Number of stages along the column [-].
    initial_value : float
        Initial inventory, spread evenly over the stages [mol].

    Inputs
    ------
    inflows
        Tritium entering with the breeder, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the liquid [mol].
    extracted
        Tritium carried out of the top by the purge gas [mol/s].
    residual
        Tritium that leaves with the breeder [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].
    y_T2_out
        Mole fraction of T2 in the gas leaving the top [-].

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
        "y_T2_out": 4,
    }

    def __init__(
        self,
        height: float,
        diameter: float,
        flow_rate: float,
        gas_holdup: float,
        volumetric_transfer_coefficient: float,
        gas_flow_rate: float,
        gas_pressure: float,
        solubility: float,
        n_cells: int,
        initial_value: float,
    ):

        # store parameters
        self.height = height
        self.diameter = diameter
        self.flow_rate = flow_rate
        self.gas_holdup = gas_holdup
        self.volumetric_transfer_coefficient = volumetric_transfer_coefficient
        self.gas_flow_rate = gas_flow_rate
        self.gas_pressure = gas_pressure
        self.solubility = solubility
        self.n_cells = n_cells

        # liquid volume of one stage [m3]
        self.volume_cell = (
            (1 - gas_holdup) * np.pi * diameter**2 / 4 * height / self.n_cells
        )

        # tritium transferred from liquid to gas in each stage [mol/s]
        def _transfer(c: np.ndarray, w: np.ndarray) -> np.ndarray:
            driving = c - self.solubility * w
            return self.volume_cell * self.volumetric_transfer_coefficient * driving

        # rhs of the liquid stages
        def _fn_d(c: np.ndarray, w: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inflows = u
            c_in = np.sum(inflows) / self.flow_rate
            c_upstream = np.concatenate(([c_in], c[:-1]))
            carried = self.flow_rate * (c_upstream - c)
            return (carried - _transfer(c, w)) / self.volume_cell

        # constraint of the gas stages
        def _fn_a(c: np.ndarray, w: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            w_below = np.concatenate((w[1:], [0.0]))
            carried = self.gas_flow_rate / self.gas_pressure * (w_below**2 - w**2)
            return carried + _transfer(c, w) / 2

        # jacobian of the constraint wrt the gas unknowns
        def _jc_z(c: np.ndarray, w: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            slope = 2 * self.gas_flow_rate / self.gas_pressure * w
            exchange = (
                self.volume_cell
                * self.volumetric_transfer_coefficient
                * self.solubility
            )
            return np.diag(-slope - exchange / 2) + np.diag(slope[1:], k=1)

        # output function: inventory, extracted, residual, loss and gas outlet
        def _fn_o(c: np.ndarray, w: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventory = self.volume_cell * np.sum(c)
            y_out = w[0] ** 2 / self.gas_pressure
            extracted = 2 * self.gas_flow_rate * y_out
            residual = self.flow_rate * c[-1]
            return np.array([inventory, extracted, residual, 0.0, y_out])

        c0 = initial_value / (self.volume_cell * self.n_cells)

        super().__init__(
            func_dyn=_fn_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_cells, c0),
            z0=np.zeros(self.n_cells),
            jac_z=_jc_z,
            func_out=_fn_o,
        )
