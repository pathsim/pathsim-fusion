#########################################################################################
##
##                          L1 Liquid Vacuum Contactor Block
##        (tritium/fc_11_tritium_extraction_system/l1_liquid_vacuum_contactor.py)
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


class LiquidVacuumContactor(DynamicalSystem):
    """Liquid vacuum contactor: a breeder film whose free surface faces vacuum.

    The liquid runs as a film of thickness :math:`r` and width :math:`w` down
    a height :math:`H` at velocity :math:`v`, split along its length into
    ``n_cells`` well-mixed cells. Tritium crosses the liquid film with the
    mass-transfer coefficient :math:`K_t` and recombines at the free surface
    with the coefficient :math:`K_r`. The state is the tritium concentration
    :math:`c_k` in each cell:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau_r} (c_{k-1} - c_k) - \\frac{1}{r} J(c_k)

    with :math:`\\tau_r = H / v` and the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q`, :math:`Q = v r w`. The flux follows from
    liquid transport in series with surface recombination,
    :math:`J = K_t (c - c_s) = K_r c_s^2`:

    .. math::

        J = K_t c \\, J^*, \\qquad
        J^* = \\frac{\\left( \\sqrt{1 + 4 / C} - 1 \\right)^2}{4 / C}, \\qquad
        C = \\frac{K_t}{K_r c}

    (Alberghi et al., Fusion Eng. Des. 180, 113083 (2022)). With
    :math:`\\tau = H K_t / (v r)`, the steady efficiency tends, as ``n_cells``
    grows, to :math:`1 - e^{-\\tau}` when the liquid limits
    (:math:`C \\ll 1`) and to :math:`1 - 1 / (\\tau / C(0) + 1)` when the
    surface limits (:math:`C \\gg 1`).

    Parameters
    ----------
    height : float
        Height of the film [m].
    film_thickness : float
        Thickness of the film [m].
    film_width : float
        Width of the film [m].
    velocity : float
        Liquid velocity in the film [m/s].
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s].
    recombination_coefficient : float
        Surface recombination coefficient, J = K_r c_s^2 [m4/mol/s].
    n_cells : int
        Number of cells along the film [-].
    initial_value : float
        Initial inventory, spread evenly over the cells [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the breeder, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the film [mol]
    extracted (1) : tritium released into vacuum [mol/s]
    residual (2) : tritium that leaves with the breeder [mol/s]
    loss (3) : tritium lost, zero in this model [mol/s]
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
        film_thickness: float,
        film_width: float,
        velocity: float,
        mass_transfer_coefficient: float,
        recombination_coefficient: float,
        n_cells: int,
        initial_value: float,
    ):

        # store parameters
        self.height = height
        self.film_thickness = film_thickness
        self.film_width = film_width
        self.velocity = velocity
        self.mass_transfer_coefficient = mass_transfer_coefficient
        self.recombination_coefficient = recombination_coefficient
        self.n_cells = n_cells

        # geometry of the film
        self.flow_rate = velocity * film_thickness * film_width  # [m3/s]
        self.volume = height * film_thickness * film_width  # [m3]
        self.specific_area = 1 / film_thickness  # free surface per volume [1/m]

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

        # output function: inventory, extracted, residual and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            volume_cell = self.volume / self.n_cells
            inventory = volume_cell * np.sum(x)
            extracted = volume_cell * self.specific_area * np.sum(self._flux(x))
            residual = self.flow_rate * x[-1]
            return np.array([inventory, extracted, residual, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_cells, initial_value / self.volume),
        )

    @property
    def tau(self) -> float:
        """Number of transfer units of the liquid side, H K_t / (v r) [-]."""
        return (
            self.height
            * self.mass_transfer_coefficient
            / (self.velocity * self.film_thickness)
        )

    def _surface_concentration(self, c: np.ndarray) -> np.ndarray:
        """Concentration at the free surface, from K_t (c - c_s) = K_r c_s^2 [mol/m3]."""
        a = self.recombination_coefficient / self.mass_transfer_coefficient
        c = np.maximum(c, 0.0)
        # rationalised root of a c_s^2 + c_s - c = 0, exact also as a -> 0
        return 2 * c / (1 + np.sqrt(1 + 4 * a * c))

    def _flux(self, c: np.ndarray) -> np.ndarray:
        """Flux from the liquid into vacuum at the concentrations ``c`` [mol/m2/s]."""
        return self.mass_transfer_coefficient * (
            np.maximum(c, 0.0) - self._surface_concentration(c)
        )

    def _flux_derivative(self, c: np.ndarray) -> np.ndarray:
        """Derivative of the flux with respect to the concentrations ``c`` [m/s]."""
        a = self.recombination_coefficient / self.mass_transfer_coefficient
        return self.mass_transfer_coefficient * (
            1 - 1 / np.sqrt(1 + 4 * a * np.maximum(c, 0.0))
        )
