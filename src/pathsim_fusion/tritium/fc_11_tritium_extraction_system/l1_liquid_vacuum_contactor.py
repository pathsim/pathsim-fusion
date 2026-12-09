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

    (Alberghi et al., Fusion Eng. Des. 177, 113083 (2022)). The block evaluates
    it as :math:`K_r c_s^2` with the positive root
    :math:`c_s = 2 K_t c / (K_t + \\sqrt{K_t^2 + 4 K_r K_t c})`, which has no
    cancellation when the surface limits. With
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
    inflows
        Tritium entering with the breeder, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the film [mol].
    extracted
        Tritium released into vacuum [mol/s].
    residual
        Tritium that leaves with the breeder [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].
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
            concentration, inflows = x, u
            c_in = np.sum(inflows) / self.flow_rate
            c_upstream = np.concatenate(([c_in], concentration[:-1]))
            transport = self.transport_rate * (c_upstream - concentration)
            flux, _ = self._flux(concentration)
            return transport - self.specific_area * flux

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration = x
            _, flux_derivative = self._flux(concentration)
            diagonal = -self.transport_rate - self.specific_area * flux_derivative
            upstream = np.full(self.n_cells - 1, self.transport_rate)
            return np.diag(diagonal) + np.diag(upstream, k=-1)

        # output function: inventory, extracted, residual and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration = x
            volume_cell = self.volume / self.n_cells
            flux, _ = self._flux(concentration)
            inventory = volume_cell * np.sum(concentration)
            extracted = volume_cell * self.specific_area * np.sum(flux)
            residual = self.flow_rate * concentration[-1]
            return np.array([inventory, extracted, residual, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_cells, initial_value / self.volume),
        )

    @property
    def transport_rate(self) -> float:
        """Rate at which the liquid moves from one cell to the next [1/s]."""
        return self.n_cells * self.flow_rate / self.volume

    @property
    def tau(self) -> float:
        """Number of transfer units of the liquid side, H K_t / (v r) [-]."""
        return (
            self.height
            * self.mass_transfer_coefficient
            / (self.velocity * self.film_thickness)
        )

    def _flux(self, concentration: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Flux into vacuum [mol/m2/s] and its derivative [m/s] at the concentrations.

        The surface concentration is the positive root of
        :math:`K_r c_s^2 + K_t c_s - K_t c = 0`, written without cancellation,
        and the flux is :math:`K_r c_s^2`. A negative concentration gives no flux.
        """
        c = np.maximum(concentration, 0.0)
        k_t = self.mass_transfer_coefficient
        k_r = self.recombination_coefficient
        c_s = 2 * k_t * c / (k_t + np.sqrt(k_t**2 + 4 * k_r * k_t * c))
        flux = k_r * c_s**2
        derivative = 2 * k_r * k_t * c_s / (k_t + 2 * k_r * c_s)
        return flux, derivative
