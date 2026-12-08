#########################################################################################
##
##                            L1 Double Wall Permeation Block
##      (tritium/fc_13_heat_exchanger_permeation/l1_double_wall_permeation.py)
##
##        Level 1 heat exchanger permeation model (FC-13), with the ports of the L0
##           HeatExchangerPermeation so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# CONSTANTS =============================================================================

R_GAS = 8.314  # universal gas constant [J/(mol K)]

# BLOCKS ================================================================================


class DoubleWallPermeation(DynamicalSystem):
    """Double-wall heat exchanger: tritium permeating into a swept gas gap.

    The primary liquid flows through ``n_tubes`` parallel tubes, split along
    their length into ``n_cells`` well-mixed cells. Tritium crosses the liquid
    film and the inner wall into a gas gap, assumed at zero back-pressure on
    the inner wall, so the inner flux :math:`J_1(c)` is that of the
    permeator against vacuum (Sieverts or Henry liquid). The gap is one
    well-mixed volume, swept by a gas flow :math:`\\dot n_s` at total pressure
    :math:`p_{tot}`. Tritium leaves the gap with the sweep gas or permeates
    the outer wall into the water or steam, diffusion-limited:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau} (c_{k-1} - c_k) - \\frac{4}{d_i} J_1(c_k)

    .. math::

        \\frac{dn}{dt} = A_1 \\bar J_1
        - \\frac{P_2 A_2}{\\mathrm{PRF}_2 \\, \\Delta x_2} \\sqrt{p}
        - \\dot n_s \\frac{p}{p_{tot}}, \\qquad p = \\frac{n R T}{V_{gap}}

    with :math:`\\tau = L / v` and the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q`. The tritium in the gap is counted as gas
    molecules. The gap balance is an own construction (FC-13 candidate C,
    after Colliva 2024).

    Parameters
    ----------
    length : float
        Tube length [m].
    inner_diameter : float
        Inner diameter of the inner wall [m].
    outer_diameter : float
        Outer diameter of the inner wall [m].
    velocity : float
        Liquid velocity in the tubes [m/s].
    n_tubes : int
        Number of tubes in parallel [-].
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s].
    permeability : float
        Permeability of the inner wall [mol/m/s/Pa^0.5].
    solubility_law : str
        Solubility law of the liquid, ``"henry"`` or ``"sieverts"``.
    solubility : float
        Solubility of the liquid: the Henry constant [mol/m3/Pa] or the
        Sieverts constant [mol/m3/Pa^0.5], depending on ``solubility_law``.
    gap_volume : float
        Gas volume of the gap [m3].
    gap_temperature : float
        Temperature of the gap gas [K].
    gap_pressure : float
        Total pressure of the sweep gas in the gap [Pa].
    sweep_flow : float
        Sweep gas flow through the gap [mol/s].
    outer_wall_area : float
        Permeation area of the outer wall [m2].
    outer_wall_thickness : float
        Thickness of the outer wall [m].
    outer_wall_permeability : float
        Permeability of the outer wall [mol/m/s/Pa^0.5].
    outer_permeation_reduction_factor : float
        Permeation reduction factor of a barrier on the outer wall, 1 for a
        bare wall [-].
    n_cells : int
        Number of cells along the tubes [-].
    initial_value : float
        Initial inventory in the liquid, spread evenly over the cells; the
        gap starts empty [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the primary liquid, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium in the liquid and in the gap [mol]
    permeated (1) : tritium carried away by the sweep gas [mol/s]
    returned (2) : tritium that leaves with the primary liquid [mol/s]
    loss (3) : tritium permeating the outer wall into the water or steam [mol/s]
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
        solubility_law: str,
        solubility: float,
        gap_volume: float,
        gap_temperature: float,
        gap_pressure: float,
        sweep_flow: float,
        outer_wall_area: float,
        outer_wall_thickness: float,
        outer_wall_permeability: float,
        outer_permeation_reduction_factor: float,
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
        self.gap_volume = gap_volume
        self.gap_temperature = gap_temperature
        self.gap_pressure = gap_pressure
        self.sweep_flow = sweep_flow
        self.outer_wall_area = outer_wall_area
        self.outer_wall_thickness = outer_wall_thickness
        self.outer_wall_permeability = outer_wall_permeability
        self.outer_permeation_reduction_factor = outer_permeation_reduction_factor
        self.n_cells = n_cells

        # geometry of the tube bank
        flow_area = n_tubes * np.pi * inner_diameter**2 / 4
        self.flow_rate = velocity * flow_area  # [m3/s]
        self.volume = length * flow_area  # [m3]
        self.specific_area = 4 / inner_diameter  # wall area per liquid volume [1/m]
        self.wall_thickness = (
            inner_diameter / 2 * np.log(outer_diameter / inner_diameter)
        )

        # rhs of the cell and gap balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            c, n_gap = x[:-1], x[-1]
            c_in = np.sum(u) / self.flow_rate
            c_upstream = np.concatenate(([c_in], c[:-1]))
            rate = self.n_cells * self.flow_rate / self.volume
            flux = self._flux(c)
            dc = rate * (c_upstream - c) - self.specific_area * flux
            into_gap = self.volume / self.n_cells * self.specific_area * np.sum(flux)
            dn = into_gap - self._outer_leak(n_gap) - self._sweep(n_gap)
            return np.append(dc, dn)

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            c, n_gap = x[:-1], x[-1]
            n = self.n_cells
            rate = n * self.flow_rate / self.volume
            dflux = self._flux_derivative(c)
            jac = np.zeros((n + 1, n + 1))
            jac[:n, :n] = np.diag(-rate - self.specific_area * dflux) + np.diag(
                np.full(n - 1, rate), k=-1
            )
            jac[n, :n] = self.volume / n * self.specific_area * dflux
            jac[n, n] = -self._outer_leak_derivative(n_gap) - self.sweep_rate
            return jac

        # output function: inventory, permeated, returned and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            c, n_gap = x[:-1], x[-1]
            inventory = self.volume / self.n_cells * np.sum(c) + n_gap
            permeated = self._sweep(n_gap)
            returned = self.flow_rate * c[-1]
            loss = self._outer_leak(n_gap)
            return np.array([inventory, permeated, returned, loss])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.append(
                np.full(self.n_cells, initial_value / self.volume), 0.0
            ),
        )

    @property
    def sweep_rate(self) -> float:
        """Rate at which the sweep gas renews the gap [1/s]."""
        return (
            self.sweep_flow
            * R_GAS
            * self.gap_temperature
            / (self.gap_volume * self.gap_pressure)
        )

    @property
    def outer_conductance(self) -> float:
        """Outer wall leak per square root of gap pressure [mol/s/Pa^0.5]."""
        return (
            self.outer_wall_permeability
            * self.outer_wall_area
            / (self.outer_permeation_reduction_factor * self.outer_wall_thickness)
        )

    def gap_partial_pressure(self, n_gap: float) -> float:
        """Tritium partial pressure in the gap for the content ``n_gap`` [Pa]."""
        return max(n_gap, 0.0) * R_GAS * self.gap_temperature / self.gap_volume

    def _sweep(self, n_gap: float) -> float:
        """Tritium carried away by the sweep gas [mol/s]."""
        return self.sweep_rate * n_gap

    def _outer_leak(self, n_gap: float) -> float:
        """Tritium permeating the outer wall [mol/s]."""
        return self.outer_conductance * np.sqrt(self.gap_partial_pressure(n_gap))

    def _outer_leak_derivative(self, n_gap: float) -> float:
        """Derivative of the outer leak wrt the gap content, finite at zero [1/s]."""
        # floor the content so that the slope of sqrt stays finite at an empty gap
        n_floor = max(n_gap, 1e-12 * self.gap_volume)
        p_per_mol = R_GAS * self.gap_temperature / self.gap_volume
        return self.outer_conductance * np.sqrt(p_per_mol) / (2 * np.sqrt(n_floor))

    def _flux(self, c: np.ndarray) -> np.ndarray:
        """Flux from the liquid through the inner wall at ``c`` [mol/m2/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return k * c * zeta / (1 + zeta)
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return 2 * k * c_star * (np.sqrt(1 + np.maximum(c, 0.0) / c_star) - 1)

    def _flux_derivative(self, c: np.ndarray) -> np.ndarray:
        """Derivative of the inner flux with respect to ``c`` [m/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return np.full_like(c, k * zeta / (1 + zeta))
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return k / np.sqrt(1 + np.maximum(c, 0.0) / c_star)
