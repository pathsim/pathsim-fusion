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

from ...constants import GAS_CONSTANT
from ...utils import surface_wall_flux, wall_flux

# BLOCKS ================================================================================


class DoubleWallPermeation(DynamicalSystem):
    """Double-wall heat exchanger: tritium permeating into a swept gas gap.

    The primary liquid flows through ``n_tubes`` parallel tubes, split along
    their length into ``n_cells`` well-mixed cells with the tritium
    concentration :math:`c_k` [mol T/m3]. Tritium crosses the liquid film and
    the diffusion-limited inner wall into a gas gap, which holds
    :math:`n` [mol T2] at the partial pressure :math:`p = n R T / V_{gap}`.
    The gap is swept by a gas flow :math:`\\dot n_s` at total pressure
    :math:`p_{tot}`, and tritium permeates its outer wall into the water or
    steam:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau} (c_{k-1} - c_k) - \\frac{4}{d_i} J_1(c_k, p)

    .. math::

        \\frac{dn}{dt} = \\frac{1}{2} \\left( A_1 \\bar J_1 - A_2 J_2(p) \\right)
        - \\dot n_s \\frac{p}{p_{tot}}

    with :math:`\\tau = L / v`, the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q` and the factor 1/2 from atoms to molecules.
    The inner flux :math:`J_1` [mol T/m2/s] includes the back-pressure of the
    gap. With :math:`\\beta = P_m / \\delta`, for a Sieverts liquid such as
    PbLi:

    .. math::

        J_1 = k_l \\frac{\\zeta}{1 + \\zeta} \\left( c - K_S \\sqrt{p} \\right), \\qquad
        \\zeta = \\frac{\\beta}{k_l K_S}

    and for a Henry liquid such as FLiBe, from the positive root of the
    quadratic :math:`k_l (c - K_H p_i) = \\beta (\\sqrt{p_i} - \\sqrt{p})` in
    :math:`\\sqrt{p_i} - \\sqrt{p}`:

    .. math::

        J_1 = \\frac{2 k_l \\beta (c - K_H p)}{B + \\sqrt{\\beta^2
        + 4 k_l K_H (\\beta \\sqrt{p} + k_l c)}}, \\qquad
        B = \\beta + 2 k_l K_H \\sqrt{p}

    At :math:`p = 0` both are the flux of the PermeatorAgainstVacuum. The
    effective inner wall thickness is
    :math:`\\delta = (d_i / 2) \\ln(d_o / d_i)`. The outer flux :math:`J_2` is
    that of the SteamGeneratorPermeation, with dissociation and recombination
    at both surfaces after Sec. 3.3.4 of [2]_, so it is linear in :math:`p` at
    low pressure.

    The inner wall follows [1]_: it is diffusion-limited, with Henry's law in
    FLiBe and continuity of the partial pressure at the interfaces (Eqs. 2
    and 4 of [1]_), which gives the :math:`\\sqrt{p}` back pressure of the gap
    at the gap-side surface. The rest is own construction: the well-mixed gap
    (the counter-flowing helium is resolved in [1]_), the outer wall with
    recombination at both surfaces (a diffusion-limited wall into water at
    zero concentration in [1]_), the liquid film through a mass-transfer
    coefficient, and the well-mixed cells along the tubes (a 2D axisymmetric
    CFD field in [1]_). A single-wall tube bank with a barrier into a coolant
    at zero partial pressure is the PermeatorAgainstVacuum with the
    permeability divided by the permeation reduction factor.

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
    outer_wall_solubility : float
        Sieverts constant of the outer wall [mol/m3/Pa^0.5].
    outer_wall_recombination_coefficient : float
        Surface recombination coefficient of the outer wall [m4/mol/s].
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
    inflows
        Tritium entering with the primary liquid, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the liquid and in the gap [mol].
    permeated
        Tritium carried away by the sweep gas [mol/s].
    returned
        Tritium that leaves with the primary liquid [mol/s].
    loss
        Tritium permeating the outer wall into the water or steam [mol/s].

    References
    ----------
    .. [1] Colliva, F., et al. (2024). "Conceptual design and supporting
           analysis of a double wall heat exchanger for an ARC-class fusion
           reactor Primary cooling system". Fusion Engineering and Design,
           201, 114261. :doi:`10.1016/j.fusengdes.2024.114261`
    .. [2] Franza, F. (2013). "Tritium transport analysis in HCPB DEMO blanket
           with the FUS-TPC code". KIT Scientific Reports 7642, KIT Scientific
           Publishing. :doi:`10.5445/KSP/1000034375`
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
        outer_wall_solubility: float,
        outer_wall_recombination_coefficient: float,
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
        self.outer_wall_solubility = outer_wall_solubility
        self.outer_wall_recombination_coefficient = outer_wall_recombination_coefficient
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
            concentration, n_gap, inflows = x[:-1], x[-1], u
            p_gap = self.pressure_per_mol * n_gap
            c_in = np.sum(inflows) / self.flow_rate
            c_upstream = np.concatenate(([c_in], concentration[:-1]))
            transport = self.transport_rate * (c_upstream - concentration)
            inner_flux, _, _ = self._inner_flux(concentration, p_gap)
            outer_flux, _ = self._outer_flux(p_gap)
            into_gap = (
                self.volume / self.n_cells * self.specific_area * np.sum(inner_flux)
            )
            out_of_gap = self.outer_wall_area * outer_flux
            d_concentration = transport - self.specific_area * inner_flux
            d_gap = (into_gap - out_of_gap) / 2 - self.sweep_rate * n_gap
            return np.append(d_concentration, d_gap)

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration, n_gap = x[:-1], x[-1]
            p_gap = self.pressure_per_mol * n_gap
            _, d_inner_dc, d_inner_dp = self._inner_flux(concentration, p_gap)
            _, d_outer_dp = self._outer_flux(p_gap)
            n = self.n_cells
            area_cell = self.volume / n * self.specific_area
            jac = np.zeros((n + 1, n + 1))
            jac[:n, :n] = np.diag(
                -self.transport_rate - self.specific_area * d_inner_dc
            ) + np.diag(np.full(n - 1, self.transport_rate), k=-1)
            jac[:n, n] = -self.specific_area * d_inner_dp * self.pressure_per_mol
            jac[n, :n] = area_cell * d_inner_dc / 2
            jac[n, n] = (
                area_cell * np.sum(d_inner_dp) - self.outer_wall_area * d_outer_dp
            ) / 2 * self.pressure_per_mol - self.sweep_rate
            return jac

        # output function: inventory, permeated, returned and loss, in mol T
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration, n_gap = x[:-1], x[-1]
            p_gap = self.pressure_per_mol * n_gap
            outer_flux, _ = self._outer_flux(p_gap)
            inventory = self.volume / self.n_cells * np.sum(concentration) + 2 * n_gap
            permeated = 2 * self.sweep_rate * n_gap
            returned = self.flow_rate * concentration[-1]
            loss = self.outer_wall_area * outer_flux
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
    def transport_rate(self) -> float:
        """Rate at which the liquid moves from one cell to the next [1/s]."""
        return self.n_cells * self.flow_rate / self.volume

    @property
    def pressure_per_mol(self) -> float:
        """Partial pressure in the gap per mol of T2, R T / V_gap [Pa/mol]."""
        return GAS_CONSTANT * self.gap_temperature / self.gap_volume

    @property
    def sweep_rate(self) -> float:
        """Rate at which the sweep gas renews the gap [1/s]."""
        return self.sweep_flow * self.pressure_per_mol / self.gap_pressure

    def _inner_flux(
        self, concentration: np.ndarray, p_gap: float
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Flux into the gap [mol/m2/s] and its derivatives wrt c [m/s] and p [mol/m2/s/Pa]."""
        return wall_flux(
            concentration,
            self.mass_transfer_coefficient,
            self.permeability,
            self.wall_thickness,
            self.solubility_law,
            self.solubility,
            back_pressure=p_gap,
        )

    def _outer_flux(self, p_gap: float) -> tuple[float, float]:
        """Flux through the outer wall [mol/m2/s] and its derivative [mol/m2/s/Pa]."""
        return surface_wall_flux(
            p_gap,
            self.outer_wall_permeability,
            self.outer_wall_thickness,
            self.outer_wall_solubility,
            self.outer_wall_recombination_coefficient,
            self.outer_permeation_reduction_factor,
        )
