#########################################################################################
##
##                L1 Tritium Extraction Blocks (tritium/tritium_extraction_l1.py)
##
##     One block per extraction technology (FC-11). Each has the ports of the L0
##     TritiumExtractionSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem, SemiExplicitDAE

# CONSTANTS =============================================================================

GRAVITY = 9.81  # acceleration of gravity [m/s2]

# BLOCKS ================================================================================


class PermeatorAgainstVacuum(DynamicalSystem):
    """Permeator against vacuum: breeder flowing through tubes that tritium permeates.

    The liquid flows through ``n_tubes`` parallel tubes, split along their
    length into ``n_cells`` well-mixed cells. Tritium crosses the liquid film
    and the tube wall into vacuum. The state is the tritium concentration
    :math:`c_k` in each cell:

    .. math::

        \\frac{dc_k}{dt} = \\frac{N}{\\tau} (c_{k-1} - c_k) - \\frac{4}{d_i} J(c_k)

    with :math:`\\tau = L / v`, the inlet concentration
    :math:`c_0 = \\sum_i u_i / Q` and the flux :math:`J` through the wall. For
    a Sieverts liquid such as PbLi with a diffusion-limited wall
    (Humrickhouse and Merrill, Fusion Sci. Technol. 68, 295 (2015)):

    .. math::

        J = k_l c \\frac{\\zeta}{1 + \\zeta}, \\qquad
        \\zeta = \\frac{P_m}{k_l K_S \\delta}

    and for a Henry liquid such as FLiBe (Rader et al., Nucl. Technol. 203, 58
    (2018)):

    .. math::

        J = 2 k_l c^* \\left( \\sqrt{1 + \\frac{c}{c^*}} - 1 \\right), \\qquad
        c^* = \\frac{1}{K_H} \\left( \\frac{P_m}{2 k_l \\delta} \\right)^2

    with the effective wall thickness
    :math:`\\delta = (d_i / 2) \\ln(d_o / d_i)`. As ``n_cells`` grows, the
    steady efficiency tends to the closed forms of these papers. The defaults
    are the nickel tube of Rader et al. (2018).

    Parameters
    ----------
    length : float
        Tube length [m]. Must be positive. Default 50.0.
    inner_diameter : float
        Tube inner diameter [m]. Must be positive. Default 0.0254.
    outer_diameter : float
        Tube outer diameter [m]. Must exceed the inner one. Default 0.0259.
    velocity : float
        Liquid velocity in the tubes [m/s]. Must be positive. Default 2.5.
    n_tubes : int
        Number of tubes in parallel [-]. Must be at least 1. Default 1.
    mass_transfer_coefficient : float
        Liquid-side mass-transfer coefficient [m/s]. Must be positive.
        Default 1.71e-4.
    permeability : float
        Permeability of the tube wall [mol/m/s/Pa^0.5]. Must be positive.
        Default 4.3e-10.
    solubility_law : str
        Solubility law of the liquid, ``"henry"`` or ``"sieverts"``.
        Default ``"henry"``.
    solubility : float
        Solubility of the liquid: the Henry constant [mol/m3/Pa] or the
        Sieverts constant [mol/m3/Pa^0.5], depending on ``solubility_law``.
        Must be positive. Default 5.3e-7.
    n_cells : int
        Number of cells along the tubes [-]. Must be at least 1. Default 20.
    initial_value : float
        Initial inventory, spread evenly over the cells [mol]. Must be
        non-negative. Default 0.0.

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the breeder, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the liquid [mol]
    extracted (1) : tritium permeated into vacuum [mol/s]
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
        length=50.0,
        inner_diameter=0.0254,
        outer_diameter=0.0259,
        velocity=2.5,
        n_tubes=1,
        mass_transfer_coefficient=1.71e-4,
        permeability=4.3e-10,
        solubility_law="henry",
        solubility=5.3e-7,
        n_cells=20,
        initial_value=0.0,
    ):

        # input validation
        for name, value in [
            ("length", length),
            ("inner_diameter", inner_diameter),
            ("velocity", velocity),
            ("mass_transfer_coefficient", mass_transfer_coefficient),
            ("permeability", permeability),
            ("solubility", solubility),
        ]:
            if not value > 0:
                raise ValueError(f"'{name}' must be positive but is {value}")
        if not outer_diameter > inner_diameter:
            raise ValueError(
                f"'outer_diameter' must exceed 'inner_diameter' but is {outer_diameter}"
            )
        if not n_tubes >= 1:
            raise ValueError(f"'n_tubes' must be at least 1 but is {n_tubes}")
        if solubility_law not in ("henry", "sieverts"):
            raise ValueError(
                f"'solubility_law' must be 'henry' or 'sieverts' but is {solubility_law}"
            )
        if not n_cells >= 1:
            raise ValueError(f"'n_cells' must be at least 1 but is {n_cells}")
        if not initial_value >= 0:
            raise ValueError(
                f"'initial_value' must be non-negative but is {initial_value}"
            )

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
        self.n_cells = int(n_cells)

        # geometry of the tube bank
        flow_area = n_tubes * np.pi * inner_diameter**2 / 4
        self.flow_rate = velocity * flow_area  # [m3/s]
        self.volume = length * flow_area  # [m3]
        self.specific_area = 4 / inner_diameter  # wall area per liquid volume [1/m]
        self.wall_thickness = (
            inner_diameter / 2 * np.log(outer_diameter / inner_diameter)
        )

        # rhs of the cell balances
        def _fn_d(x, u, t):
            c_in = np.sum(u) / self.flow_rate
            c_upstream = np.concatenate(([c_in], x[:-1]))
            transport = self.n_cells * self.flow_rate / self.volume * (c_upstream - x)
            return transport - self.specific_area * self._flux(x)

        # jacobian of rhs wrt x
        def _jc_d(x, u, t):
            rate = self.n_cells * self.flow_rate / self.volume
            diagonal = -rate - self.specific_area * self._flux_derivative(x)
            return np.diag(diagonal) + np.diag(np.full(self.n_cells - 1, rate), k=-1)

        # output function: inventory, extracted, residual and loss
        def _fn_a(x, u, t):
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

    def _flux(self, c):
        """Flux from the liquid into vacuum at the concentrations ``c`` [mol/m2/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return k * c * zeta / (1 + zeta)
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return 2 * k * c_star * (np.sqrt(1 + np.maximum(c, 0.0) / c_star) - 1)

    def _flux_derivative(self, c):
        """Derivative of the flux with respect to the concentrations ``c`` [m/s]."""
        k = self.mass_transfer_coefficient
        if self.solubility_law == "sieverts":
            zeta = self.permeability / (k * self.solubility * self.wall_thickness)
            return np.full_like(c, k * zeta / (1 + zeta))
        c_star = (
            self.permeability / (2 * k * self.wall_thickness)
        ) ** 2 / self.solubility
        return k / np.sqrt(1 + np.maximum(c, 0.0) / c_star)


class VacuumSieveTray(DynamicalSystem):
    """Vacuum sieve tray: breeder droplets that release tritium while they fall.

    The liquid leaves a nozzle plate as droplets that fall through vacuum.
    Tritium diffuses out of each droplet, a rigid sphere, during its time of
    flight :math:`t_f` (Mertens et al., Fusion Eng. Des. 112, 487 (2016)):

    .. math::

        \\eta = 1 - \\frac{6}{\\pi^2} \\sum_{n=1}^{\\infty} \\frac{1}{n^2}
        \\exp\\left( -\\frac{4 D n^2 \\pi^2 t_f}{d^2} \\right)

    The efficiency does not depend on the concentration. The state is the
    tritium in flight, :math:`I`, which leaves after the time of flight:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - \\frac{I}{t_f}

    with :math:`t_f` from :math:`h = v_0 t_f + g t_f^2 / 2`. The extracted
    tritium is :math:`\\eta I / t_f` and the residual
    :math:`(1 - \\eta) I / t_f`. The droplet diameter is about 1.89 times
    the nozzle diameter (Okino et al. 2012). The default diffusivity is the
    value fitted by Okino et al. (2013).

    Parameters
    ----------
    droplet_diameter : float
        Droplet diameter [m]. Must be positive. Default 1.2e-3.
    fall_height : float
        Height of the fall [m]. Must be positive. Default 0.5.
    nozzle_velocity : float
        Liquid velocity at the nozzle [m/s]. Must be non-negative.
        Default 4.0.
    diffusivity : float
        Tritium diffusivity in the liquid [m2/s]. Must be positive.
        Default 3.4e-7.
    n_terms : int
        Number of terms of the series [-]. Must be at least 1. Default 200.
    initial_value : float
        Initial inventory [mol]. Must be non-negative. Default 0.0.

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the breeder, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium in the falling droplets [mol]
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
        droplet_diameter=1.2e-3,
        fall_height=0.5,
        nozzle_velocity=4.0,
        diffusivity=3.4e-7,
        n_terms=200,
        initial_value=0.0,
    ):

        # input validation
        for name, value in [
            ("droplet_diameter", droplet_diameter),
            ("fall_height", fall_height),
            ("diffusivity", diffusivity),
        ]:
            if not value > 0:
                raise ValueError(f"'{name}' must be positive but is {value}")
        if not nozzle_velocity >= 0:
            raise ValueError(
                f"'nozzle_velocity' must be non-negative but is {nozzle_velocity}"
            )
        if not n_terms >= 1:
            raise ValueError(f"'n_terms' must be at least 1 but is {n_terms}")
        if not initial_value >= 0:
            raise ValueError(
                f"'initial_value' must be non-negative but is {initial_value}"
            )

        # store parameters
        self.droplet_diameter = droplet_diameter
        self.fall_height = fall_height
        self.nozzle_velocity = nozzle_velocity
        self.diffusivity = diffusivity
        self.n_terms = int(n_terms)

        # rhs of the inventory ode
        def _fn_d(x, u, t):
            return np.sum(u) - x / self.fall_time

        # jacobian of rhs wrt x
        def _jc_d(x, u, t):
            return np.array([[-1 / self.fall_time]])

        # output function: inventory, extracted, residual and loss
        def _fn_a(x, u, t):
            outflow = x[0] / self.fall_time
            eta = self.efficiency
            return np.array([x[0], eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def fall_time(self):
        """Time of flight of a droplet [s]."""
        v0 = self.nozzle_velocity
        return (-v0 + np.sqrt(v0**2 + 2 * GRAVITY * self.fall_height)) / GRAVITY

    @property
    def efficiency(self):
        """Fraction of the tritium released during the fall [-]."""
        n = np.arange(1, self.n_terms + 1)
        exponent = (
            -4 * self.diffusivity * n**2 * np.pi**2 * self.fall_time
        ) / self.droplet_diameter**2
        return 1 - 6 / np.pi**2 * np.sum(np.exp(exponent) / n**2)


class BubbleColumnExtractor(DynamicalSystem):
    """Bubble column: purge gas bubbled through the breeder, closed-form efficiency.

    Gas rises through a column of liquid breeder and carries the tritium
    away. With tritium dilute in the gas, the efficiency of a column with
    axial dispersion in the liquid is (Malara, Fusion Technol. 28, 693 (1995),
    Eq. 34):

    .. math::

        \\eta = 1 - \\frac{4 q}{(1 + q)^2 e^{Bo (q - 1)/2}
        - (1 - q)^2 e^{-Bo (q + 1)/2}}, \\qquad
        q = \\sqrt{1 + \\frac{4 N_{TU}}{Bo}}

    with :math:`N_{TU} = a k_l \\tau` and the Bodenstein number
    :math:`Bo = u_l H / ((1 - \\varepsilon_g) D_l)`. Without dispersion
    (plug flow, Eq. 26) it is :math:`\\eta = 1 - e^{-N_{TU}}`. The efficiency
    does not depend on the concentration. The state is the tritium held in
    the liquid, :math:`I`, with residence time
    :math:`\\tau = (1 - \\varepsilon_g) A H / Q`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - \\frac{I}{\\tau}

    The extracted tritium is :math:`\\eta I / \\tau` and the residual
    :math:`(1 - \\eta) I / \\tau`.

    Parameters
    ----------
    height : float
        Height of the column [m]. Must be positive. Default 3.0.
    diameter : float
        Diameter of the column [m]. Must be positive. Default 0.5.
    flow_rate : float
        Volumetric flow rate of the liquid [m3/s]. Must be positive.
        Default 0.0596.
    gas_holdup : float
        Gas volume fraction [-]. Must be in [0, 1). Default 0.04.
    volumetric_transfer_coefficient : float
        Specific area times liquid mass-transfer coefficient, per liquid
        volume [1/s]. Must be positive. Default 1.26e-2.
    dispersion_coefficient : float
        Axial dispersion coefficient of the liquid, zero for plug flow
        [m2/s]. Must be non-negative. Default 0.0.
    initial_value : float
        Initial inventory [mol]. Must be non-negative. Default 0.0.

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the breeder, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the liquid [mol]
    extracted (1) : tritium carried away by the purge gas [mol/s]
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
        height=3.0,
        diameter=0.5,
        flow_rate=0.0596,
        gas_holdup=0.04,
        volumetric_transfer_coefficient=1.26e-2,
        dispersion_coefficient=0.0,
        initial_value=0.0,
    ):

        # input validation
        for name, value in [
            ("height", height),
            ("diameter", diameter),
            ("flow_rate", flow_rate),
            ("volumetric_transfer_coefficient", volumetric_transfer_coefficient),
        ]:
            if not value > 0:
                raise ValueError(f"'{name}' must be positive but is {value}")
        if not 0 <= gas_holdup < 1:
            raise ValueError(f"'gas_holdup' must be in [0, 1) but is {gas_holdup}")
        if not dispersion_coefficient >= 0:
            raise ValueError(
                f"'dispersion_coefficient' must be non-negative but is {dispersion_coefficient}"
            )
        if not initial_value >= 0:
            raise ValueError(
                f"'initial_value' must be non-negative but is {initial_value}"
            )

        # store parameters
        self.height = height
        self.diameter = diameter
        self.flow_rate = flow_rate
        self.gas_holdup = gas_holdup
        self.volumetric_transfer_coefficient = volumetric_transfer_coefficient
        self.dispersion_coefficient = dispersion_coefficient

        # rhs of the inventory ode
        def _fn_d(x, u, t):
            return np.sum(u) - x / self.tau

        # jacobian of rhs wrt x
        def _jc_d(x, u, t):
            return np.array([[-1 / self.tau]])

        # output function: inventory, extracted, residual and loss
        def _fn_a(x, u, t):
            outflow = x[0] / self.tau
            eta = self.efficiency
            return np.array([x[0], eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def tau(self):
        """Residence time of the liquid in the column [s]."""
        cross_section = np.pi * self.diameter**2 / 4
        return (1 - self.gas_holdup) * cross_section * self.height / self.flow_rate

    @property
    def efficiency(self):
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
        growing = (1 + q) ** 2 * np.exp(bodenstein * (q - 1) / 2)
        decaying = (1 - q) ** 2 * np.exp(-bodenstein * (q + 1) / 2)
        return 1 - 4 * q / (growing - decaying)


class BubbleColumnStaged(SemiExplicitDAE):
    """Bubble column in stages, with the back-pressure of tritium in the purge gas.

    The liquid flows down through ``n_cells`` well-mixed stages and the purge
    gas flows up, entering the bottom free of tritium. The liquid
    concentrations :math:`c_k` are differential states. The gas holds little
    tritium and crosses the column quickly, so its balances are algebraic, in
    the unknowns :math:`w_k = \\sqrt{p_g y_k}` (Malara, Fusion Technol. 28,
    693 (1995), Eqs. 1, 2 and 8 without dispersion):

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
        Height of the column [m]. Must be positive. Default 3.0.
    diameter : float
        Diameter of the column [m]. Must be positive. Default 0.5.
    flow_rate : float
        Volumetric flow rate of the liquid [m3/s]. Must be positive.
        Default 0.0596.
    gas_holdup : float
        Gas volume fraction [-]. Must be in [0, 1). Default 0.04.
    volumetric_transfer_coefficient : float
        Specific area times liquid mass-transfer coefficient, per liquid
        volume [1/s]. Must be positive. Default 1.26e-2.
    gas_flow_rate : float
        Molar flow rate of the purge gas [mol/s]. Must be positive.
        Default 0.19.
    gas_pressure : float
        Pressure of the purge gas [Pa]. Must be positive. Default 5.0e5.
    solubility : float
        Sieverts constant of the liquid [mol/m3/Pa^0.5]. Must be positive.
        Default 9.7e-4.
    n_cells : int
        Number of stages along the column [-]. Must be at least 1.
        Default 20.
    initial_value : float
        Initial inventory, spread evenly over the stages [mol]. Must be
        non-negative. Default 0.0.

    Inputs
    ------
    inflows (0, 1, ...) : tritium entering with the breeder, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the liquid [mol]
    extracted (1) : tritium carried out of the top by the purge gas [mol/s]
    residual (2) : tritium that leaves with the breeder [mol/s]
    loss (3) : tritium lost, zero in this model [mol/s]
    y_T2_out (4) : mole fraction of T2 in the gas leaving the top [-]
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
        height=3.0,
        diameter=0.5,
        flow_rate=0.0596,
        gas_holdup=0.04,
        volumetric_transfer_coefficient=1.26e-2,
        gas_flow_rate=0.19,
        gas_pressure=5.0e5,
        solubility=9.7e-4,
        n_cells=20,
        initial_value=0.0,
    ):

        # input validation
        for name, value in [
            ("height", height),
            ("diameter", diameter),
            ("flow_rate", flow_rate),
            ("volumetric_transfer_coefficient", volumetric_transfer_coefficient),
            ("gas_flow_rate", gas_flow_rate),
            ("gas_pressure", gas_pressure),
            ("solubility", solubility),
        ]:
            if not value > 0:
                raise ValueError(f"'{name}' must be positive but is {value}")
        if not 0 <= gas_holdup < 1:
            raise ValueError(f"'gas_holdup' must be in [0, 1) but is {gas_holdup}")
        if not n_cells >= 1:
            raise ValueError(f"'n_cells' must be at least 1 but is {n_cells}")
        if not initial_value >= 0:
            raise ValueError(
                f"'initial_value' must be non-negative but is {initial_value}"
            )

        # store parameters
        self.height = height
        self.diameter = diameter
        self.flow_rate = flow_rate
        self.gas_holdup = gas_holdup
        self.volumetric_transfer_coefficient = volumetric_transfer_coefficient
        self.gas_flow_rate = gas_flow_rate
        self.gas_pressure = gas_pressure
        self.solubility = solubility
        self.n_cells = int(n_cells)

        # liquid volume of one stage [m3]
        self.volume_cell = (
            (1 - gas_holdup) * np.pi * diameter**2 / 4 * height / self.n_cells
        )

        # tritium transferred from liquid to gas in each stage [mol/s]
        def _transfer(c, w):
            driving = c - self.solubility * w
            return self.volume_cell * self.volumetric_transfer_coefficient * driving

        # rhs of the liquid stages
        def _fn_d(c, w, u, t):
            c_in = np.sum(u) / self.flow_rate
            c_upstream = np.concatenate(([c_in], c[:-1]))
            carried = self.flow_rate * (c_upstream - c)
            return (carried - _transfer(c, w)) / self.volume_cell

        # constraint of the gas stages
        def _fn_a(c, w, u, t):
            w_below = np.concatenate((w[1:], [0.0]))
            carried = self.gas_flow_rate / self.gas_pressure * (w_below**2 - w**2)
            return carried + _transfer(c, w) / 2

        # jacobian of the constraint wrt the gas unknowns
        def _jc_z(c, w, u, t):
            slope = 2 * self.gas_flow_rate / self.gas_pressure * w
            exchange = (
                self.volume_cell
                * self.volumetric_transfer_coefficient
                * self.solubility
            )
            return np.diag(-slope - exchange / 2) + np.diag(slope[1:], k=1)

        # output function: inventory, extracted, residual, loss and gas outlet
        def _fn_o(c, w, u, t):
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
