"""
Bubble column gas-liquid contactor model solver.

This module solves the coupled, non-linear, second-order ordinary differential
equations that describe tritium transport in a counter-current bubble column,
based on the model by C. Malara (1995). The boundary value problem is solved
with the native :class:`~pathsim.blocks.BVP1D` block, which warm-starts the
mesh between evaluations and skips the re-solve when the boundary data is
unchanged. In the gas-limited regime, where the purge gas leaves in
equilibrium with the liquid inlet, the closed-form limit replaces the solve.
"""

import math
from typing import ClassVar

import numpy as np
import scipy.constants as const
from pathsim.blocks import BVP1D
from pathsim.utils.deprecation import deprecated
from scipy.integrate import quad
from scipy.optimize import root_scalar

from ...constants import (
    GAS_LIQUID_CONTACTOR_BO_G_MAX,
    GAS_LIQUID_CONTACTOR_GAS_LIMITED_K,
    GAS_LIQUID_CONTACTOR_MESH_EDGE_NODES,
    GAS_LIQUID_CONTACTOR_MESH_EDGE_SPACING,
    GAS_LIQUID_CONTACTOR_W_IN_MIN,
)

# --- Physical Constants ---
R = const.R  # J/(mol·K), Universal gas constant
N_A = const.N_A  # 1/mol, Avogadro's number
M_LiPb = 2.875e-25  # Kg/molecule, Lipb molecular mass

# --- Boundary condition types ---
BC_TYPES = ("C-C", "O-C")


def _calculate_properties(params):
    """
    Calculate temperature-dependent and geometry-dependent physical properties.

    This function computes fluid properties, flow characteristics,
    dimensionless numbers, and hydrodynamic parameters based on the input
    geometry and operating conditions.

    Args:
        params (dict): Dictionary of input parameters including T, D, g, Flow_l,
                       Flow_g, and P_0.

    Returns:
        dict: A dictionary containing the calculated physical properties.
    """
    T = params["T"]
    D = params["D"]
    flow_l = params["flow_l"]
    flow_g = params["flow_g"]
    P_in = params["P_in"]
    g = params["g"]

    # --- Fluid Properties (Temperature Dependent) ---
    # LiPb density and viscosity of Jauch et al. (1986), surface tension of
    # Mas de les Valls et al. (2008), tritium diffusivity of Terai et al. (1992)
    # and Sieverts constant of Reiter (1991), see GasLiquidContactor
    rho_l = 10.45e3 * (1 - 1.61e-4 * T)  # kg/m^3, Liquid (LiPb) density
    sigma_l = 0.52 - 0.11e-3 * T  # N/m, Surface tension, liquid-gas interface
    mu_l = 1.87e-4 * np.exp(11640 / (R * T))  # Pa.s, Dynamic viscosity of liquid
    nu_l = mu_l / rho_l  # m^2/s, Kinematic viscosity of liquid
    D_T = 2.5e-7 * np.exp(-27000 / (R * T))  # m^2/s, Tritium diffusion coeff
    K_s_at = 2.32e-8 * np.exp(-1350 / (R * T))  # atfrac*Pa^0.5, Sievert's const
    K_s = K_s_at * (rho_l / (M_LiPb * N_A))  # mol/(m^3·Pa^0.5)

    # --- Flow Properties ---
    A = np.pi * (D / 2) ** 2  # m^2, Cross-sectional area
    Q_l = flow_l / rho_l  # m^3/s, Volumetric liquid flow rate
    Q_g = (flow_g * R * T) / P_in  # m^3/s, Volumetric gas flow rate at inlet
    u_l = Q_l / A  # m/s, Superficial liquid velocity
    u_g0 = Q_g / A  # m/s, Superficial gas velocity at inlet

    # --- Dimensionless Numbers for Correlations ---
    Bn = (g * D**2 * rho_l) / sigma_l  # Bond number
    Ga = (g * D**3) / nu_l**2  # Galilei number
    Sc = nu_l / D_T  # Schmidt number
    Fr = u_g0 / (g * D) ** 0.5  # Froude number

    # --- Hydrodynamic and Mass Transfer Parameters ---
    # Gas hold-up eps_g from the correlation eps_g / (1 - eps_g)^4 = C of Akita and
    # Yoshida (1973), like the volumetric mass transfer coefficient h_l a below;
    # bubble diameter of Akita and Yoshida (1974)
    C = 0.2 * (Bn ** (1 / 8)) * (Ga ** (1 / 12)) * Fr

    def _f_holdup(e, C_val):
        return e / (1 - e) ** 4 - C_val

    # eps_g is about C for small C, so the lower end of the bracket follows C
    # and the absolute tolerance is relative to it
    try:
        sol = root_scalar(
            _f_holdup,
            args=(C,),
            bracket=[min(1e-12, 0.5 * C), 1 - 1e-12],
            xtol=1e-15 * min(C, 1.0),
        )
        epsilon_g = sol.root
    except Exception as exc:
        raise RuntimeError("Failed to solve for gas hold-up ε_g") from exc

    epsilon_l = 1 - epsilon_g  # Liquid phase fraction

    # Dispersion coefficients, Eqs. 18 and 19 of Malara (1995)
    E_l = (D * u_g0) / ((13 * Fr) / (1 + 6.5 * (Fr**0.8)))
    E_g = (0.2 * D**2) * u_g0

    # Interfacial area and mass transfer coefficients
    d_b = (26 * (Bn**-0.5) * (Ga**-0.12) * (Fr**-0.12)) * D
    a = 6 * epsilon_g / d_b
    h_l_a = D_T * (0.6 * Sc**0.5 * Bn**0.62 * Ga**0.31 * epsilon_g**1.1) / (D**2)
    h_l = h_l_a / a  # Mass transfer coefficient

    return {
        "rho_l": rho_l,
        "sigma_l": sigma_l,
        "mu_l": mu_l,
        "nu_l": nu_l,
        "K_s": K_s,
        "Q_l": Q_l,
        "Q_g": Q_g,
        "u_l": u_l,
        "u_g0": u_g0,
        "epsilon_g": epsilon_g,
        "epsilon_l": epsilon_l,
        "E_l": E_l,
        "E_g": E_g,
        "a": a,
        "h_l": h_l,
    }


def _calculate_dimensionless_groups(params, phys_props):
    """
    Calculate the dimensionless groups for the ODE system.

    Args:
        params (dict): Dictionary of input parameters including L, T, P_in,
                       g and c_T_inlet.
        phys_props (dict): Dictionary of physical properties calculated by
                           _calculate_properties.

    Returns:
        dict: A dictionary containing the dimensionless groups (Bo_l, phi_l,
              Bo_g, psi, nu, k). The gas phase is scaled by ``nu``, so ``k`` is
              the transfer number of the scaled gas balance. It grows as
              ``1/c_T_in`` and is infinite for a tritium-free liquid inlet.
    """
    # Unpack parameters
    L, T, P_in, c_T_in, g = (
        params["L"],
        params["T"],
        params["P_in"],
        params["c_T_in"],
        params["g"],
    )

    # Unpack physical properties
    rho_l, K_s, u_l, u_g0, epsilon_g, epsilon_l, E_l, E_g, a, h_l = (
        phys_props["rho_l"],
        phys_props["K_s"],
        phys_props["u_l"],
        phys_props["u_g0"],
        phys_props["epsilon_g"],
        phys_props["epsilon_l"],
        phys_props["E_l"],
        phys_props["E_g"],
        phys_props["a"],
        phys_props["h_l"],
    )

    # Calculate dimensionless groups
    psi = (rho_l * g * epsilon_l * L) / P_in  # Hydrostatic pressure ratio
    nu = ((c_T_in / K_s) ** 2) / P_in  # Equilibrium ratio
    Bo_l = u_l * L / (epsilon_l * E_l)  # Bodenstein number, liquid
    phi_l = a * h_l * L / u_l  # Transfer units, liquid
    # Bodenstein number, gas, capped: the plug-flow limit (see GAS_LIQUID_CONTACTOR_BO_G_MAX)
    Bo_g = min(u_g0 * L / (epsilon_g * E_g), GAS_LIQUID_CONTACTOR_BO_G_MAX)

    # Transfer units of the gas balance scaled by nu, k = phi_g / nu with
    # phi_g = 0.5 (R T c_T_in / P_in) (a h_l L / u_g0), written without nu
    k = 0.5 * R * T * K_s**2 * a * h_l * L / u_g0
    k = k / c_T_in if c_T_in > 0 else math.inf

    return {
        "Bo_l": Bo_l,
        "phi_l": phi_l,
        "Bo_g": Bo_g,
        "psi": psi,
        "nu": nu,
        "k": k,
    }


def _ode_system(xi, S, dim):
    """First-order ODE system (4 equations) of the dimensionless gas-liquid contactor model.

    The state is ``S = [x_T, dx_T/d(xi), w, dw/d(xi)]``, with the liquid
    concentration scaled by ``c_T_in`` and the gas mole fraction scaled by the
    equilibrium ratio, ``w = y_T2 / nu``, so all states are of order one at any
    inlet concentration. The signature matches what the native
    :class:`~pathsim.blocks.BVP1D` block expects, with the spatial mesh ``xi``
    of shape ``(m,)`` and the state ``S`` of shape ``(4, m)``.

    Args:
        xi (numpy.ndarray): Dimensionless axial coordinate, shape ``(m,)``.
        S (numpy.ndarray): State, shape ``(4, m)``.
        dim (dict): Dimensionless groups (Bo_l, phi_l, Bo_g, psi, k).

    Returns:
        numpy.ndarray: Derivatives ``dS/d(xi)``, shape ``(4, m)``.
    """
    Bo_l, phi_l, Bo_g, psi, k = (
        dim["Bo_l"],
        dim["phi_l"],
        dim["Bo_g"],
        dim["psi"],
        dim["k"],
    )

    x_T, dx_T_dxi, w, dw_dxi = S
    theta = x_T - np.sqrt(np.maximum(0, (1 - psi * xi) * w))

    dS0_dxi = dx_T_dxi  # d(x_T)/d(xi)
    dS1_dxi = Bo_l * (phi_l * theta - dx_T_dxi)  # d^2(x_T)/d(xi)^2
    dS2_dxi = dw_dxi  # d(w)/d(xi)
    term1 = (1 + 2 * psi / Bo_g) * dw_dxi
    term2 = k * theta
    dS3_dxi = (Bo_g / (1 - psi * xi)) * (term1 - term2)  # d^2(w)/d(xi)^2

    return np.vstack((dS0_dxi, dS1_dxi, dS2_dxi, dS3_dxi))


def _boundary_conditions(Sa, Sb, dim, w_in, BCs):
    """Boundary-condition residuals at xi=0 (Sa) and xi=1 (Sb).

    Args:
        Sa (numpy.ndarray): State at xi=0 (liquid outlet).
        Sb (numpy.ndarray): State at xi=1 (liquid inlet).
        dim (dict): Dimensionless groups (uses Bo_l, Bo_g).
        w_in (float): Inlet T2 mole fraction of the gas, scaled by ``nu``.
        BCs (str): Boundary-condition type, ``"C-C"`` or ``"O-C"``.

    Returns:
        numpy.ndarray: The four boundary-condition residuals.
    """
    Bo_l, Bo_g = dim["Bo_l"], dim["Bo_g"]

    if BCs == "C-C":  # Closed-Closed
        res1 = Sa[1]  # dx_T/d(xi) = 0 at xi=0
        res2 = Sb[0] - (1 - (1 / Bo_l) * Sb[1])  # x_T(1) = 1 - ...
        res3 = Sa[2] - w_in - (1 / Bo_g) * Sa[3]  # w(0) = w_in + ...
        res4 = Sb[3]  # dw/d(xi) = 0 at xi=1
    else:  # Open-Closed
        res1 = Sa[1]  # dx_T/d(xi) = 0 at xi=0
        res2 = Sb[0] - 1.0  # x_T(1) = 1
        res3 = Sa[2] - w_in  # w(0) = w_in
        res4 = Sb[3]  # dw/d(xi) = 0 at xi=1

    return np.array([res1, res2, res3, res4])


def _gas_limited(params, dim, BCs):
    """Closed-form outlet state in the gas-limited regime.

    For a large gas transfer number ``k`` the purge gas takes up little tritium
    compared with the liquid flow. The liquid stays at its inlet concentration
    to leading order and the gas is in equilibrium with it,
    ``w = 1 / (1 - psi xi)``, after a jump from ``w_in`` at the gas inlet. The
    transfer is then ``theta = w' / k``, and the linear liquid balance with this
    source gives

    ``eff = phi_l / k [(1 - w_in) W(0) + int_0^1 psi / (1 - psi s)^2 W(s) ds]``

    with ``W = 1`` for C-C, where this is the tritium balance, and
    ``W(s) = 1 - exp(-Bo_l (1 - s))`` for O-C, whose open liquid inlet passes
    part of the transfer back out by dispersion. The efficiency goes to zero as
    ``1/k``, i.e. linearly with ``c_T_in``. A tritium-free inlet gives zero
    exactly.

    Args:
        params (dict): Input parameters including c_T_in and y_T2_in.
        dim (dict): Dimensionless groups.
        BCs (str): Boundary-condition type, ``"C-C"`` or ``"O-C"``.

    Returns:
        tuple, None: Extraction efficiency and the T2 mole fraction of the
        gas outlet, or ``None`` outside the regime:
        ``k`` below ``GAS_LIQUID_CONTACTOR_GAS_LIMITED_K``, or an inlet gas above equilibrium
        with the liquid inlet, where the liquid takes up tritium and the
        leading-order limit does not hold.
    """
    k, psi, nu, phi_l, Bo_l = (dim[key] for key in ("k", "psi", "nu", "phi_l", "Bo_l"))
    y_T2_out = nu / (1 - psi)
    if k < GAS_LIQUID_CONTACTOR_GAS_LIMITED_K or params["y_T2_in"] > y_T2_out:
        return None
    if params["c_T_in"] == 0:
        return 0.0, 0.0

    def W(s):
        return 1.0 if BCs == "C-C" else 1 - np.exp(-Bo_l * (1 - s))

    w_in = params["y_T2_in"] / nu
    uptake = quad(lambda s: psi / (1 - psi * s) ** 2 * W(s), 0, 1)[0]
    efficiency = phi_l / k * ((1 - w_in) * W(0.0) + uptake)
    return efficiency, y_T2_out


def _process_results(efficiency, y_T2_out, params, phys_props, dim_params):
    """
    Process the outlet state into dimensional results.

    This function converts the dimensionless outlet state into dimensional
    quantities, calculates the extraction efficiency, performs a mass balance
    check, and aggregates all results.

    Args:
        efficiency (float): Extraction efficiency ``1 - x_T(0)``, passed as
            such so a small efficiency keeps its digits.
        y_T2_out (float): T2 mole fraction of the gas outlet, at xi=1.
        params (dict): The original input parameters.
        phys_props (dict): The calculated physical properties.
        dim_params (dict): The calculated dimensionless groups.

    Returns:
        dict: The dimensional results dictionary.
    """

    # Unpack parameters
    c_T_in, P_in, T = params["c_T_in"], params["P_in"], params["T"]
    y_T2_in = params["y_T2_in"]

    Q_l, Q_g = phys_props["Q_l"], phys_props["Q_g"]

    # Dimensional results
    c_T_out = (1 - efficiency) * c_T_in
    P_out = P_in * (1 - dim_params["psi"])
    P_T2_out = y_T2_out * P_out
    P_T2_in = y_T2_in * P_in

    # Tritium molar flows from the converged solution (mol/s). Each T2 molecule
    # carries two tritium atoms.
    n_T_in_liquid = c_T_in * Q_l
    n_T_in_gas = 2 * P_T2_in * Q_g / (R * T)
    n_T_out_liquid = c_T_out * Q_l
    Q_g_out = Q_g * (P_in / P_out)  # m3/s
    n_T_out_gas = 2 * P_T2_out * Q_g_out / (R * T)

    n_T_in = n_T_in_liquid + n_T_in_gas
    n_T_out = n_T_out_liquid + n_T_out_gas

    # Mass-balance residual reported as a diagnostic. For closed-closed (C-C)
    # boundary conditions it is at numerical-noise level; for open-closed (O-C)
    # it reflects the dispersive flux neglected by the open inlet condition.
    return {
        "c_T_outlet [mol/m^3]": c_T_out,
        "y_T2_outlet_gas": y_T2_out,
        "extraction_efficiency [fraction]": efficiency,
        "total_gas_P_outlet [Pa]": P_out,
        "liquid_vol_flow [m^3/s]": Q_l,
        "gas_vol_flow_outlet [m^3/s]": Q_g_out,
        "tritium_out_liquid [mol/s]": n_T_out_liquid,
        "tritium_out_gas [mol/s]": n_T_out_gas,
        "Total tritium in [mol/s]": n_T_in,
        "Total tritium out [mol/s]": n_T_out,
        "mass_balance_residual [mol/s]": n_T_in - n_T_out,
    }


class GasLiquidContactor(BVP1D):
    r"""Counter-current bubble column gas-liquid contactor for tritium extraction.

    Solves the coupled, non-linear, second-order boundary value problem that
    describes tritium transport between a liquid metal (LiPb) stream and a
    purge gas in a counter-current bubble column. The model is that of [1]_
    and accounts for axial dispersion, interfacial mass transfer via
    Sieverts' law, and hydrostatic pressure variation along the column.

    The block is a specialisation of the native :class:`~pathsim.blocks.BVP1D`
    block: the constructor seeds the parent with the Malara right-hand side and
    boundary conditions, and the four block inputs supply the per-evaluation
    boundary data. The hydrodynamic correlations and dimensionless groups are
    computed from the current input inside the collocation callbacks. As for any
    ``BVP1D``, the solve is warm-started from the previous mesh and skipped
    entirely when the input is unchanged. After each solve the dimensionless
    endpoint solution is post-processed into the dimensional output ports.

    At low inlet concentration the column is gas-limited: Sieverts' law caps
    the T2 partial pressure the purge gas can reach, so the gas leaves in
    equilibrium with the liquid inlet and the efficiency goes to zero linearly
    with ``c_T_in``. There the closed-form limit replaces the solve, and a
    tritium-free inlet gives zero tritium flows exactly.

    The efficiency is ``1 - c_T_out / c_T_in``. It is negative when the purge
    gas carries tritium into the liquid (absorption).

    A NaN input is passed on as NaN outputs, an input outside its physical
    range raises a ``ValueError``.

    Use :meth:`results` to retrieve the full dimensional result dictionary,
    which additionally contains the tritium balance.

    The balance equations and the closed-closed (``"C-C"``) and open-closed
    (``"O-C"``) boundary conditions follow [1]_ and [2]_, as written out in
    Eqs. 2 to 6 of [3]_, where the model reproduces the results of [2]_. The
    LiPb properties are the density and viscosity of [4]_ (Part II), the
    surface tension of [5]_, the tritium diffusivity of [6]_ and the Sieverts
    constant of [7]_; the viscosity, diffusivity and Sieverts constant are
    those of Table II of [8]_. The gas hold-up and the volumetric
    mass-transfer coefficient follow Eqs. 11 and 18 of [9]_ (Eqs. 21 and 22
    of [1]_), the bubble diameter Eq. 35 of [1]_ (from [10]_, which was not
    read), and the axial dispersion coefficients Eqs. 18 and 19 of [1]_.

    **Input ports:**
    ``c_T_in`` -- dissolved tritium concentration in liquid inlet [mol/m³],
    ``flow_l`` -- liquid mass flow rate [kg/s],
    ``y_T2_inlet`` -- T₂ mole fraction in inlet gas [-],
    ``flow_g`` -- gas molar flow rate [mol/s].

    **Output ports:**
    ``c_T_out`` -- dissolved tritium concentration in liquid outlet [mol/m³],
    ``y_T2_out`` -- T₂ mole fraction in outlet gas [-],
    ``eff`` -- extraction efficiency [-],
    ``P_out`` -- total gas outlet pressure [Pa],
    ``Q_l`` -- liquid volumetric flow rate [m³/s],
    ``Q_g_out`` -- gas volumetric flow rate at outlet [m³/s],
    ``n_T_out_liquid`` -- tritium molar flow in liquid outlet [mol/s],
    ``n_T_out_gas`` -- tritium molar flow in gas outlet [mol/s].

    Parameters
    ----------
    P_in : float
        Inlet operating pressure [Pa].
    L : float
        Column height [m].
    D : float
        Column diameter [m].
    T : float
        Operating temperature [K]. Used to compute temperature-dependent
        LiPb properties (density, viscosity, Sieverts' constant, etc.).
    BCs : str
        Boundary condition type for the BVP: ``"C-C"`` (closed-closed) or
        ``"O-C"`` (open-closed).
    g : float, optional
        Gravitational acceleration [m/s²]. Default: ``scipy.constants.g``.
    initial_nb_of_elements : int, optional
        Number of equidistant mesh elements for the initial BVP grid, which is
        refined further towards both ends of the column. Default: 20.
    tol : float, optional
        Solver tolerance for the BVP. Default: 1e-5.
    max_nodes : int, optional
        Maximum number of mesh nodes allowed during BVP refinement. Default:
        10000.

    Raises
    ------
    ValueError
        if a parameter is outside its valid range

    References
    ----------
    .. [1] Malara, C. (1995). "Tritium Extraction from Pb-17Li by Bubble
           Columns". Fusion Technology, 28(3P1), 693-699.
           :doi:`10.13182/FST95-A30485`
    .. [2] Mohan, S., Bhanja, K., and Sandeep, K. C. (2010). "Experimental
           design of tritium extraction loop from lead lithium eutectic".
           Fusion Engineering and Design, 85(5), 803-808.
           :doi:`10.1016/j.fusengdes.2010.05.036`
    .. [3] Delaporte-Mathurin, R., et al. (2026). "Physics-informed tritium
           fuel cycle modelling workflow for fusion reactors". arXiv preprint.
           https://arxiv.org/abs/2603.25751
    .. [4] Jauch, U., Karcher, V., Schulz, B., and Haase, G. (1986).
           "Thermophysical Properties in the System Li-Pb". Kernforschungszentrum
           Karlsruhe, KfK 4144.
           https://publikationen.bibliothek.kit.edu/270023941
    .. [5] Mas de les Valls, E., et al. (2008). "Lead-lithium eutectic
           material database for nuclear fusion technology". Journal of
           Nuclear Materials, 376(3), 353-357.
           :doi:`10.1016/j.jnucmat.2008.02.016`
    .. [6] Terai, T., Nagai, S., Yoneoka, T., and Takahashi, Y. (1992).
           "Diffusion coefficient of tritium in molten lithium-lead alloy
           (Li17Pb83) under neutron irradiation at elevated temperatures".
           Journal of Nuclear Materials, 187(3), 247-253.
           :doi:`10.1016/0022-3115(92)90504-E`
    .. [7] Reiter, F. (1991). "Solubility and diffusivity of hydrogen isotopes
           in liquid Pb17Li". Fusion Engineering and Design, 14(3-4), 207-211.
           :doi:`10.1016/0920-3796(91)90003-9`
    .. [8] Humrickhouse, P. W., and Merrill, B. J. (2015). "Vacuum Permeator
           Analysis for Extraction of Tritium from DCLL Blankets". Fusion
           Science and Technology, 68(2), 295-302. :doi:`10.13182/FST14-941`
    .. [9] Akita, K., and Yoshida, F. (1973). "Gas Holdup and Volumetric Mass
           Transfer Coefficient in Bubble Columns. Effects of Liquid
           Properties". Industrial and Engineering Chemistry Process Design
           and Development, 12(1), 76-80. :doi:`10.1021/i260045a015`
    .. [10] Akita, K., and Yoshida, F. (1974). "Bubble Size, Interfacial
            Area, and Liquid-Phase Mass Transfer Coefficient in Bubble
            Columns". Industrial and Engineering Chemistry Process Design and
            Development, 13(1), 84-91. :doi:`10.1021/i260049a016`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "c_T_in": 0,
        "flow_l": 1,
        "y_T2_inlet": 2,
        "flow_g": 3,
    }
    output_port_labels: ClassVar[dict[str, int]] = {
        "c_T_out": 0,
        "y_T2_out": 1,
        "eff": 2,
        "P_out": 3,
        "Q_l": 4,
        "Q_g_out": 5,
        "n_T_out_liquid": 6,
        "n_T_out_gas": 7,
    }

    def __init__(
        self,
        P_in,
        L,
        D,
        T,
        BCs,
        g=const.g,
        initial_nb_of_elements=20,
        tol=1e-5,
        max_nodes=10000,
    ):
        for name, value in (("P_in", P_in), ("L", L), ("D", D), ("T", T), ("g", g)):
            if not value > 0:
                raise ValueError(f"'{name}' must be positive but is {value}")
        if BCs not in BC_TYPES:
            raise ValueError(f"'BCs' must be one of {BC_TYPES} but is {BCs!r}")
        if not tol > 0:
            raise ValueError(f"'tol' must be positive but is {tol}")
        if initial_nb_of_elements < 1:
            raise ValueError(
                f"'initial_nb_of_elements' must be at least 1 "
                f"but is {initial_nb_of_elements}"
            )
        if (
            max_nodes
            <= initial_nb_of_elements + 2 * GAS_LIQUID_CONTACTOR_MESH_EDGE_NODES
        ):
            raise ValueError(
                f"'max_nodes' must exceed the initial mesh "
                f"({initial_nb_of_elements + 1 + 2 * GAS_LIQUID_CONTACTOR_MESH_EDGE_NODES} nodes) "
                f"but is {max_nodes}"
            )

        # fixed operating point and geometry; the four block inputs supply the
        # per-evaluation boundary data (c_T_in, flow_l, y_T2_inlet, flow_g)
        self.params = {
            "P_in": P_in,
            "L": L,
            "g": g,
            "D": D,
            "T": T,
            "elements": initial_nb_of_elements,
            "BCs": BCs,
        }
        self.BCs = BCs

        # cache of (physical properties, dimensionless groups) keyed on the input
        # so the hydrodynamic correlations run once per operating point instead of
        # on every collocation mesh point
        self._u_cache = None
        self._phys = None
        self._dim = None

        # dimensional results of the most recent successful evaluation
        self._results = None

        # initial mesh graded towards the gas inlet and outlet layers, and a
        # guess of the liquid at its inlet concentration and the gas at
        # equilibrium with it
        edge = np.geomspace(
            GAS_LIQUID_CONTACTOR_MESH_EDGE_SPACING,
            0.1,
            GAS_LIQUID_CONTACTOR_MESH_EDGE_NODES,
        )
        mesh = np.unique(
            np.concatenate(
                (np.linspace(0.0, 1.0, initial_nb_of_elements + 1), edge, 1 - edge)
            )
        )

        # seed the native BVP block with the Malara model physics; sample the two
        # domain endpoints so the dimensionless outlet/inlet states are available
        super().__init__(
            fun=self._ode,
            bc=self._bc,
            n=4,
            domain=(0.0, 1.0),
            n_nodes=mesh,
            x_eval=np.array([0.0, 1.0]),
            y0=np.array([[1.0], [0.0], [1.0], [0.0]]),
            tol=tol,
            max_nodes=max_nodes,
        )

    def reset(self):
        """Reset the BVP warm-start and the dimensional results."""
        super().reset()
        self._results = None

    def _operating_point(self, u):
        """Parameters merged with the boundary data of the input `u`."""
        c_T_in, flow_l, y_T2_inlet, flow_g = u
        p = dict(self.params)
        p["c_T_in"] = c_T_in
        p["flow_l"] = flow_l
        p["flow_g"] = flow_g
        p["y_T2_in"] = y_T2_inlet
        return p

    def _physics(self, u):
        """Physical properties and dimensionless groups for the input `u`.

        Cached on `u` so the hydrodynamic correlations (and the gas hold-up
        root solve) run once per operating point rather than on every mesh
        point of the collocation solve.
        """
        if self._u_cache is not None and np.array_equal(u, self._u_cache):
            return self._phys, self._dim

        p = self._operating_point(u)
        phys = _calculate_properties(p)

        # guard against a non-physical (non-positive) gas outlet pressure
        P_out = p["P_in"] - phys["rho_l"] * (1 - phys["epsilon_g"]) * p["g"] * p["L"]
        if P_out <= 0:
            raise ValueError(
                f"Calculated gas outlet pressure is non-positive ({P_out:.2e} Pa). "
                "Check input parameters P_in, L, etc."
            )

        dim = _calculate_dimensionless_groups(p, phys)

        self._u_cache = np.array(u, dtype=float)
        self._phys, self._dim = phys, dim
        return phys, dim

    def _ode(self, xi, S, p, u):
        """Malara right-hand side, with dimensionless groups derived from `u`."""
        _, dim = self._physics(u)
        return _ode_system(xi, S, dim)

    def _bc(self, Sa, Sb, p, u):
        """Malara boundary conditions, with groups derived from `u`."""
        _, dim = self._physics(u)
        w_in = max(u[2] / dim["nu"], GAS_LIQUID_CONTACTOR_W_IN_MIN)
        return _boundary_conditions(Sa, Sb, dim, w_in, self.BCs)

    @staticmethod
    def _validate_input(u):
        """Raise if the boundary data is outside its physical range."""
        c_T_in, flow_l, y_T2_inlet, flow_g = u
        if c_T_in < 0:
            raise ValueError(f"'c_T_in' must be non-negative but is {c_T_in}")
        if not flow_l > 0:
            raise ValueError(f"'flow_l' must be positive but is {flow_l}")
        if not 0 <= y_T2_inlet <= 1:
            raise ValueError(f"'y_T2_inlet' must be in [0, 1] but is {y_T2_inlet}")
        if not flow_g > 0:
            raise ValueError(f"'flow_g' must be positive but is {flow_g}")
        if c_T_in == 0 and y_T2_inlet > 0:
            raise ValueError(
                "a tritium-free liquid inlet ('c_T_in' = 0) with tritium in the "
                "inlet gas is not supported, the model is scaled by 'c_T_in'"
            )

    def update(self, t):
        """Solve the BVP and expose the dimensional results at the output ports.

        In the gas-limited regime the closed-form limit is used. Otherwise the
        solve is delegated to :class:`~pathsim.blocks.BVP1D` (warm-started, and
        skipped when the input is unchanged). The dimensionless outlet state is
        post-processed into the eight dimensional output ports.

        Parameters
        ----------
        t : float
            evaluation time

        Raises
        ------
        ValueError
            if the input is outside its physical range
        RuntimeError
            if the BVP solve did not converge
        """
        u = self.inputs.to_array()

        # an upstream NaN is passed on rather than hidden or raised
        if np.isnan(u).any():
            self.outputs.update_from_array(
                np.full(len(self.output_port_labels), np.nan)
            )
            return

        self._validate_input(u)
        p = self._operating_point(u)
        phys, dim = self._physics(u)

        outlet = _gas_limited(p, dim, self.BCs)
        if outlet is None:
            super().update(t)
            if not self.success:
                raise RuntimeError("BVP solver failed to converge.")
            S_ends = self.solution()
            outlet = 1 - S_ends[0, 0], dim["nu"] * S_ends[2, 1]
        self.success = True

        self._results = res = _process_results(*outlet, p, phys, dim)
        self.outputs.update_from_array(
            np.array(
                [
                    res["c_T_outlet [mol/m^3]"],
                    res["y_T2_outlet_gas"],
                    res["extraction_efficiency [fraction]"],
                    res["total_gas_P_outlet [Pa]"],
                    res["liquid_vol_flow [m^3/s]"],
                    res["gas_vol_flow_outlet [m^3/s]"],
                    res["tritium_out_liquid [mol/s]"],
                    res["tritium_out_gas [mol/s]"],
                ]
            )
        )

    def results(self):
        """Dimensional results of the most recent successful evaluation.

        Returns
        -------
        dict, None
            Dimensional results (outlet concentration, extraction efficiency,
            outlet pressure, volumetric flows, tritium molar flows and the mass
            balance), or ``None`` if no successful evaluation has happened yet.
        """
        return self._results


# short name of earlier releases, a subclass so that PathView still finds it
@deprecated(version="0.4.0", replacement="GasLiquidContactor")
class GLC(GasLiquidContactor):
    """Counter-current bubble column gas-liquid contactor, old name of GasLiquidContactor.

    Same block as :class:`GasLiquidContactor`, kept so that scripts and PathView
    diagrams written for earlier releases still run. See
    :class:`GasLiquidContactor` for the parameters, inputs and outputs.
    """
