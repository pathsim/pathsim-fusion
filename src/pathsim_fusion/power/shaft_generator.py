#########################################################################################
##
##                  Turbine-Generator Shaft Swing Equation (power/shaft_generator.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks.dynsys import DynamicalSystem
from pathsim.utils.mutable import mutable

# BLOCKS ================================================================================


@mutable
class ShaftGenerator(DynamicalSystem):
    """Turbine-generator shaft whose speed follows the swing equation.

    The turbine rotors and the generator rotor form one rotating mass. When
    the mechanical power from the turbine exceeds the electrical power drawn
    by the grid, the shaft speeds up; when it falls short, the shaft slows
    down. With the speed deviation :math:`\\Delta\\omega` in per unit of the
    synchronous speed and powers in per unit of the machine rating
    :math:`S_{base}`, the single-mass swing equation is

    .. math::

        2H \\frac{d \\Delta\\omega}{dt} = \\frac{P_m - P_e}{S_{base}} - D \\Delta\\omega

    where :math:`H` is the inertia constant, the time for which the kinetic
    energy of the shaft at synchronous speed could supply rated power, and
    :math:`D` lumps the damping of the machine and the frequency-dependent
    load. The outputs are the shaft speed and the electrical frequency

    .. math::

        \\omega = 1 + \\Delta\\omega, \\qquad f = f_0 \\, \\omega

    This is the L1-A model of BoP-15 (Fernández-Guillamón et al., Renew.
    Sustain. Energy Rev. 115, 109369, 2019, eqs. 1 to 6). It has no rotor
    angle, so it does not describe synchronising torque or loss of
    synchronism; it suits a grid represented by one aggregate frequency. A
    load rejection is an electrical power that drops to the house load: with
    no damping the shaft then accelerates at :math:`\\Delta P / (2 H S_{base})`
    per unit per second until a governor acts.

    The defaults are an ARC-class turbine-generator: rated at the 307.1 MW
    gross output of the ARC Rankine cycle (Colliva et al. 2024, Table 7), a
    60 Hz grid, :math:`H = 4` s from the 2 to 8 s range of thermal units
    (Fernández-Guillamón 2019, Table 1), and no damping, as for about 90 % of
    fleet turbine models (Overbye, ECEN 667 Lecture 13, 2023).

    Parameters
    ----------
    H : float
        Inertia constant on the machine rating [s]. Must be positive.
    D : float
        Damping coefficient, machine plus load [pu power / pu speed]. Must be
        non-negative.
    S_base : float
        Machine rating used for the per unit powers [W]. Must be positive.
    f_0 : float
        Synchronous (nominal) electrical frequency [Hz]. Must be positive.
    omega_0 : float
        Initial shaft speed in per unit of the synchronous speed [-].

    Inputs
    ------
    P_m
        Mechanical power from the turbine [W].
    P_e
        Electrical power drawn by the grid and house load [W].

    Outputs
    -------
    omega
        Shaft speed in per unit of the synchronous speed [-].
    f
        Electrical frequency [Hz].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "P_m": 0,
        "P_e": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "omega": 0,
        "f": 1,
    }

    def __init__(
        self,
        H=4.0,
        D=0.0,
        S_base=307.1e6,
        f_0=60.0,
        omega_0=1.0,
    ):

        # input validation
        if not H > 0:
            raise ValueError(f"'H' must be positive but is {H}")
        if not D >= 0:
            raise ValueError(f"'D' must be non-negative but is {D}")
        if not S_base > 0:
            raise ValueError(f"'S_base' must be positive but is {S_base}")
        if not f_0 > 0:
            raise ValueError(f"'f_0' must be positive but is {f_0}")
        if np.ndim(omega_0) != 0 or not np.isfinite(omega_0):
            raise ValueError(f"'omega_0' must be a finite number but is {omega_0}")

        # store parameters
        self.H = H
        self.D = D
        self.S_base = S_base
        self.f_0 = f_0
        self.omega_0 = omega_0

        # rhs of the swing equation for the speed deviation
        def _fn_d(x, u, t):
            P_m, P_e = u
            return ((P_m - P_e) / self.S_base - self.D * x) / (2.0 * self.H)

        # jacobian of rhs wrt x
        def _jc_d(x, u, t):
            return -self.D / (2.0 * self.H)

        # output function: speed and frequency, no passthrough of the inputs
        def _fn_a(x, u, t):
            # the state is a plain float until a solver is set
            omega = 1.0 + np.ravel(x)[0]
            return np.array([omega, self.f_0 * omega])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=omega_0 - 1.0,
        )
