#########################################################################################
##
##                  Steam Turbine Governor, TGOV1 (power/turbine_governor.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks.dynsys import DynamicalSystem
from pathsim.utils.mutable import mutable

# BLOCKS ================================================================================


@mutable
class TurbineGovernor(DynamicalSystem):
    """Steam turbine governor with droop, valve lag and reheat (TGOV1).

    The governor opens the steam valves when the shaft slows down and closes
    them when it speeds up, in proportion to the speed error (droop). The
    valve follows its demand with a lag and stays within its position limits.
    The turbine then delivers a fast share of the power from the HP section
    and a slow share delayed by the reheater. With the speed deviation
    :math:`\\Delta\\omega = \\omega - 1` and powers in per unit of
    :math:`P_{base}`:

    .. math::

        T_v \\frac{dx_v}{dt} = P_{ref} - \\frac{\\Delta\\omega}{R} - x_v,
        \\qquad V_{min} \\le x_v \\le V_{max}

    .. math::

        T_{rh} \\frac{dx_{rh}}{dt} = x_v - x_{rh}

    .. math::

        P_m = F_{HP}\\, x_v + (1 - F_{HP})\\, x_{rh} - D_t \\Delta\\omega

    The valve limit is non-windup: at a limit the valve state stops and
    leaves it as soon as the demand turns back. A state that a solver step
    carries past the limit relaxes back onto it with :math:`T_v`. In steady state the power
    changes by :math:`-\\Delta\\omega / R`, so a 5 % droop moves the valve
    through its full range for a 5 % speed change.

    This is the TGOV1 model of Sec. 2.2 and Fig. 2-1 of [1]_, with the
    reference in per unit power, i.e. :math:`P_{ref} = V_{ref} / R` of the
    PSS/E form, and the lead-lag :math:`(1 + s T_2) / (1 + s T_3)` written
    with the HP fraction :math:`F_{HP} = T_2 / T_3` and :math:`T_{rh} = T_3`,
    as [1]_ identifies them. It assumes constant steam pressure and
    temperature, and has no valve rate limits or deadband. The relaxation
    of a state past the valve limit is own construction.

    The defaults are a 5 % droop and the time constants of the TGOV1 models
    in the 2022 EI/WECC cases (slide 15 of [2]_: :math:`T_1` below 0.5 s,
    :math:`T_3` 6 s on average, :math:`D_t` zero in about 90 % of the
    models), with the HP share of the ARC turbine, 86.4 of 311.8 MW (Table 5
    of [3]_), and the 307.1 MW ARC gross output (Table 7 of [3]_) as base.

    Parameters
    ----------
    R : float
        Droop, per unit speed change for a full per unit power change [-].
        Must be positive.
    T_v : float
        Valve (steam chest) time constant [s]. Must be positive.
    T_rh : float
        Reheater time constant [s]. Must be positive.
    F_HP : float
        Fraction of the power from the HP section, ahead of the reheater [-].
        Must be between 0 and 1.
    D_t : float
        Turbine damping [pu power / pu speed]. Must be non-negative.
    V_min : float
        Lower valve limit [pu of ``P_base``].
    V_max : float
        Upper valve limit [pu of ``P_base``]. Must exceed ``V_min``.
    P_base : float
        Base power for the per unit values [W]. Must be positive.
    P_init : float
        Initial mechanical power, the steady state the governor starts in [W].
        Must lie within the valve limits.

    Inputs
    ------
    omega
        Shaft speed in per unit of the synchronous speed [-].
    P_ref
        Load reference, the power at synchronous speed [W].

    Outputs
    -------
    P_m
        Mechanical power to the shaft [W].
    valve
        Valve position [pu of ``P_base``].

    References
    ----------
    .. [1] IEEE PES Power System Dynamic Performance Committee (2013).
           "Dynamic Models for Turbine-Governors in Power System Studies".
           Technical Report PES-TR1.
           https://resourcecenter.ieee-pes.org/publications/technical-reports/pestr1
    .. [2] Overbye, T. J. (2023). "ECEN 667 Power System Stability, Lecture 13:
           Governors". Texas A&M University.
           https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
    .. [3] Colliva, F., Ciurluini, C., Iaboni, A., Centomani, G. V., Trotta,
           A., and Giannetti, F. (2024). "Analysis of Power Conversion System
           Options for ARC-like Tokamak Fusion Reactor Balance of Plant".
           Sustainability, 16(17), 7480. :doi:`10.3390/su16177480`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "omega": 0,
        "P_ref": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "P_m": 0,
        "valve": 1,
    }

    def __init__(
        self,
        R=0.05,
        T_v=0.5,
        T_rh=6.0,
        F_HP=0.277,
        D_t=0.0,
        V_min=0.0,
        V_max=1.0,
        P_base=307.1e6,
        P_init=307.1e6,
    ):

        # input validation
        if not R > 0:
            raise ValueError(f"'R' must be positive but is {R}")
        if not T_v > 0:
            raise ValueError(f"'T_v' must be positive but is {T_v}")
        if not T_rh > 0:
            raise ValueError(f"'T_rh' must be positive but is {T_rh}")
        if not 0 <= F_HP <= 1:
            raise ValueError(f"'F_HP' must be between 0 and 1 but is {F_HP}")
        if not D_t >= 0:
            raise ValueError(f"'D_t' must be non-negative but is {D_t}")
        if not V_max > V_min:
            raise ValueError(f"'V_max' must exceed 'V_min' but is {V_max}")
        if not P_base > 0:
            raise ValueError(f"'P_base' must be positive but is {P_base}")
        if not V_min <= P_init / P_base <= V_max:
            raise ValueError(
                f"'P_init' must lie within the valve limits but is {P_init}"
            )

        # store parameters
        self.R = R
        self.T_v = T_v
        self.T_rh = T_rh
        self.F_HP = F_HP
        self.D_t = D_t
        self.V_min = V_min
        self.V_max = V_max
        self.P_base = P_base
        self.P_init = P_init

        # rhs of valve and reheater states, non-windup valve limit
        def _fn_d(x, u, t):
            x_v, x_rh = x
            omega, P_ref = u
            demand = P_ref / self.P_base - (omega - 1.0) / self.R
            dx_v = (demand - x_v) / self.T_v
            # past a limit the state relaxes back onto it instead of freezing
            if x_v >= self.V_max and dx_v > 0:
                dx_v = (self.V_max - x_v) / self.T_v
            elif x_v <= self.V_min and dx_v < 0:
                dx_v = (self.V_min - x_v) / self.T_v
            dx_rh = (np.clip(x_v, self.V_min, self.V_max) - x_rh) / self.T_rh
            return np.array([dx_v, dx_rh])

        # jacobian of rhs wrt x, away from the valve limits
        def _jc_d(x, u, t):
            return np.array(
                [
                    [-1.0 / self.T_v, 0.0],
                    [1.0 / self.T_rh, -1.0 / self.T_rh],
                ]
            )

        # output function: mechanical power and valve position
        def _fn_a(x, u, t):
            x_v, x_rh = x
            omega = u[0]
            valve = np.clip(x_v, self.V_min, self.V_max)
            P_m = self.F_HP * valve + (1.0 - self.F_HP) * x_rh
            P_m -= self.D_t * (omega - 1.0)
            return np.array([self.P_base * P_m, valve])

        x_0 = P_init / P_base
        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([x_0, x_0]),
        )
