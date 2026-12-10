#########################################################################################
##
##                  Pulse and Dwell Power Schedule (power/pulsed_power_source.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from pathsim.blocks import Block
from pathsim.events import Schedule
from pathsim.utils.mutable import mutable

# BLOCKS ================================================================================


@mutable
class PulsedPowerSource(Block):
    """Thermal power of a pulsed fusion plant, with ramps between pulse and dwell.

    A tokamak with inductive current drive alternates a burn at full power with a
    dwell in which only decay heat remains. The source holds full power until
    ``t_start``, then repeats the cycle ramp-down, dwell, ramp-up, burn:

    .. math::

        g(\\tau) =
        \\begin{cases}
        1 - \\tau / t_{rd} & 0 \\le \\tau < t_{rd} \\\\
        0 & t_{rd} \\le \\tau < t_{rd} + t_{dw} \\\\
        (\\tau - t_{rd} - t_{dw}) / t_{ru} & t_{rd} + t_{dw} \\le \\tau
            < t_{rd} + t_{dw} + t_{ru} \\\\
        1 & \\text{otherwise}
        \\end{cases}

    .. math::

        P(t) = P_{pulse} \\left[ f_{dwell} + (1 - f_{dwell})\\, g \\right]

    where :math:`\\tau = (t - t_{start}) \\bmod T` and the period is
    :math:`T = t_{rd} + t_{dw} + t_{ru} + t_{burn}`. Before ``t_start`` the
    plasma state is 1. The ramps are linear between the dwell and pulse levels.
    Scheduled events at each corner of the waveform make adaptive solvers step
    onto it, so the energy delivered over a cycle is integrated exactly.

    The defaults are the ARC-like cycle of [1]_ (Sec. 2.4.1, Fig. 2.7, and
    Sec. 3.2.2.1): 630 MWth nominal, a 1800 s burn, a 120 s dwell at 1 % of
    nominal power, and 100 s ramps, so one cycle lasts 2120 s. The
    piecewise linear form with the dwell floor :math:`f_{dwell}` follows the
    shape of Fig. 2.7 of [1]_; the default ``t_start`` is own construction.

    Parameters
    ----------
    P_pulse : float
        Thermal power during the burn [W]. Must be non-negative.
    f_dwell : float
        Fraction of ``P_pulse`` left during the dwell (decay heat) [-]. Must be
        between 0 and 1.
    t_burn : float
        Duration of the burn at full power, ramps not included [s]. Must be
        non-negative.
    t_dwell : float
        Duration of the dwell at ``f_dwell * P_pulse``, ramps not included [s].
        Must be non-negative.
    t_ramp_up : float
        Duration of the ramp from dwell to pulse power [s]. Must be non-negative.
    t_ramp_down : float
        Duration of the ramp from pulse to dwell power [s]. Must be non-negative.
    t_start : float
        Time at which the first ramp-down begins. The source is at full power
        before it [s]. Must be non-negative.

    Inputs
    ------
    None

    Outputs
    -------
    P
        Thermal power [W].
    burn
        Plasma state, 1 in the burn, 0 in the dwell, linear in the ramps [-].

    References
    ----------
    .. [1] Colliva, F. (2025). "Balance of plant design and optimization for
           Tokamak fusion power plants: applications to ARC-like and EU-DEMO
           reactors". PhD thesis, Sapienza University of Rome.
           https://hdl.handle.net/11573/1739987
    """

    input_port_labels: ClassVar[dict[str, int]] = {}

    output_port_labels: ClassVar[dict[str, int]] = {
        "P": 0,
        "burn": 1,
    }

    def __init__(
        self,
        P_pulse=630e6,
        f_dwell=0.01,
        t_burn=1800.0,
        t_dwell=120.0,
        t_ramp_up=100.0,
        t_ramp_down=100.0,
        t_start=1800.0,
    ):
        super().__init__()

        # input validation
        if not P_pulse >= 0:
            raise ValueError(f"'P_pulse' must be non-negative but is {P_pulse}")
        if not 0 <= f_dwell <= 1:
            raise ValueError(f"'f_dwell' must be between 0 and 1 but is {f_dwell}")
        for name, value in [
            ("t_burn", t_burn),
            ("t_dwell", t_dwell),
            ("t_ramp_up", t_ramp_up),
            ("t_ramp_down", t_ramp_down),
            ("t_start", t_start),
        ]:
            if not value >= 0:
                raise ValueError(f"'{name}' must be non-negative but is {value}")

        period = t_ramp_down + t_dwell + t_ramp_up + t_burn
        if not period > 0:
            raise ValueError(
                f"the cycle 't_ramp_down + t_dwell + t_ramp_up + t_burn' must be "
                f"positive but is {period}"
            )

        # store parameters
        self.P_pulse = P_pulse
        self.f_dwell = f_dwell
        self.t_burn = t_burn
        self.t_dwell = t_dwell
        self.t_ramp_up = t_ramp_up
        self.t_ramp_down = t_ramp_down
        self.t_start = t_start

        # one schedule per corner of the waveform, so the solver steps onto it
        corners = {
            0.0,
            t_ramp_down,
            t_ramp_down + t_dwell,
            t_ramp_down + t_dwell + t_ramp_up,
        }
        self.events = [
            Schedule(t_start=t_start + c, t_period=period)
            for c in sorted(corners)
            if c < period
        ]

        # outputs at the initial time
        self.update(0.0)

    def __len__(self):
        # no inputs, so no algebraic passthrough
        return 0

    def _state(self, t):
        """Plasma state at time 't', 1 in the burn and 0 in the dwell.

        Parameters
        ----------
        t : float
            evaluation time

        Returns
        -------
        g : float
            plasma state [-]
        """
        if t < self.t_start:
            return 1.0

        period = self.t_ramp_down + self.t_dwell + self.t_ramp_up + self.t_burn
        tau = (t - self.t_start) % period

        # ramp-down
        if tau < self.t_ramp_down:
            return 1.0 - tau / self.t_ramp_down
        tau -= self.t_ramp_down

        # dwell
        if tau < self.t_dwell:
            return 0.0
        tau -= self.t_dwell

        # ramp-up
        if tau < self.t_ramp_up:
            return tau / self.t_ramp_up

        # burn
        return 1.0

    def update(self, t):
        """Evaluate the power and plasma state at time 't'.

        Parameters
        ----------
        t : float
            evaluation time
        """
        g = self._state(t)
        self.outputs[0] = self.P_pulse * (self.f_dwell + (1.0 - self.f_dwell) * g)
        self.outputs[1] = g
