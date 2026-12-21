#########################################################################################
##
##                        L1 Cryogenic Distillation Column Block
##     (tritium/fc_06_isotope_separation_system/l1_cryogenic_distillation_column.py)
##
##        Level 1 isotope separation (FC-6): an equilibrium-stage distillation column
##           with constant relative volatilities and constant molal hold-ups.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class CryogenicDistillationColumn(DynamicalSystem):
    """Cryogenic distillation column with equilibrium stages and constant volatilities.

    A total condenser on top, ``n_stages`` trays, and a reboiler at the bottom
    (stages :math:`j = 0, \\dots, N + 1`). Each stage holds a constant molar
    hold-up :math:`M_j` of liquid with the fractions :math:`x_{i,j}` of the
    hydrogen isotopes H, D and T (atom basis). Vapour and liquid flows are
    constant along each section (constant molal overflow) and the feed enters
    as saturated liquid on the feed stage :math:`f`. The vapour leaving a
    stage is in equilibrium with its liquid, with constant relative
    volatilities :math:`\\alpha_i`:

    .. math::

        y_{i,j} = \\frac{\\alpha_i x_{i,j}}{\\sum_k \\alpha_k x_{k,j}}

    The species balances of the liquid on each stage are those of the
    equilibrium-stage models of [1]_ and [2]_:

    .. math::

        M_j \\frac{dx_{i,j}}{dt} = L_{j-1} x_{i,j-1} + V y_{i,j+1}
        - L_j x_{i,j} - V y_{i,j} + u_i \\delta_{j f}

    The flows scale with the total feed :math:`F = \\sum_i u_i`: the
    distillate is :math:`D = w F`, the reflux :math:`L = R D`, the boil-up
    :math:`V = L + D`, the liquid below the feed :math:`L + F` and the bottom
    product :math:`B = F - D`. The condenser returns :math:`L` and takes
    :math:`D` at its own composition; the reboiler takes :math:`B`.

    [1]_ computes the bubble point of each stage, and [2]_ solves mass and
    energy balances stage by stage. The column of Sec. 4.3.6 of [3]_ follows
    the same approach for up to six molecular species, with the
    vapour-liquid equilibrium of Sherwood and Souers, a partial condenser and
    the reflux ratio defined as reflux over feed (Eq. 4.30 of [3]_). The
    atom basis with three species, constant relative volatilities, constant
    molal overflow and the total condenser with :math:`R = L / D` are own
    simplifications. The balance is Eqs. 1 to 4 of [1]_ without side
    streams, and the component balance of [2]_ (p. 546) with fixed molar
    hold-up. [1]_ uses Raoult's law with bubble-point K values and no heat
    balance; [2]_ adjusts the flows by a stage heat balance with tritium
    decay heat. Both use a partial condenser and six molecular species. The
    step test of [1]_ (Table II, TSTA column 1: 80 stages, top gas from 3.75
    to 3.0 mol/h) is on six species and is not reproduced.

    Parameters
    ----------
    n_stages : int
        Number of trays, without the condenser and the reboiler [-].
    feed_stage : int
        Tray that receives the feed, counted from the top, 1 to
        ``n_stages`` [-].
    relative_volatility : list[float]
        Relative volatilities of H, D and T, against a common reference [-].
    reflux_ratio : float
        Reflux ratio L/D [-].
    distillate_fraction : float
        Distillate to feed ratio D/F [-].
    stage_holdup : float
        Liquid hold-up of each tray [mol].
    condenser_holdup : float
        Liquid hold-up of the condenser [mol].
    reboiler_holdup : float
        Liquid hold-up of the reboiler [mol].
    initial_fractions : list[float]
        Initial fractions of H, D and T on every stage, summing to one [-].

    Inputs
    ------
    n_H_in
        Protium feed [mol/s].
    n_D_in
        Deuterium feed [mol/s].
    n_T_in
        Tritium feed [mol/s].

    Outputs
    -------
    n_H_top
        Protium in the distillate [mol/s].
    n_D_top
        Deuterium in the distillate [mol/s].
    n_T_top
        Tritium in the distillate [mol/s].
    n_H_bottom
        Protium in the bottom product [mol/s].
    n_D_bottom
        Deuterium in the bottom product [mol/s].
    n_T_bottom
        Tritium in the bottom product [mol/s].
    inventory
        Tritium held in the column [mol].

    References
    ----------
    .. [1] Kinoshita, M. (1986). "Drastic Reduction of Computing Time in
           Dynamic Simulation for Hydrogen Isotope Distillation Columns".
           Fusion Technology, 9(3), 492-498. :doi:`10.13182/FST86-A24736`
    .. [2] Busigin, A., and Sood, S. K. (1995). "Steady State and Dynamic
           Simulation of the ITER Hydrogen Isotope Separation System". Fusion
           Technology, 28(3P1), 544-549. :doi:`10.13182/FST95-A30459`
    .. [3] Schwenzer, J. C. (2024). "A Process Simulator for the Prediction
           and Optimization of the Operation of the Fuel Cycle of a Fusion
           Power Plant". PhD thesis, Karlsruhe Institute of Technology.
           :doi:`10.5445/IR/1000175224`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_top": 0,
        "n_D_top": 1,
        "n_T_top": 2,
        "n_H_bottom": 3,
        "n_D_bottom": 4,
        "n_T_bottom": 5,
        "inventory": 6,
    }

    def __init__(
        self,
        n_stages: int,
        feed_stage: int,
        relative_volatility: list[float],
        reflux_ratio: float,
        distillate_fraction: float,
        stage_holdup: float,
        condenser_holdup: float,
        reboiler_holdup: float,
        initial_fractions: list[float],
    ):

        # store parameters
        self.n_stages = n_stages
        self.feed_stage = feed_stage
        self.relative_volatility = relative_volatility
        self.reflux_ratio = reflux_ratio
        self.distillate_fraction = distillate_fraction
        self.stage_holdup = stage_holdup
        self.condenser_holdup = condenser_holdup
        self.reboiler_holdup = reboiler_holdup
        self.initial_fractions = initial_fractions

        # rhs of the stage balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n = self.n_stages + 2
            liquid, feed = x.reshape(3, n), u
            vapour = self._vapour(liquid)
            l_in, l_out, v_in, v_out = self._flows(np.sum(feed))

            dx = -l_out * liquid - v_out * vapour
            dx[:, 1:] += l_in[1:] * liquid[:, :-1]
            dx[:, :-1] += v_in[:-1] * vapour[:, 1:]
            dx[:, self.feed_stage] += feed
            return (dx / self.holdups).ravel()

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n = self.n_stages + 2
            liquid, feed = x.reshape(3, n), u
            dy = self._vapour_derivative(liquid)
            l_in, l_out, v_in, v_out = self._flows(np.sum(feed))
            m = self.holdups
            stages = np.arange(n)

            jac = np.zeros((3, n, 3, n))
            for i in range(3):
                jac[i, stages, i, stages] -= l_out / m
                jac[i, stages[1:], i, stages[:-1]] += l_in[1:] / m[1:]
                for k in range(3):
                    jac[i, stages, k, stages] -= v_out / m * dy[i, k]
                    jac[i, stages[:-1], k, stages[1:]] += (
                        v_in[:-1] / m[:-1] * dy[i, k, 1:]
                    )
            return jac.reshape(3 * n, 3 * n)

        # output function: distillate and bottoms per species, tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            liquid, feed = x.reshape(3, self.n_stages + 2), u
            total_feed = np.sum(feed)
            distillate = self.distillate_fraction * total_feed
            bottoms = total_feed - distillate
            inventory = np.sum(self.holdups * liquid[2])
            return np.concatenate(
                (distillate * liquid[:, 0], bottoms * liquid[:, -1], [inventory])
            )

        fractions = np.asarray(initial_fractions, dtype=float)
        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.repeat(fractions, n_stages + 2),
        )

    @property
    def holdups(self) -> np.ndarray:
        """Liquid hold-up of each stage, condenser to reboiler [mol]."""
        m = np.full(self.n_stages + 2, float(self.stage_holdup))
        m[0] = self.condenser_holdup
        m[-1] = self.reboiler_holdup
        return m

    def _flows(
        self, feed: float
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Liquid in and out, vapour in and out of each stage [mol/s]."""
        n = self.n_stages + 2
        f = self.feed_stage
        distillate = self.distillate_fraction * feed
        reflux = self.reflux_ratio * distillate
        boil_up = reflux + distillate
        stripping = reflux + feed

        # liquid from the stage above, and leaving downwards (or as product)
        l_in = np.full(n, stripping)
        l_in[0] = 0.0
        l_in[1 : f + 1] = reflux
        l_out = np.full(n, stripping)
        l_out[0] = boil_up
        l_out[1:f] = reflux
        l_out[-1] = feed - distillate

        # vapour from the stage below, and leaving upwards
        v_in = np.full(n, boil_up)
        v_in[-1] = 0.0
        v_out = np.full(n, boil_up)
        v_out[0] = 0.0
        return l_in, l_out, v_in, v_out

    def _vapour(self, liquid: np.ndarray) -> np.ndarray:
        """Vapour fractions in equilibrium with the liquid fractions [-]."""
        alpha = np.asarray(self.relative_volatility, dtype=float)[:, None]
        weighted = alpha * liquid
        return weighted / np.sum(weighted, axis=0)

    def _vapour_derivative(self, liquid: np.ndarray) -> np.ndarray:
        """Derivative dy_i/dx_k on each stage, shape (3, 3, n) [-]."""
        alpha = np.asarray(self.relative_volatility, dtype=float)
        total = np.sum(alpha[:, None] * liquid, axis=0)
        vapour = alpha[:, None] * liquid / total
        identity = np.eye(3)[:, :, None]
        return (
            alpha[:, None, None] * identity - vapour[:, None, :] * alpha[None, :, None]
        ) / total
