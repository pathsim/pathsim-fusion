#########################################################################################
##
##                       L1 Cryogenic Distillation Shortcut Block
##   (tritium/fc_06_isotope_separation_system/l1_cryogenic_distillation_shortcut.py)
##
##        Level 1 isotope separation (FC-6): a distillation column lumped into one
##                hold-up, with the top/bottom split from the Fenske equation.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class CryogenicDistillationShortcut(DynamicalSystem):
    """Cryogenic distillation column as one hold-up with a Fenske top/bottom split.

    The hydrogen isotopes H, D and T (atom basis) are lumped into a light and
    a heavy pseudo-component: the ``n_light`` lightest species form the light
    key. The state is the hold-up :math:`N_i` of each species. The light-key
    fraction of the hold-up, :math:`\\bar{x}`, sets the top and bottom
    compositions :math:`x_D` and :math:`x_B` through the Fenske equation
    [1]_ at :math:`N` equilibrium stages and the hold-up average:

    .. math::

        \\frac{x_D / (1 - x_D)}{x_B / (1 - x_B)} = \\alpha^{N}, \\qquad
        \\bar{x} = w x_D + (1 - w) x_B

    with the distillate fraction :math:`w = D / (D + B)`. Together they give
    a quadratic in :math:`x_B` with a closed-form root. The column empties
    with the residence time :math:`\\tau`: the top takes :math:`w` and the
    bottom :math:`1 - w` of :math:`\\sum_i N_i / \\tau`. Inside each
    pseudo-component the species leave in proportion to their hold-up, so
    a light species leaves at

    .. math::

        \\frac{N_i}{\\tau} \\left( w \\frac{x_D}{\\bar{x}}
        + (1 - w) \\frac{x_B}{\\bar{x}} \\right) = \\frac{N_i}{\\tau}

    by the hold-up average, and a heavy one likewise with :math:`1 - x`.
    The split therefore only divides each outflow between the products and
    drops out of the balance:

    .. math::

        \\frac{dN_i}{dt} = u_i - \\frac{N_i}{\\tau}

    At steady state :math:`\\bar{x}` equals the light fraction of the feed,
    so the products are the Fenske split of the feed. The Fenske equation
    holds for a binary mixture at total reflux, where :math:`N` is the
    minimum number of stages; here :math:`N` is an effective value for the
    operating column. Sec. 4.3.6 of [2]_ names the Fenske equation as the
    shortcut for binary systems but models the column stage by stage. The
    lumping into two pseudo-components, the weighting :math:`w` and the
    residence-time form are own construction. [1]_ was not accessible; the
    equation is the standard form of the Fenske equation.

    Parameters
    ----------
    residence_time : float
        Residence time of the column hold-up [s].
    distillate_fraction : float
        Fraction of the outflow taken at the top [-].
    relative_volatility : float
        Relative volatility of the light to the heavy key [-].
    n_stages : float
        Number of equilibrium stages, the effective Fenske value [-].
    n_light : int
        Number of species in the light key: 1 (H against D and T) or 2 (H and
        D against T) [-].
    initial_value : list[float]
        Initial hold-up of H, D and T [mol].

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
        Protium in the top product [mol/s].
    n_D_top
        Deuterium in the top product [mol/s].
    n_T_top
        Tritium in the top product [mol/s].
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
    .. [1] Fenske, M. R. (1932). "Fractionation of Straight-Run Pennsylvania
           Gasoline". Industrial and Engineering Chemistry, 24(5), 482-485.
           :doi:`10.1021/ie50269a003`
    .. [2] Schwenzer, J. C. (2024). "A Process Simulator for the Prediction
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
        residence_time: float,
        distillate_fraction: float,
        relative_volatility: float,
        n_stages: float,
        n_light: int,
        initial_value: list[float],
    ):

        # store parameters
        self.residence_time = residence_time
        self.distillate_fraction = distillate_fraction
        self.relative_volatility = relative_volatility
        self.n_stages = n_stages
        self.n_light = n_light

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup, feed = x, u
            return feed - holdup / self.residence_time

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -np.eye(3) / self.residence_time

        # output function: top and bottom per species, tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup = x
            _, _, n_T = holdup
            top, bottom = self._products(holdup)
            return np.concatenate((top, bottom, [n_T]))

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.asarray(initial_value, dtype=float),
        )

    def split(self, x_mean: float) -> tuple[float, float]:
        """Top and bottom light-key fractions for a hold-up fraction ``x_mean``.

        Solves the Fenske equation together with the hold-up average, a
        quadratic in the bottom fraction, with the root that lies in [0, 1].

        Parameters
        ----------
        x_mean : float
            Light-key fraction of the hold-up [-].

        Returns
        -------
        tuple[float, float]
            Light-key fractions of the top and bottom products [-].
        """
        s = self.relative_volatility**self.n_stages
        w = self.distillate_fraction
        a = (1 - w) * (s - 1)
        b = w * s + 1 - w - x_mean * (s - 1)
        x_bottom = 2 * x_mean / (b + np.sqrt(b**2 + 4 * a * x_mean))
        x_top = s * x_bottom / (1 + (s - 1) * x_bottom)
        return float(x_top), float(x_bottom)

    def _products(self, holdup: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Top and bottom flows of each species for the hold-ups [mol/s]."""
        total = np.sum(holdup)
        light = np.arange(3) < self.n_light
        if total <= 0.0:
            return np.zeros(3), np.zeros(3)

        n_light = np.sum(holdup[light])
        x_top, x_bottom = self.split(n_light / total)

        # share of each species within its pseudo-component
        n_group = np.where(light, n_light, total - n_light)
        share = np.divide(holdup, n_group, out=np.zeros(3), where=n_group > 0)

        # pseudo-component fractions of the two products, per species
        frac_top = np.where(light, x_top, 1 - x_top)
        frac_bottom = np.where(light, x_bottom, 1 - x_bottom)

        outflow = total / self.residence_time
        w = self.distillate_fraction
        top = w * outflow * frac_top * share
        bottom = (1 - w) * outflow * frac_bottom * share
        return top, bottom
