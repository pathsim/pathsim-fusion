#########################################################################################
##
##                           L1 Plasma Facing Delay Lag Block
##       (tritium/fc_14_plasma_facing_component/l1_plasma_facing_delay_lag.py)
##
##       Level 1 plasma facing component (FC-14), with the ports of the L0
##           PlasmaFacingComponent so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class PlasmaFacingDelayLag(DynamicalSystem):
    """Plasma facing component with a dead time and a first-order lag.

    Tritium implanted into a first wall or divertor reaches the coolant only
    after it has diffused through the wall. The response of the permeation
    flux to a step of the implantation flux is a dead time :math:`\\tau_0`
    followed by a first-order rise with the time constant :math:`\\tau_1`
    (Yang et al., arXiv:2604.19647 (2026), Eq. 11). As a dynamic model (own
    construction):

    .. math::

        \\tau_1 \\frac{dJ}{dt} = f \\, u(t - \\tau_0) - J

    .. math::

        \\frac{dI}{dt} = u - J - \\lambda I

    with :math:`u = \\sum_i u_i` the inflows, :math:`J` the flux that leaves
    the wall and :math:`I` the wall inventory. The dead time is approximated
    by a chain of ``n_stages`` first-order tanks with :math:`\\tau_0 / N`
    each (an Erlang delay), which tends to a pure delay as :math:`N` grows.
    ``n_stages = 0`` drops the dead time.

    At steady state :math:`J = f u` and, with :math:`f = 1` and no decay,
    :math:`I = u (\\tau_0 + \\tau_1)`, against :math:`u \\tau` at L0. With
    :math:`f < 1` the rest of the inflow stays in the wall. First estimates
    are :math:`\\tau_1 \\approx L^2 / (\\pi^2 D)` and
    :math:`\\tau_0 \\approx x_0^2 / (6 D_{eff})`, with a trap-reduced
    :math:`D_{eff}` (Doyle and Brice 1985).

    Parameters
    ----------
    dead_time : float
        Dead time before the flux starts to rise [s].
    lag_time : float
        Time constant of the first-order rise [s].
    n_stages : int
        Number of tanks of the delay chain [-].
    steady_fraction : float
        Fraction of the inflow that leaves the wall at steady state [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial wall inventory [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium implanted into the wall, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in the wall [mol]
    outflow (1) : tritium leaving the wall, the lagged flux J [mol/s]
    loss (2) : radioactive decay [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
    }

    def __init__(
        self,
        dead_time: float,
        lag_time: float,
        n_stages: int,
        steady_fraction: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.dead_time = dead_time
        self.lag_time = lag_time
        self.n_stages = n_stages
        self.steady_fraction = steady_fraction
        self.decay_constant = decay_constant

        # state: delay chain (n_stages flows), lagged flux J, inventory I
        n = n_stages

        # rhs of the delay chain, the lag and the inventory
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inflow = np.sum(u)
            chain, flux, inventory = x[:n], x[n], x[n + 1]
            if n > 0:
                rate = n / self.dead_time
                upstream = np.concatenate(([inflow], chain[:-1]))
                d_chain = rate * (upstream - chain)
                delayed = chain[-1]
            else:
                d_chain = np.zeros(0)
                delayed = inflow
            d_flux = (self.steady_fraction * delayed - flux) / self.lag_time
            d_inventory = inflow - flux - self.decay_constant * inventory
            return np.concatenate((d_chain, [d_flux, d_inventory]))

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            jac = np.zeros((n + 2, n + 2))
            if n > 0:
                rate = n / self.dead_time
                jac[:n, :n] = np.diag(np.full(n, -rate)) + np.diag(
                    np.full(n - 1, rate), k=-1
                )
                jac[n, n - 1] = self.steady_fraction / self.lag_time
            jac[n, n] = -1 / self.lag_time
            jac[n + 1, n] = -1.0
            jac[n + 1, n + 1] = -self.decay_constant
            return jac

        # output function: inventory, outflow and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            flux, inventory = x[n], x[n + 1]
            return np.array([inventory, flux, self.decay_constant * inventory])

        initial = np.zeros(n + 2)
        initial[n + 1] = initial_value

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=initial,
        )
