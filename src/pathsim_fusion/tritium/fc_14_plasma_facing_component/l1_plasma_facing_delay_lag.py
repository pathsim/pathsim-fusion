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
    followed by a first-order rise with the time constant :math:`\\tau_1`,
    the fit of Eq. 10 of [1]_. As a dynamic model, the wall is a chain of
    tanks that hold tritium [mol]. The dead time is a chain of ``n_stages``
    tanks :math:`m_k`, each with the outflow :math:`m_k N / \\tau_0` (an
    Erlang delay, which tends to a pure delay as :math:`N` grows):

    .. math::

        \\frac{dm_k}{dt} = \\frac{N}{\\tau_0} (m_{k-1} - m_k) - \\lambda m_k,
        \\qquad \\frac{N}{\\tau_0} m_0 = u

    The share :math:`f` of the delayed flow :math:`D = m_N N / \\tau_0` enters
    the lag tank :math:`m_J`, which releases the flux :math:`J = m_J / \\tau_1`,
    and the rest stays in the wall in a retained pool :math:`m_R`:

    .. math::

        \\frac{dm_J}{dt} = f D - \\frac{m_J}{\\tau_1} - \\lambda m_J, \\qquad
        \\frac{dm_R}{dt} = (1 - f) D - \\lambda m_R

    with :math:`u = \\sum_i u_i` the inflows. ``n_stages = 0`` drops the
    dead time, :math:`D = u`. The wall inventory is the sum of all tanks, so
    :math:`dI/dt = u - J - \\lambda I`.

    At steady state :math:`J = f u` and, with :math:`f = 1` and no decay,
    :math:`I = u (\\tau_0 + \\tau_1)`, against :math:`u \\tau` at L0.

    For a step of the inflow and :math:`N \\to \\infty`, the flux is Eq. 10
    of [1]_ with :math:`J_\\infty = f u`. The chain of tanks and the retained
    pool are own construction. The system-level model of [1]_ (Eq. 15) instead
    multiplies the release :math:`I / \\tau_1` by a smooth step in the time
    since start-up, which delays only the first rise and not later changes of
    the inflow, and it has no retained pool. First estimates for a plate of
    thickness :math:`L` follow from [2]_, which approximates the permeation
    transient as a saturating exponential with the time constant
    :math:`\\tau_D = L^2 / (\\pi^2 D_w)` (Eq. 38), with the diffusivity
    :math:`D_w` of the wall, offset by about :math:`\\tau_D / 2`, so
    :math:`\\tau_1 \\approx \\tau_D` and :math:`\\tau_0 \\approx \\tau_D / 2`.
    With traps, :math:`D_w` is replaced by the effective diffusivity of Eq. 39
    of [2]_.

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
        Initial wall inventory, placed in the first tank of the chain (the lag
        tank without a chain) [mol].

    Inputs
    ------
    inflows
        Tritium implanted into the wall, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in the wall [mol].
    outflow
        Tritium leaving the wall, the lagged flux J [mol/s].
    loss
        Radioactive decay [mol/s].

    References
    ----------
    .. [1] Yang, L., et al. (2026). "Multiscale assessment of tritium behavior
           in preliminary fusion pilot plant design using surrogate models in
           TMAP8". Nuclear Fusion, 66(10), 106028.
           :doi:`10.1088/1741-4326/ae9965`
    .. [2] Longhurst, G. R. (1992). "Tritium permeation model for plasma
           facing components". Report EGG-FSP-10609, Idaho National
           Engineering Laboratory. :doi:`10.2172/6741957`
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

        # state: delay chain (n_stages tanks), lag tank m_J, retained pool m_R
        n = n_stages
        f = steady_fraction

        # the balances are linear, dx/dt = A x + b u
        self.system_matrix = -decay_constant * np.eye(n + 2)
        self.system_matrix[n, n] -= 1 / lag_time
        self.inflow_vector = np.zeros(n + 2)
        if n > 0:
            rate = n / dead_time
            self.system_matrix[:n, :n] += rate * (np.eye(n, k=-1) - np.eye(n))
            self.system_matrix[n, n - 1] = f * rate
            self.system_matrix[n + 1, n - 1] = (1 - f) * rate
            self.inflow_vector[0] = 1.0
        else:
            self.inflow_vector[n] = f
            self.inflow_vector[n + 1] = 1 - f

        # rhs of the tanks
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inflows = u
            return self.system_matrix @ x + self.inflow_vector * np.sum(inflows)

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self.system_matrix

        # output function: inventory, outflow and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            tanks, lag_tank = x, x[n]
            inventory = np.sum(tanks)
            return np.array(
                [inventory, lag_tank / self.lag_time, self.decay_constant * inventory]
            )

        initial = np.zeros(n + 2)
        initial[0] = initial_value

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=initial,
        )
