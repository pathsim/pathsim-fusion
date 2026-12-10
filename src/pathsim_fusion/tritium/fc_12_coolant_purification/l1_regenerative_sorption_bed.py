#########################################################################################
##
##                         L1 Regenerative Sorption Bed Block
##      (tritium/fc_12_coolant_purification/l1_regenerative_sorption_bed.py)
##
##        Level 1 coolant purification (FC-12), with the ports of the L0
##              CoolantPurification so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from collections.abc import Callable
from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import Schedule

# BLOCKS ================================================================================


class RegenerativeSorptionBed(DynamicalSystem):
    """Coolant purification by staggered sorption beds that adsorb, then regenerate.

    The tritium in the coolant is held in the coolant inventory
    :math:`I_c = m_c c`. A fraction :math:`\\alpha` of the coolant flow
    :math:`W` goes through the beds that are adsorbing, split equally between
    them. Each bed is ``n_nodes`` well-mixed nodes in series, of sorbent mass
    :math:`m_n` each. The loading :math:`q_k` [mol/kg] of node :math:`k`
    follows the linear driving force of Eq. 4 of [1]_ towards a linear
    isotherm :math:`q^* = K c`:

    .. math::

        \\frac{dq_k}{dt} = k_{LDF} (K c_k - q_k) - \\lambda q_k

    The gas leaving node :math:`k` has the concentration

    .. math::

        c_k = \\frac{F_b c_{k-1} + m_n k_{LDF} q_k}{F_b + m_n k_{LDF} K}

    from the node balance with no gas hold-up, where :math:`F_b` is the flow
    through the bed and :math:`c_0 = I_c / m_c`. With no flow,
    :math:`F_b = 0`, the nodes stay at equilibrium. A bed that is regenerating
    releases its loading to the outflow:

    .. math::

        \\frac{dq_k}{dt} = - \\frac{q_k}{\\tau_{rel}} - \\lambda q_k

    The coolant balance is

    .. math::

        \\frac{dI_c}{dt} = \\sum_i u_i - \\sum_{k} F_b (c_0 - c_{N})
        - (k_{leak} + \\lambda) I_c

    summed over the adsorbing beds. The beds are staggered: bed :math:`j`
    starts adsorbing at :math:`j T / n_{beds}` of each cycle
    :math:`T = t_{ads} + t_{reg}`, adsorbs for :math:`t_{ads}` and regenerates
    for :math:`t_{reg}`. Scheduled events switch the phases. The fraction
    regenerated in one phase is :math:`1 - e^{-t_{reg} / \\tau_{rel}}`.
    Between two switches the balances are linear in the state,
    :math:`\\dot{x} = A x + b`, and each switch rebuilds the matrix :math:`A`.

    Only the linear driving force is taken from [1]_. The rest is own
    construction: [1]_ solves the gas phase with axial dispersion and hold-up
    (Eq. 3) and the energy balances (Eqs. 5 to 7), uses a dual-site Langmuir
    isotherm (Eq. A8) whose low-pressure limit is the linear isotherm used
    here, and simulates the regeneration with a heated purge loop, which the
    block replaces by the first-order release. The schedule of Fig. 2 of [1]_
    also has a standby phase after the regeneration, which the block does not
    have.

    Parameters
    ----------
    coolant_mass : float
        Mass of coolant in the primary loop [kg].
    coolant_flow : float
        Mass flow of coolant in the primary loop [kg/s].
    bypass_fraction : float
        Fraction of the coolant flow sent through the beds [-].
    bed_mass : float
        Mass of sorbent in one bed [kg].
    n_beds : int
        Number of beds [-].
    n_nodes : int
        Number of nodes along each bed [-].
    ldf_coefficient : float
        Linear driving force coefficient [1/s].
    isotherm_constant : float
        Slope of the linear isotherm, loading per coolant concentration
        [kg coolant/kg sorbent].
    adsorption_time : float
        Duration of the adsorption phase of a bed [s].
    regeneration_time : float
        Duration of the regeneration phase of a bed [s].
    release_time : float
        Time constant of the release during regeneration [s].
    leak_rate : float
        Fraction of the coolant inventory leaking out per second [1/s].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory in the coolant, beds clean [mol].

    Inputs
    ------
    inflows
        Tritium entering the coolant, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the coolant and on the beds [mol].
    outflow
        Tritium released by the regenerating beds [mol/s].
    loss
        Tritium leaked plus decayed [mol/s].
    bed_inventory
        Tritium on the beds [mol].

    References
    ----------
    .. [1] Narcisi, V., & Santucci, A. (2024). "Analysis of the integral
           zeolite molecular sieve process for helium CPS application". Fusion
           Engineering and Design, 202, 114321.
           :doi:`10.1016/j.fusengdes.2024.114321`
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "bed_inventory": 3,
    }

    def __init__(
        self,
        coolant_mass: float,
        coolant_flow: float,
        bypass_fraction: float,
        bed_mass: float,
        n_beds: int,
        n_nodes: int,
        ldf_coefficient: float,
        isotherm_constant: float,
        adsorption_time: float,
        regeneration_time: float,
        release_time: float,
        leak_rate: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.coolant_mass = coolant_mass
        self.coolant_flow = coolant_flow
        self.bypass_fraction = bypass_fraction
        self.bed_mass = bed_mass
        self.n_beds = n_beds
        self.n_nodes = n_nodes
        self.ldf_coefficient = ldf_coefficient
        self.isotherm_constant = isotherm_constant
        self.adsorption_time = adsorption_time
        self.regeneration_time = regeneration_time
        self.release_time = release_time
        self.leak_rate = leak_rate
        self.decay_constant = decay_constant

        # phase of each bed and the matrix of the balances, switched by the events
        self.adsorbing = self._phases_at_start()
        self.system_matrix = self._system_matrix()

        # rhs of the coolant and bed balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inflows = u
            dx = self.system_matrix @ x
            dx[0] += np.sum(inflows)
            return dx

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self.system_matrix

        # output function: inventory, outflow, loss and bed inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            coolant, loading = x[0], x[1:].reshape(self.n_beds, self.n_nodes)
            node_mass = self.bed_mass / self.n_nodes
            bed_inventory = node_mass * np.sum(loading)
            regenerating = ~self.adsorbing
            outflow = node_mass * np.sum(loading[regenerating]) / self.release_time
            loss = (self.leak_rate + self.decay_constant) * coolant
            loss += self.decay_constant * bed_inventory
            return np.array([coolant + bed_inventory, outflow, loss, bed_inventory])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.concatenate(
                ([initial_value], np.zeros(self.n_beds * self.n_nodes))
            ),
        )

        # scheduled phase switches of each bed
        cycle = self.adsorption_time + self.regeneration_time
        self.events = []
        for j in range(self.n_beds):
            offset = j * cycle / self.n_beds
            for start, phase in [
                (offset, True),
                ((offset + self.adsorption_time) % cycle, False),
            ]:
                self.events.append(
                    Schedule(
                        t_start=start,
                        t_period=cycle,
                        func_act=self._switch(j, phase),
                    )
                )

    def _phases_at_start(self) -> np.ndarray:
        """Phase of each bed at t = 0, True when adsorbing."""
        cycle = self.adsorption_time + self.regeneration_time
        offsets = np.arange(self.n_beds) * cycle / self.n_beds
        return np.mod(-offsets, cycle) < self.adsorption_time

    def _switch(self, bed: int, adsorbing: bool) -> Callable[[float], None]:
        """Event action that sets the phase of one bed."""

        def _act(t: float) -> None:
            self.adsorbing[bed] = adsorbing
            self.system_matrix = self._system_matrix()

        return _act

    def _system_matrix(self) -> np.ndarray:
        """Matrix of the coolant and bed balances for the current phases."""
        N = self.n_nodes
        node_mass = self.bed_mass / N
        k, K = self.ldf_coefficient, self.isotherm_constant
        lam = self.decay_constant

        # flow through each adsorbing bed, unused when no bed adsorbs
        bed_flow = (
            self.bypass_fraction
            * self.coolant_flow
            / max(int(np.count_nonzero(self.adsorbing)), 1)
        )

        # node balance c_n = r c_{n-1} + s q_n, so c = p c_0 + L q along a bed
        r = bed_flow / (bed_flow + node_mass * k * K)
        s = node_mass * k / (bed_flow + node_mass * k * K)
        p = r ** np.arange(1, N + 1)
        lag = np.subtract.outer(np.arange(N), np.arange(N))
        L = np.tril(s * r ** np.maximum(lag, 0))

        A = np.zeros((1 + self.n_beds * N, 1 + self.n_beds * N))
        A[0, 0] = -(self.leak_rate + lam)
        for j, adsorbing in enumerate(self.adsorbing):
            bed = slice(1 + j * N, 1 + (j + 1) * N)
            if adsorbing:
                # removal F_b (c_0 - c_N) from the coolant, LDF uptake on the nodes
                A[0, 0] -= bed_flow * (1 - p[-1]) / self.coolant_mass
                A[0, bed] = bed_flow * L[-1]
                A[bed, 0] = k * K * p / self.coolant_mass
                A[bed, bed] = k * K * L - (k + lam) * np.eye(N)
            else:
                A[bed, bed] = -(1 / self.release_time + lam) * np.eye(N)
        return A

    def reset(self) -> None:
        """Reset the state and set the beds back to their phases at t = 0."""
        super().reset()
        self.adsorbing = self._phases_at_start()
        self.system_matrix = self._system_matrix()
