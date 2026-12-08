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
    follows a linear driving force (Narcisi et al. 2024, Eq. 4) towards a
    linear isotherm :math:`q^* = K c`:

    .. math::

        \\frac{dq_k}{dt} = k_{LDF} (K c_k - q_k) - \\lambda q_k

    The gas leaving node :math:`k` has the concentration
    :math:`c_k = (c_{k-1} + m_n k_{LDF} q_k / F_b) / (1 + m_n k_{LDF} K / F_b)`,
    from the node balance with no gas hold-up, where :math:`F_b` is the flow
    through the bed and :math:`c_0 = I_c / m_c`. A bed that is regenerating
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
    inflows (0, 1, ...) : tritium entering the coolant, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium in the coolant and on the beds [mol]
    outflow (1) : tritium released by the regenerating beds [mol/s]
    loss (2) : tritium leaked plus decayed [mol/s]
    bed_inventory (3) : tritium on the beds [mol]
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

        # phase of each bed, switched by the events
        self.adsorbing = self._phases_at_start()

        # rhs of the coolant and bed balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            removal, dq = self._bed_rates(x)
            sink = self.leak_rate + self.decay_constant
            dx_coolant = np.sum(u) - removal - sink * x[0]
            return np.concatenate(([dx_coolant], dq.ravel()))

        # output function: inventory, outflow, loss and bed inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            q = x[1:].reshape(self.n_beds, self.n_nodes)
            node_mass = self.bed_mass / self.n_nodes
            bed_inventory = node_mass * np.sum(q)
            regenerating = ~self.adsorbing
            outflow = node_mass * np.sum(q[regenerating]) / self.release_time
            loss = (self.leak_rate + self.decay_constant) * x[0]
            loss += self.decay_constant * bed_inventory
            return np.array([x[0] + bed_inventory, outflow, loss, bed_inventory])

        super().__init__(
            func_dyn=_fn_d,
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

        return _act

    def _bed_rates(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Removal rate from the coolant [mol/s] and loading rates [mol/kg/s]."""
        q = x[1:].reshape(self.n_beds, self.n_nodes)
        dq = -(1 / self.release_time + self.decay_constant) * q
        n_adsorbing = int(np.sum(self.adsorbing))
        if n_adsorbing == 0:
            return 0.0, dq

        node_mass = self.bed_mass / self.n_nodes
        bed_flow = self.bypass_fraction * self.coolant_flow / n_adsorbing
        k = self.ldf_coefficient
        c_inlet = x[0] / self.coolant_mass
        removal = 0.0
        for j in np.flatnonzero(self.adsorbing):
            c = c_inlet
            for n in range(self.n_nodes):
                c = (c + node_mass * k * q[j, n] / bed_flow) / (
                    1 + node_mass * k * self.isotherm_constant / bed_flow
                )
                dq[j, n] = k * (self.isotherm_constant * c - q[j, n])
                dq[j, n] -= self.decay_constant * q[j, n]
            removal += bed_flow * (c_inlet - c)
        return removal, dq

    def reset(self) -> None:
        """Reset the state and set the beds back to their phases at t = 0."""
        super().reset()
        self.adsorbing = self._phases_at_start()
