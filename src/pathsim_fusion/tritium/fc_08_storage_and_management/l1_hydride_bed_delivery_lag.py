#########################################################################################
##
##                          L1 Hydride Bed Delivery Lag Block
##      (tritium/fc_08_storage_and_management/l1_hydride_bed_delivery_lag.py)
##
##        Level 1 tritium storage (FC-8): a hydride bed seen from the fuel cycle,
##             delivering a demanded flow through a first-order lag.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class HydrideBedDeliveryLag(DynamicalSystem):
    """Hydride bed delivery lag: the delivered flow follows the demand with a time constant.

    Control-oriented model of a storage bed (Eqs. 14-15 of [1]_). The
    delivered flow :math:`F` follows the demand :math:`U` through a
    first-order lag, :math:`F(s) = \\kappa U(s) / (\\tau s + 1)`. The limit to
    the maximum flow of the bed is own construction:

    .. math::

        \\tau \\frac{dF}{dt} = \\min(\\max(\\kappa U, 0), F_{max}) - F

    The inventory :math:`I` is loaded by the inflow and decays:

    .. math::

        \\frac{dI}{dt} = F_{in} - F \\, \\min(1, I / I_{low}) - \\lambda I

    The inventory balance is own construction. Below the inventory
    :math:`I_{low}` the delivery falls in proportion to the inventory, so the
    bed cannot go below empty. [1]_ gives no values for :math:`\\kappa` and
    :math:`\\tau`; fit them, for example to ``HydrideBed``.

    Parameters
    ----------
    time_constant : float
        Time constant of the delivery [s].
    gain : float
        Gain from the demand to the delivered flow [mol/s per unit of demand].
    max_flow : float
        Maximum delivered flow of the bed [mol/s].
    low_inventory : float
        Inventory below which the delivery falls with the inventory [mol].
    decay_constant : float
        Radioactive decay constant of tritium [1/s].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflow
        Tritium loaded into the bed [mol/s].
    demand
        Demanded delivery [-, or mol/s with gain 1].

    Outputs
    -------
    inventory
        Tritium in the bed [mol].
    loss
        Decay [mol/s].
    outflow
        Tritium delivered [mol/s].

    References
    ----------
    .. [1] Gomez-Perez, C. A., van Berkel, M., and Ozkan, L. (2026). "Dynamic
           analysis and control design for the gas distribution and storage
           system of the tritium fuel cycle in EU-DEMO". SSRN preprint, also
           arXiv:2607.10866. :doi:`10.2139/ssrn.7135132`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "inflow": 0,
        "demand": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "loss": 1,
        "outflow": 2,
    }

    def __init__(
        self,
        time_constant: float,
        gain: float,
        max_flow: float,
        low_inventory: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.time_constant = time_constant
        self.gain = gain
        self.max_flow = max_flow
        self.low_inventory = low_inventory
        self.decay_constant = decay_constant

        # rhs: delivered flow and inventory
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            flow, inventory = x
            inflow, demand = u
            target = np.clip(self.gain * demand, 0.0, self.max_flow)
            return np.array(
                [
                    (target - flow) / self.time_constant,
                    inflow - self._outflow(x) - self.decay_constant * inventory,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            flow, inventory = x
            on_slope = 0.0 < inventory < self.low_inventory
            d_dI = flow / self.low_inventory if on_slope else 0.0
            return np.array(
                [
                    [-1 / self.time_constant, 0.0],
                    [-self._fraction(inventory), -d_dI - self.decay_constant],
                ]
            )

        # output function: inventory, loss, outflow
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            _, inventory = x
            return np.array(
                [inventory, self.decay_constant * inventory, self._outflow(x)]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([0.0, initial_value]),
        )

    def _fraction(self, inventory: float) -> float:
        """Fraction of the lagged flow that the inventory can deliver [-]."""
        return float(np.clip(inventory / self.low_inventory, 0.0, 1.0))

    def _outflow(self, x: np.ndarray) -> float:
        """Flow delivered by the bed [mol/s]."""
        flow, inventory = x
        return flow * self._fraction(inventory)
