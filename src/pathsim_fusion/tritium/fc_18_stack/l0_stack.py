#########################################################################################
##
##                           Stack Blocks (tritium/fc_18_stack/l0_stack.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class Stack(FuelCycleComponent):
    """Stack that accumulates the tritium released to the environment.

    The stack is the end of the fuel cycle and has no outflow. It accumulates
    what flows in, so its inventory is the cumulative release. The ARC
    model of [1]_ has no stack; the balance is Eq. 20 of [1]_ without outflow:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - \\lambda I

    Parameters
    ----------
    decay_constant : float
        Radioactive decay constant of the released tritium [1/s]. Default 0.0.
    initial_value : float
        Initial cumulative release [unit]. Default 0.0.

    Inputs
    ------
    inflows
        Any number of inflows, summed [unit/s].

    Outputs
    -------
    inventory
        Cumulative release [unit].
    loss
        Decay [unit/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    """

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "loss": 1,
    }

    def __init__(self, decay_constant=0.0, initial_value=0.0):
        super().__init__(
            tau=np.inf,
            decay_constant=decay_constant,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return ()
