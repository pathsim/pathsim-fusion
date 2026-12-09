#########################################################################################
##
##                     Residence Time Fuel Cycle Component Block
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks.dynsys import DynamicalSystem

# BLOCKS ================================================================================


class FuelCycleComponent(DynamicalSystem):
    """Fuel cycle component as a residence time model.

    Residence time model of a tritium fuel cycle component, Eq. 20 (and
    Eq. A.1) of [1]_. The summed inflows :math:`u_i` and the source :math:`S`
    fill the inventory :math:`I`. The inventory flows out after the residence
    time :math:`\\tau`, a fraction :math:`\\varepsilon` of the outflow is lost
    on top of it, and the inventory decays with the constant :math:`\\lambda`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    The outputs are the inventory, the outflow and the loss (non-radioactive
    loss plus decay), the terms of Table A.12 of [1]_:

    .. math::

        y_0 = I, \\quad y_1 = \\frac{I}{\\tau}, \\quad y_2 = \\varepsilon \\frac{I}{\\tau} + \\lambda I

    The components derived from this block split the outflow into several
    outlets with fixed fractions :math:`f_{i \\to j}`, see
    ``_outlet_fractions``. With an infinite ``tau`` the component has no
    outflow and describes a storage. The unit of the inventory is free (for
    example kg or mol), flows are in that unit per second. The ARC case of
    [1]_ sets :math:`\\varepsilon = 10^{-4}` in every component except the
    first wall, the divertor and the storage (Eqs. A.14 and A.15) and
    :math:`\\lambda` to the decay constant of tritium; here both default to
    zero.

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 1.0.
    loss_fraction : float
        Non-radioactive loss as a fraction of the outflow [-]. Default 0.0.
    decay_constant : float
        Radioactive decay constant [1/s]. Default 0.0.
    source_term : float
        Constant generation rate inside the component [unit/s]. Default 0.0.
    initial_value : float
        Initial inventory [unit]. Default 0.0.

    Inputs
    ------
    inflows
        Any number of inflows, summed [unit/s].

    Outputs
    -------
    inventory
        Inventory of the component [unit].
    outflow
        Flow to the next component, ``inventory / tau`` [unit/s].
    loss
        Non-radioactive loss plus decay [unit/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
    }

    def __init__(
        self,
        tau=1.0,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):

        # store parameters
        self.tau = tau
        self.loss_fraction = loss_fraction
        self.decay_constant = decay_constant
        self.source_term = source_term

        # rhs of the inventory ode
        def _fn_d(x, u, t):
            (inventory,), inflows = x, u
            return np.array(
                [np.sum(inflows) + self.source_term - self.removal_rate * inventory]
            )

        # jacobian of rhs wrt x
        def _jc_d(x, u, t):
            return np.array([[-self.removal_rate]])

        # output function: inventory, the outflow to each outlet and the loss
        def _fn_a(x, u, t):
            (inventory,) = x
            outflow = inventory / self.tau
            loss = self.loss_fraction * outflow + self.decay_constant * inventory
            outlets = [fraction * outflow for fraction in self._outlet_fractions()]
            return np.array([inventory, *outlets, loss])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def removal_rate(self):
        """Rate at which the inventory leaves by outflow, loss and decay [1/s]."""
        return (1 + self.loss_fraction) / self.tau + self.decay_constant

    def _outlet_fractions(self):
        """Fractions of the outflow that go to each outlet port, in port order.

        The components derived from this block override it to split their
        outflow into several named outlets.
        """
        return (1.0,)
