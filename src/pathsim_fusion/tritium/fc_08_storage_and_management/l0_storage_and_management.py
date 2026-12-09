#########################################################################################
##
##                             Storage and Management Blocks
##          (tritium/fc_08_storage_and_management/l0_storage_and_management.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class StorageAndManagement(FuelCycleComponent):
    """Fuel storage that accumulates its inflows and decays (lowest fidelity).

    The storage has no residence time, as in [1]_ (Sec. 3.1). It
    accumulates what flows in, and the fuel taken out for fuelling is
    connected as a negative inflow, as in Eq. A.11 of [1]_:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - \\lambda I

    Parameters
    ----------
    decay_constant : float
        Radioactive decay constant [1/s]. Default 0.0.
    source_term : float
        Constant generation rate inside the component [unit/s]. Default 0.0.
    initial_value : float
        Initial inventory, for example the startup inventory [unit]. Default 0.0.

    Inputs
    ------
    inflows
        Any number of inflows, summed, withdrawals negative [unit/s].

    Outputs
    -------
    inventory
        Inventory of the storage [unit].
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

    def __init__(self, decay_constant=0.0, source_term=0.0, initial_value=0.0):
        super().__init__(
            tau=np.inf,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return ()
