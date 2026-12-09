#########################################################################################
##
##                               Fusion Chamber Pump Blocks
##             (tritium/fc_03_fusion_chamber_pump/l0_fusion_chamber_pump.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class FusionChamberPump(FuelCycleComponent):
    """Fusion chamber vacuum pump with direct internal recycling (lowest fidelity).

    Holds the unburnt fuel pumped out of the fusion chamber. The outflow
    :math:`I / \\tau` is split by the direct internal recycling fraction
    :math:`f_{DIR}` into the fuel that is recycled directly and the exhaust
    that goes to the exhaust processing:

    .. math::

        y_{recycled} = f_{DIR} \\frac{I}{\\tau}

    .. math::

        y_{exhaust} = (1 - f_{DIR}) \\frac{I}{\\tau}

    The inventory follows the residence time model of
    :class:`FuelCycleComponent`. The default residence time is that of the
    vacuum pump in Table 4 of [1]_ (600 s), the default DIR fraction that of
    Table 3 (0.3). In [1]_ the recycled fuel goes to the storage (Eq. A.11).

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 600.0.
    dir_fraction : float
        Fraction of the outflow that is recycled directly [-]. Default 0.3.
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
        Inventory of the pump [unit].
    recycled
        Directly recycled fuel, ``dir_fraction * inventory / tau`` [unit/s].
    exhaust
        Flow to the exhaust processing [unit/s].
    loss
        Non-radioactive loss plus decay [unit/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    """

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "recycled": 1,
        "exhaust": 2,
        "loss": 3,
    }

    def __init__(
        self,
        tau=600.0,
        dir_fraction=0.3,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):

        # store parameters
        self.dir_fraction = dir_fraction

        super().__init__(
            tau=tau,
            loss_fraction=loss_fraction,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return (self.dir_fraction, 1 - self.dir_fraction)
