#########################################################################################
##
##                            Heat Exchanger Permeation Blocks
##       (tritium/fc_13_heat_exchanger_permeation/l0_heat_exchanger_permeation.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class HeatExchangerPermeation(FuelCycleComponent):
    """Heat exchanger tritium holdup with a permeated fraction (lowest fidelity).

    Tritium that reaches the heat exchanger with the breeder or coolant. The
    outflow :math:`I / \\tau` is split by the permeation fraction
    :math:`f_p` into the tritium that permeates through the heat exchanger
    wall and the tritium that returns with the fluid:

    .. math::

        y_{permeated} = f_p \\frac{I}{\\tau}

    .. math::

        y_{returned} = (1 - f_p) \\frac{I}{\\tau}

    The inventory follows the residence time model of
    :class:`FuelCycleComponent`. The default residence time is that of
    Table 4 of [1]_ (1000 s), the default permeation fraction is
    :math:`f_{5 \\to 6}` of Table A.13 (1e-4), where the permeated tritium
    goes to the detritiation system. In [1]_ the returned tritium is split
    further, 0.33 each to the blanket and the first wall and the rest to the
    divertor (Table A.13).

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 1000.0.
    permeation_fraction : float
        Fraction of the outflow that permeates through the wall [-]. Must
        be between 0 and 1. Default 1e-4.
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
        Inventory of the heat exchanger [unit].
    permeated
        Tritium permeating through the wall [unit/s].
    returned
        Tritium returning with the fluid [unit/s].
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
        "permeated": 1,
        "returned": 2,
        "loss": 3,
    }

    def __init__(
        self,
        tau=1000.0,
        permeation_fraction=1e-4,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):

        # store parameters
        self.permeation_fraction = permeation_fraction

        super().__init__(
            tau=tau,
            loss_fraction=loss_fraction,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return (self.permeation_fraction, 1 - self.permeation_fraction)
