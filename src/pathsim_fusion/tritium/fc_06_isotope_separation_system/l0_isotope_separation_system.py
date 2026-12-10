#########################################################################################
##
##                            Isotope Separation System Blocks
##       (tritium/fc_06_isotope_separation_system/l0_isotope_separation_system.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class IsotopeSeparationSystem(FuelCycleComponent):
    """Isotope separation system as a residence time model with a waste fraction.

    Lowest fidelity model of the isotope separation. The outflow
    :math:`I / \\tau` is split by the waste fraction :math:`f_w` into the
    product that goes to the storage and the waste stream that goes to the
    detritiation:

    .. math::

        y_{product} = (1 - f_w) \\frac{I}{\\tau}

    .. math::

        y_{waste} = f_w \\frac{I}{\\tau}

    The inventory follows the residence time model of
    :class:`FuelCycleComponent`. The default residence time is that of
    Table 4 of [1]_ (3.7 h), the default waste fraction is
    :math:`f_{9 \\to 6}` of Table A.13 (0.1).

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 13320.0.
    waste_fraction : float
        Fraction of the outflow that goes to the detritiation [-]. Default 0.1.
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
        Inventory of the isotope separation [unit].
    product
        Separated fuel to the storage [unit/s].
    waste
        Waste stream to the detritiation [unit/s].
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
        "product": 1,
        "waste": 2,
        "loss": 3,
    }

    def __init__(
        self,
        tau=13320.0,
        waste_fraction=0.1,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):

        # store parameters
        self.waste_fraction = waste_fraction

        super().__init__(
            tau=tau,
            loss_fraction=loss_fraction,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return (1 - self.waste_fraction, self.waste_fraction)
