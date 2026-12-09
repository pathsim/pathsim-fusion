#########################################################################################
##
##                            Tritium Extraction System Blocks
##       (tritium/fc_11_tritium_extraction_system/l0_tritium_extraction_system.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class TritiumExtractionSystem(FuelCycleComponent):
    """Tritium extraction system as a residence time model with an efficiency.

    Lowest fidelity model of the extraction of tritium from the breeder. The
    outflow :math:`I / \\tau` is split by the extraction efficiency
    :math:`\\eta` into the extracted tritium and the residual that stays in
    the breeder:

    .. math::

        y_{extracted} = \\eta \\frac{I}{\\tau}

    .. math::

        y_{residual} = (1 - \\eta) \\frac{I}{\\tau}

    The inventory follows the residence time model of
    :class:`FuelCycleComponent`. The default residence time is that of
    Table 4 of [1]_ (24 h). The paper sets no baseline efficiency (Sec. 3.5)
    and varies it from 0.4 to 1 (Table 5); the default 0.95 is that of the
    published model of [1]_ (``eta2`` in ``inputData.m`` of [2]_).

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 86400.0.
    efficiency : float
        Fraction of the outflow that is extracted [-]. Default 0.95.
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
        Inventory of the extraction system [unit].
    extracted
        Extracted tritium, ``efficiency * inventory / tau`` [unit/s].
    residual
        Tritium that stays in the breeder [unit/s].
    loss
        Non-radioactive loss plus decay [unit/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    .. [2] Meschini, S. (2022). "fuel-cycle", MATLAB Simulink model of [1]_,
           commit ece6a72. https://github.com/SamueleMeschini/fuel-cycle
    """

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "extracted": 1,
        "residual": 2,
        "loss": 3,
    }

    def __init__(
        self,
        tau=86400.0,
        efficiency=0.95,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):

        # store parameters
        self.efficiency = efficiency

        super().__init__(
            tau=tau,
            loss_fraction=loss_fraction,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )

    def _outlet_fractions(self):
        return (self.efficiency, 1 - self.efficiency)
