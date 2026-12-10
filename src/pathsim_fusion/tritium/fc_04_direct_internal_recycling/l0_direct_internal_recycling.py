#########################################################################################
##
##                            Direct Internal Recycling Blocks
##       (tritium/fc_04_direct_internal_recycling/l0_direct_internal_recycling.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class DirectInternalRecycling(FuelCycleComponent):
    """Direct internal recycling as a residence time model (lowest fidelity).

    Holds the unburnt fuel that returns to the fuelling without passing the
    exhaust processing and the isotope separation. The share of the pumped
    fuel that takes this path is set upstream, for example by the
    ``dir_fraction`` of :class:`FusionChamberPump`. The inventory leaves
    after the residence time :math:`\\tau`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    In the ARC model of [1]_ the directly recycled fuel goes from the
    vacuum pump to the storage without a residence time (Eq. A.11), so the
    default residence time is a placeholder.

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
        Inventory of the direct internal recycling [unit].
    outflow
        Recycled fuel, ``inventory / tau`` [unit/s].
    loss
        Non-radioactive loss plus decay [unit/s].

    References
    ----------
    .. [1] Meschini, S., et al. (2023). "Modeling and analysis of the tritium
           fuel cycle for ARC- and STEP-class D-T fusion power plants".
           Nuclear Fusion, 63(12), 126005. :doi:`10.1088/1741-4326/acf3fc`
    """

    def __init__(
        self,
        tau=1.0,
        loss_fraction=0.0,
        decay_constant=0.0,
        source_term=0.0,
        initial_value=0.0,
    ):
        super().__init__(
            tau=tau,
            loss_fraction=loss_fraction,
            decay_constant=decay_constant,
            source_term=source_term,
            initial_value=initial_value,
        )
