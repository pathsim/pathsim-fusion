#########################################################################################
##
##                                Breeding Blanket Blocks
##                (tritium/fc_10_breeding_blanket/l0_breeding_blanket.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class BreedingBlanket(FuelCycleComponent):
    """Breeding blanket as a residence time model (lowest fidelity).

    Tritium bred in the blanket and tritium returned to it are the inflows.
    The inventory leaves towards the tritium extraction after the residence
    time :math:`\\tau`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    The breeding rate (tritium breeding ratio times burn rate) is one of the
    inflows. The default residence time is that of the breeding zone in
    Table 4 of [1]_ (1.25 h).

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 4500.0.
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
        Inventory of the blanket [unit].
    outflow
        Flow to the tritium extraction, ``inventory / tau`` [unit/s].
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
        tau=4500.0,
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
