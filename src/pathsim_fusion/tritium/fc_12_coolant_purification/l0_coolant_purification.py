#########################################################################################
##
##                              Coolant Purification Blocks
##            (tritium/fc_12_coolant_purification/l0_coolant_purification.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class CoolantPurification(FuelCycleComponent):
    """Coolant purification system as a residence time model (lowest fidelity).

    Recovers the tritium that permeated into the primary coolant. The
    inventory leaves as recovered tritium after the residence time
    :math:`\\tau`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    The ARC model of [1]_ does not model a coolant purification system
    (Sec. 2.1.1), so the default residence time is a placeholder.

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
        Inventory of the coolant purification [unit].
    outflow
        Recovered tritium, ``inventory / tau`` [unit/s].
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
