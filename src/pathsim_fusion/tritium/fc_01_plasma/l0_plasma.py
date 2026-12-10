#########################################################################################
##
##                          Plasma Blocks (tritium/fc_01_plasma/l0_plasma.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class Plasma(FuelCycleComponent):
    """Plasma as a residence time model (lowest fidelity).

    Holds the fuel inside the plasma. The fuel injected by the fuelling
    system is the inflow, the inventory leaves towards the fusion chamber
    pump after the residence time :math:`\\tau`. The burning of the fuel is
    not part of this model:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    The ARC model of [1]_ has no plasma component: the injected tritium
    leaves the plasma at once, split by the tritium burn efficiency
    (Eq. A.8). The default residence time is therefore a placeholder.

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
        Inventory of the plasma [unit].
    outflow
        Flow to the fusion chamber pump, ``inventory / tau`` [unit/s].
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
