#########################################################################################
##
##                             Plasma Facing Component Blocks
##         (tritium/fc_14_plasma_facing_component/l0_plasma_facing_component.py)
##
#########################################################################################

# IMPORTS ===============================================================================

from ..fuel_cycle import FuelCycleComponent

# BLOCKS ================================================================================


class PlasmaFacingComponent(FuelCycleComponent):
    """Plasma facing component as a residence time model (lowest fidelity).

    Describes a first wall or a divertor. Tritium implanted from the plasma
    and tritium arriving with the coolant are the inflows, the inventory
    leaves after the residence time :math:`\\tau`:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I

    The default residence time is that of the first wall and the divertor
    in Table 4 of [1]_ (1000 s). The paper sets no non-radioactive loss for
    them (Eq. A.15), which is the default here.

    Parameters
    ----------
    tau : float
        Residence time [s]. Default 1000.0.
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
        Flow leaving the component, ``inventory / tau`` [unit/s].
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
        tau=1000.0,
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
