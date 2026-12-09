#########################################################################################
##
##                          L1 Water Detritiation CECE Block
##     (tritium/fc_15_water_detritiation_system/l1_water_detritiation_cece.py)
##
##       Level 1 water detritiation technology (FC-15), with the ports of the L0
##          WaterDetritiationSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...utils import kremser_factor

# BLOCKS ================================================================================


class WaterDetritiationCECE(DynamicalSystem):
    """Water detritiation by combined electrolysis and catalytic exchange (CECE).

    Tritiated water is fed to an electrolyser. The hydrogen it produces rises
    through an exchange column against a counter-current of clean water,
    which takes the tritium back down to the electrolyser, and leaves the
    top of the column detritiated. A side stream of the electrolyser
    hydrogen goes to the isotope separation system (ISS). The column is
    quasi-steady and the state is the tritium inventory :math:`I` of the
    electrolyser water, of holdup :math:`M` (Iwai et al., Fusion Sci.
    Technol. 41, 1126 (2002)):

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - G y_t - G_{ISS} y_b - \\lambda I

    The hydrogen leaving the electrolyser has the tritium fraction
    :math:`y_b = I / (M \\alpha_{el})`, and the column lowers it to
    :math:`y_t = y_b / DF` at the top, with the Kremser detritiation factor
    of :math:`N` equilibrium stages fed with tritium-free water:

    .. math::

        DF = \\frac{A^{N+1} - 1}{A - 1}, \\qquad A = \\frac{\\alpha L}{G}

    where :math:`\\alpha` is the liquid-vapour separation factor of the
    column, :math:`L` the water flow down the column and :math:`G` the
    hydrogen flow up it. Fractions are mol of tritium per mol of water or
    hydrogen, and the water and hydrogen flows are parameters, since a port
    carries tritium only.

    Parameters
    ----------
    n_stages : int
        Number of equilibrium stages of the exchange column [-].
    separation_factor : float
        Liquid-vapour separation factor of the column [-].
    electrolysis_separation_factor : float
        Separation factor of the electrolyser, water over hydrogen [-].
    gas_flow : float
        Hydrogen flow up the column, vented at the top [mol/s].
    liquid_flow : float
        Water flow down the column [mol/s].
    iss_flow : float
        Hydrogen flow from the electrolyser to the ISS [mol/s].
    electrolyser_holdup : float
        Water held in the electrolyser [mol].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflows
        Tritium in the water fed to the electrolyser, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the electrolyser water [mol].
    outflow
        Tritium in the hydrogen sent to the ISS [mol/s].
    loss
        Radioactive decay [mol/s].
    release
        Tritium in the hydrogen vented at the top of the column [mol/s].
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "release": 3,
    }

    def __init__(
        self,
        n_stages: int,
        separation_factor: float,
        electrolysis_separation_factor: float,
        gas_flow: float,
        liquid_flow: float,
        iss_flow: float,
        electrolyser_holdup: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.n_stages = n_stages
        self.separation_factor = separation_factor
        self.electrolysis_separation_factor = electrolysis_separation_factor
        self.gas_flow = gas_flow
        self.liquid_flow = liquid_flow
        self.iss_flow = iss_flow
        self.electrolyser_holdup = electrolyser_holdup
        self.decay_constant = decay_constant

        # rhs of the inventory ode
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventory, inflows = x, u
            return np.sum(inflows) - self.removal_rate * inventory

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return np.array([[-self.removal_rate]])

        # output function: inventory, outflow, loss and release
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            y_bottom = inventory / (
                self.electrolyser_holdup * self.electrolysis_separation_factor
            )
            outflow = self.iss_flow * y_bottom
            release = self.gas_flow * y_bottom / self.detritiation_factor
            loss = self.decay_constant * inventory
            return np.array([inventory, outflow, loss, release])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def detritiation_factor(self) -> float:
        """Kremser detritiation factor of the column, bottom over top [-]."""
        absorption_factor = self.separation_factor * self.liquid_flow / self.gas_flow
        return kremser_factor(absorption_factor, self.n_stages)

    @property
    def removal_rate(self) -> float:
        """Rate constant at which the inventory leaves the block [1/s]."""
        flow = self.iss_flow + self.gas_flow / self.detritiation_factor
        return (
            flow / (self.electrolyser_holdup * self.electrolysis_separation_factor)
            + self.decay_constant
        )
