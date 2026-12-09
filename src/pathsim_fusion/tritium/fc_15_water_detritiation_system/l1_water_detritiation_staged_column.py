#########################################################################################
##
##                     L1 Water Detritiation Staged Column Block
## (tritium/fc_15_water_detritiation_system/l1_water_detritiation_staged_column.py)
##
##       Level 1 water detritiation technology (FC-15), with the ports of the L0
##          WaterDetritiationSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class WaterDetritiationStagedColumn(DynamicalSystem):
    """Water detritiation by CECE with a dynamic exchange column of N stages.

    The same process as ``WaterDetritiationCECE``, with the tritium held up
    in the column resolved stage by stage, so that start-up, breakthrough
    and recovery after a trip are resolved. Stages are numbered from the top,
    each holds the water :math:`h` with the tritium fraction :math:`x_n`, and
    the hydrogen leaving it is in equilibrium,
    :math:`y_n = x_n / \\alpha`. Clean water :math:`L` enters at the top
    (:math:`x_0 = 0`) and the electrolyser hydrogen :math:`G` at the bottom
    (:math:`y_{N+1} = y_b`):

    .. math::

        h \\frac{dx_n}{dt} = L (x_{n-1} - x_n) + G (y_{n+1} - y_n) - \\lambda h x_n

    The electrolyser, of holdup :math:`M` and fraction :math:`x_{el}`,
    receives the feed and the water from the column, and sends hydrogen at
    :math:`y_b = x_{el} / \\alpha_{el}` up the column and to the isotope
    separation system (ISS):

    .. math::

        M \\frac{dx_{el}}{dt} = \\sum_i u_i + L x_N - (G + G_{ISS}) y_b
        - \\lambda M x_{el}

    Fractions are mol of tritium per mol of water or hydrogen. At steady
    state the column gives the Kremser detritiation factor of
    ``WaterDetritiationCECE``, which follows from Eq. 2 of [2]_. The process
    and the electrolyser relation :math:`y_b = x_{el} / \\alpha_{el}` are
    those of Sec. II.C and II.D of [1]_. The dynamic stage balances, with
    the hold-up in the liquid only, are own construction.

    Parameters
    ----------
    n_stages : int
        Number of equilibrium stages of the exchange column [-].
    separation_factor : float
        Separation factor of tritium between the water and the hydrogen in
        the column [-].
    electrolysis_separation_factor : float
        Separation factor of the electrolyser, water over hydrogen, for
        example 2 for an SPE electrolyser (Sec. II.C of [1]_) [-].
    gas_flow : float
        Hydrogen flow up the column, vented at the top [mol/s].
    liquid_flow : float
        Water flow down the column [mol/s].
    iss_flow : float
        Hydrogen flow from the electrolyser to the ISS [mol/s].
    stage_holdup : float
        Water held on each stage of the column [mol].
    electrolyser_holdup : float
        Water held in the electrolyser [mol].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory, spread over the stages and the electrolyser at a
        uniform tritium fraction [mol].

    Inputs
    ------
    inflows
        Tritium in the water fed to the electrolyser, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the column and the electrolyser water [mol].
    outflow
        Tritium in the hydrogen sent to the ISS [mol/s].
    loss
        Radioactive decay [mol/s].
    release
        Tritium in the hydrogen vented at the top of the column [mol/s].

    References
    ----------
    .. [1] Perevezentsev, A. N., and Bell, A. C. (2008). "Development of Water
           Detritiation Facility for JET". Fusion Science and Technology,
           53(3), 816-829. :doi:`10.13182/fst08-a1737`
    .. [2] Perevezentsev, A. N., et al. (2009). "Wet Scrubber Column for Air
           Detritiation". Fusion Science and Technology, 56(4), 1455-1461.
           :doi:`10.13182/fst56-1455`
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
        stage_holdup: float,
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
        self.stage_holdup = stage_holdup
        self.electrolyser_holdup = electrolyser_holdup
        self.decay_constant = decay_constant

        # rhs of the stage and electrolyser balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            fractions, inflows = x, u
            feed = np.zeros(self.n_stages + 1)
            feed[-1] = np.sum(inflows) / self.electrolyser_holdup
            return self._matrix() @ fractions + feed

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self._matrix()

        # output function: inventory, outflow, loss and release
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            x_stages, x_el = x[:-1], x[-1]
            inventory = (
                self.stage_holdup * np.sum(x_stages) + self.electrolyser_holdup * x_el
            )
            outflow = self.iss_flow * x_el / self.electrolysis_separation_factor
            loss = self.decay_constant * inventory
            release = self.gas_flow * x_stages[0] / self.separation_factor
            return np.array([inventory, outflow, loss, release])

        holdup = n_stages * stage_holdup + electrolyser_holdup
        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(n_stages + 1, initial_value / holdup),
        )

    def _matrix(self) -> np.ndarray:
        """System matrix of the linear stage and electrolyser balances [1/s]."""
        n = self.n_stages
        h, m = self.stage_holdup, self.electrolyser_holdup
        liquid = self.liquid_flow
        gas = self.gas_flow / self.separation_factor
        gas_el = self.gas_flow / self.electrolysis_separation_factor
        iss_el = self.iss_flow / self.electrolysis_separation_factor

        # tridiagonal stage block; the last column and row couple the electrolyser
        diagonal = np.append(np.full(n, -(liquid + gas) / h), -(gas_el + iss_el) / m)
        below = np.append(np.full(n - 1, liquid / h), liquid / m)
        above = np.append(np.full(n - 1, gas / h), gas_el / h)
        a = np.diag(diagonal) + np.diag(below, k=-1) + np.diag(above, k=1)
        return a - self.decay_constant * np.eye(n + 1)
