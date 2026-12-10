#########################################################################################
##
##                             L1 Pellet Injection Line Block
##          (tritium/fc_02_fuelling_system/l1_pellet_injection_line.py)
##
##        Level 1 fuelling system (FC-2), with the outputs of the L0 FuellingSystem
##         first so that it can replace it in a fuel cycle, plus the gas puff.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class PelletInjectionLine(DynamicalSystem):
    """Pellet injection line: manifold, liquefier and extruder, with losses returned.

    Pellet fuel passes through a gas manifold, a liquefier and a screw
    extruder before it is shot into the plasma (Sec. 3.1.3 and Sec. 5.2.2 of
    [1]_). Each volume is a linear hold-up with a residence time; the
    extruder, where the fuel moves as a plug, is a chain of :math:`N` cells,
    which approximates its dead time :math:`\\tau_e`. The states are the
    tritium in the manifold :math:`I_m`, the liquefier :math:`I_l` and each
    extruder cell :math:`I_k`:

    .. math::

        \\frac{dI_m}{dt} = u + r F_e - \\frac{I_m}{\\tau_m} - \\lambda I_m

    .. math::

        \\frac{dI_l}{dt} = \\frac{I_m}{\\tau_m} - \\frac{I_l}{\\tau_l} - \\lambda I_l

    .. math::

        \\frac{dI_k}{dt} = \\frac{N}{\\tau_e} (I_{k-1} - I_k) - \\lambda I_k

    with :math:`N I_0 / \\tau_e = I_l / \\tau_l` and the extruder output
    :math:`F_e = N I_N / \\tau_e`. A fraction :math:`f` of the extruded fuel
    is lost and returned to the manifold. In dwell the pellets are off and
    all of it returns, so the returned fraction is

    .. math::

        r = 1 - (1 - f)(1 - d)

    with :math:`d` the ``dwell`` input, 0 in burn and 1 in dwell. The pellets
    to the plasma are :math:`(1 - r) F_e`. The gas puff passes straight
    through, with no hold-up, as in [1]_.

    The equations are a transcription of the prose of Sec. 5.2.2 of [1]_,
    which prints none. The thesis models the manifold as a gas volume held
    at constant pressure, the liquefier as an ideally mixed hold-up, the
    extruder as a pure dead time and the pellet selector and guide tube as a
    splitter that returns rejected pellets and losses to the manifold. Own
    construction are the linear residence time of the manifold, the cell
    chain for the dead time and the returned fraction :math:`r` in dwell.
    The residence times stand in for the volumes of Table A.1 of [1]_
    (manifold 0.1 m3 at 600 mbar and 300 K, liquefier 2 l, extruder 2 l),
    because the molar densities of liquid and solid DT are not set. The
    recoverable pellet loss fraction of Table A.1 is 20 %.

    Parameters
    ----------
    manifold_residence_time : float
        Residence time of the gas manifold [s].
    liquefier_residence_time : float
        Residence time of the liquefier [s].
    extruder_residence_time : float
        Residence time of the extruder, its dead time [s].
    n_cells : int
        Number of cells in the extruder chain [-].
    loss_fraction : float
        Fraction of the extruded fuel lost and returned to the manifold [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : float
        Initial inventory, all in the manifold [mol].

    Inputs
    ------
    inflow
        Tritium fed to the pellet line [mol/s].
    puff_in
        Tritium in the gas puff [mol/s].
    dwell
        0 in burn, 1 in dwell (pellets off) [-].

    Outputs
    -------
    inventory
        Tritium held in the line [mol].
    outflow
        Tritium in the pellets that enter the plasma [mol/s].
    loss
        Radioactive decay [mol/s].
    puff_out
        Tritium in the gas puff [mol/s].

    References
    ----------
    .. [1] Schwenzer, J. C. (2024). "A Process Simulator for the Prediction
           and Optimization of the Operation of the Fuel Cycle of a Fusion
           Power Plant". Doctoral thesis, Karlsruhe Institute of Technology.
           :doi:`10.5445/IR/1000175224`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "inflow": 0,
        "puff_in": 1,
        "dwell": 2,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "puff_out": 3,
    }

    def __init__(
        self,
        manifold_residence_time: float,
        liquefier_residence_time: float,
        extruder_residence_time: float,
        n_cells: int,
        loss_fraction: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.manifold_residence_time = manifold_residence_time
        self.liquefier_residence_time = liquefier_residence_time
        self.extruder_residence_time = extruder_residence_time
        self.n_cells = n_cells
        self.loss_fraction = loss_fraction
        self.decay_constant = decay_constant

        # rhs of the hold-up balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            manifold, liquefier, cells = x[0], x[1], x[2:]
            inflow, _, dwell = u
            rate_m, rate_l, rate_e = self._rates()
            extruded = rate_e * cells[-1]
            upstream = np.concatenate(([rate_l / rate_e * liquefier], cells[:-1]))
            d_manifold = (
                inflow + self._returned_fraction(dwell) * extruded - rate_m * manifold
            )
            d_liquefier = rate_m * manifold - rate_l * liquefier
            d_cells = rate_e * (upstream - cells)
            dx = np.concatenate(([d_manifold, d_liquefier], d_cells))
            return dx - self.decay_constant * x

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            _, _, dwell = u
            rate_m, rate_l, rate_e = self._rates()
            diagonal = np.concatenate(([rate_m, rate_l], np.full(self.n_cells, rate_e)))
            jac = np.diag(-diagonal - self.decay_constant)
            jac += np.diag(diagonal[:-1], k=-1)
            jac[0, -1] += self._returned_fraction(dwell) * rate_e
            return jac

        # output function: inventory, pellets, loss and puff
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            cells = x[2:]
            _, puff_in, dwell = u
            inventory = np.sum(x)
            extruded = self._rates()[2] * cells[-1]
            pellets = (1 - self._returned_fraction(dwell)) * extruded
            return np.array(
                [inventory, pellets, self.decay_constant * inventory, puff_in]
            )

        initial = np.zeros(2 + self.n_cells)
        initial[0] = initial_value

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=initial,
        )

    def _rates(self) -> tuple[float, float, float]:
        """Transfer rates out of the manifold, the liquefier and each cell [1/s]."""
        return (
            1 / self.manifold_residence_time,
            1 / self.liquefier_residence_time,
            self.n_cells / self.extruder_residence_time,
        )

    def _returned_fraction(self, dwell: float) -> float:
        """Fraction of the extruded fuel returned to the manifold [-]."""
        return 1 - (1 - self.loss_fraction) * (1 - dwell)
