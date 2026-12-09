#########################################################################################
##
##                                Cell Chain Base Block
##               (tritium/fc_11_tritium_extraction_system/cell_chain.py)
##
##        Chain of well-mixed liquid cells with plug-flow transport and a flux out
##           of each cell, shared by the L1 extractors that release into vacuum.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class CellChain(DynamicalSystem):
    """Chain of ``n_cells`` well-mixed liquid cells with a flux out of each cell.

    The liquid carries the tritium from cell to cell at the transport rate
    :math:`N Q / V`, and each cell loses the flux :math:`J(c_k)` through the
    area :math:`a V / N`. A subclass computes its geometry and implements
    ``_flux``, the flux [mol/m2/s] and its derivative [m/s] at the cell
    concentrations.

    Parameters
    ----------
    flow_rate : float
        Volumetric flow rate of the liquid [m3/s].
    volume : float
        Liquid volume of the chain [m3].
    specific_area : float
        Transfer area per liquid volume [1/m].
    n_cells : int
        Number of cells [-].
    initial_value : float
        Initial inventory, spread evenly over the cells [mol].
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "extracted": 1,
        "residual": 2,
        "loss": 3,
    }

    def __init__(
        self,
        flow_rate: float,
        volume: float,
        specific_area: float,
        n_cells: int,
        initial_value: float,
    ):

        # store geometry
        self.flow_rate = flow_rate
        self.volume = volume
        self.specific_area = specific_area
        self.n_cells = n_cells

        # rhs of the cell balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration, inflows = x, u
            c_in = np.sum(inflows) / self.flow_rate
            c_upstream = np.concatenate(([c_in], concentration[:-1]))
            transport = self.transport_rate * (c_upstream - concentration)
            flux, _ = self._flux(concentration)
            return transport - self.specific_area * flux

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration = x
            _, flux_derivative = self._flux(concentration)
            diagonal = -self.transport_rate - self.specific_area * flux_derivative
            upstream = np.full(self.n_cells - 1, self.transport_rate)
            return np.diag(diagonal) + np.diag(upstream, k=-1)

        # output function: inventory, extracted, residual and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            concentration = x
            volume_cell = self.volume / self.n_cells
            flux, _ = self._flux(concentration)
            inventory = volume_cell * np.sum(concentration)
            extracted = volume_cell * self.specific_area * np.sum(flux)
            residual = self.flow_rate * concentration[-1]
            return np.array([inventory, extracted, residual, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.full(self.n_cells, initial_value / self.volume),
        )

    @property
    def transport_rate(self) -> float:
        """Rate at which the liquid moves from one cell to the next [1/s]."""
        return self.n_cells * self.flow_rate / self.volume

    def _flux(self, concentration: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Flux out of the cells [mol/m2/s] and its derivative [m/s]."""
        raise NotImplementedError
