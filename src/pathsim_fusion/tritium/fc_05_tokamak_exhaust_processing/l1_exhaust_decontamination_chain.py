#########################################################################################
##
##                        L1 Exhaust Decontamination Chain Block
##   (tritium/fc_05_tokamak_exhaust_processing/l1_exhaust_decontamination_chain.py)
##
##       Level 1 tokamak exhaust processing (FC-5), with the ports of the L0
##        TokamakExhaustProcessing so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class ExhaustDecontaminationChain(DynamicalSystem):
    """Exhaust processing as a chain of decontamination steps in series.

    The exhaust passes through :math:`K` steps (for ITER: permeator,
    impurity processing, PERMCAT). Each step holds an inventory
    :math:`I_k` that leaves after its residence time :math:`\\tau_k`. Of
    what leaves step :math:`k`, the share :math:`1/DF_k` is still
    contaminated and goes on to the next step; the rest is recovered as
    product. The share that leaves the last step is the waste:

    .. math::

        \\frac{dI_k}{dt} = \\frac{1}{DF_{k-1}} \\frac{I_{k-1}}{\\tau_{k-1}}
        - \\frac{I_k}{\\tau_k} - \\lambda I_k

    with the summed inflows entering the first step. The product is
    :math:`\\sum_k (1 - 1/DF_k) I_k / \\tau_k` and the waste
    :math:`I_K / (DF_K \\tau_K)`. At steady state the waste is the inflow
    divided by :math:`\\prod_k DF_k`. The structure is own construction; the
    decontamination factors and residence times are published, e.g.
    DF = 150 and :math:`\\tau` = 1.6 min for the impurity processing
    (Bornschein et al. 2007) and :math:`\\tau` of about 40 min for PERMCAT.

    Parameters
    ----------
    residence_times : list[float]
        Residence time of each step, in order [s].
    decontamination_factors : list[float]
        Decontamination factor of each step, by flow [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_value : list[float]
        Initial inventory of each step [mol].

    Inputs
    ------
    inflows (0, 1, ...) : tritium in the exhaust, summed [mol/s]

    Outputs
    -------
    inventory (0) : tritium held in all steps [mol]
    outflow (1) : tritium recovered as product, to the isotope separation [mol/s]
    loss (2) : tritium lost by decay [mol/s]
    waste (3) : tritium left in the waste after the last step [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "loss": 2,
        "waste": 3,
    }

    def __init__(
        self,
        residence_times: list[float],
        decontamination_factors: list[float],
        decay_constant: float,
        initial_value: list[float],
    ):

        # store parameters
        self.residence_times = residence_times
        self.decontamination_factors = decontamination_factors
        self.decay_constant = decay_constant

        # rates of the chain
        tau = np.asarray(residence_times, dtype=float)
        df = np.asarray(decontamination_factors, dtype=float)
        self._rates = 1 / tau  # outflow rate of each step [1/s]
        self._onward = 1 / df  # share passed on to the next step [-]

        # constant system matrix of the linear chain
        n_steps = len(tau)
        transfer = self._onward[:-1] * self._rates[:-1]
        self._matrix = np.diag(-self._rates - decay_constant) + np.diag(transfer, k=-1)

        # rhs of the step balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            feed = np.zeros(n_steps)
            feed[0] = np.sum(u)
            return self._matrix @ x + feed

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self._matrix

        # output function: inventory, outflow, loss and waste
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            leaving = self._rates * x
            product = np.sum((1 - self._onward) * leaving)
            waste = self._onward[-1] * leaving[-1]
            loss = self.decay_constant * np.sum(x)
            return np.array([np.sum(x), product, loss, waste])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.asarray(initial_value, dtype=float),
        )
