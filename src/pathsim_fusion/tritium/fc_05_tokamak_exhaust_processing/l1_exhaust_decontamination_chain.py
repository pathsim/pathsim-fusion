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

    The exhaust passes through :math:`K` steps (for the CAPER process of the
    ITER tokamak exhaust processing: front-end permeator, impurity
    processing, PERMCAT [1]_ [2]_). Each step holds an inventory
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
    divided by :math:`\\prod_k DF_k`. The decontamination factors apply to
    the flow. The chain structure, the first-order hold-up of each step and
    the decay term are own construction. [1]_ demonstrates the overall
    factor of about :math:`10^8` by flow that ITER requires from the three
    steps of CAPER, and [2]_ reports factors above
    1000 for the impurity processing step, which drop when the permeator
    cokes. Both fit the response of the impurity processing step with a
    single exponential, with a time constant of 1.6 min after permeator
    regeneration and 20 to 25 min when coked (Sec. 4 of [2]_; about 7 min in
    Sec. III.B of [1]_), which supports a first-order hold-up per step.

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
    inflows
        Tritium in the exhaust, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium held in all steps [mol].
    outflow
        Tritium recovered as product, to the isotope separation [mol/s].
    loss
        Tritium lost by decay [mol/s].
    waste
        Tritium left in the waste after the last step [mol/s].

    References
    ----------
    .. [1] Bornschein, B., Glugla, M., Günther, K., Le, T. L., Simon, K. H.,
           and Welte, S. (2005). "Successful Experimental Verification of the
           Tokamak Exhaust Processing Concept of ITER with the CAPER
           Facility". Fusion Science and Technology, 48(1), 11-16.
           :doi:`10.13182/FST05-A870`
    .. [2] Bornschein, B., Corneli, D., Glugla, M., Günther, K., Le, T. L.,
           and Simon, K. H. (2007). "Experimental validation of a method for
           performance monitoring of the impurity processing stage in the TEP
           system of ITER". Fusion Engineering and Design, 82(15-24),
           2133-2139. :doi:`10.1016/j.fusengdes.2006.12.010`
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

        # rhs of the step balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventories, inflows = x, u
            feed = np.zeros_like(inventories)
            feed[0] = np.sum(inflows)
            return self.matrix @ inventories + feed

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self.matrix

        # output function: inventory, outflow, loss and waste
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inventories = x
            leaving = self.rates * inventories
            product = np.sum((1 - self.onward) * leaving)
            waste = self.onward[-1] * leaving[-1]
            loss = self.decay_constant * np.sum(inventories)
            return np.array([np.sum(inventories), product, loss, waste])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.asarray(initial_value, dtype=float),
        )

    @property
    def rates(self) -> np.ndarray:
        """Outflow rate of each step [1/s]."""
        return 1 / np.asarray(self.residence_times, dtype=float)

    @property
    def onward(self) -> np.ndarray:
        """Share of the outflow of each step passed on to the next step [-]."""
        return 1 / np.asarray(self.decontamination_factors, dtype=float)

    @property
    def matrix(self) -> np.ndarray:
        """System matrix of the linear chain [1/s]."""
        rates = self.rates
        transfer = self.onward[:-1] * rates[:-1]
        return np.diag(-rates - self.decay_constant) + np.diag(transfer, k=-1)
