#########################################################################################
##
##                             L1 Stack Release Dose Block
##                   (tritium/fc_18_stack/l1_stack_release_dose.py)
##
##          Level 1 stack (FC-18), with the ports of the L0 Stack first so that
##                       it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem
from pathsim.events import Schedule

# BLOCKS ================================================================================


class StackReleaseDose(DynamicalSystem):
    """Stack that counts the tritium released as HT and HTO and the dose it gives.

    The release is tracked in two chemical forms, because HTO gives about
    24 times the dose of HT per gram (effective dose with ingestion at 1 km
    for a release at 10 m with building wake, Table 10 of [1]_). One state
    holds the release since the start, with radioactive decay, as the L0
    ``Stack`` does:

    .. math::

        \\frac{dR}{dt} = u_{HT} + u_{HTO} - \\lambda R

    Two more states hold the release over the current accounting period,
    :math:`W_{HT}` and :math:`W_{HTO}`, which follow
    :math:`dW/dt = u` and are reset to zero at the end of each period, as
    release guidelines are set per year (ITER: 1 g T as HT and 0.1 g T as
    HTO per year in normal operation, Table 5.2.3-2 of [2]_). The dose is
    that of the release in the current period:

    .. math::

        D = d_{HT} W_{HT} + d_{HTO} W_{HTO}

    With the ports in mol of tritium, the dose factors are in Sv/mol. For
    example, the effective doses with ingestion of Table 10 of [1]_ at 1 km,
    for 1 g released over one year at 10 m height with building wake, of
    1.49e-2 mSv/g (HTO) and 6.18e-4 mSv/g (HT) are 4.49e-5 and
    1.86e-6 Sv/mol with 3.016 g/mol of tritium. These factors hold for the
    site, weather and building of [1]_. Scaling the dose linearly with the
    release in a period and resetting it per period are own construction.

    Parameters
    ----------
    dose_factor_ht : float
        Dose per amount of tritium released as HT [Sv/mol].
    dose_factor_hto : float
        Dose per amount of tritium released as HTO [Sv/mol].
    accounting_period : float
        Length of the accounting period, after which the period release is
        reset [s].
    decay_constant : float
        Radioactive decay constant of the released tritium [1/s].
    initial_value : float
        Initial cumulative release [mol].

    Inputs
    ------
    release_ht
        Tritium released as HT [mol/s].
    release_hto
        Tritium released as HTO [mol/s].

    Outputs
    -------
    inventory
        Cumulative release since the start, with decay [mol].
    loss
        Decay of the released tritium [mol/s].
    cumulative_ht
        HT released since the start of the current period [mol].
    cumulative_hto
        HTO released since the start of the current period [mol].
    dose
        Dose from the release in the current period [Sv].

    References
    ----------
    .. [1] Raskob, W., Hasemann, I., Schichtel, T., and Ottenburger, S.
           (2026). "Dose to the population from unit releases of tritium and
           activation products in EU DEMO". Fusion Engineering and Design,
           230, 115889. :doi:`10.1016/j.fusengdes.2026.115889`
    .. [2] ITER (2001). "Plant Description Document, Chapter 5: Safety". ITER
           Final Design Report, G A0 FDR 1 01-07-13 R1.0.
           https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "release_ht": 0,
        "release_hto": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "loss": 1,
        "cumulative_ht": 2,
        "cumulative_hto": 3,
        "dose": 4,
    }

    def __init__(
        self,
        dose_factor_ht: float,
        dose_factor_hto: float,
        accounting_period: float,
        decay_constant: float,
        initial_value: float,
    ):

        # store parameters
        self.dose_factor_ht = dose_factor_ht
        self.dose_factor_hto = dose_factor_hto
        self.accounting_period = accounting_period
        self.decay_constant = decay_constant

        # rhs of the release odes
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            released, _, _ = x
            release_ht, release_hto = u
            return np.array(
                [
                    release_ht + release_hto - self.decay_constant * released,
                    release_ht,
                    release_hto,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return np.diag([-self.decay_constant, 0.0, 0.0])

        # output function: inventory, loss, period releases and dose
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            released, period_ht, period_hto = x
            dose = self.dose_factor_ht * period_ht + self.dose_factor_hto * period_hto
            loss = self.decay_constant * released
            return np.array([released, loss, period_ht, period_hto, dose])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value, 0.0, 0.0]),
        )

        # reset the period release at the end of each accounting period
        self.events = [
            Schedule(
                t_start=accounting_period,
                t_period=accounting_period,
                func_act=self._reset_period,
            )
        ]

    def _reset_period(self, t: float) -> None:
        """Set the release of the current accounting period to zero."""
        released, _, _ = self.engine.get()
        self.engine.set(np.array([released, 0.0, 0.0]))
