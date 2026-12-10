#########################################################################################
##
##                             L1 Direct Recycling Split Block
##        (tritium/fc_04_direct_internal_recycling/l1_direct_recycling_split.py)
##
##          Level 1 direct internal recycling (FC-4), multi-species, with one
##             scalar port per species until the stream carrier exists.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

from pathsim.blocks import Function

# BLOCKS ================================================================================


class DirectRecyclingSplit(Function):
    """Direct recycling: a fixed share of the hydrogen isotopes is permeated, with a cut-off.

    A metal foil pump in the torus exhaust lets a fixed share :math:`\\eta` of
    each hydrogen isotope through to the direct internal recycling loop. The
    helium and impurities never permeate. Below the cut-off pressure
    :math:`p_{low}` the plasma source of the foil pump cannot operate and
    everything goes to the retentate (Sec. 3.1.4 and 5.2.3 of [1]_):

    .. math::

        F_{i,perm} = \\begin{cases}
        \\eta F_{i,in} & p_{in} \\geq p_{low} \\\\
        0 & p_{in} < p_{low}
        \\end{cases}
        \\qquad i \\in \\{H, D, T\\}

    .. math::

        F_{i,ret} = F_{i,in} - F_{i,perm}

    The block holds nothing, so it is algebraic. [1]_ describes this split
    in words only, as a parametric unit with a recovery fraction per
    molecular hydrogen species; the equations are a transcription. The flows are
    counted in atoms of each species, which gives the same split when all
    isotopes share one efficiency. The make-up gas of the dwell bypass is
    not part of this block.

    Parameters
    ----------
    efficiency : float
        Share of each hydrogen isotope that is permeated [-]. Table A.1 of
        [1]_ uses 0.8 for all three, the DIR ratio that [2]_ (Sec. 3.1)
        finds optimal.
    cutoff_pressure : float
        Upstream pressure below which nothing is permeated [Pa]. Table A.1
        of [1]_ uses 1 Pa.

    Inputs
    ------
    n_H_in
        Protium entering [mol/s].
    n_D_in
        Deuterium entering [mol/s].
    n_T_in
        Tritium entering [mol/s].
    n_He_in
        Helium entering [mol/s].
    n_Z_in
        Impurities entering [mol/s].
    p_in
        Upstream pressure [Pa].

    Outputs
    -------
    perm_H
        Protium permeated, to the direct recycling loop [mol/s].
    perm_D
        Deuterium permeated [mol/s].
    perm_T
        Tritium permeated [mol/s].
    ret_H
        Protium in the retentate, to the exhaust processing [mol/s].
    ret_D
        Deuterium in the retentate [mol/s].
    ret_T
        Tritium in the retentate [mol/s].
    ret_He
        Helium in the retentate [mol/s].
    ret_Z
        Impurities in the retentate [mol/s].

    References
    ----------
    .. [1] Schwenzer, J. C. (2024). "A Process Simulator for the Prediction
           and Optimization of the Operation of the Fuel Cycle of a Fusion
           Power Plant". PhD thesis, Karlsruhe Institute of Technology.
           :doi:`10.5445/IR/1000175224`
    .. [2] Day, C., et al. (2022). "The pre-concept design of the DEMO
           tritium, matter injection and vacuum systems". Fusion Engineering
           and Design, 179, 113139. :doi:`10.1016/j.fusengdes.2022.113139`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
        "p_in": 5,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "perm_H": 0,
        "perm_D": 1,
        "perm_T": 2,
        "ret_H": 3,
        "ret_D": 4,
        "ret_T": 5,
        "ret_He": 6,
        "ret_Z": 7,
    }

    def __init__(self, efficiency: float, cutoff_pressure: float):

        # store parameters
        self.efficiency = efficiency
        self.cutoff_pressure = cutoff_pressure

        # split of the feed into permeate and retentate
        def _fn(
            n_h: float,
            n_d: float,
            n_t: float,
            n_he: float,
            n_z: float,
            p_in: float,
        ) -> tuple[float, ...]:
            eta = self.efficiency if p_in >= self.cutoff_pressure else 0.0
            perm_h, perm_d, perm_t = eta * n_h, eta * n_d, eta * n_t
            return (
                perm_h,
                perm_d,
                perm_t,
                n_h - perm_h,
                n_d - perm_d,
                n_t - perm_t,
                n_he,
                n_z,
            )

        super().__init__(func=_fn)
