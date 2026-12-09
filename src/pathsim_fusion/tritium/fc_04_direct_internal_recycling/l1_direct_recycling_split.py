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
    :math:`p_{low}` the foil pump stops and everything goes to the
    retentate (Schwenzer 2024, Sec. 5.2.3 and Table A.1):

    .. math::

        F_{i,perm} = \\begin{cases}
        \\eta F_{i,in} & p_{in} \\geq p_{low} \\\\
        0 & p_{in} < p_{low}
        \\end{cases}
        \\qquad i \\in \\{H, D, T\\}

    .. math::

        F_{i,ret} = F_{i,in} - F_{i,perm}

    The block holds nothing, so it is algebraic. Schwenzer describes this
    split in words only; the equations are a transcription. The flows are
    counted in atoms of each species.

    Parameters
    ----------
    efficiency : float
        Share of each hydrogen isotope that is permeated [-]. Schwenzer
        uses 0.8 for all three.
    cutoff_pressure : float
        Upstream pressure below which nothing is permeated [Pa]. Schwenzer
        uses 1 Pa.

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
