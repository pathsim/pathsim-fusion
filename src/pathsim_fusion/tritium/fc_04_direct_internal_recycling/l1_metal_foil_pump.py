#########################################################################################
##
##                                L1 Metal Foil Pump Block
##           (tritium/fc_04_direct_internal_recycling/l1_metal_foil_pump.py)
##
##          Level 1 direct internal recycling (FC-4), multi-species, with one
##             scalar port per species until the stream carrier exists.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import GAS_CONSTANT

# BLOCKS ================================================================================


class MetalFoilPump(DynamicalSystem):
    """Metal foil pump: superpermeation of hydrogen isotopes into a pumped volume.

    A plasma-driven metal foil is in the surface-limited regime. Hydrogen
    absorbed on either side leaves the foil downstream with the permeation
    probability :math:`\\chi` and upstream with :math:`1 - \\chi` (Sec. 4.2
    of [1]_, Eq. 4.32 and 4.35):

    .. math::

        \\chi = \\frac{1}{1 + \\sigma_u \\alpha_{m,u} / \\sigma_d \\alpha_{m,d}}

    The upstream absorption :math:`J_{abs,u}` is set by the plasma source.
    Here it is the absorbed flux density :math:`j` over the foil area,
    capped by the hydrogen arriving with the feed, and zero below the
    cut-off pressure (own construction):

    .. math::

        J_{abs,u} = \\min\\left( j A, \\tfrac{1}{2} \\sum_{i} F_{i,in} \\right),
        \\qquad i \\in \\{H, D, T\\}

    The state is the amount :math:`N_i` of each isotope (atoms) in the
    downstream volume :math:`V`, at the pressure
    :math:`p_d = \\sum_i N_i R T / (2 V)`. Gas there is re-absorbed by the foil
    (Eq. 4.31 of [1]_) and pumped away at the speed :math:`S`:

    .. math::

        \\frac{dN_i}{dt} = \\chi \\phi F_{i,in}
        - \\left( (1 - \\chi) k_{abs} + \\frac{S}{V} \\right) N_i,
        \\qquad k_{abs} = \\frac{A \\mu \\sigma_d \\alpha_{m,d} R T}{V}

    with :math:`\\phi = 2 J_{abs,u} / \\sum_i F_{i,in}` the share of the feed
    absorbed and :math:`\\mu = 1 / \\sqrt{2 \\pi M R T}` (Eq. 3.10 of [1]_).
    With :math:`S = 0` and one species this is Eq. 4.38 of [1]_ in moles,
    whose closed-volume solution is shown in Fig. 4.8 of [1]_. The pumping
    term :math:`S / V` and the equal behaviour of the isotopes, so that each
    one permeates in proportion to its share, are own construction.

    Parameters
    ----------
    area : float
        Foil area [m2].
    volume : float
        Downstream (permeate-side) volume [m3].
    temperature : float
        Temperature of the foil and the gas [K].
    molar_mass : float
        Molar mass of the permeating molecules, e.g. 2.016e-3 for H2 [kg/mol].
    sticking_upstream : float
        Upstream surface roughness factor times sticking coefficient
        :math:`\\sigma_u \\alpha_{m,u}` [-].
    sticking_downstream : float
        Downstream surface roughness factor times sticking coefficient
        :math:`\\sigma_d \\alpha_{m,d}` [-].
    absorbed_flux : float
        Molecular flux density absorbed upstream from the plasma
        [mol/m2/s].
    pumping_speed : float
        Speed of the pump that empties the downstream volume [m3/s].
    cutoff_pressure : float
        Upstream pressure below which the foil pump stops [Pa].
    initial_value : array[float]
        Initial amounts of H, D and T in the downstream volume [mol].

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
        Protium pumped from the downstream volume [mol/s].
    perm_D
        Deuterium pumped from the downstream volume [mol/s].
    perm_T
        Tritium pumped from the downstream volume [mol/s].
    ret_H
        Protium in the retentate [mol/s].
    ret_D
        Deuterium in the retentate [mol/s].
    ret_T
        Tritium in the retentate [mol/s].
    ret_He
        Helium in the retentate [mol/s].
    ret_Z
        Impurities in the retentate [mol/s].
    p_d
        Downstream pressure [Pa].
    inventory
        Tritium in the downstream volume [mol].

    References
    ----------
    .. [1] Peters, B. J. (2020). "Development of a Hydrogen-Selective Vacuum
           Pump on the Basis of Superpermeation". PhD thesis, Karlsruhe
           Institute of Technology. :doi:`10.5445/IR/1000122305`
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
        "p_d": 8,
        "inventory": 9,
    }

    def __init__(
        self,
        area: float,
        volume: float,
        temperature: float,
        molar_mass: float,
        sticking_upstream: float,
        sticking_downstream: float,
        absorbed_flux: float,
        pumping_speed: float,
        cutoff_pressure: float,
        initial_value: np.ndarray,
    ):

        # store parameters
        self.area = area
        self.volume = volume
        self.temperature = temperature
        self.molar_mass = molar_mass
        self.sticking_upstream = sticking_upstream
        self.sticking_downstream = sticking_downstream
        self.absorbed_flux = absorbed_flux
        self.pumping_speed = pumping_speed
        self.cutoff_pressure = cutoff_pressure

        # rhs of the downstream species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            held = x
            n_H_in, n_D_in, n_T_in, _, _, p_in = u
            absorbed = self._absorbed(np.array([n_H_in, n_D_in, n_T_in]), p_in)
            return self.permeation_probability * absorbed - self.removal_rate * held

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -self.removal_rate * np.eye(3)

        # output function: permeate, retentate, pressure and inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            held = x
            n_H_in, n_D_in, n_T_in, n_He_in, n_Z_in, p_in = u
            isotopes_in = np.array([n_H_in, n_D_in, n_T_in])
            chi = self.permeation_probability
            absorbed = self._absorbed(isotopes_in, p_in)
            permeate = self.pumping_speed / self.volume * held
            retentate = isotopes_in - chi * absorbed
            retentate += (1 - chi) * self.reabsorption_rate * held
            p_d = np.sum(held) / 2 * GAS_CONSTANT * self.temperature / self.volume
            return np.array([*permeate, *retentate, n_He_in, n_Z_in, p_d, held[2]])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=initial_value,
        )

    @property
    def permeation_probability(self) -> float:
        """Share of the hydrogen in the foil that leaves downstream, chi [-]."""
        return 1 / (1 + self.sticking_upstream / self.sticking_downstream)

    @property
    def reabsorption_rate(self) -> float:
        """Rate at which the downstream gas is absorbed by the foil, k_abs [1/s]."""
        rt = GAS_CONSTANT * self.temperature
        impingement = 1 / np.sqrt(2 * np.pi * self.molar_mass * rt)  # Eq. 3.10
        return self.area * impingement * self.sticking_downstream * rt / self.volume

    @property
    def removal_rate(self) -> float:
        """Total rate at which the downstream gas is removed [1/s]."""
        chi = self.permeation_probability
        return (1 - chi) * self.reabsorption_rate + self.pumping_speed / self.volume

    def _absorbed(self, isotopes_in: np.ndarray, p_in: float) -> np.ndarray:
        """Atoms of each isotope absorbed upstream from the feed [mol/s]."""
        if p_in < self.cutoff_pressure:
            return np.zeros(3)
        total = np.sum(isotopes_in)
        capacity = 2 * self.absorbed_flux * self.area
        share = 1.0 if total <= capacity else capacity / total
        return share * isotopes_in
