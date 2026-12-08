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

# CONSTANTS =============================================================================

R_GAS = 8.314462618  # universal gas constant [J/(mol K)]

# BLOCKS ================================================================================


class MetalFoilPump(DynamicalSystem):
    """Metal foil pump: superpermeation of hydrogen isotopes into a pumped volume.

    A plasma-driven metal foil is in the surface-limited regime. Hydrogen
    absorbed on either side leaves the foil downstream with the permeation
    probability :math:`\\chi` and upstream with :math:`1 - \\chi` (Peters
    2020, KIT thesis, Sec. 4.2, Eqs. 4.30 to 4.40):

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
    (Eq. 4.31) and pumped away at the speed :math:`S`:

    .. math::

        \\frac{dN_i}{dt} = \\chi \\phi F_{i,in}
        - \\left( (1 - \\chi) k_{abs} + \\frac{S}{V} \\right) N_i,
        \\qquad k_{abs} = \\frac{A \\mu \\sigma_d \\alpha_{m,d} R T}{V}

    with :math:`\\phi = 2 J_{abs,u} / \\sum_i F_{i,in}` the share of the feed
    absorbed and :math:`\\mu = 1 / \\sqrt{2 \\pi M R T}` (Eq. 3.10). With
    :math:`S = 0` and one species this is Peters Eq. 4.38. The isotopes
    behave alike, so each one permeates in proportion to its share. The
    hydrogen dissolved in the foil is in equilibrium (Eq. 4.39); it is
    reported but not part of the balance.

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
        Upstream surface factor times sticking coefficient
        :math:`\\sigma_u \\alpha_{m,u}` [-].
    sticking_downstream : float
        Downstream surface factor times sticking coefficient
        :math:`\\sigma_d \\alpha_{m,d}` [-].
    absorbed_flux : float
        Molecular flux density absorbed upstream from the plasma
        [mol/m2/s].
    pumping_speed : float
        Speed of the pump that empties the downstream volume [m3/s].
    solubility : float
        Sieverts constant of the foil [mol/m3/Pa^0.5].
    thickness : float
        Foil thickness [m].
    cutoff_pressure : float
        Upstream pressure below which the foil pump stops [Pa].

    Inputs
    ------
    n_H_in (0) : protium entering [mol/s]
    n_D_in (1) : deuterium entering [mol/s]
    n_T_in (2) : tritium entering [mol/s]
    n_He_in (3) : helium entering [mol/s]
    n_Z_in (4) : impurities entering [mol/s]
    p_in (5) : upstream pressure [Pa]

    Outputs
    -------
    perm_H (0) : protium pumped from the downstream volume [mol/s]
    perm_D (1) : deuterium pumped from the downstream volume [mol/s]
    perm_T (2) : tritium pumped from the downstream volume [mol/s]
    ret_H (3) : protium in the retentate [mol/s]
    ret_D (4) : deuterium in the retentate [mol/s]
    ret_T (5) : tritium in the retentate [mol/s]
    ret_He (6) : helium in the retentate [mol/s]
    ret_Z (7) : impurities in the retentate [mol/s]
    p_d (8) : downstream pressure [Pa]
    inventory (9) : tritium in the downstream volume [mol]
    foil_inventory (10) : hydrogen isotopes dissolved in the foil [mol]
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
        "foil_inventory": 10,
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
        solubility: float,
        thickness: float,
        cutoff_pressure: float,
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
        self.solubility = solubility
        self.thickness = thickness
        self.cutoff_pressure = cutoff_pressure

        # rhs of the downstream species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return self.permeation_probability * self._absorbed(u) - self._rate * x

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -self._rate * np.eye(3)

        # output function: permeate, retentate, pressure and inventories
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            chi = self.permeation_probability
            absorbed = self._absorbed(u)
            permeate = self.pumping_speed / self.volume * x
            reabsorbed = self.reabsorption_rate * x
            retentate = u[:3] - chi * absorbed + (1 - chi) * reabsorbed
            p_d = np.sum(x) * R_GAS * self.temperature / (2 * self.volume)

            # equilibrium concentration in the foil (Peters Eq. 4.39)
            p_foil = chi * (np.sum(absorbed) / 2 / self._surface_rate + p_d)
            foil = self.solubility * np.sqrt(max(p_foil, 0.0)) * self.area
            foil *= self.thickness

            return np.array(
                [*permeate, *retentate, u[3], u[4], p_d, x[2], foil],
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.zeros(3),
        )

    @property
    def permeation_probability(self) -> float:
        """Share of the hydrogen in the foil that leaves downstream [-]."""
        return 1 / (1 + self.sticking_upstream / self.sticking_downstream)

    @property
    def impingement_factor(self) -> float:
        """Molecular flux on a surface per unit pressure, mu [mol/m2/s/Pa]."""
        return 1 / np.sqrt(2 * np.pi * self.molar_mass * R_GAS * self.temperature)

    @property
    def reabsorption_rate(self) -> float:
        """Rate at which the downstream gas is absorbed by the foil [1/s]."""
        return self._surface_rate * R_GAS * self.temperature / self.volume

    @property
    def _surface_rate(self) -> float:
        """Molecules absorbed downstream per unit pressure [mol/s/Pa]."""
        return self.area * self.impingement_factor * self.sticking_downstream

    @property
    def _rate(self) -> float:
        """Total rate at which the downstream gas is removed [1/s]."""
        chi = self.permeation_probability
        return (1 - chi) * self.reabsorption_rate + self.pumping_speed / self.volume

    def _absorbed(self, u: np.ndarray) -> np.ndarray:
        """Atoms of each isotope absorbed upstream from the feed ``u`` [mol/s]."""
        if u[5] < self.cutoff_pressure:
            return np.zeros(3)
        feed = u[:3]
        total = np.sum(feed)
        capacity = 2 * self.absorbed_flux * self.area
        share = 1.0 if total <= capacity else capacity / total
        return share * feed
