#########################################################################################
##
##                           L1 Chamber Pumping Volume Block
##        (tritium/fc_03_fusion_chamber_pump/l1_chamber_pumping_volume.py)
##
##        Level 1 fusion chamber pump (FC-3): the pumped gas volume with one
##             port per species, waiting for the stream carrier (#8).
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import GAS_CONSTANT, MOLECULES_PER_ATOM, SPECIES

# BLOCKS ================================================================================


class ChamberPumpingVolume(DynamicalSystem):
    """Chamber pumping volume: well-mixed gas pumped out through several ports.

    The gas in the volume :math:`V` at temperature :math:`T` is pumped out by
    ``n_ports`` ports of effective pumping speed :math:`S_{eff}` each, so the
    total speed is :math:`S = N_{ports} S_{eff}` (Teichmann et al., Fusion
    Sci. Technol. 80, 399 (2024), Eq. 8):

    .. math::

        V \\frac{dp}{dt} = Q_{in} - S p

    The state is the content :math:`N_i` of each species, counted as atoms
    (H, D, T, He and the impurities Z). Every species is pumped at the same
    volumetric speed, so the pumped flow of species :math:`i` is
    :math:`S N_i / V` and the balance is linear:

    .. math::

        \\frac{dN_i}{dt} = \\dot n_{i,in} - \\frac{S}{V} N_i

    The pressure counts molecules, with the hydrogen isotopes as diatomic
    and He and Z as one particle per atom:

    .. math::

        p = \\frac{R T}{V} \\left( \\frac{N_H + N_D + N_T}{2} + N_{He} + N_Z \\right)

    The outgassing :math:`Q_{outgas}` [Pa m3/s] enters as protium, as in the
    estimate of Day et al. quoted by Teichmann.

    This block is the one torus and chamber gas volume of the toolbox. The
    burn of a plasma enters through the species inputs: the exhaust flows of
    CoreParticleBalance already carry it, and a burn rate :math:`R` such as
    the one of PlasmaBurnRelations enters as :math:`-R` on D and T and
    :math:`+R` on He.

    Parameters
    ----------
    volume : float
        Pumped gas volume [m3].
    temperature : float
        Gas temperature [K].
    n_ports : int
        Number of pumping ports [-].
    pumping_speed : float
        Effective pumping speed of one port [m3/s].
    initial_value : list[float]
        Initial content of H, D, T, He and Z [mol].

    Inputs
    ------
    n_H_in
        Protium inflow [mol/s].
    n_D_in
        Deuterium inflow [mol/s].
    n_T_in
        Tritium inflow [mol/s].
    n_He_in
        Helium inflow [mol/s].
    n_Z_in
        Impurity inflow [mol/s].
    q_outgas
        Outgassing into the volume, as protium [Pa m3/s].

    Outputs
    -------
    n_H_out
        Pumped protium [mol/s].
    n_D_out
        Pumped deuterium [mol/s].
    n_T_out
        Pumped tritium [mol/s].
    n_He_out
        Pumped helium [mol/s].
    n_Z_out
        Pumped impurities [mol/s].
    pressure
        Gas pressure [Pa].
    inventory
        Tritium in the volume [mol].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
        "q_outgas": 5,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_out": 0,
        "n_D_out": 1,
        "n_T_out": 2,
        "n_He_out": 3,
        "n_Z_out": 4,
        "pressure": 5,
        "inventory": 6,
    }

    def __init__(
        self,
        volume: float,
        temperature: float,
        n_ports: int,
        pumping_speed: float,
        initial_value: list[float],
    ):

        # store parameters
        self.volume = volume
        self.temperature = temperature
        self.n_ports = n_ports
        self.pumping_speed = pumping_speed

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            content = x
            n_H_in, n_D_in, n_T_in, n_He_in, n_Z_in, q_outgas = u
            outgas = q_outgas / (
                GAS_CONSTANT * self.temperature * MOLECULES_PER_ATOM[0]
            )
            inflow = np.array([n_H_in + outgas, n_D_in, n_T_in, n_He_in, n_Z_in])
            return inflow - self.pumping_rate * content

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -self.pumping_rate * np.eye(len(SPECIES))

        # output function: pumped flows, pressure and tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            content = x
            _, _, n_T, _, _ = content
            molecules = np.dot(MOLECULES_PER_ATOM, content)
            pressure = GAS_CONSTANT * self.temperature / self.volume * molecules
            return np.concatenate((self.pumping_rate * content, [pressure, n_T]))

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array(initial_value, dtype=float),
        )

    @property
    def pumping_rate(self) -> float:
        """Fraction of the volume pumped out per second, ``S / V`` [1/s]."""
        return self.n_ports * self.pumping_speed / self.volume
