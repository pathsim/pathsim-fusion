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

# CONSTANTS =============================================================================

R_GAS = 8.314462618  # universal gas constant [J/(mol K)]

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
    n_H_in (0) : protium inflow [mol/s]
    n_D_in (1) : deuterium inflow [mol/s]
    n_T_in (2) : tritium inflow [mol/s]
    n_He_in (3) : helium inflow [mol/s]
    n_Z_in (4) : impurity inflow [mol/s]
    q_outgas (5) : outgassing into the volume, as protium [Pa m3/s]

    Outputs
    -------
    n_H_out (0) : pumped protium [mol/s]
    n_D_out (1) : pumped deuterium [mol/s]
    n_T_out (2) : pumped tritium [mol/s]
    n_He_out (3) : pumped helium [mol/s]
    n_Z_out (4) : pumped impurities [mol/s]
    pressure (5) : gas pressure [Pa]
    inventory (6) : tritium in the volume [mol]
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

        # particles per atom: hydrogen isotopes are diatomic
        self.molecules_per_atom = np.array([0.5, 0.5, 0.5, 1.0, 1.0])

        # rhs of the species balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            inflow = u[:5].copy()
            inflow[0] += 2 * u[5] / (R_GAS * self.temperature)
            return inflow - self.pumping_rate * x

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return -self.pumping_rate * np.eye(5)

        # output function: pumped flows, pressure and tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            pressure = (
                R_GAS
                * self.temperature
                / self.volume
                * np.dot(self.molecules_per_atom, x)
            )
            return np.concatenate((self.pumping_rate * x, [pressure, x[2]]))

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
