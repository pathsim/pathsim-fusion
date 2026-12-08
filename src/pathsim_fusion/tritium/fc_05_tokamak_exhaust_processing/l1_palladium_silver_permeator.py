#########################################################################################
##
##                          L1 Palladium-Silver Permeator Block
##     (tritium/fc_05_tokamak_exhaust_processing/l1_palladium_silver_permeator.py)
##
##        Level 1 tokamak exhaust processing (FC-5), with one scalar port per
##                     species (H, D, T, He, impurities).
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# CONSTANTS =============================================================================

R_GAS = 8.314  # universal gas constant [J/(mol K)]

# molecules per atom of each species: hydrogen isotopes as Q2, He and Z as atoms
MOLECULES_PER_ATOM = np.array([0.5, 0.5, 0.5, 1.0, 1.0])

# BLOCKS ================================================================================


class PalladiumSilverPermeator(DynamicalSystem):
    """Pd-Ag permeator: hydrogen isotopes permeate from the exhaust into vacuum.

    Model of Hörstensmeyer et al., Fusion Sci. Technol. 76, 232 (2020). The
    exhaust flows through ``n_tubes`` parallel Pd-Ag tubes (lumen) at the
    constant pressure :math:`p_{feed}`; the hydrogen isotopes permeate through
    the membrane into the evacuated shell at :math:`p_{perm}`, the other
    species cannot. Each tube is split along its length into ``n_cells``
    well-mixed nodes. The state is the hold-up :math:`I_{n,i}` of each
    species :math:`i` (H2, D2, T2, He, Z) in each node :math:`n` (Eq. 1):

    .. math::

        \\frac{dI_{n,i}}{dt} = F_{n-1,i} - J_{n,i} - F_{n,i}

    The total flow out of a node is what enters minus what permeates (Eq. 2),
    which keeps the pressure constant, and it carries the composition of the
    node (Eq. 3):

    .. math::

        F_{n,i} = \\frac{I_{n,i}}{\\sum_k I_{n,k}}
        \\left( \\sum_k F_{n-1,k} - \\sum_k J_{n,k} \\right)

    The flux of each hydrogen isotope :math:`j` follows Sieverts' law
    (Eqs. 7, 12, 13):

    .. math::

        J_{n,j} = \\frac{A_n}{s} \\frac{p_{n,j}}{p_{Q_2,n}} P_j
        \\left( \\sqrt{p_{Q_2,n}} - \\sqrt{p_{perm}} \\right)

    with :math:`p_{Q_2,n}` the sum of the hydrogen partial pressures. Back
    permeation is not modelled: the flux is zero where
    :math:`p_{Q_2,n} < p_{perm}`. The lumen starts filled with inert gas
    (He) at :math:`p_{feed}`.

    The ports count atoms, the model counts molecules (H2, D2, T2; HD, HT
    and DT are neglected, as in the paper). The permeabilities are per
    mole of molecules, as in Table II of the paper. Since the total flow
    out follows the feed at once, the retentate depends directly on the
    inputs.

    Parameters
    ----------
    length : float
        Tube length [m].
    diameter : float
        Membrane (inner tube) diameter [m].
    thickness : float
        Membrane thickness [m].
    n_tubes : int
        Number of tubes in parallel [-].
    temperature : float
        Temperature of the gas and the membrane [K].
    feed_pressure : float
        Total pressure on the lumen side [Pa].
    permeate_pressure : float
        Pressure on the shell side [Pa].
    permeability_h : float
        Permeability of the membrane to H2 [mol/m/s/Pa^0.5].
    permeability_d : float
        Permeability of the membrane to D2 [mol/m/s/Pa^0.5].
    permeability_t : float
        Permeability of the membrane to T2 [mol/m/s/Pa^0.5].
    n_cells : int
        Number of nodes along the tubes [-].

    Inputs
    ------
    n_H (0) : protium in the feed [mol/s]
    n_D (1) : deuterium in the feed [mol/s]
    n_T (2) : tritium in the feed [mol/s]
    n_He (3) : helium in the feed [mol/s]
    n_Z (4) : impurities in the feed [mol/s]

    Outputs
    -------
    perm_H (0) : protium permeated [mol/s]
    perm_D (1) : deuterium permeated [mol/s]
    perm_T (2) : tritium permeated [mol/s]
    ret_H (3) : protium in the retentate [mol/s]
    ret_D (4) : deuterium in the retentate [mol/s]
    ret_T (5) : tritium in the retentate [mol/s]
    ret_He (6) : helium in the retentate [mol/s]
    ret_Z (7) : impurities in the retentate [mol/s]
    efficiency (8) : hydrogen removal efficiency, permeate over permeate plus
        retentate hydrogen [-]
    inventory (9) : tritium held in the lumen gas [mol]
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H": 0,
        "n_D": 1,
        "n_T": 2,
        "n_He": 3,
        "n_Z": 4,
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
        "efficiency": 8,
        "inventory": 9,
    }

    def __init__(
        self,
        length: float,
        diameter: float,
        thickness: float,
        n_tubes: int,
        temperature: float,
        feed_pressure: float,
        permeate_pressure: float,
        permeability_h: float,
        permeability_d: float,
        permeability_t: float,
        n_cells: int,
    ):

        # store parameters
        self.length = length
        self.diameter = diameter
        self.thickness = thickness
        self.n_tubes = n_tubes
        self.temperature = temperature
        self.feed_pressure = feed_pressure
        self.permeate_pressure = permeate_pressure
        self.permeability_h = permeability_h
        self.permeability_d = permeability_d
        self.permeability_t = permeability_t
        self.n_cells = n_cells

        # geometry of one node over all tubes (Eqs. 9, 10)
        self.node_area = n_tubes * np.pi * diameter * length / n_cells  # [m2]
        self.node_volume = n_tubes * np.pi * diameter**2 / 4 * length / n_cells
        self.node_moles = feed_pressure * self.node_volume / (R_GAS * temperature)

        # rhs of the node balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup = x.reshape(self.n_cells, 5)
            flux, flow_out = self._flows(holdup, u)
            flow_in = np.vstack((MOLECULES_PER_ATOM * u, flow_out[:-1]))
            return (flow_in - flux - flow_out).ravel()

        # output function: permeate, retentate, efficiency and inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            holdup = x.reshape(self.n_cells, 5)
            flux, flow_out = self._flows(holdup, u)
            permeate = np.sum(flux[:, :3], axis=0)
            retentate = flow_out[-1]
            total = np.sum(permeate) + np.sum(retentate[:3])
            efficiency = np.sum(permeate) / total if total > 0 else 0.0
            inventory = np.sum(holdup[:, 2]) / MOLECULES_PER_ATOM[2]
            return np.concatenate(
                (
                    permeate / MOLECULES_PER_ATOM[:3],
                    retentate / MOLECULES_PER_ATOM,
                    [efficiency, inventory],
                )
            )

        # lumen filled with inert gas at the feed pressure
        initial = np.zeros((n_cells, 5))
        initial[:, 3] = self.node_moles

        super().__init__(
            func_dyn=_fn_d,
            func_alg=_fn_a,
            initial_value=initial.ravel(),
        )

    def _flows(self, holdup: np.ndarray, u: np.ndarray) -> tuple:
        """Permeation flux and flow out of each node, in molecules [mol/s]."""
        permeability = np.array(
            [self.permeability_h, self.permeability_d, self.permeability_t]
        )

        # composition and hydrogen partial pressure of each node
        fractions = holdup / np.sum(holdup, axis=1, keepdims=True)
        fraction_q2 = np.sum(fractions[:, :3], axis=1)
        p_q2 = self.feed_pressure * np.maximum(fraction_q2, 0.0)
        drive = np.maximum(np.sqrt(p_q2) - np.sqrt(self.permeate_pressure), 0.0)

        # sieverts flux of each isotope, zero for He and Z (Eqs. 7, 8)
        share = np.divide(
            fractions[:, :3],
            fraction_q2[:, None],
            out=np.zeros_like(fractions[:, :3]),
            where=fraction_q2[:, None] > 0,
        )
        flux = np.zeros_like(holdup)
        flux[:, :3] = (
            self.node_area / self.thickness * share * permeability * drive[:, None]
        )

        # total flow out of each node at constant pressure (Eqs. 2, 3)
        feed = np.sum(MOLECULES_PER_ATOM * u)
        total_out = feed - np.cumsum(np.sum(flux, axis=1))
        flow_out = fractions * total_out[:, None]
        return flux, flow_out
