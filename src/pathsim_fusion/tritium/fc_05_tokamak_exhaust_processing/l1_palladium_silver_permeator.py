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

from ...constants import GAS_CONSTANT, MOLECULES_PER_ATOM, SPECIES

# species whose hold-up follows from the node pressure; its state slot holds the
# overpressure over the feed pressure
BALANCE = SPECIES.index("He")

# BLOCKS ================================================================================


class PalladiumSilverPermeator(DynamicalSystem):
    """Pd-Ag permeator: hydrogen isotopes permeate from the exhaust into vacuum.

    Model of [1]_, checked against its summary in Sec. 6.1 of [2]_. The
    exhaust flows through ``n_tubes`` parallel Pd-Ag tubes (lumen); the
    hydrogen isotopes permeate through the membrane into the evacuated shell
    at :math:`p_{perm}`, the other species cannot. Each tube is split along
    its length into ``n_cells`` well-mixed nodes of volume :math:`V_n` and
    membrane area :math:`A_n`. The hold-up :math:`I_{n,i}` of each species
    :math:`i` (H, D, T, He, Z, counted as atoms) in each node :math:`n`
    follows the balance (Eq. 1 of [1]_; Eq. 6.5 of [2]_):

    .. math::

        \\frac{dI_{n,i}}{dt} = F_{n-1,i} - J_{n,i} - F_{n,i}

    with the feed as :math:`F_{0,i}`. The gas is ideal, so with
    :math:`m_i` molecules per atom the partial pressures are
    :math:`p_{n,i} = m_i I_{n,i} R T / V_n` and the node pressure is
    :math:`p_n = \\sum_i p_{n,i}`. The flux of each hydrogen isotope
    :math:`j`, in molecules, follows Sieverts' law:

    .. math::

        m_j J_{n,j} = \\frac{A_n}{s} \\frac{p_{n,j}}{p_{Q_2,n}} P_j
        \\left( \\sqrt{p_{Q_2,n}} - \\sqrt{p_{perm}} \\right)

    with :math:`p_{Q_2,n}` the sum of the hydrogen partial pressures. In
    molecules this is Eqs. 7, 12 and 13 of [1]_; :math:`m_j` converts the
    flux to atoms. Eq. 6.4 of [2]_ as printed weights the
    flux with the fraction of the isotope in the whole gas instead.
    Back permeation is not modelled: the flux is zero where
    :math:`p_{Q_2,n} < p_{perm}`, which sets the efficiency limit of Eq. 6.8
    of [2]_.

    [1]_ and [2]_ hold every node at the lumen pressure :math:`p_{feed}`, so
    that the outflow is the inflow minus the permeation (Eq. 2 of [1]_).
    That closure gives a negative outflow when the membrane can permeate
    more than the feed brings. Here instead the molecules leave each node in
    proportion to its overpressure above :math:`p_{feed}`, with the
    conductance :math:`C`, and carry the composition of the node (own
    construction):

    .. math::

        F_{n,i} = \\frac{C R T}{V_n}
        \\max\\left( 1 - \\frac{p_{feed}}{p_n}, 0 \\right) I_{n,i}

    A node below :math:`p_{feed}` holds its gas. At steady state the node
    pressure exceeds :math:`p_{feed}` by the molecular outflow over
    :math:`C`, and as :math:`C` grows the model tends to the constant
    pressure model of [1]_.

    The outflow depends on the hold-ups through the overpressure
    :math:`q_n = p_n - p_{feed}`, a difference of two pressures that agree
    to a few parts per million in the first stage of [1]_ (about 1 Pa at
    2e5 Pa). Hold-ups resolved to a relative tolerance would resolve the
    overpressure only to that tolerance times :math:`p_{feed} / q_n`. The
    states of each node are therefore the partial pressures of H, D, T and
    Z and the overpressure, all over the feed pressure,
    :math:`x_{n,i} = p_{n,i} / p_{feed}` and
    :math:`x_{n,q} = q_n / p_{feed}` [-], in the order
    :math:`(x_{n,H}, x_{n,D}, x_{n,T}, x_{n,q}, x_{n,Z})`. The He hold-up
    follows from the node pressure,

    .. math::

        m_{He} I_{n,He} = \\frac{(p_{feed} + q_n) V_n}{R T}
        - \\sum_{i \\neq He} m_i I_{n,i}

    and the overpressure follows from the balances above,

    .. math::

        \\frac{dq_n}{dt} = \\frac{R T}{V_n} \\sum_i m_i \\frac{dI_{n,i}}{dt}

    He is the balance species because it does not permeate, so that the
    Sieverts flux depends on the states only, and because the exhaust
    carries it as the fusion ash. The subtraction leaves an absolute error
    of the machine precision times the node pressure in the He partial
    pressure. With Z as the balance species, the same error would give an
    absent impurity a nonzero flow. The scaled partial pressures are of
    order one, so that the absolute tolerances of the solver resolve each
    species down to a mole fraction equal to their value. The overpressure
    is scaled with the same pressure, although it is small against it. Its
    rate is :math:`R T / V_n` times a sum of molecular flows of the size of
    the outflow :math:`G_n`, so that the residual of an implicit step of
    length :math:`h` carries a rounding error of about
    :math:`h \\epsilon R T G_n / V_n`, with :math:`\\epsilon` the machine
    precision. In Pa this error exceeds an absolute tolerance of 1e-10 for
    steps longer than about 0.1 s in the first stage of [1]_, and the
    implicit solves near steady state do not converge. Over the feed
    pressure it stays below that tolerance for steps up to about 1e4 s.

    The hydrogen isotopes are present as H2, D2 and T2; HD, HT and DT are
    not modelled. The permeabilities are per mole of molecules. The H2 and
    D2 values of [1]_ (Table II of [1]_, Table 6.3 of [2]_) are the fits of
    [3]_,
    :math:`7.73 \\cdot 10^{-8} \\exp(-6600 / RT)` and
    :math:`3.37 \\cdot 10^{-8} \\exp(-3980 / RT)` mol/(m s Pa^0.5); Table 6.3
    of [2]_ prints 7.63e-8 for H2. The T2 value of
    :math:`6.6 \\cdot 10^{-9}` mol/(m s Pa^0.5) was measured at 673 K [4]_.
    With these values the first stage of [1]_, 40 tubes with the geometry
    and conditions of Table 6.2 of [2]_, removes 53.3 % of the hydrogen in
    plug flow, while [1]_ reports 95.06 % (Table III of [1]_). The cause of
    this gap is open.
    The outputs depend on the state only.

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
        Lumen pressure that the outflow holds [Pa].
    permeate_pressure : float
        Pressure on the shell side [Pa].
    permeability_h : float
        Permeability of the membrane to H2 [mol/m/s/Pa^0.5].
    permeability_d : float
        Permeability of the membrane to D2 [mol/m/s/Pa^0.5].
    permeability_t : float
        Permeability of the membrane to T2 [mol/m/s/Pa^0.5].
    outflow_conductance : float
        Molecules that leave a node per second per pascal of overpressure
        [mol/s/Pa].
    n_cells : int
        Number of nodes along the tubes [-].
    initial_value : array[float]
        Initial amounts of H, D, T, He and Z in the lumen, spread evenly over
        the nodes [mol].

    Inputs
    ------
    n_H
        Protium in the feed [mol/s].
    n_D
        Deuterium in the feed [mol/s].
    n_T
        Tritium in the feed [mol/s].
    n_He
        Helium in the feed [mol/s].
    n_Z
        Impurities in the feed [mol/s].

    Outputs
    -------
    perm_H
        Protium permeated [mol/s].
    perm_D
        Deuterium permeated [mol/s].
    perm_T
        Tritium permeated [mol/s].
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
    efficiency
        Hydrogen removal efficiency, permeate over permeate plus retentate hydrogen
        [-].
    inventory
        Tritium held in the lumen gas [mol].

    References
    ----------
    .. [1] Hörstensmeyer, Y. N., Tosti, S., Santucci, A., and Bruni, G.
           (2020). "Permeator Simulations for the EU-DEMO Fuel Cycle". Fusion
           Science and Technology, 76(3), 232-237.
           :doi:`10.1080/15361055.2019.1705690`
    .. [2] Hörstensmeyer, Y. N. (2022). "Holistic fuel cycle modelling of a
           future fusion reactor". PhD thesis, Karlsruhe Institute of
           Technology. :doi:`10.5445/IR/1000148749`
    .. [3] Ackerman, F. J., and Koskinas, G. J. (1972). "Permeation of
           hydrogen and deuterium through palladium-silver alloys". Journal
           of Chemical and Engineering Data, 17(1), 51-55.
           :doi:`10.1021/je60052a011`
    .. [4] Glugla, M., Cristescu, I. R., Cristescu, I., and Demange, D.
           (2006). "Hydrogen isotope separation by permeation through
           palladium membranes". Journal of Nuclear Materials, 355(1-3),
           47-53. :doi:`10.1016/j.jnucmat.2006.04.003`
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
        outflow_conductance: float,
        n_cells: int,
        initial_value: np.ndarray,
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
        self.outflow_conductance = outflow_conductance
        self.n_cells = n_cells

        # rhs of the node balances, mapped to the states
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            state, feed = x.reshape(self.n_cells, 5), u
            permeation, outflow, _, _ = self._flows(state)
            inflow = np.vstack((feed, outflow[:-1]))
            to_state, _ = self._state_maps()
            return ((inflow - permeation - outflow) @ to_state.T).ravel()

        # jacobian of rhs wrt x, block lower bidiagonal over the nodes
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            state = x.reshape(self.n_cells, 5)
            _, _, d_permeation, d_outflow = self._flows(state)
            to_state, _ = self._state_maps()
            jac = np.zeros((self.n_cells, 5, self.n_cells, 5))
            for n in range(self.n_cells):
                jac[n, :, n, :] = to_state @ (-d_permeation[n] - d_outflow[n])
                if n > 0:
                    jac[n, :, n - 1, :] = to_state @ d_outflow[n - 1]
            return jac.reshape(5 * self.n_cells, 5 * self.n_cells)

        # output function: permeate, retentate, efficiency and inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            state = x.reshape(self.n_cells, 5)
            permeation, outflow, _, _ = self._flows(state)
            permeate = np.sum(permeation[:, :3], axis=0)
            retentate = outflow[-1]
            hydrogen = np.sum(permeate) + np.sum(retentate[:3])
            efficiency = np.sum(permeate) / hydrogen if hydrogen > 0 else 0.0
            inventory = np.sum(self._holdup(state)[:, 2])
            return np.concatenate((permeate, retentate, [efficiency, inventory]))

        # initial hold-ups spread evenly over the nodes, mapped to the states
        to_state, _ = self._state_maps()
        state = np.asarray(initial_value) / n_cells @ to_state.T
        state[BALANCE] -= 1.0

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.tile(state, n_cells),
        )

    @property
    def node_area(self) -> float:
        """Membrane area of one node over all tubes [m2]."""
        return self.n_tubes * np.pi * self.diameter * self.length / self.n_cells

    @property
    def node_volume(self) -> float:
        """Lumen volume of one node over all tubes [m3]."""
        return self.n_tubes * np.pi * self.diameter**2 / 4 * self.length / self.n_cells

    @property
    def _pressure_per_atom(self) -> np.ndarray:
        """Partial pressure of each species per mole of its atoms in one node [Pa/mol]."""
        return MOLECULES_PER_ATOM * GAS_CONSTANT * self.temperature / self.node_volume

    def _state_maps(self) -> tuple[np.ndarray, np.ndarray]:
        """Linear maps between the hold-ups and the states of one node.

        With one added to the overpressure in the state ``x``,
        ``x = to_state @ I`` and ``I = to_holdup @ x``. The hold-up of a
        species other than He depends on its own state only, so that an
        absent species stays exactly zero.
        """
        scaled = self._pressure_per_atom / self.feed_pressure  # [1/mol]
        to_state = np.diag(scaled)
        to_state[BALANCE] = scaled
        to_holdup = np.diag(1 / scaled)
        to_holdup[BALANCE] = -1 / scaled[BALANCE]
        to_holdup[BALANCE, BALANCE] = 1 / scaled[BALANCE]
        return to_state, to_holdup

    def _holdup(self, state: np.ndarray) -> np.ndarray:
        """Hold-ups of the species in each node from the states [mol]."""
        _, to_holdup = self._state_maps()
        shifted = state.copy()
        shifted[:, BALANCE] += 1.0
        return shifted @ to_holdup.T

    def _flows(self, state: np.ndarray) -> tuple[np.ndarray, ...]:
        """Permeation and outflow of each species in each node, in atoms [mol/s].

        Also returns their derivatives with respect to the state of the same
        node, as arrays of shape (n_cells, 5, 5).
        """
        permeability = np.array(
            [self.permeability_h, self.permeability_d, self.permeability_t]
        )
        p_perm = self.permeate_pressure
        _, to_holdup = self._state_maps()
        holdup = self._holdup(state)
        overpressure = state[:, BALANCE]  # over the feed pressure

        # hydrogen partial pressure of the ideal gas in each node
        rt_per_volume = GAS_CONSTANT * self.temperature / self.node_volume
        pressure_per_atom = self._pressure_per_atom
        p_q2 = holdup[:, :3] @ pressure_per_atom[:3]

        # sieverts flux of each isotope, zero for He and Z; the
        # bound by the permeate pressure leaves the flux unchanged and zero below it
        bounded = np.maximum(p_q2, p_perm)
        drive = (np.sqrt(bounded) - np.sqrt(p_perm)) / bounded
        d_drive = np.where(
            p_q2 > p_perm, (np.sqrt(p_perm) - np.sqrt(bounded) / 2) / bounded**2, 0.0
        )
        conductance = self.node_area / self.thickness * permeability * rt_per_volume
        permeation = np.zeros_like(holdup)
        permeation[:, :3] = conductance * holdup[:, :3] * drive[:, None]
        d_permeation = np.zeros((self.n_cells, 5, 5))
        d_permeation[:, :3, :3] = conductance[:, None] * (
            np.eye(3) * drive[:, None, None]
            + (holdup[:, :3] * d_drive[:, None])[:, :, None] * pressure_per_atom[:3]
        )

        # outflow at the node composition, driven by the overpressure
        bounded = np.maximum(overpressure, 0.0)
        rate = self.outflow_conductance * rt_per_volume * bounded / (1 + bounded)
        d_rate = np.where(
            overpressure > 0.0,
            self.outflow_conductance * rt_per_volume / (1 + bounded) ** 2,
            0.0,
        )
        outflow = rate[:, None] * holdup
        d_outflow = rate[:, None, None] * to_holdup
        d_outflow[:, :, BALANCE] += holdup * d_rate[:, None]

        return permeation, outflow, d_permeation @ to_holdup, d_outflow
