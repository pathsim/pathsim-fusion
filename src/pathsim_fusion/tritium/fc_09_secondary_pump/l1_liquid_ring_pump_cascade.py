#########################################################################################
##
##                          L1 Liquid Ring Pump Cascade Block
##           (tritium/fc_09_secondary_pump/l1_liquid_ring_pump_cascade.py)
##
##      Level 1 secondary pump (FC-9): the ring line and the transfer line of a
##           liquid ring pump train, per species on plain scalar ports.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import GAS_CONSTANT, MOLECULES_PER_ATOM, SPECIES

# BLOCKS ================================================================================


class LiquidRingPumpCascade(DynamicalSystem):
    """Liquid ring pump cascade: gas held in the ring line and transfer line.

    The diffusion pumps deliver the exhaust into the ring line, of volume
    :math:`V_r`. The first liquid ring pump stages (1 to 3) pump it into the
    transfer line, of volume :math:`V_t`, at the speed :math:`S_r`, and the
    last stages (4 to 6) pump the transfer line out at the speed :math:`S_t`
    (Schwenzer 2024, Sec. 5.2.3 and Table A.1). The pumps hold no gas
    themselves. The states are the amounts :math:`N_{r,i}` and
    :math:`N_{t,i}` of each species :math:`i` in the two lines [mol of
    atoms]. A volumetric pump moves each species in proportion to its
    concentration:

    .. math::

        \\frac{dN_{r,i}}{dt} = \\dot{n}_{i,in} - \\frac{S_r}{V_r} N_{r,i}
        \\left( 1 - \\frac{p_{min}}{p_r} \\right)^+

    .. math::

        \\frac{dN_{t,i}}{dt} = \\frac{S_r}{V_r} N_{r,i}
        \\left( 1 - \\frac{p_{min}}{p_r} \\right)^+ - \\frac{S_t}{V_t} N_{t,i}

    with the ideal-gas pressures, counting hydrogen isotopes as diatomic
    molecules and helium and impurities as monatomic:

    .. math::

        p_r = \\frac{R T}{V_r} \\sum_i m_i N_{r,i}, \\qquad
        p_t = \\frac{R T}{V_t} \\sum_i m_i N_{t,i}

    where :math:`m = (1/2, 1/2, 1/2, 1, 1)` for H, D, T, He and Z. During
    the dwell the bypass recirculates gas around the first stages so that the
    ring line does not drop below :math:`p_{min}` (100 Pa in the thesis).
    Here this is a throttle on the net flow of the first stages, which is
    zero at :math:`p_{min}`, so the ring pressure relaxes towards
    :math:`p_{min}` instead of being clamped to it (own construction). Set
    :math:`p_{min} = 0` for plain linear pumps.

    Parameters
    ----------
    ring_volume : float
        Volume of the ring line [m3].
    transfer_volume : float
        Volume of the transfer line [m3].
    ring_pumping_speed : float
        Pumping speed of the first stages, from the ring line into the
        transfer line [m3/s].
    transfer_pumping_speed : float
        Pumping speed of the last stages, out of the transfer line [m3/s].
    temperature : float
        Gas temperature in both lines [K].
    minimum_ring_pressure : float
        Ring line pressure held by the bypass [Pa]. Zero for no bypass.
    initial_value : list[float]
        Initial amounts of H, D, T, He and Z in the ring line, then in the
        transfer line, ten values [mol].

    Inputs
    ------
    n_H_in
        Protium entering the ring line [mol/s].
    n_D_in
        Deuterium entering the ring line [mol/s].
    n_T_in
        Tritium entering the ring line [mol/s].
    n_He_in
        Helium entering the ring line [mol/s].
    n_Z_in
        Impurities entering the ring line [mol/s].

    Outputs
    -------
    n_H_out
        Protium leaving the transfer line [mol/s].
    n_D_out
        Deuterium leaving the transfer line [mol/s].
    n_T_out
        Tritium leaving the transfer line [mol/s].
    n_He_out
        Helium leaving the transfer line [mol/s].
    n_Z_out
        Impurities leaving the transfer line [mol/s].
    p_ring
        Ring line pressure [Pa].
    p_transfer
        Transfer line pressure [Pa].
    inventory
        Tritium held in both lines [mol].
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "n_H_in": 0,
        "n_D_in": 1,
        "n_T_in": 2,
        "n_He_in": 3,
        "n_Z_in": 4,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "n_H_out": 0,
        "n_D_out": 1,
        "n_T_out": 2,
        "n_He_out": 3,
        "n_Z_out": 4,
        "p_ring": 5,
        "p_transfer": 6,
        "inventory": 7,
    }

    def __init__(
        self,
        ring_volume: float,
        transfer_volume: float,
        ring_pumping_speed: float,
        transfer_pumping_speed: float,
        temperature: float,
        minimum_ring_pressure: float,
        initial_value: list[float],
    ):

        # store parameters
        self.ring_volume = ring_volume
        self.transfer_volume = transfer_volume
        self.ring_pumping_speed = ring_pumping_speed
        self.transfer_pumping_speed = transfer_pumping_speed
        self.temperature = temperature
        self.minimum_ring_pressure = minimum_ring_pressure

        n = len(SPECIES)

        # rhs of the species balances in both lines
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            ring, transfer = np.split(x, 2)
            inflows = u
            pumped = self._ring_flow(ring)
            delivered = self.transfer_pumping_speed / self.transfer_volume * transfer
            return np.concatenate((inflows - pumped, pumped - delivered))

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            ring, _ = np.split(x, 2)
            d_pumped = self._ring_flow_jacobian(ring)
            rate_t = self.transfer_pumping_speed / self.transfer_volume
            jac = np.zeros((2 * n, 2 * n))
            jac[:n, :n] = -d_pumped
            jac[n:, :n] = d_pumped
            jac[n:, n:] = -rate_t * np.eye(n)
            return jac

        # output function: delivered flows, pressures and tritium inventory
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            ring, transfer = np.split(x, 2)
            _, _, ring_T, _, _ = ring
            _, _, transfer_T, _, _ = transfer
            delivered = self.transfer_pumping_speed / self.transfer_volume * transfer
            p_ring = self._pressure(ring, self.ring_volume)
            p_transfer = self._pressure(transfer, self.transfer_volume)
            inventory = ring_T + transfer_T
            return np.concatenate((delivered, [p_ring, p_transfer, inventory]))

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.asarray(initial_value, dtype=float),
        )

    def _pressure(self, amounts: np.ndarray, volume: float) -> float:
        """Ideal-gas pressure of the species ``amounts`` in ``volume`` [Pa]."""
        molecules = np.dot(MOLECULES_PER_ATOM, amounts)
        return float(molecules * GAS_CONSTANT * self.temperature / volume)

    def _ring_flow(self, ring: np.ndarray) -> np.ndarray:
        """Net flow of each species through the first stages [mol/s]."""
        p_ring = self._pressure(ring, self.ring_volume)
        if p_ring <= self.minimum_ring_pressure:
            return np.zeros_like(ring)
        throttle = 1 - self.minimum_ring_pressure / p_ring
        return self.ring_pumping_speed / self.ring_volume * ring * throttle

    def _ring_flow_jacobian(self, ring: np.ndarray) -> np.ndarray:
        """Derivative of the first-stage flows with respect to ``ring`` [1/s]."""
        n = len(ring)
        p_ring = self._pressure(ring, self.ring_volume)
        if p_ring <= self.minimum_ring_pressure:
            return np.zeros((n, n))
        rate = self.ring_pumping_speed / self.ring_volume
        p_min = self.minimum_ring_pressure
        dp = GAS_CONSTANT * self.temperature / self.ring_volume * MOLECULES_PER_ATOM
        return rate * (
            (1 - p_min / p_ring) * np.eye(n) + p_min / p_ring**2 * np.outer(ring, dp)
        )
