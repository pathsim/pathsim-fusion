#########################################################################################
##
##                          L1 Plasma Facing Implantation Block
##      (tritium/fc_14_plasma_facing_component/l1_plasma_facing_implantation.py)
##
##          Level 1 plasma facing component (FC-14): steady implantation-driven
##             recycling, permeation and inventory (Doyle and Brice 1985).
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import Function

# CONSTANTS =============================================================================

K_BOLTZMANN = 8.617333262e-5  # Boltzmann constant [eV/K]

# BLOCKS ================================================================================


class PlasmaFacingImplantation(Function):
    """Plasma facing wall at steady state: implanted tritium recycled or permeated.

    Hydrogen from the plasma is implanted at the depth :math:`R` of a wall of
    thickness :math:`x_0`, diffuses, and recombines at the plasma-side surface
    (recycled) or at the coolant-side surface (permeated). The steady
    solution of Doyle and Brice, Radiat. Eff. 89, 21 (1985), gives the
    permeated fraction (Eqs. 29 and 31, exact for :math:`r = 1`):

    .. math::

        v^r = \\alpha \\frac{1 + W}{W + \\alpha (\\gamma^r + 1)}

    with the transport parameter :math:`W`, the effective depth ratio
    :math:`\\alpha` and the surface ratio :math:`\\gamma`:

    .. math::

        W = \\frac{\\phi R}{D_1} \\left( \\frac{k_1}{\\phi} \\right)^{1/r}, \\qquad
        \\alpha = \\frac{R}{x_0} \\frac{x_0 / \\delta}{e^{x_0 / \\delta} - 1}, \\qquad
        \\gamma = e^{x_0 / x_s} \\left( \\frac{k_1}{k_2} \\right)^{1/r}

    The penetrating hydrogen flux is :math:`\\phi = u / (F_t A)`, with
    :math:`u = \\sum_i u_i` the tritium inflows and :math:`F_t` the tritium
    fraction of the hydrogen. The temperature falls from :math:`T_1` at the
    plasma side to :math:`T_2` at the coolant side; with
    :math:`T_0 = T_1 T_2 / (T_1 - T_2)` the lengths of Eqs. 17, 22 and 23
    give :math:`x_0 / \\delta = (E_D - Q^*) / (k_B T_0)` and
    :math:`x_0 / x_s = -Q^* / (k_B T_0)`. The diffusivity is
    :math:`D_1 = D_0 e^{-E_D / k_B T_1}` and the recombination coefficients
    (Eq. 26, Baskes) are

    .. math::

        k_i = k_0 \\sqrt{500 / T_i} \\, e^{-E_k / k_B T_i}

    The tritium permeated is :math:`v^r u` and the tritium recycled
    :math:`(1 - v^r) u`. The inventory is the mobile tritium in the wall,
    :math:`F_t A x_0 \\bar{C}`, with :math:`\\bar{C}` the average over the
    wall of the profile of Eq. 32 and :math:`C_R` from Eq. 33. Trapping is not
    included (see ``PlasmaFacingTrapping``). The model is algebraic: the
    inventory follows the inflow at once.

    Parameters
    ----------
    area : float
        Wall area exposed to the plasma [m2].
    thickness : float
        Wall thickness [m].
    implantation_depth : float
        Mean implantation depth R [m].
    tritium_fraction : float
        Tritium fraction of the implanted hydrogen [-].
    plasma_side_temperature : float
        Temperature of the plasma-side surface [K].
    coolant_side_temperature : float
        Temperature of the coolant-side surface [K].
    diffusivity_prefactor : float
        Pre-exponential factor of the diffusivity [m2/s].
    diffusion_energy : float
        Activation energy of the diffusivity [eV].
    recombination_prefactor : float
        Recombination coefficient at 500 K without the activation term, k0
        of Doyle and Brice Eq. 26 [m4/mol/s for r = 2].
    recombination_energy : float
        Activation energy of the recombination coefficient [eV].
    heat_of_transport : float
        Heat of transport of the Soret effect, Q* [eV].
    release_order : int
        Kinetic order of the surface release, 2 for H2 [-].

    Inputs
    ------
    inflows (0, 1, ...) : tritium implanted into the wall, summed [mol/s]

    Outputs
    -------
    inventory (0) : mobile tritium held in the wall [mol]
    permeation (1) : tritium permeated to the coolant [mol/s]
    recycled (2) : tritium released back to the plasma [mol/s]
    loss (3) : tritium lost, zero in this model [mol/s]
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "permeation": 1,
        "recycled": 2,
        "loss": 3,
    }

    def __init__(
        self,
        area: float,
        thickness: float,
        implantation_depth: float,
        tritium_fraction: float,
        plasma_side_temperature: float,
        coolant_side_temperature: float,
        diffusivity_prefactor: float,
        diffusion_energy: float,
        recombination_prefactor: float,
        recombination_energy: float,
        heat_of_transport: float,
        release_order: int,
    ):

        # store parameters
        self.area = area
        self.thickness = thickness
        self.implantation_depth = implantation_depth
        self.tritium_fraction = tritium_fraction
        self.plasma_side_temperature = plasma_side_temperature
        self.coolant_side_temperature = coolant_side_temperature
        self.diffusivity_prefactor = diffusivity_prefactor
        self.diffusion_energy = diffusion_energy
        self.recombination_prefactor = recombination_prefactor
        self.recombination_energy = recombination_energy
        self.heat_of_transport = heat_of_transport
        self.release_order = release_order

        # algebraic map: inventory, permeation, recycled and loss
        def _fn(*u: float) -> tuple[float, float, float, float]:
            inflow = max(float(np.sum(u)), 0.0)
            fraction = self.permeated_fraction(inflow)
            inventory = (
                self.tritium_fraction
                * self.area
                * self.thickness
                * self.mean_concentration(inflow)
            )
            return inventory, fraction * inflow, (1 - fraction) * inflow, 0.0

        super().__init__(func=_fn)

    def recombination_coefficient(self, temperature: float) -> float:
        """Recombination coefficient at a surface temperature, Eq. 26 [m4/mol/s]."""
        return (
            self.recombination_prefactor
            * np.sqrt(500 / temperature)
            * np.exp(-self.recombination_energy / (K_BOLTZMANN * temperature))
        )

    def _parameters(self, inflow: float) -> tuple[float, float, float, float]:
        """Flux phi and the dimensionless W, alpha and gamma at an inflow."""
        r = self.release_order
        t1, t2 = self.plasma_side_temperature, self.coolant_side_temperature
        phi = inflow / (self.tritium_fraction * self.area)
        k1 = self.recombination_coefficient(t1)
        k2 = self.recombination_coefficient(t2)
        d1 = self.diffusivity_prefactor * np.exp(
            -self.diffusion_energy / (K_BOLTZMANN * t1)
        )

        # thickness over the lengths delta and x_s, zero without a gradient
        inv_t0 = (t1 - t2) / (K_BOLTZMANN * t1 * t2)
        x0_delta = (self.diffusion_energy - self.heat_of_transport) * inv_t0
        x0_xs = -self.heat_of_transport * inv_t0

        reduction = x0_delta / np.expm1(x0_delta) if x0_delta != 0 else 1.0
        alpha = self.implantation_depth / self.thickness * reduction
        gamma = np.exp(x0_xs) * (k1 / k2) ** (1 / r)
        w = self.implantation_depth / d1 * phi ** (1 - 1 / r) * k1 ** (1 / r)
        return phi, w, alpha, gamma

    def transport_parameter(self, inflow: float) -> float:
        """Transport parameter W at an inflow, Eq. 29a [-]."""
        return self._parameters(inflow)[1]

    def permeated_fraction(self, inflow: float) -> float:
        """Fraction of the implanted tritium that permeates, Eq. 31 [-]."""
        _, w, alpha, gamma = self._parameters(inflow)
        r = self.release_order
        return alpha * (1 + w) / (w + alpha * (gamma**r + 1))

    def mean_concentration(self, inflow: float) -> float:
        """Hydrogen concentration averaged over the wall, from Eq. 32 [mol/m3]."""
        phi, w, alpha, gamma = self._parameters(inflow)
        r = self.release_order
        k1 = self.recombination_coefficient(self.plasma_side_temperature)
        vr = alpha * (1 + w) / (w + alpha * (gamma**r + 1))
        c_r = (phi / k1) ** (1 / r) * (1 - vr) ** (1 / r) * (1 + w)

        # profile C_R e^(-s x) [1 - F (e^(q x) - 1) / (e^q - 1)] over x in [0, 1]
        t1, t2 = self.plasma_side_temperature, self.coolant_side_temperature
        inv_t0 = (t1 - t2) / (K_BOLTZMANN * t1 * t2)
        q = (self.diffusion_energy - self.heat_of_transport) * inv_t0
        s = -self.heat_of_transport * inv_t0
        f = w / (w + alpha * (1 + gamma**r))
        mean_exp = _mean_exp(-s)
        if q != 0:
            shape = mean_exp - f * (_mean_exp(q - s) - mean_exp) / np.expm1(q)
        else:
            shape = mean_exp - f * _mean_exp_derivative(-s)
        return c_r * shape


def _mean_exp(z: float) -> float:
    """Mean of exp(z x) over x in [0, 1], (e^z - 1) / z."""
    return np.expm1(z) / z if z != 0 else 1.0


def _mean_exp_derivative(z: float) -> float:
    """Derivative of ``_mean_exp`` with respect to z, the mean of x exp(z x)."""
    if abs(z) < 1e-6:
        return 0.5 + z / 3
    return (z * np.exp(z) - np.expm1(z)) / z**2
