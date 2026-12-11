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

from ...constants import BOLTZMANN_EV

# BLOCKS ================================================================================


class PlasmaFacingImplantation(Function):
    """Plasma facing wall at steady state: implanted tritium recycled or permeated.

    Hydrogen from the plasma is implanted at the depth :math:`R` of a wall of
    thickness :math:`x_0`, diffuses, and recombines at the plasma-side surface
    (recycled) or at the coolant-side surface (permeated). The steady
    solution of [1]_ gives the permeated fraction for the second-order
    release of H2 (Eqs. 29 and 31 of [1]_ with :math:`r = 2`, exact for
    :math:`r = 1` and approximate for :math:`r = 2`):

    .. math::

        v^2 = \\alpha \\frac{1 + W}{W + \\alpha (\\gamma^2 + 1)}

    with the transport parameter :math:`W` of [2]_ (Eq. 29a of [1]_), the
    effective depth ratio :math:`\\alpha` and the surface ratio
    :math:`\\gamma`:

    .. math::

        W = \\frac{R}{D_1} \\sqrt{\\phi k_1}, \\qquad
        \\alpha = \\frac{R}{x_0} \\frac{x_0 / \\delta}{e^{x_0 / \\delta} - 1}, \\qquad
        \\gamma = e^{x_0 / x_s} \\sqrt{k_1 / k_2}

    The penetrating hydrogen flux is :math:`\\phi = u / (F_t A)`, with
    :math:`u = \\sum_i u_i` the tritium inflows and :math:`F_t` the tritium
    fraction of the hydrogen. The temperature falls from :math:`T_1` at the
    plasma side to :math:`T_2` at the coolant side; with
    :math:`T_0 = T_1 T_2 / (T_1 - T_2)` the lengths of Eqs. 17, 22 and 23
    of [1]_ give :math:`x_0 / \\delta = (E_D - Q^*) / (k_B T_0)` and
    :math:`x_0 / x_s = -Q^* / (k_B T_0)`. The diffusivity is
    :math:`D_1 = D_0 e^{-E_D / k_B T_1}` and the recombination coefficients
    (Eq. 26 of [1]_, after [3]_) are

    .. math::

        k_i = k_0 \\sqrt{500 / T_i} \\, e^{-E_k / k_B T_i}

    The tritium permeated is :math:`v^2 u` and the tritium recycled
    :math:`(1 - v^2) u`. The inventory is the mobile tritium in the wall,
    :math:`F_t A x_0 \\bar{C}`, with :math:`\\bar{C}` the average over the
    wall of the profile of Eq. 32 of [1]_ and :math:`C_R` from Eq. 33. Eq. 33
    approximates Eq. 13 of [1]_ at :math:`x = R`, which has the factor
    :math:`1 + W \\sqrt{1 - v^2}` in place of :math:`1 + W`; the two differ by
    at most a fraction :math:`W v^2 / (1 + W)`. Trapping
    is not included (see ``PlasmaFacingTrapping``). The model is algebraic: the
    inventory follows the inflow at once, which is an own construction on top
    of the steady solution of [1]_, as is the inventory from the average of
    the profile.

    The formula for :math:`v^2` has three limits, which are the transport
    regimes DD, RD and RR of [2]_: :math:`v^2 \\to \\alpha` for
    :math:`W \\gg 1` (diffusion limited at both surfaces),
    :math:`v^2 \\to \\alpha / W` for
    :math:`\\alpha (1 + \\gamma^2) \\ll W \\ll 1` (recombination limited at
    the front, diffusion limited at the back) and
    :math:`v^2 \\to 1 / (1 + \\gamma^2)` for
    :math:`W \\ll \\alpha (1 + \\gamma^2)` (recombination limited at both).
    For a DEMO first wall, [4]_ uses a mean implantation depth of 3.8 nm
    (100 eV tritium in tungsten) and fluxes of :math:`10^{18}` to
    :math:`10^{20}` m-2 s-1, and
    notes that ion-driven permeation in the diffusion-limited regime does not
    depend on temperature, which is the isothermal limit
    :math:`v^2 \\to R / x_0` here.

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
        of Eq. 26 of [1]_ [m4/mol/s].
    recombination_energy : float
        Activation energy of the recombination coefficient [eV].
    heat_of_transport : float
        Heat of transport of the Soret effect, Q* [eV].

    Inputs
    ------
    inflows
        Tritium implanted into the wall, summed [mol/s].

    Outputs
    -------
    inventory
        Mobile tritium held in the wall [mol].
    permeation
        Tritium permeated to the coolant [mol/s].
    recycled
        Tritium released back to the plasma [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].

    References
    ----------
    .. [1] Doyle, B. L., & Brice, D. K. (1985). "Steady state hydrogen
           transport in solids". Radiation Effects, 89(1-2), 21-48.
           :doi:`10.1080/00337578508220694`
    .. [2] Brice, D. K., & Doyle, B. L. (1984). "Steady state hydrogen
           transport in solids exposed to fusion reactor plasmas". Journal of
           Nuclear Materials, 120(2-3), 230-244.
           :doi:`10.1016/0022-3115(84)90061-8`
    .. [3] Baskes, M. I. (1980). "A calculation of the surface recombination
           rate constant for hydrogen isotopes on metals". Journal of Nuclear
           Materials, 92(2-3), 318-324. :doi:`10.1016/0022-3115(80)90117-8`
    .. [4] Arredondo, R., et al. (2021). "Preliminary estimates of tritium
           permeation and retention in the first wall of DEMO due to ion
           bombardment". Nuclear Materials and Energy, 28, 101039.
           :doi:`10.1016/j.nme.2021.101039`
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

        # algebraic map: inventory, permeation, recycled and loss
        def _fn(*u: float) -> tuple[float, float, float, float]:
            inflows = u
            inflow = np.sum(inflows)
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
            * np.exp(-self.recombination_energy / (BOLTZMANN_EV * temperature))
        )

    def _parameters(self, inflow: float) -> tuple[float, ...]:
        """Flux phi, W, alpha, gamma and the exponents x0/delta, x0/x_s at an inflow."""
        t1, t2 = self.plasma_side_temperature, self.coolant_side_temperature
        phi = inflow / (self.tritium_fraction * self.area)
        k1 = self.recombination_coefficient(t1)
        k2 = self.recombination_coefficient(t2)
        d1 = self.diffusivity_prefactor * np.exp(
            -self.diffusion_energy / (BOLTZMANN_EV * t1)
        )

        # thickness over the lengths delta and x_s, zero without a gradient
        inv_t0 = (t1 - t2) / (BOLTZMANN_EV * t1 * t2)
        x0_delta = (self.diffusion_energy - self.heat_of_transport) * inv_t0
        x0_xs = -self.heat_of_transport * inv_t0

        reduction = x0_delta / np.expm1(x0_delta) if x0_delta != 0 else 1.0
        alpha = self.implantation_depth / self.thickness * reduction
        gamma = np.exp(x0_xs) * np.sqrt(k1 / k2)
        w = self.implantation_depth / d1 * np.sqrt(phi * k1)
        return phi, w, alpha, gamma, x0_delta, x0_xs

    def permeated_fraction(self, inflow: float) -> float:
        """Fraction of the implanted tritium that permeates, Eq. 31 [-]."""
        _, w, alpha, gamma, _, _ = self._parameters(inflow)
        return alpha * (1 + w) / (w + alpha * (gamma**2 + 1))

    def mean_concentration(self, inflow: float) -> float:
        """Hydrogen concentration averaged over the wall, from Eq. 32 [mol/m3]."""
        phi, w, alpha, gamma, q, s = self._parameters(inflow)
        k1 = self.recombination_coefficient(self.plasma_side_temperature)
        v2 = self.permeated_fraction(inflow)
        c_r = np.sqrt(phi / k1 * (1 - v2)) * (1 + w)

        # profile C_R e^(-s x) [1 - F (e^(q x) - 1) / (e^q - 1)] over x in [0, 1]
        f = w / (w + alpha * (1 + gamma**2))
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
