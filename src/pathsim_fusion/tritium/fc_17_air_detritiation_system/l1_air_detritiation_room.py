#########################################################################################
##
##                             L1 Air Detritiation Room Block
##          (tritium/fc_17_air_detritiation_system/l1_air_detritiation_room.py)
##
##        Level 1 air detritiation (FC-17): a room with HT to HTO conversion,
##              wall soaking and a once-through clean-up to the stack.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

# BLOCKS ================================================================================


class AirDetritiationRoom(DynamicalSystem):
    """Room air with HT to HTO conversion, wall soaking and a detritiation clean-up.

    Tritium released into a room as HT and HTO is held in the air (volume
    :math:`V`) and soaks into the painted walls. HT turns into HTO by
    radiolysis, at a rate of second order in the air concentrations, as in
    the test cell model of Holland and Jalbert (1986) in TMAP7 [1]_ and in
    TMAP8 validation case val-2c ([2]_, [3]_):

    .. math::

        r = K_0 V c_{HT} (c_{HT} + c_{HTO})

    T2 is folded into HT: with :math:`c_{HT}` the elemental tritium
    :math:`2 c_{T_2} + c_{HT}` of [3]_, the sum of its two reaction rates
    is exactly :math:`r`. The paint is one lumped node per form with a
    linear driving force towards equilibrium with the air,
    :math:`k_i = 3 D_i / l^2`, which is exact for a parabolic profile in a
    layer of thickness :math:`l` with no flux at its back face:

    .. math::

        j_i = k_i (K_i A l \\, c_i - W_i)

    The clean-up unit draws the flow :math:`Q` (an input, so it can be
    switched on and off) and recovers the fraction :math:`\\eta`; the rest is
    exhausted to the stack. A leak :math:`Q_{leak}` and decay are losses.
    With :math:`c_i = N_i / V`, the states are the air contents
    :math:`N_{HT}, N_{HTO}` and the wall contents
    :math:`W_{HT}, W_{HTO}` [mol]:

    .. math::

        \\frac{dN_{HT}}{dt} = S_{HT} - r - (Q + Q_{leak}) c_{HT}
        - j_{HT} - \\lambda N_{HT}

    .. math::

        \\frac{dN_{HTO}}{dt} = S_{HTO} + r - (Q + Q_{leak}) c_{HTO}
        - j_{HTO} - \\lambda N_{HTO}

    .. math::

        \\frac{dW_i}{dt} = j_i - \\lambda W_i

    Amounts count tritium atoms, one per HT or HTO molecule. A rate constant
    :math:`K_0'` per molecule converts as :math:`K_0 = K_0' N_A`, and one in
    m3/Ci/s as :math:`K_0 = K_0' a_T`, with the specific activity of tritium
    :math:`a_T \\approx 2.9 \\times 10^4` Ci/mol. TMAP8 val-2c calibrates
    :math:`K_0' = 2.833 \\times 10^{-29}` m3/s per molecule (the value
    2.833e-11 of its input is in um3), which gives
    :math:`K_0 \\approx 1.7 \\times 10^{-5}` m3/mol/s.

    The single wall node per form, the clean-up unit with its recovery
    fraction, the leak and the decay are own construction. In val-2c the
    only flow is a once-through purge, a clean-up flow with
    :math:`\\eta = 0`. The clean-up of a room with tritium soaking into
    its walls was measured in [4]_, which fits a different wall model to
    it: Freundlich adsorption of water vapour on stainless steel with
    exponent 0.53 and first-order desorption (Eq. 2 of [4]_,
    :math:`k_a = 2.26 \\times 10^{-9}` m/s,
    :math:`k_d = 2.68 \\times 10^{-5}` 1/s), in which added H2O dilutes and
    strips the adsorbed HTO. The linear paint node here does not represent
    this dependence on humidity; the ventilation balance is Eq. 1 of [4]_.

    Parameters
    ----------
    volume : float
        Air volume of the room [m3].
    leak_rate : float
        Uncontrolled leak flow out of the room [m3/s].
    cleanup_efficiency : float
        Fraction of the tritium drawn by the clean-up unit that it
        recovers [-].
    conversion_rate_constant : float
        Rate constant of the HT to HTO conversion, :math:`K_0` [m3/mol/s].
    wall_area : float
        Painted wall area exposed to the air [m2].
    wall_thickness : float
        Paint thickness [m].
    diffusivity_ht : float
        Diffusivity of HT in the paint [m2/s].
    diffusivity_hto : float
        Diffusivity of HTO in the paint [m2/s].
    partition_ht : float
        Equilibrium ratio of HT concentration in the paint to that in the
        air [-]. A solubility :math:`S` in mol/m3/Pa gives :math:`S R T`,
        and a TMAP8 solubility :math:`K_S` in molecules/m3/Pa gives
        :math:`K_S k_B T`.
    partition_hto : float
        Equilibrium ratio of HTO concentration in the paint to that in the
        air [-].
    decay_constant : float
        Radioactive decay constant [1/s].
    initial_ht : float
        Initial HT in the air, e.g. a release puff [mol].
    initial_hto : float
        Initial HTO in the air [mol].

    Inputs
    ------
    source_ht
        HT released into the room [mol/s].
    source_hto
        HTO released into the room [mol/s].
    cleanup_flow
        Air flow drawn by the clean-up unit [m3/s].

    Outputs
    -------
    inventory
        Tritium in the air and the walls [mol].
    outflow
        Tritium recovered by the clean-up unit [mol/s].
    release_ht
        HT exhausted to the stack [mol/s].
    release_hto
        HTO exhausted to the stack [mol/s].
    loss
        Leak plus decay [mol/s].
    concentration_hto
        HTO concentration in the air [mol/m3].

    References
    ----------
    .. [1] Ambrosek, J., and Longhurst, G. R. (2008). "Verification and
           Validation of TMAP7". Report INEEL/EXT-04-01657 Rev. 2, Idaho
           National Engineering and Environmental Laboratory, Sec. 3.3.
           https://www.osti.gov/biblio/952009
    .. [2] Simon, P.-C. A., et al. (2025). "MOOSE-based Tritium Migration
           Analysis Program, Version 8 (TMAP8) for advanced open-source
           tritium transport and fuel cycle modeling". Fusion Engineering and
           Design, 214, 114874. :doi:`10.1016/j.fusengdes.2025.114874`
    .. [3] TMAP8 validation case val-2c, "Test Cell Release Experiment".
           https://github.com/idaholab/TMAP8/blob/main/doc/content/verification_and_validation/val-2c.md
    .. [4] Kobayashi, K., Hayashi, T., Iwai, Y., Asanuma, N., and Nishi, M.
           (2002). "Tritium Behavior Study for Detritiation of Atmosphere in
           a Room". Fusion Science and Technology, 41(3P2), 673-677.
           :doi:`10.13182/fst02-a22672`
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "source_ht": 0,
        "source_hto": 1,
        "cleanup_flow": 2,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "outflow": 1,
        "release_ht": 2,
        "release_hto": 3,
        "loss": 4,
        "concentration_hto": 5,
    }

    def __init__(
        self,
        volume: float,
        leak_rate: float,
        cleanup_efficiency: float,
        conversion_rate_constant: float,
        wall_area: float,
        wall_thickness: float,
        diffusivity_ht: float,
        diffusivity_hto: float,
        partition_ht: float,
        partition_hto: float,
        decay_constant: float,
        initial_ht: float,
        initial_hto: float,
    ):

        # store parameters
        self.volume = volume
        self.leak_rate = leak_rate
        self.cleanup_efficiency = cleanup_efficiency
        self.conversion_rate_constant = conversion_rate_constant
        self.wall_area = wall_area
        self.wall_thickness = wall_thickness
        self.diffusivity_ht = diffusivity_ht
        self.diffusivity_hto = diffusivity_hto
        self.partition_ht = partition_ht
        self.partition_hto = partition_hto
        self.decay_constant = decay_constant

        # rhs of the air and wall balances
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n_ht, n_hto, w_ht, w_hto = x
            source_ht, source_hto, cleanup_flow = u
            k_ht, k_hto = self.wall_rates
            e_ht, e_hto = self.air_wall_rates
            r = self.conversion_rate_constant / self.volume * n_ht * (n_ht + n_hto)
            j_ht = e_ht * n_ht - k_ht * w_ht
            j_hto = e_hto * n_hto - k_hto * w_hto
            exchange = (cleanup_flow + self.leak_rate) / self.volume
            lam = self.decay_constant
            return np.array(
                [
                    source_ht - r - exchange * n_ht - j_ht - lam * n_ht,
                    source_hto + r - exchange * n_hto - j_hto - lam * n_hto,
                    j_ht - lam * w_ht,
                    j_hto - lam * w_hto,
                ]
            )

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n_ht, n_hto, _, _ = x
            _, _, cleanup_flow = u
            a = self.conversion_rate_constant / self.volume
            dr_ht = a * (2 * n_ht + n_hto)
            dr_hto = a * n_ht
            k_ht, k_hto = self.wall_rates
            e_ht, e_hto = self.air_wall_rates
            exchange = (cleanup_flow + self.leak_rate) / self.volume
            lam = self.decay_constant
            return np.array(
                [
                    [-dr_ht - exchange - e_ht - lam, -dr_hto, k_ht, 0.0],
                    [dr_ht, dr_hto - exchange - e_hto - lam, 0.0, k_hto],
                    [e_ht, 0.0, -k_ht - lam, 0.0],
                    [0.0, e_hto, 0.0, -k_hto - lam],
                ]
            )

        # output function: inventory, outflow, releases, loss, concentration
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            n_ht, n_hto, w_ht, w_hto = x
            _, _, cleanup_flow = u
            drawn = cleanup_flow / self.volume
            eta = self.cleanup_efficiency
            inventory = n_ht + n_hto + w_ht + w_hto
            outflow = eta * drawn * (n_ht + n_hto)
            release_ht = (1 - eta) * drawn * n_ht
            release_hto = (1 - eta) * drawn * n_hto
            loss = (
                self.leak_rate / self.volume * (n_ht + n_hto)
                + self.decay_constant * inventory
            )
            return np.array(
                [
                    inventory,
                    outflow,
                    release_ht,
                    release_hto,
                    loss,
                    n_hto / self.volume,
                ]
            )

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_ht, initial_hto, 0.0, 0.0]),
        )

    @property
    def wall_rates(self) -> np.ndarray:
        """Linear driving force rates of the HT and HTO wall nodes [1/s]."""
        diffusivity = np.array([self.diffusivity_ht, self.diffusivity_hto])
        return 3 * diffusivity / self.wall_thickness**2

    @property
    def air_wall_rates(self) -> np.ndarray:
        """Rates at which the walls take HT and HTO out of clean air [1/s]."""
        partition = np.array([self.partition_ht, self.partition_hto])
        wall_volume = self.wall_area * self.wall_thickness
        return self.wall_rates * partition * wall_volume / self.volume

    def __len__(self) -> int:
        """Passthrough from the clean-up flow to the outputs [-].

        The outputs are bilinear in the clean-up flow and the air contents.
        The core check evaluates the input Jacobian at the initial state,
        which is zero for a clean room, so the passthrough is declared here.
        """
        return 1
