#########################################################################################
##
##                               L1 Vacuum Sieve Tray Block
##           (tritium/fc_11_tritium_extraction_system/l1_vacuum_sieve_tray.py)
##
##        Level 1 tritium extraction technology (FC-11), with the ports of the L0
##           TritiumExtractionSystem so that it can replace it in a fuel cycle.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import DynamicalSystem

from ...constants import GRAVITY

# BLOCKS ================================================================================


class VacuumSieveTray(DynamicalSystem):
    """Vacuum sieve tray: breeder droplets that release tritium while they fall.

    The liquid leaves a nozzle plate as droplets that fall through vacuum.
    Tritium diffuses out of each droplet, a rigid sphere, during its time of
    flight :math:`t_f` (Eq. 1.1 of [1]_ with the radius :math:`d / 2`; see
    also [3]_):

    .. math::

        \\eta = 1 - \\frac{6}{\\pi^2} \\sum_{n=1}^{\\infty} \\frac{1}{n^2}
        \\exp\\left( -\\frac{4 D n^2 \\pi^2 t_f}{d^2} \\right)

    The efficiency does not depend on the concentration. The state is the
    tritium in flight, :math:`I`, which leaves after the time of flight:

    .. math::

        \\frac{dI}{dt} = \\sum_i u_i - \\frac{I}{t_f}

    with :math:`t_f` from :math:`h = v_0 t_f + g t_f^2 / 2`, a fall without
    drag. The extracted tritium is :math:`\\eta I / t_f` and the residual
    :math:`(1 - \\eta) I / t_f`. The inventory balance and the fall time are
    own construction. The droplet diameter is about 1.89 times the nozzle
    diameter (Eq. 1.9 of [1]_). Falling Pb-17Li droplets release deuterium
    faster than molecular diffusion predicts; [2]_ fits the effective
    coefficient 3.4e-7 m2/s for ``diffusivity`` between 648 and 723 K.

    Parameters
    ----------
    droplet_diameter : float
        Droplet diameter [m].
    fall_height : float
        Height of the fall [m].
    nozzle_velocity : float
        Liquid velocity at the nozzle [m/s].
    diffusivity : float
        Tritium diffusivity in the liquid [m2/s].
    n_terms : int
        Number of terms of the series [-].
    initial_value : float
        Initial inventory [mol].

    Inputs
    ------
    inflows
        Tritium entering with the breeder, summed [mol/s].

    Outputs
    -------
    inventory
        Tritium in the falling droplets [mol].
    extracted
        Tritium released into vacuum [mol/s].
    residual
        Tritium that leaves with the breeder [mol/s].
    loss
        Tritium lost, zero in this model [mol/s].

    References
    ----------
    .. [1] Okino, F., Noborio, K., Yamamoto, Y., and Konishi, S. (2012).
           "Vacuum sieve tray for tritium extraction from liquid Pb-17Li".
           Fusion Engineering and Design, 87(7-8), 1014-1018.
           :doi:`10.1016/j.fusengdes.2012.02.071`
    .. [2] Okino, F., Noborio, K., Kasada, R., and Konishi, S. (2013).
           "Enhanced Mass Transfer of Deuterium Extracted from Falling Liquid
           Pb-17Li Droplets". Fusion Science and Technology, 64(3), 543-548.
           :doi:`10.13182/FST12-546`
    .. [3] Mertens, M. A. J., Demange, D., and Frances, L. (2016). "Model and
           simulation of a vacuum sieve tray for T extraction from liquid PbLi
           breeding blankets". Fusion Engineering and Design, 112, 541-547.
           :doi:`10.1016/j.fusengdes.2016.05.038`
    """

    input_port_labels = None

    output_port_labels: ClassVar[dict[str, int]] = {
        "inventory": 0,
        "extracted": 1,
        "residual": 2,
        "loss": 3,
    }

    def __init__(
        self,
        droplet_diameter: float,
        fall_height: float,
        nozzle_velocity: float,
        diffusivity: float,
        n_terms: int,
        initial_value: float,
    ):

        # store parameters
        self.droplet_diameter = droplet_diameter
        self.fall_height = fall_height
        self.nozzle_velocity = nozzle_velocity
        self.diffusivity = diffusivity
        self.n_terms = n_terms

        # rhs of the inventory ode
        def _fn_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,), inflows = x, u
            return np.array([np.sum(inflows) - inventory / self.fall_time])

        # jacobian of rhs wrt x
        def _jc_d(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            return np.array([[-1 / self.fall_time]])

        # output function: inventory, extracted, residual and loss
        def _fn_a(x: np.ndarray, u: np.ndarray, t: float) -> np.ndarray:
            (inventory,) = x
            outflow = inventory / self.fall_time
            eta = self.efficiency
            return np.array([inventory, eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=_fn_d,
            jac_dyn=_jc_d,
            func_alg=_fn_a,
            initial_value=np.array([initial_value]),
        )

    @property
    def fall_time(self) -> float:
        """Time of flight of a droplet [s]."""
        v0 = self.nozzle_velocity
        return (-v0 + np.sqrt(v0**2 + 2 * GRAVITY * self.fall_height)) / GRAVITY

    @property
    def efficiency(self) -> float:
        """Fraction of the tritium released during the fall [-]."""
        n = np.arange(1, self.n_terms + 1)
        exponent = (
            -4 * self.diffusivity * n**2 * np.pi**2 * self.fall_time
        ) / self.droplet_diameter**2
        return 1 - 6 / np.pi**2 * np.sum(np.exp(exponent) / n**2)
