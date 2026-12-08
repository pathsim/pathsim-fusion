#########################################################################################
##
##                              L1 Stack Plume Dose Block
##                    (tritium/fc_18_stack/l1_stack_plume_dose.py)
##
##       Level 1 stack (FC-18): dose rate downwind of the stack from a Gaussian
##                  plume, for the HT and HTO released by the plant.
##
#########################################################################################

# IMPORTS ===============================================================================

from typing import ClassVar

import numpy as np
from pathsim.blocks import Function

# CONSTANTS =============================================================================

AVOGADRO = 6.02214076e23  # avogadro constant [1/mol]
HALF_LIFE_T = 12.32 * 365.25 * 86400  # half-life of tritium [s]
SPECIFIC_ACTIVITY_T = np.log(2) / HALF_LIFE_T * AVOGADRO  # activity of tritium [Bq/mol]

# BLOCKS ================================================================================


class StackPlumeDose(Function):
    """Dose rate downwind of the stack from a sector-averaged Gaussian plume.

    The release of each chemical form is turned into an activity rate
    :math:`Q = a_T u` with the specific activity of tritium :math:`a_T`, then
    into an air concentration at the distance :math:`x` downwind, as in IAEA
    Safety Reports Series No. 19 (2001):

    .. math::

        C_A = \\frac{P_p F Q}{u_a}, \\qquad
        F = \\frac{12}{\\sqrt{2 \\pi^3}} \\frac{1}{x \\sigma_z}
        \\exp\\left( -\\frac{H^2}{2 \\sigma_z^2} \\right), \\qquad
        \\sigma_z = E x^G

    which is the Gaussian plume averaged over a 30° sector (12 sectors). The
    inhalation dose rate of each form is

    .. math::

        \\dot{D} = B e C_A

    with the breathing rate :math:`B` and the dose coefficient :math:`e` of the
    form (for example 1.8e-11 Sv/Bq for HTO and 1.8e-15 Sv/Bq for HT). The
    model is steady: each output follows the release with no delay. Building
    wake is not modelled, so the receptor must be well away from buildings.

    Parameters
    ----------
    stack_height : float
        Effective release height [m].
    distance : float
        Distance from the stack to the receptor [m].
    wind_speed : float
        Mean wind speed at the release height [m/s].
    wind_fraction : float
        Fraction of the time the wind blows towards the receptor's sector [-].
    sigma_coefficient : float
        Coefficient E of the vertical dispersion :math:`\\sigma_z = E x^G` [-].
    sigma_exponent : float
        Exponent G of the vertical dispersion [-].
    breathing_rate : float
        Breathing rate of the receptor [m3/s].
    dose_coefficient_ht : float
        Dose per activity inhaled as HT [Sv/Bq].
    dose_coefficient_hto : float
        Dose per activity inhaled as HTO [Sv/Bq].

    Inputs
    ------
    release_ht (0) : tritium released as HT [mol/s]
    release_hto (1) : tritium released as HTO [mol/s]

    Outputs
    -------
    dose_rate_ht (0) : dose rate at the receptor from the HT [Sv/s]
    dose_rate_hto (1) : dose rate at the receptor from the HTO [Sv/s]
    air_concentration (2) : tritium activity in the air at the receptor [Bq/m3]
    """

    input_port_labels: ClassVar[dict[str, int]] = {
        "release_ht": 0,
        "release_hto": 1,
    }

    output_port_labels: ClassVar[dict[str, int]] = {
        "dose_rate_ht": 0,
        "dose_rate_hto": 1,
        "air_concentration": 2,
    }

    def __init__(
        self,
        stack_height: float,
        distance: float,
        wind_speed: float,
        wind_fraction: float,
        sigma_coefficient: float,
        sigma_exponent: float,
        breathing_rate: float,
        dose_coefficient_ht: float,
        dose_coefficient_hto: float,
    ):

        # store parameters
        self.stack_height = stack_height
        self.distance = distance
        self.wind_speed = wind_speed
        self.wind_fraction = wind_fraction
        self.sigma_coefficient = sigma_coefficient
        self.sigma_exponent = sigma_exponent
        self.breathing_rate = breathing_rate
        self.dose_coefficient_ht = dose_coefficient_ht
        self.dose_coefficient_hto = dose_coefficient_hto

        # dose rates and air concentration from the two releases
        def _fn(release_ht: float, release_hto: float) -> tuple[float, float, float]:
            factor = SPECIFIC_ACTIVITY_T * self.dilution_factor
            c_ht = factor * release_ht
            c_hto = factor * release_hto
            return (
                self.breathing_rate * self.dose_coefficient_ht * c_ht,
                self.breathing_rate * self.dose_coefficient_hto * c_hto,
                c_ht + c_hto,
            )

        super().__init__(func=_fn)

    @property
    def dilution_factor(self) -> float:
        """Air concentration per activity released, :math:`P_p F / u_a` [s/m3]."""
        x = self.distance
        sigma_z = self.sigma_coefficient * x**self.sigma_exponent
        f = (
            12
            / np.sqrt(2 * np.pi**3)
            / (x * sigma_z)
            * np.exp(-(self.stack_height**2) / (2 * sigma_z**2))
        )
        return self.wind_fraction * f / self.wind_speed
