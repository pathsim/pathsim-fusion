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

from ...constants import AVOGADRO, TRITIUM_DECAY_CONSTANT

# BLOCKS ================================================================================


class StackPlumeDose(Function):
    """Dose rate downwind of the stack from a sector-averaged Gaussian plume.

    The release of each chemical form is turned into an activity rate
    :math:`Q = a_T u` with the specific activity of tritium
    :math:`a_T = \\lambda_T N_A`, then into an air concentration at the
    distance :math:`x` downwind with Eqs. 2 and 3 of Sec. 3.4 of [1]_:

    .. math::

        C_A = \\frac{P_p F Q}{u_a}, \\qquad
        F = \\frac{12}{\\sqrt{2 \\pi^3}} \\frac{1}{x \\sigma_z}
        \\exp\\left( -\\frac{H^2}{2 \\sigma_z^2} \\right), \\qquad
        \\sigma_z = E x^G

    which is the Gaussian plume averaged over a 30 degree sector (12
    sectors). [1]_ gives :math:`E = 0.215`, :math:`G = 0.885` for release
    heights of 46 to 80 m and :math:`E = 0.265`, :math:`G = 0.818` above
    80 m (Table I); for lower releases it uses a :math:`\\sigma_z` that is not
    a power law. The inhalation dose rate of each form is that of Eq. 44 of
    [1]_,

    .. math::

        \\dot{D} = B e C_A

    with the breathing rate :math:`B` and the dose coefficient :math:`e` of
    the form, 1.8e-11 Sv/Bq for HTO and 1.8e-15 Sv/Bq for HT for adults
    ([2]_, Table H.1 of [3]_). :math:`\\dot{D}` is the committed effective
    dose per time of exposure. Skin absorption of HTO and ingestion are not
    included. The model is steady, so each output follows the release with
    no delay, and it applies the annual average dispersion of [1]_ to the
    instantaneous release. Building wake is not modelled, which requires a
    release height above 2.5 times the building height (Sec. 3.4 of [1]_).
    The constant :math:`F` near the source that [1]_ assumes for screening
    is not applied.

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
        Coefficient E of the vertical dispersion :math:`\\sigma_z = E x^G`
        [m^(1-G)].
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
    release_ht
        Tritium released as HT [mol/s].
    release_hto
        Tritium released as HTO [mol/s].

    Outputs
    -------
    dose_rate_ht
        Dose rate at the receptor from the HT [Sv/s].
    dose_rate_hto
        Dose rate at the receptor from the HTO [Sv/s].
    air_concentration
        Tritium activity in the air at the receptor [Bq/m3].

    References
    ----------
    .. [1] International Atomic Energy Agency (2001). "Generic Models for Use
           in Assessing the Impact of Discharges of Radioactive Substances to
           the Environment". Safety Reports Series No. 19, IAEA, Vienna.
           https://www-pub.iaea.org/MTCD/publications/PDF/Pub1103_scr.pdf
    .. [2] ICRP (1996). "Age-dependent dose to members of the public from
           intake of radionuclides: Part 5 compilation of ingestion and
           inhalation dose coefficients". ICRP Publication 72, Annals of the
           ICRP, 26(1), 1-91. :doi:`10.1016/S0146-6453(00)89192-7`
    .. [3] Eckerman, K., Harrison, J., Menzel, H.-G., and Clement, C. H.
           (2012). "ICRP Publication 119: Compendium of Dose Coefficients
           based on ICRP Publication 60". Annals of the ICRP, 41, 1-130.
           :doi:`10.1016/j.icrp.2012.06.038`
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
            factor = TRITIUM_DECAY_CONSTANT * AVOGADRO * self.dilution_factor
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
