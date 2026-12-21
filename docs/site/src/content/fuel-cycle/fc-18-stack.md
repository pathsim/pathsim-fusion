---
id: FC-18
title: "Stack"
aka: "environmental release accounting"
order: 180
status: notes
caption: "The stack monitors how much tritium leaves the plant in exhaust gases."
summary: "The stack is the monitored point where the plant's remaining gaseous tritium leaves to the atmosphere. In fuel cycle models it is the only path by which tritium reaches the environment."
receives: "Cleaned exhausts of the detritiation systems, vented hydrogen and ventilation air"
sends: "A release rate and a cumulative release to the environment, split into HT and HTO"
technologies:
  - key: A
    name: "Species-resolved release integrator with unit-dose factors"
    anchor: model-a-species-resolved-release-integrator-with-limit-check-and-unit-dose-factors-recommended
    how: "HT and HTO releases are summed over the accounting year and multiplied by published dose-per-gram factors."
    reported: "JET stack discharges of typically 50 GBq/month HTO and 200 GBq/month HT during DTE1, under 3 % of the site authorisation (measurement)."
    blocks: ["StackReleaseDose"]
  - key: B
    name: "Gaussian plume dilution factor plus dose conversion"
    anchor: model-b-gaussian-plume-dilution-factor-plus-dose-conversion
    how: "The release rate is turned into a ground-level air concentration with the IAEA sector-averaged plume, then into a dose."
    reported: "HT deposition velocities to soil of 0.041 to 0.13 cm/s in the 1986 Chalk River field release, with HTO in air coming from soil re-emission (measurement)."
    blocks: ["StackPlumeDose"]
---
## What it is

The stack is the monitored point where the plant's remaining gaseous tritium leaves to the atmosphere. In fuel cycle models it is the only path by which tritium reaches the environment [Coleman 2019, Sec. 2.6]. Its job in a model is bookkeeping: how much tritium left, in which chemical form, and what dose that implies.

Inputs are the cleaned exhausts of the detritiation systems, vented hydrogen from water detritiation, and low-level HVAC air [ITER PDD 2001, 5]. The outputs, a release rate and a cumulative release split into HT and HTO, are compared with annual limits or converted to a public dose.

Physically it is a tall duct that dilutes the release in the wind before it reaches people. Height matters: a 150 m release gives roughly ten times less dose at 1 km than a 10 m release [Raskob 2026]. Chemical form matters more. Inhaled HTO carries 10 000 times the dose of HT per becquerel [Karajgikar 2023; Raskob 2026]. HT deposited on soil is oxidised by microorganisms and re-emitted as HTO, which narrows the gap in practice [Bartels 1992, abstract].

## L1 model options

### Model A: Species-resolved release integrator with limit check and unit-dose factors (recommended)

Idea: integrate HT and HTO releases separately, compare the running annual totals with published targets, and multiply by published dose-per-gram factors. The balance and the dose sum are own construction; all numbers are sourced.

State variables: `R_HT`, `R_HTO` cumulative releases over the accounting year.

Accumulation for each chemical form j (own construction):

$$
\frac{dR_j}{dt} = \dot{m}_{j,stack}(t)
$$

::source[own construction]{status=own}

Annual dose to the most exposed individual from unit-dose factors (own construction):

$$
D = d_{HT}\,R_{HT} + d_{HTO}\,R_{HTO}
$$

::source[own construction]{status=own}

Conservative analytical release rate of the fuel cycle used in EU-DEMO studies, for comparison with the integrator [Coleman 2019, Eq. 8]:

$$
\dot{m}_{release} = A_{max}\left[\left(\dot{m}_b\left[\left(\frac{1}{f_b}-1\right) + (1-\eta_{f_{pump}})\frac{1-\eta_f}{f_b\,\eta_f}\right] + \dot{m}_{gas}\right)(1-f_{DIR})(1-f_{exh})(1-f_{detrit}) + \Lambda\,\dot{m}_b\,(1-f_{TERS+CPS})\right]
$$

::source[Coleman 2019, eq. 8]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| limit, HT | ITER project release guideline, normal operation | < 1 g T per year as HT | [ITER PDD 2001, 5, Table 5.2.3-2] |
| limit, HTO | ITER project release guideline, normal operation | < 0.1 g T per year as HTO | [ITER PDD 2001, 5, Table 5.2.3-2] |
| ITER estimate | expected end-of-life effluents | 0.18 g/a as HT (67 TBq/a); 0.05 g/a as HTO in air (18 TBq/a); 0.0004 g/a in water | [ITER PDD 2001, 5, Table 5.4.1-1] |
| incident and accident guidelines | per event | 1 g HT or 0.1 g HTO; 50 g HT or 5 g HTO | [ITER PDD 2001, 5, Table 5.2.3-2] |
| limit, EU-DEMO | assumed legal limit, gaseous plus liquid | 9.9 g T per calendar year | [Coleman 2019, Secs. 1 and 2.6] |
| US goal | DOE Fusion Safety Standard, normal operation | < 0.1 mSv/yr; 20 to 30 Ci/day up the stack as HTO at a 1 km boundary; ten times more if HT | [Petti 2001] |
| JET target | normal operation | 40 GBq/day (14.6 TBq/yr) | [Raskob 2026] |
| specific activity | tritium | 3.57e14 Bq/g | [Raskob 2026] |
| `d_HTO` | effective dose with ingestion at 1 km, 1 g released over a year | 1.49e-2 mSv/g (10 m release with building wake); 1.60e-3 mSv/g (150 m) | [Raskob 2026, Table 10] |
| `d_HT` | same, for HT | 6.18e-4 mSv/g (10 m); 4.94e-5 mSv/g (150 m) | [Raskob 2026, Table 10] |
| early dose only | HTO, 1 g over a year | 4.96e-3 mSv/g (10 m); 2.28e-4 mSv/g (150 m) | [Raskob 2026, Table 10] |
| derived allowance | HTO before 0.1 mSv/yr at 1 km; before food limits are exceeded | about 7 g/yr; about 3 g/yr | [Raskob 2026] |

Where the "about 1 g per year" scale comes from (own arithmetic): 20 to 30 Ci/day [Petti 2001] is 7300 to 11 000 Ci/yr, or 0.8 to 1.1 g/yr at 3.57e14 Bq/g [Raskob 2026]. The ITER guideline is 1 g/yr as HT and 0.1 g/yr as HTO [ITER PDD 2001, 5].

What it shows that a residence time cannot: a stack is not a holdup at all, so tau has no meaning here. Splitting by chemical form shows that an upstream oxidiser can raise the dose while lowering the grams. The annual window exposes maintenance campaigns. ITER's estimate splits effluents between operation and maintenance, and 80 % of HTO comes from maintenance, while all HT comes from operation [ITER PDD 2001, 5, Fig. 5.4.1-2].

Main limitation: the unit-dose factors belong to one site model, one distance and one set of weather statistics [Raskob 2026]. They cannot be rescaled for another stack height or boundary distance. That needs Model B.

#### The same relations in Python

```python title="Release integrator and dose sum as functions"
import numpy as np


def cumulative_release(rate, t):
    """Release accumulated at a constant rate over a time t, R = m t [g]."""
    return rate * t


def annual_dose(r_ht, r_hto, d_ht, d_hto):
    """Dose from the year's releases, D = d_HT R_HT + d_HTO R_HTO [mSv]."""
    return d_ht * r_ht + d_hto * r_hto


# ITER end-of-life estimate (0.18 g HT, 0.05 g HTO a year), Raskob factors for a 10 m release
dose = annual_dose(0.18, 0.05, 6.18e-4, 1.49e-2)
print(f"{dose * 1e3:.2f} microSv per year, {0.05 * 1.49e-2 / dose:.0%} of it from HTO")
```

The ITER effluent estimate with the 10 m unit-dose factors gives 0.86 microSv per year, 87 % of it from the HTO although HTO is a fifth of the grams (own arithmetic, mixing a site model from [Raskob 2026] with release figures from [ITER PDD 2001, 5]). The release formula of [Coleman 2019] is not coded here, since its parameters belong to FC-1 to FC-16.

#### As a PathSim block

`StackReleaseDose` follows the two equations above, with ports in mol and dose factors in Sv/mol. Its period releases $W_{HT}, W_{HTO}$ are reset to zero at the end of each accounting period, and a third state holds the release since the start with radioactive decay, as the L0 `Stack` does.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import StackReleaseDose

year, M_T = 365.25 * 86400.0, 3.016
stack = StackReleaseDose(
    dose_factor_ht=6.18e-7 * M_T,  # 6.18e-4 mSv/g as Sv/mol
    dose_factor_hto=1.49e-5 * M_T,
    accounting_period=year,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
ht, hto = Constant(0.18 / M_T / year), Constant(0.05 / M_T / year)  # [mol/s]
scope = Scope(labels=["dose"])
links = [
    Connection(ht, stack["release_ht"]),
    Connection(hto, stack["release_hto"]),
    Connection(stack["dose"], scope[0]),
]
sim = Simulation([ht, hto, stack, scope], links, dt=86400.0, log=False)
sim.run(0.999 * year)

time, (dose_block,) = scope.read()
print(f"{dose_block[-1] * 1e6:.2f} microSv at the end of the year")
```

Just before the reset the block holds the same 0.86 microSv.

::block{name=StackReleaseDose}

#### Built or operated

- JET, 1997: stack discharges from the tritium plant were typically 50 GBq/month of HTO and 200 GBq/month of HT during DTE1, and 550 and 20 GBq/month in the remote tile exchange that followed [Patel 1999, sec. 5.1]. The site discharged 1.28 TBq of HTO and 1.31 TBq of HT over the 32 weeks of DTE1 and the injector repair, and 3.2 TBq of HTO and 0.1 TBq of HT over the 18 weeks of tile exchange, peaking at 1350 GBq/month of HTO in February 1998; the total stayed below 3 % of the annual authorisation [Patel 1999, sec. 6].
- JET torus hall ventilation added routine stack discharges of about 10 GBq/day, close to 80 % HTO, from tritium permeating out of the vessel [Patel 1999, sec. 5.2]; the torus hall stack gave some 55 % of the site HTO total in 1997 [Patel 1999, sec. 6].
- ITER release figures on this page are design estimates [ITER PDD 2001, 5]; no fusion power plant has operated yet.

#### Further reading

- [Patel 1999]: measured HT and HTO discharges at JET by source and month.
- [Coleman 2019]: an analytical release estimate for the EU-DEMO fuel cycle against a legal limit.
- [Raskob 2026]: unit-release doses for EU-DEMO by chemical form, height and pathway.
- [ITER PDD 2001, 5]: ITER release guidelines and effluent estimates split by operation and maintenance.

### Model B: Gaussian plume dilution factor plus dose conversion

Idea: turn the release rate into a ground-level air concentration with the IAEA screening form of the sector-averaged Gaussian plume, then into dose by inhalation or by the tritium specific-activity model.

State variables: none beyond Model A; this is an algebraic output map.

Annual average ground-level air concentration [IAEA SRS-19, Eq. 2]:

$$
C_A = \frac{P_p\,F\,Q_i}{u_a}
$$

::source[IAEA SRS-19, eq. 2]{status=verified}

Diffusion factor for a 30 degree sector average [IAEA SRS-19, Eq. 3]:

$$
F = \frac{12}{\sqrt{2\pi^3}}\;\frac{\exp\!\left[-H^2/(2\sigma_z^2)\right]}{x\,\sigma_z}
$$

::source[IAEA SRS-19, eq. 3]{status=verified}

Vertical diffusion parameter for release heights above 45 m [IAEA SRS-19, Table I, note b]:

$$
\sigma_z = E\,x^{G}
$$

::source[IAEA SRS-19, Table I, note b]{status=verified}

Inhalation dose rate [Karajgikar 2023, Eq. 2.2], with C_A standing for the long-term concentration C_LT of the paper:

$$
\dot{D} = B\,e_i\,C_A
$$

::source[Karajgikar 2023, eq. 2.2]{status=verified}

Specific-activity alternative for HTO: tritium in air moisture, then dose rate from body water [IAEA SRS-19, Annex III, Eqs. III-2 and III-1, the latter with the default intake fraction of one and without the liquid-discharge term]:

$$
C_{wv} = \frac{C_A}{H_{abs}}
$$

::source[IAEA SRS-19, eq. III-2]{status=verified}

$$
D_T = g\,C_{wv}
$$

::source[IAEA SRS-19, eq. III-1, with f_A = 1 and no liquid-discharge term]{status=verified}

Early dose after an acute HT release, through deposition of HT into the soil, oxidation to HTO and re-emission, with Q the released activity, chi the time-integrated dispersion factor, BR the breathing rate raised by 1.5 for skin uptake and cf the HTO dose conversion factor [Bartels 1992, Eq. 2.6]:

$$
D = \frac{Q\,\chi\,v_{HT,soil}\,BR \cdot 1.5\,cf}{v_{reemission}}
$$

::source[Bartels 1992, eq. 2.6]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `Q_i` | release rate | Bq/s | [IAEA SRS-19] |
| `P_p` | fraction of time the wind blows to the receptor | 0.25 (screening default) | [IAEA SRS-19] |
| `u_a` | mean wind speed at release height | 2 m/s (default) | [IAEA SRS-19] |
| `H` | release height | 60 m minimum recommended; 150 m or more recommended for DEMO | [Karajgikar 2023]; [Raskob 2026] |
| `E`, `G` | sigma_z coefficients | 0.215, 0.885 for H = 46 to 80 m; 0.265, 0.818 for H > 80 m | [IAEA SRS-19, Table I, note b] |
| `F` | tabulated diffusion factor at x = 1000 m | 4e-5 m-2 (H = 0 to 5 m); 1e-5 m-2 (H = 46 to 80 m and > 80 m) | [IAEA SRS-19, Table I] |
| `e_HTO` | inhalation dose coefficient, HTO | 1.8e-11 Sv/Bq | [Karajgikar 2023]; [Raskob 2026] |
| `e_HT` | inhalation dose coefficient, HT | 1.8e-15 Sv/Bq | [Karajgikar 2023]; [Raskob 2026] |
| skin uptake | allowance for HTO absorbed through skin | coefficient raised 50 % to 2.7e-11 Sv/Bq; or separate rate 1.6e-4 m3/s | [Karajgikar 2023]; [Raskob 2026] |
| `B` | breathing rate | 3.3e-4 m3/s; 2.66e-4 m3/s | [Karajgikar 2023]; [Raskob 2026] |
| `H_abs` | absolute humidity, default | 6e-3 L/m3 | [IAEA SRS-19, Annex III] |
| `g` | dose rate factor for tritium in body water | 2.6e-8 Sv/a per Bq/L | [IAEA SRS-19, Annex III] |
| acute HTO | worst-case early dose at the fence | 0.5 to 1 mSv per g HTO; up to 3 mSv/g effective dose | [Raskob 1995, abstract] |
| acute, simple model | early dose at 1000 m, worst case (Pasquill F, 0.4 m/s), building wake included | 0.036 Sv per kg T as HT; 0.57 Sv per kg T as HTO, 80 % of it from plume passage and 20 % from re-emission | [Bartels 1992, sec. VI and conclusions] |
| `chi`, `v_HT,soil` | worst-case dispersion factor at 1000 m; HT deposition velocity into soil | 1.8e-4 s/m3 (uncertain by 2.5 up and down); 1e-4 to 1e-3 m/s | [Bartels 1992, secs. II and III] |
| `BR`, `cf` | breathing rate; HTO dose conversion factor used | 2.7e-4 m3/s (times 1.5 for skin); 2e-11 Sv/Bq | [Bartels 1992, sec. II] |
| acute, EU-DEMO | worst case, class F, 10 m release, 1 km | 0.12 mSv per g HTO | [Raskob 2026] |
| accident allowance | 10 mSv at 1 km, HTO | 1500 g (elevated, average weather) down to 15 g (ground level, conservative weather) | [Petti 2001] |

Worked example (own arithmetic): 1 g/yr of HTO is 1.13e7 Bq/s. With F = 1e-5 m-2, P_p = 0.25 and u_a = 2 m/s, C_A is 14 Bq/m3 at 1 km. Inhalation with skin allowance gives about 4 microSv/yr. The specific-activity model gives about 60 microSv/yr. The detailed EU-DEMO assessment gives 1.6 microSv/yr for a 150 m stack [Raskob 2026]. The IAEA screening method is designed not to underestimate by more than a factor of ten, so this spread is expected [IAEA SRS-19].

What it shows that a residence time cannot: how stack height, site boundary distance and weather defaults move the allowable release. It also shows the weak leverage of chemical form in practice. The inhalation coefficients differ by 1e4, but the acute doses in [Bartels 1992] differ only by a factor of 16, and the annual doses in [Raskob 2026] by about 24 to 32 (own ratios from its Table 10). The cause is HT conversion to HTO in soil followed by re-emission.

Main limitation: the screening plume is for long-term average releases over flat terrain and assumes neutral stability [IAEA SRS-19]. It ignores building wake unless the wake form is used, soil conversion of HT, ingestion and organically bound tritium. Ingestion raises the HTO dose by a factor of 4 to 7 over the early dose [Raskob 2026]. Short maintenance releases need a puff model and worst-case weather [Karajgikar 2023].

#### The same relations in Python

```python title="Screening plume and dose as functions"
A_T = 3.57e14  # specific activity of tritium [Bq/g]


def diffusion_factor(h, x, e, g):
    """Sector-averaged diffusion factor with sigma_z = E x^G [1/m2]."""
    sigma_z = e * x**g
    return (
        12 / np.sqrt(2 * np.pi**3) * np.exp(-(h**2) / (2 * sigma_z**2)) / (x * sigma_z)
    )


def air_concentration(q, f, p_p=0.25, u_a=2.0):
    """Annual mean ground-level concentration, C_A = P_p F Q / u_a [Bq/m3]."""
    return p_p * f * q / u_a


def inhalation_dose_rate(c_a, e_i, b=3.3e-4):
    """Inhalation dose rate, D = B e C_A [Sv/s]."""
    return b * e_i * c_a


def body_water_dose(c_a, h_abs=6e-3, g=2.6e-8):
    """Specific-activity dose for HTO, D_T = g C_A / H_abs [Sv/a]."""
    return g * c_a / h_abs


# 1 g/yr of HTO from a 150 m stack, receptor at 1 km
q = A_T / year
f_150 = diffusion_factor(150.0, 1000.0, 0.265, 0.818)
c_a = air_concentration(q, f_150)
inhaled = inhalation_dose_rate(c_a, 2.7e-11) * year
print(
    f"F = {f_150:.1e} m-2, C_A = {c_a:.1f} Bq/m3, inhalation {inhaled * 1e6:.1f}, "
    f"body water {body_water_dose(c_a) * 1e6:.0f} microSv/yr"
)
```

At 150 m the formula gives F = 2.8e-6 m-2, below the tabulated 1e-5 m-2 of the worked example, so all three numbers drop by a factor of 3.6: 3.9 Bq/m3, 1.1 microSv/yr by inhalation with skin allowance and 17 microSv/yr from body water (own arithmetic).

#### As a PathSim block

`StackPlumeDose` computes the diffusion factor, the air concentration and the inhalation dose rate above for HT and HTO separately, with the activity rate taken as $\lambda_T N_A$ times the release in mol/s. It does not include the specific-activity model ($C_{wv}$, $D_T$) or a skin allowance; a skin allowance has to go into the dose coefficient. It has no state: the dose rate follows the release with no delay.

```python title="Run the block"
from pathsim_fusion import StackPlumeDose

plume = StackPlumeDose(
    stack_height=150.0,
    distance=1000.0,
    wind_speed=2.0,
    wind_fraction=0.25,
    sigma_coefficient=0.265,
    sigma_exponent=0.818,
    breathing_rate=3.3e-4,
    dose_coefficient_ht=1.8e-15,
    dose_coefficient_hto=1.8e-11,
)
none, hto_1g = Constant(0.0), Constant(1.0 / M_T / year)  # 1 g/yr as HTO [mol/s]
scope = Scope(labels=["dose_rate_hto"])
links = [
    Connection(none, plume["release_ht"]),
    Connection(hto_1g, plume["release_hto"]),
    Connection(plume["dose_rate_hto"], scope[0]),
]
sim = Simulation([none, hto_1g, plume, scope], links, dt=86400.0, log=False)
sim.run(10 * 86400.0)

time, (dose_rate,) = scope.read()
print(f"{dose_rate[-1] * year * 1e6:.2f} microSv/yr by inhalation, no skin allowance")
```

Without the skin allowance the block gives 0.74 microSv/yr, two thirds of the 1.1 above.

::block{name=StackPlumeDose}

#### Built or operated

- Chalk River, August 1986: a field release of HT showed no rapid conversion to HTO in the air; HTO in air came from HT oxidised in soil and re-emitted, with deposition velocities of 0.041 to 0.13 cm/s [Brown 1990, abstract only].
- Large-scale HT releases in France (1986) and Canada (1987, 3.54 TBq) were used to fit the soil re-emission velocity of a dose model. For an HT release the dose comes mainly from the re-emitted HTO; for an HTO release re-emission adds about 20 % [Bartels 1992].
- No measurement of a plume from a fusion facility stack was found; the IAEA screening model is built to be conservative rather than fitted to one site [IAEA SRS-19].

#### Further reading

- [IAEA SRS-19]: the screening dispersion and dose models with their default parameters.
- [Raskob 2026]: a detailed EU-DEMO assessment against which the screening result can be checked.
- [Karajgikar 2023]: stack height, distance and weather choices for accident releases.
- [Brown 1990]: field measurements of HT oxidation and HTO re-emission after a release.

Recommendation: start with Model A, because the fuel cycle model needs grams per year by chemical form against a limit, and published unit-dose factors give a defensible dose without a dispersion model.

## Unverified leads

- The Gaussian plume point-source formula [IAEA SRS-19, Eq. V-1] is an image in the PDF and did not extract. Only its variable list was read, so it is not reproduced. The sector-averaged Eq. 3 above, including its prefactor 12/sqrt(2 pi^3), has since been checked on an image of the printed page.
- The inhalation dose coefficients are quoted from two fusion papers. [Karajgikar 2023] takes them from an internal UKAEA handbook. They are probably the ICRP adult values; no ICRP publication was opened.
- The EU-DEMO limit of 9.9 g per year rests on an internal document, Johnston 2017, "DEMO Plant Safety Requirements Document", cited by [Coleman 2019]. Not public as far as could be found.
- The ITER release guidelines quoted are from the 2001 design documents. Current licensed discharge limits for ITER in France were not found in this session.
- The DOE Fusion Safety Standard itself was not opened. Its values are quoted from the [Petti 2001] slides.
- Nie B. et al., "Preliminary environmental radiation considerations for CFETR", Fusion Engineering and Design 140, 16-22, 2019, is cited by [Raskob 2026] for the 0.1 mSv/yr reference. Seen only in that reference list.
- Willms et al. state that HTO is "more than 20 000 times" as hazardous as HT (Fusion Science and Technology 41, 974, 2002), against 10 000 from the dose coefficients above. The reason for the difference was not traced.
- What Abdou 2021 says about release targets was not checked; the full text was not opened.

## References

- [Bartels 1992] Bartels H.-W., "A simple model to calculate doses for acute tritium releases, based on HT field experiments in Canada and France", Fusion Technology 21(2P2), 544-549, 1992. https://doi.org/10.13182/FST92-A29803 ; record https://www.osti.gov/biblio/5102131 (full text read)
- [Brown 1990] Brown R.M., Ogram G.L., Spencer F.S., "Oxidation and dispersion of HT in the environment: the August 1986 field experiment at Chalk River", Health Physics 58(2), 1990 (pages not seen). https://doi.org/10.1097/00004032-199002000-00004 ; record https://www.osti.gov/biblio/7028203 (abstract only)
- [Coleman 2019] Coleman M., Hörstensmeyer Y., Cismondi F., "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141, 79-90, 2019. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read)
- [IAEA SRS-19] IAEA, "Generic Models for Use in Assessing the Impact of Discharges of Radioactive Substances to the Environment", Safety Reports Series No. 19, STI/PUB/1103, Vienna, 2001. https://www-pub.iaea.org/mtcd/publications/pdf/pub1103_scr.pdf (full text read)
- [ITER PDD 2001, 5] ITER, "Plant Description Document, Chapter 5 Safety", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf (full text read)
- [Karajgikar 2023] Karajgikar G., Lawless R., Xu T., O'Callaghan J., Butler B., "Methods to minimise effective public dose in the event of an accident at a fusion power plant", Fusion Engineering and Design 194, 113685, 2023. https://doi.org/10.1016/j.fusengdes.2023.113685 ; preprint UKAEA-CCFE-CP(23)52 read at https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-CP2352.PDF (full text read: journal version, open copy at https://scientific-publications.ukaea.uk/wp-content/uploads/1-S2-0-S0920379623002685-MAIN.PDF)
- [Patel 1999] Patel B., Campling D.C., Macheta P., Sandland K., Schofield P.A., "Health Physics Aspects of Tritium Operation at JET", preprint JET-P(99)05, submitted to Fusion Engineering and Design, 1999. https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP99005.pdf (full text read as preprint)
- [Petti 2001] Petti D., "Tritium Safety Issues", Tritium Town Meeting, Livermore CA, 7 March 2001 (slides). https://aries.pppl.gov/LIB/MEETINGS/0103-ARIES-TTM/Petti.pdf (full text read)
- [Raskob 1995] Raskob W., "Assessment of the Environmental Impact from Tritium Releases Under Normal Operation Conditions and After Accidents", Fusion Technology 28(3), 934-939, 1995. https://doi.org/10.13182/FST95-A30525 (abstract only)
- [Raskob 2026] Raskob W., Hasemann I., Schichtel T., Ottenburger S., "Dose to the population from unit releases of tritium and activation products in EU DEMO", Fusion Engineering and Design 230, 115889, 2026. https://doi.org/10.1016/j.fusengdes.2026.115889 ; read at https://publikationen.bibliothek.kit.edu/1000195173/185006670 (full text read)
- [Abdou 2021] Abdou M., Riva M., Ying A., Day C., Loarte A., Baylor L.R., Humrickhouse P., Fuerst T.F., Cho S., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61(1), 013001, 2021. https://doi.org/10.1088/1741-4326/abbf35 (context for the L0 model; existence confirmed, not used for numbers)
- [Meschini 2023] Meschini S. et al., "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005, 2023. https://doi.org/10.1088/1741-4326/acf3fc (context for the L0 model, not used for numbers; author list and title beyond the first author not checked)
