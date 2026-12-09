---
id: FC-18
title: "Stack"
aka: "environmental release accounting"
order: 180
status: notes
summary: "The stack is the monitored point where the plant's remaining gaseous tritium leaves to the atmosphere. In fuel cycle models it is the only path by which tritium reaches the environment."
receives: "Cleaned exhausts of the detritiation systems, vented hydrogen and ventilation air"
sends: "A release rate and a cumulative release to the environment, split into HT and HTO"
---
## What it is

The stack is the monitored point where the plant's remaining gaseous tritium leaves to the atmosphere. In fuel cycle models it is the only path by which tritium reaches the environment [Coleman 2019, Sec. 2.6]. Its job in a model is bookkeeping: how much tritium left, in which chemical form, and what dose that implies.

Inputs are the cleaned exhausts of the detritiation systems, vented hydrogen from water detritiation, and low-level HVAC air [ITER PDD 2001, 5]. The outputs are a release rate and a cumulative release, split into HT and HTO. These are compared with annual limits or converted to a public dose.

Physically it is a tall duct that dilutes the release in the wind before it reaches people. Height matters: a 150 m release gives roughly ten times less dose at 1 km than a 10 m release [Raskob 2026]. Chemical form matters more. Inhaled HTO carries 10 000 times the dose of HT per becquerel [Karajgikar 2023; Raskob 2026]. HT deposited on soil is oxidised by microorganisms and re-emitted as HTO, which narrows the gap in practice [Bartels 1992, abstract].

## L1 candidates

### Candidate A: species-resolved release integrator with limit check and unit-dose factors (recommended)

Idea: integrate HT and HTO releases separately, compare the running annual totals with published targets, and multiply by published dose-per-gram factors. The balance and the dose sum are my own construction; all numbers are sourced.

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
| limit, EU-DEMO | assumed legal limit, gaseous plus liquid | 9.9 g T per calendar year | [Coleman 2019, Sec. 1] |
| US goal | DOE Fusion Safety Standard, normal operation | < 0.1 mSv/yr; 20 to 30 Ci/day up the stack as HTO at a 1 km boundary; ten times more if HT | [Petti 2001] |
| JET target | normal operation | 40 GBq/day (14.6 TBq/yr) | [Raskob 2026] |
| specific activity | tritium | 3.57e14 Bq/g | [Raskob 2026] |
| `d_HTO` | effective dose with ingestion at 1 km, 1 g released over a year | 1.49e-2 mSv/g (10 m release with building wake); 1.60e-3 mSv/g (150 m) | [Raskob 2026, Table 10] |
| `d_HT` | same, for HT | 6.18e-4 mSv/g (10 m); 4.94e-5 mSv/g (150 m) | [Raskob 2026, Table 10] |
| early dose only | HTO, 1 g over a year | 4.96e-3 mSv/g (10 m); 2.28e-4 mSv/g (150 m) | [Raskob 2026, Table 10] |
| derived allowance | HTO before 0.1 mSv/yr at 1 km; before food limits are exceeded | about 7 g/yr; about 3 g/yr | [Raskob 2026] |

Where the "about 1 g per year" scale comes from (my arithmetic): 20 to 30 Ci/day [Petti 2001] is 7300 to 11 000 Ci/yr, or 0.8 to 1.1 g/yr at 3.57e14 Bq/g [Raskob 2026]. The ITER guideline is 1 g/yr as HT and 0.1 g/yr as HTO [ITER PDD 2001, 5].

What it shows that a residence time cannot: a stack is not a holdup at all, so tau has no meaning here. Splitting by chemical form shows that an upstream oxidiser can raise the dose while lowering the grams. The annual window exposes maintenance campaigns. ITER's estimate splits effluents between operation and maintenance, and by my reading of the extracted chart labels about 80 % of HTO comes from maintenance [ITER PDD 2001, 5, Fig. 5.4.1-2; chart read from text extraction, so treat the split as approximate].

Main limitation: the unit-dose factors belong to one site model, one distance and one set of weather statistics [Raskob 2026]. They cannot be rescaled for another stack height or boundary distance. That needs Candidate B.

### Candidate B: Gaussian plume dilution factor plus dose conversion

Idea: turn the release rate into a ground-level air concentration with the IAEA screening form of the sector-averaged Gaussian plume, then into dose by inhalation or by the tritium specific-activity model.

State variables: none beyond Candidate A; this is an algebraic output map.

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

Vertical diffusion parameter for release heights above 45 m [IAEA SRS-19, text below Eq. 3]:

$$
\sigma_z = E\,x^{G}
$$

::source[IAEA SRS-19, text below eq. 3]{status=verified}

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

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `Q_i` | release rate | Bq/s | [IAEA SRS-19] |
| `P_p` | fraction of time the wind blows to the receptor | 0.25 (screening default) | [IAEA SRS-19] |
| `u_a` | mean wind speed at release height | 2 m/s (default) | [IAEA SRS-19] |
| `H` | release height | 60 m minimum recommended; 150 m or more recommended for DEMO | [Karajgikar 2023]; [Raskob 2026] |
| `E`, `G` | sigma_z coefficients | 0.215, 0.885 for H = 46 to 80 m; 0.265, 0.818 for H > 80 m | [IAEA SRS-19, text below Eq. 3] |
| `F` | tabulated diffusion factor at x = 1000 m | 4e-5 m-2 (H = 0 to 5 m); 1e-5 m-2 (H = 46 to 80 m and > 80 m) | [IAEA SRS-19, Table I] |
| `e_HTO` | inhalation dose coefficient, HTO | 1.8e-11 Sv/Bq | [Karajgikar 2023]; [Raskob 2026] |
| `e_HT` | inhalation dose coefficient, HT | 1.8e-15 Sv/Bq | [Karajgikar 2023]; [Raskob 2026] |
| skin uptake | allowance for HTO absorbed through skin | coefficient raised 50 % to 2.7e-11 Sv/Bq; or separate rate 1.6e-4 m3/s | [Karajgikar 2023]; [Raskob 2026] |
| `B` | breathing rate | 3.3e-4 m3/s; 2.66e-4 m3/s | [Karajgikar 2023]; [Raskob 2026] |
| `H_abs` | absolute humidity, default | 6e-3 L/m3 | [IAEA SRS-19, Annex III] |
| `g` | dose rate factor for tritium in body water | 2.6e-8 Sv/a per Bq/L | [IAEA SRS-19, Annex III] |
| acute HTO | worst-case early dose at the fence | 0.5 to 1 mSv per g HTO; up to 3 mSv/g effective dose | [Raskob 1995, abstract] |
| acute, simple model | early dose at 1000 m, worst case | 0.04 Sv per kg T as HT; 0.6 Sv per kg T as HTO | [Bartels 1992, abstract] |
| acute, EU-DEMO | worst case, class F, 10 m release, 1 km | 0.12 mSv per g HTO | [Raskob 2026] |
| accident allowance | 10 mSv at 1 km, HTO | 1500 g (elevated, average weather) down to 15 g (ground level, conservative weather) | [Petti 2001] |

Worked example (my arithmetic): 1 g/yr of HTO is 1.13e7 Bq/s. With F = 1e-5 m-2, P_p = 0.25 and u_a = 2 m/s, C_A is 14 Bq/m3 at 1 km. Inhalation with skin allowance gives about 4 microSv/yr. The specific-activity model gives about 60 microSv/yr. The detailed EU-DEMO assessment gives 1.6 microSv/yr for a 150 m stack [Raskob 2026]. The IAEA screening method is designed not to underestimate by more than a factor of ten, so this spread is expected [IAEA SRS-19].

What it shows that a residence time cannot: how stack height, site boundary distance and weather defaults move the allowable release. It also shows the weak leverage of chemical form in practice. The inhalation coefficients differ by 1e4, but the acute doses in [Bartels 1992] differ only by a factor of 15, and the annual doses in [Raskob 2026] by about 24 to 32 (my ratios from its Table 10). The cause is HT conversion to HTO in soil followed by re-emission.

Main limitation: the screening plume is for long-term average releases over flat terrain and assumes neutral stability [IAEA SRS-19]. It ignores building wake unless the wake form is used, soil conversion of HT, ingestion and organically bound tritium. Ingestion raises the HTO dose by a factor of 4 to 7 over the early dose [Raskob 2026]. Short maintenance releases need a puff model and worst-case weather [Karajgikar 2023].

Recommendation: start with Candidate A, because the fuel cycle model needs grams per year by chemical form against a limit, and published unit-dose factors give a defensible dose without a dispersion model.

## Unverified leads

- The Gaussian plume point-source formula [IAEA SRS-19, Eq. V-1] is an image in the PDF and did not extract. Only its variable list was read, so it is not reproduced. The sector-averaged Eq. 3 above was restored from partly garbled text; check the prefactor against the printed report.
- The inhalation dose coefficients are quoted from two fusion papers. [Karajgikar 2023] takes them from an internal UKAEA handbook. I believe they are the ICRP adult values but did not open an ICRP publication.
- The EU-DEMO limit of 9.9 g per year rests on an internal document, Johnston 2017, "DEMO Plant Safety Requirements Document", cited by [Coleman 2019]. Not public as far as I could see.
- The ITER release guidelines quoted are from the 2001 design documents. Current licensed discharge limits for ITER in France were not found in this session.
- The DOE Fusion Safety Standard itself was not opened. Its values are quoted from the [Petti 2001] slides.
- Nie B. et al., "Preliminary environmental radiation considerations for CFETR", Fusion Engineering and Design 140, 16-22, 2019, is cited by [Raskob 2026] for the 0.1 mSv/yr reference. Seen only in that reference list.
- Willms et al. state that HTO is "more than 20 000 times" as hazardous as HT (Fusion Science and Technology 41, 974, 2002), against 10 000 from the dose coefficients above. I did not trace the reason for the difference.
- I did not check what Abdou 2021 says about release targets; the full text was not opened.

## References

- [Bartels 1992] Bartels H.W., "A simple model to calculate doses for acute tritium releases, based on HT field experiments in Canada and France", Fusion Technology 21(2), 1992 (pages not seen). https://www.osti.gov/biblio/5102131 (abstract only)
- [Coleman 2019] Coleman M., Hörstensmeyer Y., Cismondi F., "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141, 79-90, 2019. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read)
- [IAEA SRS-19] IAEA, "Generic Models for Use in Assessing the Impact of Discharges of Radioactive Substances to the Environment", Safety Reports Series No. 19, STI/PUB/1103, Vienna, 2001. https://www-pub.iaea.org/mtcd/publications/pdf/pub1103_scr.pdf (full text read)
- [ITER PDD 2001, 5] ITER, "Plant Description Document, Chapter 5 Safety", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf (full text read)
- [Karajgikar 2023] Karajgikar G., Lawless R., Xu T., O'Callaghan J., Butler B., "Methods to minimise effective public dose in the event of an accident at a fusion power plant", Fusion Engineering and Design 194, 113685, 2023. https://doi.org/10.1016/j.fusengdes.2023.113685 ; preprint UKAEA-CCFE-CP(23)52 read at https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-CP2352.PDF (full text read: journal version, open copy at https://scientific-publications.ukaea.uk/wp-content/uploads/1-S2-0-S0920379623002685-MAIN.PDF)
- [Petti 2001] Petti D., "Tritium Safety Issues", Tritium Town Meeting, Livermore CA, 7 March 2001 (slides). https://aries.pppl.gov/LIB/MEETINGS/0103-ARIES-TTM/Petti.pdf (full text read)
- [Raskob 1995] Raskob W., "Assessment of the Environmental Impact from Tritium Releases Under Normal Operation Conditions and After Accidents", Fusion Technology 28(3), 934-939, 1995. https://doi.org/10.13182/FST95-A30525 (abstract only)
- [Raskob 2026] Raskob W., Hasemann I., Schichtel T., Ottenburger S., "Dose to the population from unit releases of tritium and activation products in EU DEMO", Fusion Engineering and Design 230, 115889, 2026. https://doi.org/10.1016/j.fusengdes.2026.115889 ; read at https://publikationen.bibliothek.kit.edu/1000195173/185006670 (full text read) Context papers for the L0 model, existence confirmed, not used for numbers here:
- [Abdou 2021] Abdou M., Riva M., Ying A., Day C., Loarte A., Baylor L.R., Humrickhouse P., Fuerst T.F., Cho S., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61(1), 013001, 2021. https://doi.org/10.1088/1741-4326/abbf35
- [Meschini 2023] Meschini S. et al., "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005, 2023. https://doi.org/10.1088/1741-4326/acf3fc (author list and title beyond the first author not checked by me)
