---
id: FC-16
title: "Gas detritiation system"
aka: "glovebox and process vent detritiation"
order: 160
status: notes
summary: "This system cleans tritium out of gas streams before they reach the stack. It serves glovebox atmospheres, process vents, purge gases and the oxygen from the water detritiation electrolysers."
receives: "Glovebox atmospheres, process vents and purge gases carrying HT, tritiated water vapour and hydrocarbons"
sends: "Cleaned gas to the stack (FC-18); tritiated water to water detritiation (FC-15)"
---
## What it is

This system cleans tritium out of gas streams before they reach the stack. It serves glovebox atmospheres, process vents, purge gases and the oxygen from the water detritiation electrolysers. It is the last active barrier between the tritium plant and the environment during normal operation.

Gas enters carrying elemental tritium (HT, DT), tritiated water vapour and some tritiated hydrocarbons. Cleaned gas leaves to the stack. Tritiated water leaves as condensate or scrubber water and goes to the water detritiation system [ITER PDD 2001, 3.1].

The classic route is "oxidise then dry". A catalytic recombiner converts tritium to water, then molecular sieve beds adsorb the water [ITER PDD 2001, 3.1]. ITER's 2001 design uses a 150 C stage for elemental tritium and a 500 C stage for hydrocarbons [ITER PDD 2001, 3.1]. Dryer beds must be regenerated, which means cycling valves and heaters [Perevezentsev 2009]. The alternative is a wet scrubber column, where tritiated vapour exchanges with falling clean water and no regeneration is needed [Perevezentsev 2009]. The EU-DEMO inventory study assumes wet scrubbers for exhaust detritiation [Schwenzer 2022].

## L1 candidates

### Candidate A: catalytic oxidiser plus molecular sieve dryer

Idea: an algebraic conversion factor for the catalyst and a decontamination factor for the dryer, with the dryer bed as the dynamic holdup of water and tritium between regenerations.

State variables: `W` water loading on the active bed, `I_bed` tritium on the bed.

Catalyst conversion factor (unoxidised tritium in over out) as a function of residence time and temperature, the functional form given in [Longhurst 1989, Eq. 1]:

$$
\mathrm{CF} = \exp\!\left[K_1\,\frac{V}{Q}\,\exp(K_2\,T)\right]
$$

::source[Longhurst 1989, eq. 1]{status=verified}

Stream composition after the two steps (own construction from the definitions of CF and of the dryer decontamination factor):

$$
c_{HT,out} = \frac{c_{HT,in}}{\mathrm{CF}}
$$

::source[own construction]{status=own}

$$
c_{HTO,out} = \frac{c_{HTO,in} + c_{HT,in}\,(1 - 1/\mathrm{CF})}{\mathrm{DF}_{dry}}
$$

::source[own construction]{status=own}

Bed tritium and water inventories between regenerations (own construction):

$$
\frac{dI_{bed}}{dt} = Q\,(c_{HTO,in} + c_{HT,in} - c_{HT,out} - c_{HTO,out}) - \lambda_d\,I_{bed}
$$

::source[own construction]{status=own}

$$
\frac{dW}{dt} = Q\,c_{H_2O,in}\,\left(1 - \frac{1}{\mathrm{DHF}}\right)
$$

::source[own construction]{status=own}

Regeneration is an event: when `W` reaches the bed capacity, `W` and `I_bed` are transferred to the water detritiation feed.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `CF` elemental | first-stage recombiner at 150 C | > 1e4 | [ITER PDD 2001, 3.1] |
| `CF` organics | second-stage recombiner at 500 C | > 1e3 | [ITER PDD 2001, 3.1] |
| `CF` test rig | Engelhard A-16825, 673 K, 10 s residence | > 99.5 % conversion | [Longhurst 1989] |
| `DF_dry` | molecular sieve dryer, design range before regeneration | 1e2 to 1e4 | [ITER PDD 2001, 3.1] |
| system DF | glovebox ADS; standby ADS; normal and standby vent DS | > 1e2; > 1e3; > 1e4 | [ITER PDD 2001, 3.1] |
| removal efficiency | operational atmosphere detritiation, effluent estimate | 99.9 % | [ITER PDD 2001, 5] |
| `Q` | throughput: glovebox DS; normal vent DS; standby vent DS; hot cell vent DS | 150; 500; 3000; 700 m3/h | [ITER PDD 2001, 3.1] |
| `Q` (JET) | Exhaust Detritiation System, 3 driers of about 400 kg sieve each | 500 m3/h | [Perevezentsev 2009] |
| single-pass DF range | reported for oxidation plus water collection | "less than 10 to more than 10^7" (exponent read as 7 in the scan) | [Longhurst 1989] |
| dry sieve outlet | water vapour pressure over sieve with < 2 wt% water | < 0.05 Pa | [Longhurst 1989] |
| HTO/H2O separation factor on 4A sieve | adsorbed over gas phase | 1.12 +/- 0.03 above 223 K | [Longhurst 1989], quoting Tanaka et al. 1985 |
| mechanism change | water loading of 4A zeolite | about 4.5 wt% | [Longhurst 1989] |
| glovebox setpoint | switch to dedicated clean-up | 1 mCi/m3 | [ITER PDD 2001, 3.1] |

What it shows that a residence time cannot: the strong temperature sensitivity of emissions, since conversion "sharply accelerates above 623 K" [Longhurst 1989]. It also shows the chemical form of what reaches the stack (HT slip versus HTO slip), the batch transfer of tritiated water to the WDS, and the sawtooth bed inventory.

Main limitation: DF of a dryer is not the same as its dehumidification factor. Residual tritium after incomplete regeneration and isotope exchange with bound hydrogen make DF drift above or below DHF [Perevezentsev 2009]. A constant DF hides this memory effect. The numerical fit constants K1, K2 are catalyst specific and were not recovered reliably (see Unverified leads).

### Candidate B: wet scrubber column (recommended)

Idea: a counter-current packed column where tritiated water vapour exchanges isotopically with liquid water. The decontamination factor follows from the number of theoretical plates and the vapour-to-liquid ratio. The liquid holdup is the tritium inventory. An upstream low-temperature oxidiser is treated as in Candidate A.

State variables: `x` mean tritium fraction of the column liquid holdup (one node), or a few stage values.

Exchange reaction and stage count, as given in [Perevezentsev 2009, Eq. 2]:

$$
N = \frac{\ln\left(\Delta Y_B / \Delta Y_T\right)}{\ln\left(\alpha/\lambda\right)}
$$

::source[Perevezentsev 2009, eq. 2]{status=verified}

Plate height, transfer unit height and volumetric mass transfer coefficient [Perevezentsev 2009, Eqs. 4 to 6]:

$$
\mathrm{HETP} = \frac{H}{N}
$$

::source[Perevezentsev 2009, eq. 4]{status=verified}

$$
\mathrm{HTU} = \mathrm{HETP}\,\frac{1 - \lambda/\alpha}{\ln(\alpha/\lambda)}
$$

::source[Perevezentsev 2009, eq. 5]{status=verified}

$$
K_G = \frac{G_V}{S\,\mathrm{HTU}}
$$

::source[Perevezentsev 2009, eq. 6]{status=verified}

Closed-form decontamination factor for tritium-free feedwater (Kremser equation, own construction, equivalent to Eq. 2 above):

$$
\mathrm{DF} = \frac{Y_B}{Y_T} = \frac{(\alpha/\lambda)^{N+1} - 1}{(\alpha/\lambda) - 1}, \qquad \lambda = \frac{G_V}{L}
$$

::source[own construction]{status=own}

Liquid/vapour equilibrium separation factor for HTO, the Van Hook fit as quoted in [Matsumoto 2024] (T in kelvin):

$$
\alpha = \exp\!\left(\frac{37813.2}{T^2} - \frac{136.751}{T} + 0.124096\right)
$$

::source[Matsumoto 2024, eq. 2, citing Van Hook 1968 (publisher full text from Europe PMC)]{status=verified}

One-node liquid inventory balance (own construction; tritium mass balance of [Perevezentsev 2009, Eq. 3] made transient):

$$
M_L\,\frac{dx}{dt} = G_V\,(Y_B - Y_T) - L\,x_{out} - \lambda_d\,M_L\,x
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `alpha` | HTO liquid/vapour separation factor | about 1.09 at 303 K | [Matsumoto 2024] |
| `lambda` | molar ratio of water vapour flow to liquid flow | recommended between 1 and alpha; tests 0.2 to 1.03 | [Perevezentsev 2009] |
| `HETP` | Sulzer CY copper alloy packing, 293 to 324 K | 0.045 to 0.116 m | [Perevezentsev 2009, Table II] |
| `HETP` | Sulzer CY stainless steel packing, 303 to 333 K | 0.32 to 1.33 m | [Perevezentsev 2009, Table I] |
| `HTU` | copper alloy packing | 0.041 to 0.110 m | [Perevezentsev 2009, Table II] |
| `K_G` normalised to 303 K | copper alloy; stainless steel | 22 to 32; 1.7 to 7.5 mol/m3/s | [Perevezentsev 2009, Tables III, IV] |
| gas velocity | superficial, upper end | about 2 m/s | [Perevezentsev 2009] |
| sizing example | 1000 m3/h, DF 1000 | 0.6 m inner diameter, about 5 m packing | [Perevezentsev 2009] |
| EU-DEMO EDS load | gas, humidity, tritium | 12 000 Nm3/h, 150 kg/h water, 1 g/h tritium | [Schwenzer 2022] |
| EU-DEMO column | cross section; HETP; stages; liquid holdup; temperature; liquid/vapour ratio | 8 m2; 0.4 m; 30; 30 vol%; 320 K; 1.2 mol/mol | [Schwenzer 2022, Table IV] |
| `M_L` | liquid in column (EU-DEMO) | up to 30 m3 | [Schwenzer 2022] |
| inventory check | EDS tritium inventory, upper bound | 11 g at bottom fraction x_HTO = 2.1e-6 | [Schwenzer 2022] |

What it shows that a residence time cannot: DF is tunable in operation through the feedwater flow [Perevezentsev 2009]. More water means lower emissions but more tritiated water for the WDS, so the block couples FC-16 to FC-15 through a real trade-off. The liquid inventory follows from holdup and concentration instead of an assumed tau.

Main limitation: only tritiated water vapour is removed. Any HT or tritiated hydrocarbon that slips the oxidiser passes straight through [Perevezentsev 2009]. Alpha is close to one, so DF is very sensitive to lambda and to HETP, which depends on packing wetting and temperature.

### Candidate C: bubbler or adsorber with collector tank (HTO only)

Idea: for low-cost systems that do not oxidise HT, a lumped tank model of water and HTO build-up, as developed in [Willms 2002].

State variables: `m` moles of water in the bubbler or collector, and its HTO fraction.

Water accumulation and its solution [Willms 2002, Eqs. 3 to 5]:

$$
\frac{dm}{dt} = F_1\,x_{1,w} - F_3\,x_{3,w}
$$

::source[Willms 2002, eq. 3 (LANL preprint)]{status=verified}

$$
m(t) = A\,F_1\,t + m_0, \qquad A = \frac{x_{1,w} - x_{3,w}}{1 - x_{3,w}}
$$

::source[Willms 2002, eqs. 4, 5 (LANL preprint)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `F_1`, `F_3` | molar gas flow in and out | case specific | [Willms 2002] |
| `x_{i,w}` | water mole fraction, partial pressure over total pressure | set by dew point | [Willms 2002, Eq. 1] |
| HTO versus HT hazard | motivation for not oxidising | HTO > 20 000 times HT | [Willms 2002] |

What it shows: exhaust HTO rises as the collector water becomes tritiated, which a constant-efficiency block misses. Main limitation: HT and tritiated methane pass through unchanged [Willms 2002]. The HTO equations of the paper were only partly legible, so only the water balance is reproduced.

Recommendation: start with Candidate B, because it has a published closed-form DF with measured packing data and is the technology assumed for EU-DEMO exhaust detritiation.

## Unverified leads

- The numerical catalyst fit in [Longhurst 1989, Eq. 2] reads in the scan (checked on an image crop) as CF = 37 exp[2.1e-8 exp(0.023 T)] for 1.4 s residence, 373 to 673 K. With that exponent CF barely changes with temperature, which contradicts the text. A prefactor of 2.1e-6 would match the text, but that is my guess. Check the journal version before using any coefficient.
- The same scan gives the molecular sieve HTO removal factor as "at least 1.2 x 10^7" (exponent read as 7 on an image crop), which the report itself calls probably optimistic.
- Rozenkevich, Pak, Perevezentsev, a 2016 follow-up on wet scrubber mass transfer in Fusion Science and Technology vol. 70 (ANS record a_38985). Seen only as a search summary. Authors, pages and DOI not confirmed.
- Allsop P.J. et al., "The Effects of Residual Tritium on Air-Detritiation Drier Performance", Fusion Technology 21, 599, 1992, and Sabatier F. et al., "Assessment of Performance of the JET Exhaust Detritiation System", Fusion Engineering and Design 54, 547, 2001. Both seen only in the reference list of [Perevezentsev 2009].
- Beloglazov S., Camp P., Hayashi T., Lepetit L., Perevezentsev A., Yamanishi T., Fusion Engineering and Design 85(7-9), 1670-1674, 2010, on the ITER Tokamak Complex detritiation system. Seen as a library catalogue record only; title wording and DOI not confirmed.
- I did not confirm from an ITER source that the present ITER detritiation system uses scrubber columns. The 2001 design documents read here use recombiners and molecular sieve dryers only.
- No breakthrough-curve or isotherm model for the dryer bed was sourced. A model with a mass transfer zone would need one.

## References

- [ITER PDD 2001, 3.1] ITER, "Plant Description Document, Chapter 3.1 Tritium Plant and Detritiation", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [ITER PDD 2001, 5] ITER, "Plant Description Document, Chapter 5 Safety", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf (full text read)
- [Longhurst 1989] Longhurst G.R., Jalbert R.A., Rossmassler R.L., "Atmospheric Detritiation System Performance", report EGG-M-88268 (CONF-881031-74), 8th Topical Meeting on Technology of Fusion Energy, 1988; published in Fusion Technology 15(2P2B), 1989. https://doi.org/10.13182/FST89-A39873 ; report scan https://www.osti.gov/servlets/purl/5327095 (scanned report read)
- [Matsumoto 2024] Matsumoto T., Sakuragawa C., Mu T., Tachibana K., Ishihara M., Tomita M., Sugimoto H., "Removal of tritiated water molecules by isotope exchange reaction between H2O vapor and tritium water", Heliyon 10(15), e33956, 2024. https://doi.org/10.1016/j.heliyon.2024.e33956 (full text read, open access; the fit is eq. 2 there and returns 1.09 at 303 K)
- [Perevezentsev 2009] Perevezentsev A.N., Bell A.C., Andreev B.M., Rozenkevich M.B., Pak Yu.S., Ovcharov A.V., "Wet Scrubber Column for Air Detritiation", Fusion Science and Technology 56(4), 1455-1461, 2009. https://doi.org/10.13182/FST56-1455 ; open copy https://scientific-publications.ukaea.uk/wp-content/uploads/Published/FusionSTVOL56P1455.pdf (full text read)
- [Schwenzer 2022] Schwenzer J.C., Day C., Giegerich T., Santucci A., "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675, 2022. https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Willms 2002] Willms R.S., Gentile C., Rule K., Than C., Williams P., "Mathematical Comparison of Three Tritium System Effluent HTO Cleanup Systems", Fusion Science and Technology 41(3P2), 974-980, 2002. https://doi.org/10.13182/FST02-A22730 ; preprint LA-UR-01-6198 https://www.osti.gov/servlets/purl/788940 (full text read as preprint; equation numbers may differ from the journal version)
