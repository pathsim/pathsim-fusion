---
id: FC-15
title: "Water detritiation system"
aka: "WDS"
order: 150
status: notes
summary: "The WDS takes tritiated water from all over the plant and removes the tritium from it. Its job is to let the bulk hydrogen and oxygen leave the plant almost tritium-free."
receives: "Tritiated water from the detritiation dryers, coolers and drains of the plant"
sends: "Detritiated hydrogen and oxygen to the vents; a tritium-enriched hydrogen stream to isotope separation (FC-6)"
---
## What it is

The WDS takes tritiated water from all over the plant and removes the tritium from it. Its job is to let the bulk hydrogen and oxygen leave the plant almost tritium-free. The recovered tritium goes back to the isotope separation system (ISS) instead of becoming waste.

In ITER the feed is condensate from the atmosphere detritiation dryers, HVAC coolers and maintenance drains, sorted into holding tanks by activity [ITER PDD 2001, 3.1]. About 20 kg/h of tritiated water and about 20 kg/h of clean water go in [ITER PDD 2001, 3.1]. Out come detritiated hydrogen (vented with air dilution), oxygen (sent to vent detritiation), and a tritium-enriched hydrogen stream to the ISS [ITER PDD 2001, 3.1].

The reference technology is combined electrolysis and catalytic exchange (CECE). An electrolyser splits tritium-rich water into hydrogen, which rises through a liquid phase catalytic exchange (LPCE) column against falling clean water. On a hydrophobic catalyst HT swaps its tritium into water vapour, and on hydrophilic packing the vapour swaps it into liquid [ITER PDD 2001, 3.1]. Tritium is thus washed down to the electrolyser, which acts as the reboiler. CANDU plants use related front ends feeding cryogenic distillation: vapour phase catalytic exchange at Darlington [Sood 1985, abstract] and LPCE at Wolsong [Ahn 2006]. Water distillation is the simpler, bulkier alternative [Busigin 2014].

## L1 candidates

No ready-made 0-D dynamic WDS model was found in the literature opened in this session. The published models are steady-state column models (stage or mass-transfer based). Both candidates below are therefore my own constructions, assembled from the standard counter-current stage relations and from published parameter values.

### Candidate A: quasi-steady Kremser column plus electrolyser holdup (recommended)

Idea: the LPCE column is treated as a fixed number of theoretical stages in steady state, giving an algebraic detritiation factor. The only dynamic state is the tritium in the electrolyser water, which is the largest and slowest holdup at the highest concentration [Schwenzer 2022].

State variables: `x_el` tritium atom fraction in electrolyser water (or the inventory `I_el = M_el x_el`).

Number of theoretical stages from packed height, the definition used in [Perevezentsev 2009, Eq. 4]:

$$
N = \frac{H}{\mathrm{HETP}}
$$

::source[Perevezentsev 2009, eq. 4, rearranged]{status=verified}

Tritium fraction in the hydrogen leaving the electrolyser (own construction: the paper does not print this relation, but the ratio x_el / (alpha_el y_t) appears in the column height formula of [Shmayda 2019, Eq. 1]):

$$
y_b = \frac{x_{el}}{\alpha_{el}}
$$

::source[own construction, built on Shmayda 2019 eq. 1]{status=own}

Column detritiation factor for tritium-free water fed at the top (Kremser equation for a linear equilibrium, own construction; it is the closed form of the stage count relation in [Perevezentsev 2009, Eq. 2] and reproduces the "one decade per ln10/ln(alpha/lambda) stages" behaviour reported by [Shmayda 2019]):

$$
\mathrm{DF} = \frac{y_b}{y_t} = \frac{(\alpha_{col}/\lambda)^{N+1} - 1}{(\alpha_{col}/\lambda) - 1}, \qquad \lambda = \frac{G}{L}
$$

::source[own construction]{status=own}

Electrolyser tritium balance (own construction; column liquid returns everything that the gas does not carry out of the top):

$$
M_{el}\,\frac{dx_{el}}{dt} = F_f\,x_f - G\,y_t - G_{ISS}\,y_b - \lambda_d\,M_{el}\,x_{el}
$$

::source[own construction]{status=own}

Release to the stack as HT with the vented hydrogen (own construction):

$$
\dot{n}_{T,stack} = G\,\frac{x_{el}}{\alpha_{el}\,\mathrm{DF}}
$$

::source[own construction]{status=own}

Steady-state concentrate balance for a volume-reduction plant, as given in [Shmayda 2019, Eq. 2]:

$$
L_c = L_f\,\frac{x_f}{x_c}
$$

::source[Shmayda 2019, eq. 2 (OSTI accepted manuscript)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `F_f` | tritiated water feed | ~20 kg/h (ITER); 150 t/yr capacity | [ITER PDD 2001, 3.1]; [Iwai 2002] |
| `L` | clean water fed to column top | ~20 kg/h (ITER) | [ITER PDD 2001, 3.1] |
| `G_ISS` | hydrogen side stream to ISS | 280 mol/h (ITER) | [ITER PDD 2001, 3.1] |
| `x_f` | feed activity | < 10 Ci/kg to column; 100 to 500 Ci/kg direct to electrolyser | [ITER PDD 2001, 3.1] |
| `alpha_col` | H2/H2O tritium separation factor in column, light water | 4.9 at 60 C | [Shmayda 2019] |
| `alpha_el` | electrolyser separation factor, light water | 5 at 60 C | [Shmayda 2019] |
| `alpha_col`, `alpha_el` | same, heavy water (D/T) | 1.55 and 2 at 60 C | [Shmayda 2019] |
| `lambda` | gas to liquid molar ratio | 2 (worked example); 1.05 to 1.33 (heavy water runs) | [Shmayda 2019] |
| `HETP` | height of a theoretical plate | 0.30 m unit height (ITER design, from Fugen); 0.35 m (EU-DEMO model) | [Iwai 2002]; [Schwenzer 2022] |
| `N` | theoretical stages | 22 to 23 (EU-DEMO model) | [Schwenzer 2022] |
| `H` | column height | 8 m (TLK TRENTA); 3.9 m (Shmayda example); 17 to 25 m (heavy water) | [KIT TLK web page]; [Shmayda 2019] |
| `M_el` | electrolyser liquid holdup | 0.038 m3 per 30 Nm3/h module, i.e. 1.27e-4 m3 per Nm3/h | [Schwenzer 2022], quoting [Iwai 2002] |
| column liquid holdup | fraction of packed volume | 5 vol% | [Schwenzer 2022] |
| inventory check | WDS tritium inventory | 35 g (WCLL) or 31.5 g (HCPB) EU-DEMO upper bound; of which electrolyser 1.65 or 1.55 g; ITER EDA figure 15 g | [Schwenzer 2022]; [Petti 2001] |
| DF check | measured or design detritiation factor | 35 per pass, 97 % (Wolsong LPCE, 100 kg/h); up to 5e7 (25 m heavy-water CECE at G/L = 1) | [Ahn 2006]; [Shmayda 2019] |

Consistency check (my arithmetic): [Shmayda 2019] states that 0.7 m of extra column cuts the top activity tenfold at lambda = 2. With alpha_col = 4.9 this is ln(10)/ln(2.45) = 2.6 stages, so HETP is about 0.27 m, close to the 0.30 m ITER unit height.

What it shows that a residence time cannot: the stack release depends exponentially on column height and on G/L, so throughput and emissions trade off explicitly. The electrolyser concentration builds up over time and sets both the inventory and the emission, which a fixed tau cannot represent. Deuterium build-up lowering DF [Busigin 2014] could be added through alpha.

Main limitation: the column is assumed to be at steady state and at equilibrium-stage efficiency. Real columns need a long time to establish the profile, and a trip destroys it [Shmayda 2019]. A temperature correlation for alpha was not obtained in this session (see Unverified leads).

### Candidate B: few-node dynamic equilibrium-stage column

Idea: split the column into a handful of stages, each with a liquid holdup, so the concentration profile has its own dynamics. The electrolyser is the bottom node.

State variables: `x_n` liquid tritium fraction on stage n (n = 1..N), plus `x_el`.

Stage balance with gas in equilibrium with the stage liquid (own construction from the standard equilibrium-stage model; stages numbered upward):

$$
h_n\,\frac{dx_n}{dt} = L\,(x_{n+1} - x_n) + G\,(y_{n-1} - y_n) - \lambda_d\,h_n\,x_n
$$

::source[own construction]{status=own}

Stage equilibrium (definition of the separation factor at trace tritium):

$$
y_n = \frac{x_n}{\alpha_{col}}
$$

::source[own construction]{status=own}

The Wolsong design model refines each section into a catalyst bed with an efficiency and a hydrophilic bed with its own number of stages, with separate gas/vapour and vapour/liquid separation factors [Ahn 2006]. The equations of that paper were not legible in the extracted text, so they are not reproduced here.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `h_n` | liquid holdup per stage | 5 vol% of stage volume | [Schwenzer 2022] |
| column cross section | EU-DEMO sizing | 10.9 m2 (WCLL), 10.75 m2 (HCPB) | [Schwenzer 2022] |
| catalyst rate constant | Wolsong design requirement | 2.0e-4 mol(D2)/s/g(pellet) | [Ahn 2006] |
| operating point | Wolsong recycle test | 60 C, 135 kPa(abs) | [Ahn 2006] |
| vapour/liquid alpha | HTO liquid over vapour | about 1.09 at 303 K (Van Hook fit) | [Matsumoto 2024] |

What it shows that a residence time cannot: start-up time of the profile, breakthrough at the top after a feed step, and recovery after a trip. [Shmayda 2019] reports the profile was re-established only after about 3 t of water was processed.

Main limitation: N extra states and stiffer dynamics. Stage efficiency, catalyst deactivation and axial mixing, which matter in practice, still need lumping into HETP.

A full two-film mass-transfer model with water-vapour back-mixing exists [Busigin 2014] but belongs to a level above L1.

Recommendation: start with Candidate A, because one state plus an algebraic DF already links column height, G/L and electrolyser holdup to the stack release.

## Unverified leads

- Temperature dependence of the H2/H2O tritium separation factor. Ovcharov A.V., "More Precise Values of Separation Factors in Water-Hydrogen Isotopic Exchange for Modeling of Combined Electrolysis and Catalytic Exchange Process", Fusion Science and Technology 71(3), 333-338, 2017, https://doi.org/10.1080/15361055.2016.1273693 was confirmed to exist and is said (search snippet) to give polynomial fits. The publisher page returned 403, so no coefficients were seen. Only the single values at 60 C above are verified. A 1943 J. Chem. Phys. paper measuring HT + H2O = H2 + HTO from 289 to 576 K (DOI 10.1063/1.1723864 per a search summary) was not opened either.
- The column height formula of [Shmayda 2019, Eq. 1] (attributed there to Bruggeman et al., IAEA-SM-245/52, 1980) reads h = HETP ln[(x_el / (alpha_el y_t)) (alpha_col - lambda) / (alpha_col - 1)] / ln(alpha_col / lambda). The page uses the Kremser form instead.
- TRENTA and TLK column performance (HETP, mass transfer coefficients): Cristescu et al., Fusion Engineering and Design 69, 109-113, 2003 is listed in the KIT repository (https://publikationen.bibliothek.kit.edu/110051856) with a 2 m by 58 mm glass column in its abstract (search snippet). Full text and HETP numbers not seen.
- Darlington TRF capacity and detritiation factor: not found in any opened source. Only the process type is confirmed.
- Wolsong plant prediction paper: Song K.M. et al., Fusion Science and Technology 48, 290-293, 2005 appears only in another paper's reference list (search snippet).
- Andreev B.M. et al., Fusion Technology 28(3P1), 515, 1995 (https://doi.org/10.13182/FST95-A30454) is the packing-data source used by [Schwenzer 2022]. Seen only in that reference list.
- [Ahn 2006] reports that the calculated LPCE detritiation factor rises steeply with temperature. The stage equations behind this were illegible in extraction, so the mechanism is not reproduced here.
- I did not confirm from an ITER source that the final ITER WDS design matches the 2001 values quoted above.

## References

- [Ahn 2006] Ahn D.-H., Paek S., Choi H.-J., Kim K.-R., Chung H., Yim S.P., Lee M.S., "Development of Water Detritiation Process Using the Hydrophobic Platinum Catalyst", WM'06 Conference, Tucson AZ, paper 6083, 2006. https://archivedproceedings.econference.io/wmsym/2006/pdfs/6083.pdf (full text read)
- [Busigin 2014] Busigin A., "Comparison of Water-Hydrogen Catalytic Exchange Processes Versus Water Distillation for Water Detritiation", Tritium Focus Group Meeting, Aiken SC, April 2014 (slides). https://www.energy.gov/sites/prod/files/2015/09/f26/13%20-%20Anthony%20Busigin%20-%20Mass%20Transfer%20Model%20Liquid%20Phase%20Catalytic%20Exchange%20Column%20Simulation.pdf (full text read)
- [Cristescu 2008] Cristescu I. et al., "Experiments on Water Detritiation and Cryogenic Distillation at TLK; Impact on ITER Fuel Cycle Subsystems Interfaces", Fusion Science and Technology 54(2), 440-445, 2008. https://doi.org/10.13182/FST08-A1849 (abstract only)
- [ITER PDD 2001, 3.1] ITER, "Plant Description Document, Chapter 3.1 Tritium Plant and Detritiation", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Iwai 2002] Iwai Y., Misaki Y., Hayashi T., Yamanishi T., Konishi S., Nishi M., Ninomiya R., Yanagimachi S., Senrui S., Yoshida H., "The Water Detritiation System of the ITER Tritium Plant", Fusion Science and Technology 41(3), 1126-1130, 2002. https://doi.org/10.13182/FST02-A22759 (full text read)
- [KIT TLK web page] KIT Tritium Laboratory Karlsruhe, "TRENTA (Water detritiation and cryogenic distillation)", web page. https://www.tlk.kit.edu/english/84.php
- [Matsumoto 2024] Matsumoto T., Sakuragawa C., Mu T., Tachibana K., Ishihara M., Tomita M., Sugimoto H., "Removal of tritiated water molecules by isotope exchange reaction between H2O vapor and tritium water", Heliyon 10(15), e33956, 2024. https://doi.org/10.1016/j.heliyon.2024.e33956 (full text read, open access; quotes the Van Hook 1968 fit as its eq. 2)
- [Perevezentsev 2009] Perevezentsev A.N., Bell A.C., Andreev B.M., Rozenkevich M.B., Pak Yu.S., Ovcharov A.V., "Wet Scrubber Column for Air Detritiation", Fusion Science and Technology 56(4), 1455-1461, 2009. https://doi.org/10.13182/FST56-1455 ; open copy https://scientific-publications.ukaea.uk/wp-content/uploads/Published/FusionSTVOL56P1455.pdf (full text read)
- [Petti 2001] Petti D., "Tritium Safety Issues", Tritium Town Meeting, Livermore CA, 7 March 2001 (slides). https://aries.pppl.gov/LIB/MEETINGS/0103-ARIES-TTM/Petti.pdf (full text read)
- [Schwenzer 2022] Schwenzer J.C., Day C., Giegerich T., Santucci A., "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675, 2022. https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Shmayda 2019] Shmayda W.T., Shmayda C.R., Torres J., "Tritium Extraction from Water", Fusion Science and Technology, 2019 (volume and pages not seen). https://doi.org/10.1080/15361055.2019.1658482 ; accepted manuscript https://www.osti.gov/servlets/purl/1574950 (full text read as accepted manuscript; equation numbers may differ from the journal version)
- [Sood 1985] Sood S.K., Sissingh R.A.P., Kveton O.K., "Removal and Immobilization of Tritium from Ontario Hydro's Nuclear Generating Stations", Fusion Technology 8(2), 2478-2485, 1985. https://doi.org/10.13182/FST85-A24651 (abstract only)
