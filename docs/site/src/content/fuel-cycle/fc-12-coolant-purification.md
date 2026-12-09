---
id: FC-12
title: "Coolant purification system"
order: 120
status: notes
summary: "The coolant purification system (CPS) keeps tritium in the primary coolant low. Tritium reaches the coolant by permeation from the blanket and plasma-facing walls."
receives: "A slip stream of primary coolant carrying permeated tritium"
sends: "Cleaned coolant back to the loop; the removed tritium to water detritiation (FC-15) or the inner fuel cycle"
---
## What it is

The coolant purification system (CPS) keeps tritium in the primary coolant low. Tritium reaches the coolant by permeation from the blanket and plasma-facing walls. Left alone it builds up and permeates through the steam generator.

A small slip stream of coolant is taken from the main loop. It returns cleaned. The removed tritium leaves as tritiated water or hydrogen gas, sent to water detritiation or the inner fuel cycle [Narcisi 2024].

For helium, the reference process oxidises hydrogen isotopes on copper oxide beds. The water formed is then adsorbed on zeolite molecular sieve beds, regenerated in batches. An alternative sorbs hydrogen directly on non-evaporable getter beds [Schwenzer 2023]. An ARC-class plant has no separate coolant; there this block applies to a secondary loop or a double-wall sweep gas [Meschini 2023].

## L1 candidates

### Candidate A - Well-mixed coolant loop with a bypass CPS of fixed efficiency

**Idea.** The coolant loop is one node with mass-averaged tritium concentration. A fraction alpha of the loop flow passes through a CPS that removes a fraction eta. This is the CPS model of the FUS-TPC code. A steady-state sizing rule of the same kind is used for the EU-DEMO helium CPS.

**State variable.** Coolant tritium concentration C^c (mol per kg coolant), per chemical form if needed.

**Equations.** Loop balance for the HT form [Franza 2013, eq. 3.1]:

$$
\frac{dC_{HT}^{c}}{dt} = \frac{\Phi_{perm}^{CP} + \Phi_{imp}^{FW} - \Phi_{perm}^{SG} - \dot\Delta_{HT}^{c} - \Phi_{leak,HT}^{c} - \Phi_{CPS}^{HT}}{m_{He}^{c}}
$$

::source[Franza 2013, eq. 3.1]{status=verified}

Mixing of treated and untreated flow, with the loop concentration taken as the mean of blanket inlet and outlet values [Franza 2013, eq. 3.5]:

$$
C_i^c = \frac{C_{inl,i}^c + C_{out,i}^c}{2}
$$

::source[Franza 2013, eq. 3.5]{status=verified}

$$
C_{inl,i}^c = \left( 1 - \alpha_{CPS} \right) C_{out,i}^c + \alpha_{CPS} \left( 1 - \eta_{CPS}^i \right) C_{out,i}^c
$$

::source[Franza 2013, eq. 3.5]{status=verified}

CPS removal rate [Franza 2013, eq. 3.6]:

$$
\Phi_{CPS}^i = W_{He}^c \, \frac{2 \alpha_{CPS} \eta_{CPS}^i}{2 - \alpha_{CPS} \eta_{CPS}^i} \, C_i^c
$$

::source[Franza 2013, eq. 3.6]{status=verified}

Required CPS flow for a target coolant concentration c_0, given a permeation rate into the coolant F_T,p and total loop flow F_PHTS [Narcisi 2024, eq. 1]:

$$
F_{CPS} = \frac{F_{T,p}}{\eta_{CPS} \left( c_0 - \dfrac{F_{T,p}}{F_{PHTS}} \right)}
$$

::source[Narcisi 2024, eq. 1]{status=verified}

Steady coolant concentration when the CPS is the only sink (**my own rearrangement** of the Franza balance, with Phi_in the total permeation into the coolant):

$$
C_{ss}^c = \frac{\Phi_{in}}{W_{He}^c} \, \frac{2 - \alpha_{CPS} \eta_{CPS}}{2 \alpha_{CPS} \eta_{CPS}}
$$

::source[own construction, built on Franza 2013 eq. 3.1 and eq. 3.6]{status=own}

For small alpha times eta this reduces to Phi_in / (alpha eta W), and the loop time constant is m_He / (alpha eta W). Both follow from the same balance.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| eta_CPS | CPS removal efficiency, HCPB study | 0.95 | [Franza 2013, Table 4-3] |
| alpha_CPS | fraction of coolant flow sent to CPS, HCPB study | 0.1 % | [Franza 2013, Table 4-3] |
| eta_CPS | conservative design value, EU-DEMO helium CPS | 0.90 (close to 1 expected) | [Narcisi 2024] |
| eta_CPS | requirement met by both process variants in simulation | 90 % (from abstract) | [Schwenzer 2023] |
| F_PHTS | total helium primary flow, EU-DEMO HCPB | 1777.76 kg/s | [Narcisi 2024] |
| F_CPS | helium flow routed to CPS | 1.297 kg/s, about 0.7 % of primary flow | [Narcisi 2024] |
| F_T,p | blanket tritium permeation into coolant | 0.36 g/d | [Narcisi 2024, Table 1] |
| p_HT target | HT partial pressure allowed in coolant | 0.04 Pa | [Narcisi 2024, Table 1; Schwenzer 2023] |
| H2 addition | protium added to coolant | 640 Pa [Narcisi 2024]; 80, 300 or 1000 Pa under study [Schwenzer 2023] | - |
| p_He | helium coolant pressure | 8 MPa | [Schwenzer 2023] |
| eta (experiment) | hydrogen removal by CuO plus zeolite beds, HYDREX facility | 96 % (from abstract) | [Narcisi 2025] |

**What it shows that a residence time cannot.** The coolant concentration becomes a predicted quantity. It scales as 1/(alpha eta), which is the trade between CPS size and steam-generator losses. The loop time constant follows from coolant mass and CPS flow. Franza's sensitivity study identified the recirculation fraction as an especially influential parameter [Franza 2013].

**Main limitation.** eta is a fixed number, independent of concentration, bed loading and chemical form. The mean-of-inlet-and-outlet closure is an approximation. Isotope exchange and co-permeation with added H2 are outside this candidate.

### Candidate B - Candidate A plus a lumped sorption bed with batch regeneration

**Idea.** Replace the fixed efficiency by a bed whose loading grows until breakthrough, then is regenerated. The published process models use a linear-driving-force uptake law along a discretised bed. One or a few bed nodes give the L1 version; that reduction is **my own construction**.

**State variables.** Coolant concentration, bed loading q (mol per kg sorbent), and a bed mode (adsorbing or regenerating).

**Equations.** Linear driving force uptake [Narcisi 2024, eq. 4]:

$$
\frac{\partial q}{\partial t} = k_{LDF} \left( q^* - q \right)
$$

::source[Narcisi 2024, eq. 4]{status=verified}

Here q* is the loading in equilibrium with the local gas composition. [Schwenzer 2023] describes the same first-order law in words, with a combined film and intraparticle (Glueckauf) coefficient, and uses Sieverts' law for the getter equilibrium.

Single-node bed efficiency (**own construction**: uptake rate divided by tritium feed rate, with m_bed the sorbent mass, F the molar feed and y_in the inlet mole fraction):

$$
\eta_{CPS}(t) = \frac{m_{bed} \, k_{LDF} \left( q^*(y_{in}) - q \right)}{F \, y_{in}}
$$

::source[own construction, built on Narcisi 2024 eq. 4]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| k_LDF | linear-driving-force coefficient | computed from film and pore diffusion; no single value quoted | [Narcisi 2024; Schwenzer 2023] |
| bed void fraction | zeolite bed | 0.37 | [Narcisi 2024] |
| regeneration efficiency | zeolite bed, studied procedure | 74.4 % (from abstract) | [Narcisi 2024] |
| CuO bed temperature | oxidation step | 300 C | [Narcisi 2024] |
| bed discretisation used in the reference model | axial elements | 80 | [Schwenzer 2023] |

**What it shows that a residence time cannot.** Tritium held up in the beds, its batch release to the water detritiation system, and loss of efficiency near breakthrough. These set a periodic load on the inner fuel cycle.

**Main limitation.** A single node smears the breakthrough front, so timing of breakthrough is wrong unless several nodes are used. Isotherm data (q*) must be taken from the cited papers; I did not extract them.

**Recommendation.** Start with candidate A, because its two parameters (bypass fraction and efficiency) are exactly the ones design studies quote, and it already yields the coolant concentration that FC-13 needs.

## Unverified leads

- Water coolant CPS: the Energies 2023 paper above is the obvious source for the water-cooled case (target activity, bypass flow, distillation or electrolysis options). The paper is now held and covers these topics (target activities of 0.21 to 27 Ci/kg, a bypass of a fraction of the primary flow to the CPS, water distillation and combined electrolysis); no numbers from it are used on this page yet.
- Tosti et al. (reference 14 of Narcisi 2024) is cited there as the origin of the bed dimensioning procedure. I did not identify or open it.
- Spagnuolo et al., "Integration ..." (https://pure.mpg.de/pubman/item/item_3326331_4/component/file_3326532/Spagnuolo_Integration.pdf) appeared in search as a DEMO integration paper touching the CPS. The server blocked the download; title, authors and journal are unconfirmed.
- Units in Narcisi 2024 eq. 1: the paper gives F_PHTS in kg/s and c_0 as an HT concentration; I did not check which concentration units make the expression consistent.
- No published 0-D CPS model for a FLiBe or PbLi plant secondary loop was found.

## References

- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Franza 2013 (FED)] F. Franza, L.V. Boccaccini, A. Ciampichetti, M. Zucchetti. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. Fusion Engineering and Design 88 (2013). https://doi.org/10.1016/j.fusengdes.2013.05.045 (record only; one index gives pages 2444-2447, another 652-656)
- [Franza 2012] F. Franza, A. Ciampichetti, I. Ricapito, M. Zucchetti. A model for tritium transport in fusion reactor components: the FUS-TPC code. Fusion Engineering and Design 87, 299-302 (2012). https://doi.org/10.1016/j.fusengdes.2012.01.002 (record only)
- [Narcisi 2024] V. Narcisi, A. Santucci. Analysis of the integral zeolite molecular sieve process for helium CPS application. Fusion Engineering and Design 202, 114321 (2024). Read at https://iris.enea.it/bitstream/20.500.12079/82808/1/Analysis%20of%20the%20integral%20zeolite%20molecular%20sieve%20process%20for%20helium%20CPS%20application.pdf (full text read)
- [Schwenzer 2023] J.C. Schwenzer, A. Santucci, C. Day. Modeling of the HCPB helium coolant purification system for EU-DEMO: process simulations of molecular sieves and NEG sorbents. Fusion Science and Technology 79, 1208-1218 (2023). https://doi.org/10.1080/15361055.2023.2189550 (full text read, open copy at https://publikationen.bibliothek.kit.edu/1000158618)
- [Narcisi 2025] V. Narcisi, D. Diamanti, D. Martelli, A. Santucci. First experimental results of HYDREX operation in hydrogen removal from helium for fusion applications. Fusion Engineering and Design 215, 114936 (2025). https://doi.org/10.1016/j.fusengdes.2025.114936
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Narcisi 2023] V. Narcisi, A. Quartararo, I. Moscato, A. Santucci. Analysis of coolant purification strategies for tritium control in DEMO water primary coolant. Energies 16, 617 (2023). https://doi.org/10.3390/en16020617 (full text read)
