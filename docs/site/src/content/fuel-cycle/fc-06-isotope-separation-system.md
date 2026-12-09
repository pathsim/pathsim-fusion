---
id: FC-6
title: "Isotope separation system"
aka: "ISS"
order: 60
status: notes
summary: "The isotope separation system splits a mixed hydrogen stream into fractions of different isotopic composition. It rejects protium with almost no tritium and delivers tritium-rich and deuterium-rich products for fuelling."
receives: "Hydrogen isotopes from exhaust processing, water detritiation and tritium extraction"
sends: "Tritium-rich and deuterium-rich products to storage (FC-8); stripped protium to water detritiation or the stack"
---
## What it is

The isotope separation system splits a mixed hydrogen stream into fractions of different isotopic composition. It rejects protium with almost no tritium and delivers tritium-rich and deuterium-rich products for fuelling. In ITER it makes up to five products, including 50/50 and 10/90 D-T fuelling streams [ITER PDD 2001].

Feeds are pure hydrogen isotopes from exhaust processing, water detritiation, neutral beams and tritium extraction [ITER PDD 2001; Schwenzer 2024]. In EU-DEMO the system mainly treats protium-rich streams carrying tritium as HT [Schwenzer 2024]. Products go to storage or gas distribution, and the stripped protium returns to water detritiation or the stack [Schwenzer 2024; Bartlit 1978].

The reference technology is cryogenic distillation near 20 K, which exploits the vapour-pressure differences of the six isotopologues [Schwenzer 2024; Xiao 2022]. Distillation cannot split mixed molecules such as HT or DT. Room-temperature catalytic equilibrators between columns therefore reshuffle the atoms [Bartlit 1978; ITER PDD 2001]. The liquid held on the packing and in the reboilers makes the ISS a dominant tritium inventory [Schwenzer 2022; Bartlit 1978]. The main alternative is the thermal cycling absorption process (TCAP), a palladium-column chromatographic process used at Savannah River since 1994 [Xiao 2022].

## L1 candidates

Published column models are stage-by-stage codes: CRYDIS [Kinoshita 1984], a dynamic code using the Ballard-Brosilow integrator [Kinoshita 1986], FLOSHEET and its dynamic successor DYNSIM [Busigin 1988; Busigin 1995], and the Aspen Custom Modeler model of [Schwenzer 2024]. I found no published 0-D shortcut model for a hydrogen-isotope column. [Schwenzer 2024] notes that Fenske-Underwood and McCabe-Thiele apply to binary systems only. Candidate A is therefore my own construction from standard relations.

### Candidate A: Fenske-split column with physically sized hold-up (own construction)

Idea: treat each column as one hold-up whose two product compositions are tied together by a fixed separation power alpha^N between a light and a heavy pseudo-component. Size the hold-up from packing data, so inventory follows from geometry and throughput.

State variables: per column, the hold-up-averaged light-key mole fraction x_bar (or equivalently the tritium inventory); hold-up N_hold is a sized constant.

Fenske relation between distillate and bottoms at total reflux, x being the mole fraction of the more volatile component [Fenske 1932, as given on the cited encyclopedia page]:

$$
N_{\min} = \frac{\ln\!\left[\left(\dfrac{x_D}{1-x_D}\right)\left(\dfrac{1-x_B}{x_B}\right)\right]}{\ln \alpha_{\mathrm{avg}}}
$$

::source[Fenske 1932, not read]{status=unverified}

Relative volatility from pure-component vapour pressures (ideal Raoult-Dalton limit of the vapour-liquid model in [Schwenzer 2024, section 4.2.2]):

$$
\alpha_{ij} = \frac{p_i^{*}(T)}{p_j^{*}(T)}
$$

::source[own construction, built on Schwenzer 2024 eq. 4.10]{status=own}

Vapour pressure correlation for all six isotopologues [Schwenzer 2024, eq. 4.7, after Souers 1979], written here in logarithmic form:

$$
\ln\!\left(\frac{p_i^{*}}{\mathrm{Pa}}\right) = C_{1,i} - \frac{C_{2,i}}{T} + C_{3,i}\,\ln\!\left(\frac{T}{\mathrm{K}}\right)
$$

::source[Schwenzer 2024, eq. 4.7]{status=verified}

Column mass balance, as in [Schwenzer 2024, eqs. 4.28-4.29] with distillate-to-feed ratio DTF:

$$
F_{\mathrm{feed}} = F_{\mathrm{top}} + F_{\mathrm{bot}}, \qquad DTF = \frac{F_{\mathrm{top}}}{F_{\mathrm{feed}}}
$$

::source[Schwenzer 2024, eqs. 4.28-4.29]{status=verified}

Lumped dynamic species balance (own construction; close it by taking x_bar as a weighted mean of x_D and x_B and solving the Fenske relation each step):

$$
N_{\mathrm{hold}}\,\frac{d\bar{x}}{dt} = F_{\mathrm{feed}}\,z_{\mathrm{feed}} - F_{\mathrm{top}}\,x_D - F_{\mathrm{bot}}\,x_B
$$

::source[own construction]{status=own}

Liquid hold-up per theoretical stage from packing data, the three in-text relations of [Schwenzer 2022] (I_liq = V_liq rho_liq,av, V_liq = V_n h_l, V_n = HETP A) combined:

$$
I_{\mathrm{liq}} = HETP \cdot A \cdot h_l \cdot \rho_{\mathrm{liq,av}}
$$

::source[Schwenzer 2022, p. 670]{status=verified}

Total tritium inventory of a column with n stages, reboiler and condenser [Schwenzer 2022, eq. 1]:

$$
m_{T_2,\mathrm{tot}} = \left[\sum_{n}\left(I_{\mathrm{liq},n}\,x_{n,T_2} + I_{\mathrm{gas},n}\,y_{n,T_2}\right) + I_{\mathrm{liq,reb}}\,x_{\mathrm{bot},T_2} + I_{\mathrm{gas,cond}}\,y_{\mathrm{cond},T_2}\right] MW_{T_2}
$$

::source[Schwenzer 2022, eq. 1]{status=verified}

Equilibrator between columns, one relation per isotope pair plus atom balances [Schwenzer 2024, eq. 4.9]:

$$
K_{QP} = \frac{[PQ]^2}{[PP]\,[QQ]} = A_{QP}\,\exp\!\left(-\frac{B_{QP}}{T}\right)
$$

::source[Schwenzer 2024, eq. 4.9]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| C1, C2 (K), C3 | vapour pressure constants | H2: 9.64596, 83.5177, 1.98042; HD: 11.5827, 109.419, 1.57756; HT: 12.7295, 123.995, 1.3444; D2: 12.6317, 130.249, 1.38962; DT: 14.2203, 147.349, 1.0495; T2: 15.8148, 164.486, 0.707997 | [Schwenzer 2024, Table B.2] after [Souers 1979] |
| T_b | normal boiling points | H2 20.4, HD 22.1, HT 23.6, D2 23.7, DT 24.3, T2 25.0 K | [Xiao 2022] |
| alpha | ideal relative volatility at 24 K | D2/DT 1.23, DT/T2 1.23, D2/T2 1.51, H2/HD 1.53, H2/HT 1.87, HT/D2 1.24 | my own evaluation of the correlation above; not a published table |
| - | measured correction | D2/DT and D2/T2 volatilities about 5 % below the ideal ratio | [Bartlit 1978] citing [Sherman 1976] |
| - | non-ideality | ideal method over-predicts mixture vapour pressure by about 10 % at 20 K; full model within 5 % | [Schwenzer 2024, section 4.2.2] citing [Sherwood 1984] |
| HETP | height of a theoretical plate | 5 cm (TSTA 50 +/- 5 mm; ITER 5.5 cm; JET 6 cm) | [Bartlit 1978; Schwenzer 2022, Table VI] |
| h_l | liquid hold-up fraction of packing volume | 15 % (ITER 10 %, JET 14.5 %, TSTA 10-15 %) | [Schwenzer 2022, Table VI] |
| v_gas | superficial vapour velocity that sets the cross-section A | 0.1 m/s (TSTA design 89 mm/s) | [Schwenzer 2022, Table VI; Bartlit 1978] |
| - | reboiler liquid level | 10 cm (stable operation shown down to 7 cm) | [Schwenzer 2022] |
| n | equilibrium stages, columns 1-3, EU-DEMO | 42, 50, 35 | [Schwenzer 2024, Table A.1] |
| RR, DTF | reflux ratio; distillate-to-feed ratio | 4, 4, 10; 0.9895, 0.94, 0.92 | [Schwenzer 2024, Table A.1] |
| p | column pressure | 1.0e5, 0.95e5, 0.90e5 Pa (TSTA 101.35 kPa) | [Schwenzer 2024, Table A.1; Bartlit 1978] |
| N_stage, N_reb | stage and reboiler liquid hold-up, simulator case | 9.4, 2.7, 0.33 mol; 112, 32.6, 3.90 mol | [Schwenzer 2024, Table A.1] |
| N_stage, N_reb | same, inventory study (HCPB) | 22, 2.8, 2.4 mol; 294, 40.0, 33.2 mol | [Schwenzer 2022, Table VII] |
| A | column cross-sections (HCPB) | 0.082, 0.01, 0.0078 m^2 | [Schwenzer 2022, Table VII] |
| A_QP, B_QP | equilibrator constants | HD 4.075, 19.456 K; HT 4.207, 75.316 K; DT 4.518, 166.588 K; see caveat below | [Schwenzer 2024, Table B.3] |
| T_eq | equilibrator temperature | 300 K | [Schwenzer 2024, Table A.1] |
| q_decay | decay heat load on the column | 1.95 W per mol T2 | [Schwenzer 2024] citing [Pillinger 1961] |
| m_T | ISS tritium inventory | EU-DEMO 592 g (HCPB) or 613 g (WCLL); TSTA about 100 g of 170 g plant total | [Schwenzer 2022; Bartlit 1978] |
| F | feed scale | TSTA 360 mol/day; EU-DEMO 0.60 + 0.22 + 7.1e-4 mol/s | [Bartlit 1978; Schwenzer 2024, section 5.2.8] |
| - | time to steady state | product usable after about 20 h, full isotopologue steady state after more than 160 h; ITER cascade 1000 s or more | [Schwenzer 2024, section 5.2.8]; [ITER PDD 2001] |

Caveat on the equilibrator constants: the values are those printed in Table B.3 (re-read in the PDF). With them, K_DT(300 K) is 2.6 and K_HD(300 K) is 3.8. That ordering looks reversed against the mass-difference trend the thesis itself describes. Check the source of Table B.3 before use.

What it shows that a residence time cannot: product purity and tritium loss to the protium stream as functions of stage count, cut and feed composition. Inventory scales with throughput through the column cross-section and with stage count through column height. It also reproduces the observation that small composition-profile shifts change the inventory strongly [Schwenzer 2022].

Main limitation: Fenske holds at total reflux, so alpha^N is an upper bound on separation at finite reflux; use an effective stage number fitted to a stage model. Six species are squeezed into two pseudo-components, so the HT problem and the equilibrators are only approximated. The closure for x_bar is a modelling choice.

### Candidate B: equilibrium-stage dynamic column (few-node if stages are lumped)

Idea: the standard literature model. Each theoretical stage has a constant liquid hold-up, negligible vapour hold-up, and vapour in equilibrium with the liquid [Schwenzer 2024, section 4.3.6]. Same structure as [Kinoshita 1986] and [Busigin 1995]. To keep it cheap, group stages into a few compartments (my suggestion).

State variables: liquid mole fractions x_{i,n} of six isotopologues on each stage or compartment n.

Stage species balance. [Schwenzer 2024] describes it in words only. This is [Kinoshita 1986, eqs. 1-4] written out row by row for constant molal hold-up, with y = K x and no side streams:

$$
N_{l,n}\,\frac{dx_{i,n}}{dt} = L_{n-1}\,x_{i,n-1} - L_n\,x_{i,n} + V_{n+1}\,y_{i,n+1} - V_n\,y_{i,n} + F_n\,z_{i,n}
$$

::source[Kinoshita 1986, eqs. 1-4]{status=verified}

Vapour-liquid equilibrium with fugacity and activity coefficients [Schwenzer 2024, eq. 4.11, after Sherwood 1984]; set both coefficients to one for the ideal version:

$$
\phi_i\, p\, y_i = \gamma_i\, x_i\, f_i^{0}
$$

::source[Schwenzer 2024, eq. 4.11]{status=verified}

Reflux ratio as defined in the simulator, liquid returned at the top over feed [Schwenzer 2024, eq. 4.30]:

$$
RR = \frac{F_{l,0}}{F_{\mathrm{feed}}}
$$

::source[Schwenzer 2024, eq. 4.30]{status=verified}

Parameters: as in the Candidate A table; virial and interaction parameters for the non-ideal version are in [Schwenzer 2024, Tables B.5 and B.6].

What it shows that a residence time cannot: full isotopologue profiles, start-up transients, response to pulsed feeds, and the profile-dependent inventory of [Schwenzer 2022, eq. 1].

Main limitation: 35 to 50 stages times six species per column gives a stiff system [Kinoshita 1986]. Equal-molal-overflow can be badly wrong for H-T systems: one study reports a reboiler load error above 250 % [Kinoshita 1982, from abstract]. Compartment lumping needs validation against the full stage model.

### Candidate C: cyclic absorption separator (TCAP or TSA alternative)

Idea: for thermal-cycling absorption, the inventory follows from a material balance over the cycle. The column holds many cycles' worth of feed because only a small fraction is exchanged per cycle [Schwenzer 2022].

State variable: column tritium inventory I.

Effective residence time from cycle time and exchanged fraction, as used in [Schwenzer 2022], which gives the numbers in the text but no equation:

$$
\tau = \frac{t_{\mathrm{cycle}}}{f_{\mathrm{exch}}}, \qquad I = F_{\mathrm{feed}}\, x_{T}\, \tau
$$

::source[own construction, built on Schwenzer 2022 p. 668]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| t_cycle | cycle time | 30-60 min for comparable systems; 2380 s assumed for EU-DEMO | [Schwenzer 2022] citing [Heung 2011] |
| f_exch | fraction of column inventory fed and extracted per cycle | 8 % | [Schwenzer 2022] |
| tau | resulting residence time | 29 750 s | [Schwenzer 2022] |
| - | inventory benefit claimed against cryogenic distillation | factor of about 90 | [Xiao 2022] |
| - | scale-up target | up to 100 standard litres per minute | [Xiao 2022] |

What it shows that a residence time cannot: it ties the residence time to cycle time and exchanged fraction, so heat-transfer improvements translate into inventory. Published 1-D column models exist [Ducret 2001; Zhou 2014] and a rate-based version is in [Schwenzer 2024, section 4.3.2].

Main limitation: product compositions are inputs, not results. Getting them needs the 1-D column model.

### Which to start with

Start with Candidate A, because it adds purity, cut and geometry-based inventory with a handful of algebraic relations, and Candidate B can later calibrate its effective stage number.

## Unverified leads

- ITER ISS tritium inventory and column data: [Schwenzer 2022] takes its ITER packing numbers from A. Busigin et al., "ITER hydrogen isotope separation system conceptual design description", Fusion Engineering and Design 13, 77 (1990), https://doi.org/10.1016/0920-3796(90)90035-5. I did not open it and give no ITER inventory figure.
- A JAEA report titled "Derivation of Basic Equations for Rigorous Dynamic Simulation of Cryogenic Distillation Column for Hydrogen Isotope Separation" (2023) appeared in a library search result. Title only; authors and report number not confirmed. It may contain the stage equations I transcribed for Candidate B.
- I recall Yamanishi and Kinoshita papers on column cascades and on HETP in JAERI columns, and Cristescu's TRENTA facility papers. None was confirmed in this session.
- I recall Underwood and Gilliland shortcut correlations that would turn the Fenske minimum stage number into a finite-reflux estimate. Not confirmed here, so not used.
- Pressure or temperature swing absorption as an ISS option is named in [Meschini 2023, Table 2] and ranked in [Day 2022]. I found no model or data for it.
- The Table B.3 equilibrator constants are as printed in the thesis but need checking against their source, as noted above.

## References

- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675 (2022). https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Bartlit 1978] J. R. Bartlit, W. H. Denton, R. H. Sherman, "Hydrogen isotope distillation for the Tritium Systems Test Assembly", Los Alamos Scientific Laboratory, LA-UR-78-1325, Third Topical Meeting on Technology of Controlled Nuclear Fusion (1978). https://www.osti.gov/servlets/purl/6715858 (scanned full text read; its Table III was not legible in my extraction, so only values stated in the running text are used)
- [Sherman 1976] R. H. Sherman, J. R. Bartlit, R. A. Briesmeister, "Relative volatilities for the isotopic system deuterium-deuterium tritide-tritium", Cryogenics 16(10), 611-613 (1976). https://doi.org/10.1016/0011-2275(76)90198-3 (record only; result taken as quoted in Bartlit 1978)
- [Souers 1979] P. C. Souers, "Cryogenic hydrogen data pertinent to magnetic fusion energy", Lawrence Livermore National Laboratory, UCRL-52628 (1979). https://doi.org/10.2172/6205719 (full text read: the three-constant form is its eq. 21 and the constants of its liquid-vapor table match Schwenzer 2024, Table B.2)
- [Sherwood 1984] A. E. Sherwood, P. C. Souers, "Thermodynamics of Liquid Hydrogen Solutions", Nuclear Technology - Fusion 5(3), 350 (1984). https://doi.org/10.13182/FST84-A23110 (full text read)
- [Fenske 1932] M. R. Fenske, "Fractionation of straight-run Pennsylvania gasoline", Industrial and Engineering Chemistry 24(5), 482 (1932). Equation taken from https://en.wikipedia.org/wiki/Fenske_equation ; the original paper was not opened.
- [Kinoshita 1982] M. Kinoshita, Y. Naruse, "Separation Characteristics of Cryogenic Distillation Column with a Feedback Stream for Separation of Protium Tritium Systems and Tritium", Fusion Science and Technology 2(3), 410-425 (1982). https://doi.org/10.13182/FST82-A20773 (abstract only)
- [Kinoshita 1984] M. Kinoshita, "An Efficient Simulation Procedure Especially Developed for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 6(3), 574-583 (1984). https://doi.org/10.13182/FST84-A23139 (full text read)
- [Kinoshita 1986] M. Kinoshita, "Drastic Reduction of Computing Time in Dynamic Simulation for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 9(3), 492-498 (1986). https://doi.org/10.13182/FST86-A24736 (full text read)
- [Busigin 1988] A. Busigin, S. K. Sood, "FLOSHEET - A Computer Program for Simulating Hydrogen Isotope Separation Systems", Fusion Technology 14, 529 (1988). https://doi.org/10.13182/FST88-A25187 (full text read)
- [Busigin 1995] A. Busigin, S. K. Sood, "Steady State and Dynamic Simulation of the ITER Hydrogen Isotope Separation System", Fusion Technology 28(3P1), 544 (1995). https://doi.org/10.13182/FST95-A30459 (full text read)
- [Xiao 2022] X. Xiao, H. T. Sessions, R. Rabun, "Advanced Isotope Separation Technology for Fusion Fuel", Fusion Science and Technology 78(3) (2022). https://doi.org/10.1080/15361055.2021.1982331 ; accepted manuscript read at https://www.osti.gov/servlets/purl/1846758
- [Heung 2011] L. K. Heung, H. T. Sessions, X. Xiao, "TCAP Hydrogen Isotope Separation Using Palladium and Inverse Columns", Fusion Science and Technology 60(4), 1331 (2011). https://doi.org/10.13182/FST11-T39 (not opened; cited through Schwenzer 2022 and Xiao 2022)
- [Ducret 2001] D. Ducret, A. Ballanger, J. Steimetz, C. Laquerbe, O. Baudouin, P. Sere Peyrigain, "Hydrogen isotopes separation by thermal cycling absorption process", Fusion Engineering and Design 58-59, 417 (2001). https://doi.org/10.1016/S0920-3796(01)00475-6 (not opened; cited through Schwenzer 2024)
- [Zhou 2014] J. Zhou, X. Zhang, S. Hao, W. Huang, "Dynamic simulation of Thermal Cycling Absorption Process with twin columns for hydrogen isotopes separation", International Journal of Hydrogen Energy 39(25), 13873 (2014). https://doi.org/10.1016/j.ijhydene.2014.04.025 (not opened; cited through Schwenzer 2024)
- [Pillinger 1961] W. L. Pillinger, J. J. Hentges, J. A. Blair, "Tritium Decay Energy", Physical Review 121, 232 (1961). https://doi.org/10.1103/PhysRev.121.232 (not opened; value as quoted in Schwenzer 2024)
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read from https://iris.polito.it/handle/11583/2995586)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
