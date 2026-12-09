---
id: FC-7
title: "Isotope adjustment / isotope rebalancing"
order: 70
status: notes
summary: "This function makes sure the fuel sent to the plasma has the commanded D:T ratio and little protium. Burn-up, separate deuterium injection and outgassing all push the recycled gas off target."
receives: "Recycled hydrogen from direct recycling and exhaust processing, tritium-rich product from isotope separation, bottled deuterium"
sends: "Fuel at the commanded D:T ratio to the fuelling system (FC-2); a protium-rich side stream to isotope separation"
---
## What it is

This function makes sure the fuel sent to the plasma has the commanded D:T ratio and little protium. Burn-up, separate deuterium injection and outgassing all push the recycled gas off target [Shaw 2017; Schwenzer 2024]. EU-DEMO requires fuel protium below 1 % [Day 2022].

The inputs are recycled hydrogen from direct recycling and exhaust processing, tritium-rich product from isotope separation, and bottled deuterium [Schwenzer 2024]. The output is fuel at the set composition for pellet injection and gas puffing. A small protium-rich side stream leaves toward the outer-loop isotope separation system [Schwenzer 2024].

Two mechanisms do the work. The first is simple blending in buffer and mixing vessels, with make-up flows metered under composition control [Schwenzer 2024; ITER PDD 2001]. The second is a small separation unit on a bleed of the recycle flow. EU-DEMO calls it isotope rebalancing and protium removal (IRPR). Its reference technology is membrane-coupled temperature swing absorption, with cryogenic distillation as fall-back [Day 2022]. Two columns with opposite isotope effects are thermally cycled against each other [Day 2022; Schwenzer 2024].

## L1 candidates

### Candidate A: well-mixed buffer and mixing vessels with composition control

Idea: each vessel is an isothermal ideal-gas volume with a pressure state and composition states. Make-up flows of deuterium and tritium-rich gas are chosen to hold pressure and isotopic ratio. This is a published control-oriented model [Gómez-Pérez 2026] and matches the gas-volume blocks of [Schwenzer 2024, sections 4.3.7 and 5.2.1].

State variables: vessel pressure P and mole fractions x_i of H2, HD, HT, D2, DT, T2 (or just atomic fractions of H, D, T) per vessel.

Pressure dynamics of a vessel from the total mole balance, generic form of [Gómez-Pérez 2026, eqs. 1-6], with the valve flows (printed there as rho_g F) counted in the molar flow sums:

$$
\frac{dP}{dt} = \frac{R T}{V}\left(\sum_{\mathrm{in}} \dot n_{\mathrm{in}} - \sum_{\mathrm{out}} \dot n_{\mathrm{out}}\right)
$$

::source[Gómez-Pérez 2026, eqs. 3-6]{status=verified}

Composition dynamics, generic form of [Gómez-Pérez 2026, eqs. 7-13], valve flows again counted in the sums:

$$
\frac{dx_i}{dt} = \frac{R T}{V P}\left(\sum_{\mathrm{in}} x_{i,\mathrm{in}}\,\dot n_{\mathrm{in}} - x_i \sum_{\mathrm{out}} \dot n_{\mathrm{out}}\right) - \frac{x_i}{P}\,\frac{dP}{dt}
$$

::source[Gómez-Pérez 2026, eqs. 10-13]{status=verified}

Controlled quantity, the isotopic ratio [Gómez-Pérez 2026, eq. 45]:

$$
IR = \frac{x_T}{x_D}
$$

::source[Gómez-Pérez 2026, eq. 45]{status=verified}

Supply from a hydride storage bed as a first-order lag on the demand signal U [Gómez-Pérez 2026, eqs. 14-15]:

$$
N(s) = \frac{\kappa}{\tau s + 1}\,U(s)
$$

::source[Gómez-Pérez 2026, eq. 15]{status=verified}

Inter-vessel valve flow in the choked regime [Gómez-Pérez 2026, eq. 18], as printed, with the last factor outside the square root; the subsonic branch and a smooth blend are eqs. 17 and 19 of the same paper:

$$
F_c = C_d\,\alpha\,A\,\frac{P_{\mathrm{up}}}{\sqrt{\omega}\,\rho_g}\sqrt{\frac{\gamma}{R T}}\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{\gamma-1}}
$$

::source[Gómez-Pérez 2026, eq. 18]{status=verified}

Isotopic equilibrium used to turn atomic fractions into the six molecules [Gómez-Pérez 2026, eqs. 40-42; Schwenzer 2024, eq. 4.9]:

$$
K_{DT} = \frac{C_{DT}^{2}}{C_{D_2}\,C_{T_2}} = a_{DT}\,\exp\!\left(-\frac{b_{DT}}{T}\right)
$$

::source[Gómez-Pérez 2026, eq. 42]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V | buffer vessel volume | 1 m^3 | [Schwenzer 2024, section 5.2.1 and Table A.1] |
| p_low, p_high | buffer pressure thresholds | 0.7 bar; 1.0 bar in the stand-alone test, 1.5 bar in the reference table | [Schwenzer 2024, section 5.2.1; Table A.1] |
| T | operating temperature | 300 K | [Schwenzer 2024, Table A.1] |
| - | make-up and discharge flow | 0.05 mol/s and 0.1 mol/s | [Schwenzer 2024, Table A.1] |
| IR set-point | D/T ratio of the fuel | 1.0, held within 1 % by the mixers | [Schwenzer 2024, section 5.2.1] |
| - | fuel demand at flat-top | 380 Pa m^3/s pellets plus 50 Pa m^3/s gas puffing | [Schwenzer 2022; Schwenzer 2024] |
| - | recycle inputs at flat-top | 350 Pa m^3/s from direct recycling, 90 Pa m^3/s from the inner tritium plant loop | [Schwenzer 2024, section 5.2.1] |
| - | tritium-rich make-up composition | 50 % T2, 50 % DT | [Schwenzer 2024, section 5.2.1] |
| x_H limit | protium in fuel | below 1 % | [Day 2022] |
| eta | direct-recycling separation yield | 0 to 0.8 | [Gómez-Pérez 2026; Schwenzer 2024, Table A.1] |
| - | pellet system transport delay | 30 s | [Gómez-Pérez 2026] |
| gamma | specific heat ratio of hydrogen | 1.4 | [Gómez-Pérez 2026] |
| - | ITER blending practice | bed outputs mixed, proportions metered by mass flow controllers | [ITER PDD 2001] |
| - | reference volumetric flow temperature | 273.15 K (so 1 Pa m^3/s is 4.40e-4 mol/s, my conversion) | [Schwenzer 2022] |

What it shows that a residence time cannot: the delivered D:T ratio and its transient after a composition step, pressure swings, and how often make-up or over-pressure discharge is triggered. It shows protium build-up as the recycled fraction rises: the fed protium fraction climbs from about 0 to 0.067 as the yield goes from 0 to 0.8 while tritium drawn from storage falls [Gómez-Pérez 2026, Table 2]. Vessel volume sets the response time [Schwenzer 2024, section 5.2.1].

Main limitation: it blends but does not separate, so protium only leaves if a separation block (Candidate B) is attached. The gains and time constants of the hydride-bed lag are not tabulated in the part of [Gómez-Pérez 2026] I read. The paper is a 2026 preprint, not yet peer reviewed.

### Candidate B: bleed-and-separate rebalancing unit (algebraic split plus cyclic hold-up)

Idea: only a fraction of the recycle flow needs to pass through the separation unit. That fraction follows from an atom balance on the imbalance to be removed. The unit itself is a split-factor separator with a hold-up set by its cycle time.

State variables: tritium inventory of the columns I_col and of the feed and product buffer tanks; optionally the protium fraction of the circulating fuel.

Fraction of the circulating fuel that must be processed, the largest over the isotopes i = H, D, T, with imbalance source Delta F_i and tolerated atomic fraction z_i [Schwenzer 2024, eq. 2.2]:

$$
R_i = \max\left(\frac{\Delta F_i}{z_i\,F_{\mathrm{fuel}} + \Delta F_i}\right) \quad (i = \mathrm{H, D, T})
$$

::source[Schwenzer 2024, eq. 2.2]{status=verified}

Equivalent "split before separation" heuristic for an exhaust with X of isotope A, X + delta of isotope B and alpha of protium (mol/h) [Shaw 2017]:

$$
F = \frac{\delta}{X+\delta}\left(2X + \delta + \alpha\right)
$$

::source[Shaw 2017, p. 6 of the preprint, unnumbered]{status=verified}

Protium removal condition, beta being the protium ingress rate [Shaw 2017]:

$$
x_H\,F = \frac{\alpha\,\delta}{X+\delta} \ge \beta
$$

::source[Shaw 2017, p. 6 of the preprint, unnumbered]{status=verified}

Column inventory of the semi-continuous process from a global material balance; [Schwenzer 2022, p. 668] gives the steps and numbers in words, the formula is own construction:

$$
I_{\mathrm{col}} = F\,x_{T}\,\frac{t_{\mathrm{cycle}}}{f_{\mathrm{exch}}}
$$

::source[own construction, built on Schwenzer 2022 p. 668]{status=own}

Dynamic form with heavy and light product split (own construction, L0 form with a physically derived residence time):

$$
\frac{dI_{\mathrm{col}}}{dt} = F\,x_{T,\mathrm{feed}} - \frac{f_{\mathrm{exch}}}{t_{\mathrm{cycle}}}\,I_{\mathrm{col}}
$$

::source[own construction]{status=own}

Sorbent equilibrium that drives the swing, integral van 't Hoff form [Schwenzer 2024, eq. 4.18]; see the caveat on the pressure reference below:

$$
\ln\!\left(\frac{p^{*}}{\mathrm{Pa}}\right) = -\frac{a}{R T} + \frac{b}{R}
$$

::source[Schwenzer 2024, eq. 4.18]{status=verified}

Absorption and desorption rate in the column, first-order in the pressure difference [Schwenzer 2024, eq. 4.22]:

$$
\Phi_i = k\, dV\,\left(p_i - p_i^{*}\right)
$$

::source[Schwenzer 2024, eq. 4.22]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| F | flow through the IRPR columns | 11.1 Pa m^3/s | [Schwenzer 2022] |
| t_cycle | cycle time | 2380 s (30-60 min for comparable systems) | [Schwenzer 2022] |
| f_exch | column inventory exchanged per cycle | 8 % | [Schwenzer 2022] |
| - | resulting residence time | 29 750 s | [Schwenzer 2022] |
| x_T feed | tritium mole fraction of the feed | 0.495 | [Schwenzer 2022] |
| I_col | column tritium inventory | 433.7 g | [Schwenzer 2022] |
| I_tanks | feed, heavy, light buffer tanks | 74.1, 43.7, 5.1 g in 0.15, 0.075, 0.015 m^3 | [Schwenzer 2022, Table III] |
| I_IRPR | whole system block | 556 g | [Schwenzer 2022] |
| R_H* | reference processed fraction for rebalancing | 0.025 | [Schwenzer 2024, Table 6.2] |
| - | light-product share and protium enrichment | 15 % of throughput carries six times the protium of the heavy product | [Schwenzer 2024, section 5.2.5] |
| - | protium response time | first appears after about 2 h, steady after about 12 h | [Schwenzer 2024, section 5.2.5] |
| - | columns | 2.0 m long, 0.1 m diameter, 100 in parallel; Pd column 273-350 K, TiMn column 230-280 K | [Schwenzer 2024, Table A.1] |
| - | max column pressure when desorbed | 4.2 bar | [Schwenzer 2024, section 5.2.5] |
| a, b for Pd | van 't Hoff constants, H / D / T | 39.0 / 35.3 / 33.3 kJ/mol; 92.5 / 93.4 / 91.6 J/mol/K | [Schwenzer 2024, Table B.8] |
| a, b for TiMn | same, inverse isotope effect; T extrapolated | 23.16 / 27.02 / 29.95 kJ/mol; 99.93 / 109.04 / 115.96 J/mol/K | [Schwenzer 2024, Table B.8] |
| beta | protium ingress, outgassing plus air leaks | 1.64e-3 Pa m^3/s (2.44e-3 mol/h) | [Shaw 2017] |
| - | torus outgassing in the simulator | 1e-4 mol/s with 1 % H2 | [Schwenzer 2024, Table A.1] |
| - | share of exhaust that needs processing | below about 10 % | [Shaw 2017] |

Caveat on the van 't Hoff constants: the thesis writes the left side as ln(p*/Pa). The palladium numbers only give a sensible plateau (about 1 kPa at 300 K) if the reference pressure is 1 bar. That is my own check; confirm before use.

What it shows that a residence time cannot: how much of the loop must be processed for a given imbalance or protium source, and why inventory grows when the cycle slows. It gives the steady protium level of the fuel as a balance between ingress and removal. Inventory scales linearly with the protium load [Schwenzer 2022].

Main limitation: the split factors are inputs. Predicting them needs the 1-D cycled-column model of [Schwenzer 2024]. The idealised split assumes perfect separation [Shaw 2017].

### Which to start with

Start with Candidate A, because the delivered D:T ratio is the commanded output of this block and the vessel equations are fully specified, then attach Candidate B as its protium sink.

## Unverified leads

- The journal version of [Shaw 2017]: Crossref lists the same title in Fusion Engineering and Design 141 (2019), https://doi.org/10.1016/j.fusengdes.2019.02.083. It was not opened; the equations were read in the preprint.
- [Day 2022] cites a dedicated paper on the membrane-coupled temperature swing absorption process and its materials (its reference 66). I did not identify or open it.
- The time constant and gain of the hydride-bed lag in [Gómez-Pérez 2026] are said to be identified from [Schwenzer 2024]. I did not find the numbers.
- The TiMn isotherm data are unpublished measurements reprinted in [Schwenzer 2024, Figure B.1]. Day 2022 instead names a Ti40Cr60 alloy; the final sorbent pair is open.
- Abdou 2021 discusses 50-50 DT fuelling by gas and pellets (found by text search, not used here). Coleman 2019 was searched and does not discuss the fuelling D:T ratio or the plasma isotope mix.

## References

- [Gómez-Pérez 2026] C. A. Gómez-Pérez, M. van Berkel, L. Özkan, "Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO", arXiv:2607.10866 (2026). https://arxiv.org/abs/2607.10866 (preprint, full text read)
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675 (2022). https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179, 113139 (2022). https://doi.org/10.1016/j.fusengdes.2022.113139 (full text read)
- [Shaw 2017] R. C. R. Shaw, B. Butler, "Applicability of a Cryogenic Distillation System for D-T Isotope Rebalancing and Protium Removal in a DEMO Power Plant", EUROfusion preprint WPTFV-PR(17) 18065 (2017), submitted to Fusion Engineering and Design. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPTFVPR17_18065_submitted.pdf (full text of the preprint read; the intermediate equation for x_B is printed there with a missing plus sign, the flow formula above is the line that follows it)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Day 2019] C. Day, B. Butler, T. Giegerich, B. Ploeckl, S. Varoutis, "A smart three-loop fuel cycle architecture for DEMO", Fusion Engineering and Design 146, 2462-2468 (2019). https://doi.org/10.1016/j.fusengdes.2019.04.019 (not opened; background, cited through Schwenzer 2022 and Gómez-Pérez 2026)
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141, 79-90 (2019). https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read; background)
