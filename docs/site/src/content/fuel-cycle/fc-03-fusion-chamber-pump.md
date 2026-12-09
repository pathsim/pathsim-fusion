---
id: FC-3
title: "Fusion chamber pump"
aka: "torus vacuum pumping"
order: 30
status: notes
summary: "The torus pump removes the exhaust gas from the divertor region. It holds the neutral pressure during the burn so that helium ash is flushed out."
receives: "Neutral exhaust gas from the divertor at about 1 to 10 Pa (FC-1)"
sends: "Compressed gas to the secondary pumps (FC-9); with direct internal recycling, pure hydrogen isotopes to FC-4"
---
## What it is

The torus pump removes the exhaust gas from the divertor region. It holds the neutral pressure during the burn so that helium ash is flushed out. Between pulses it pumps the vessel down to a clean base pressure [Day 2022].

Neutral gas at about 1 to 10 Pa goes in: unburnt D and T, helium, seeding gases and impurities [Haertl 2022]. Compressed gas at a higher pressure goes out to the roughing pumps. With direct internal recycling, a second outlet carries pure hydrogen isotopes (see FC-4).

Two technology families exist. ITER uses cryosorption pumps that freeze gas onto charcoal-coated 4.5 K panels and must be warmed up to release it, so several pumps take turns [Giegerich 2016]. EU-DEMO plans the continuous KALPUREX train: metal foil pumps, then mercury vapour diffusion pumps, then mercury liquid ring pumps [Giegerich 2014; Day 2022].

## L1 candidates

### Candidate A: Gas-volume network with effective pumping speed (continuous pump, KALPUREX type)

The pump is a throughput device with a constant effective pumping speed at its inlet, connected to gas volumes whose pressure follows from the ideal gas law. The KIT simulator models the whole vacuum system this way [Schwenzer 2024, Sec. 5.2.3]. The effective speed comes from capture coefficients and duct transmission probabilities [Teichmann 2024].

State variables: gas content (or pressure) per species in the torus volume and in each ring line or transfer line volume.

Pressure balance of the pumped isothermal torus volume during the dwell pump-down, with S_eff the effective speed per port and Q_dwell the gas load [Teichmann 2024, Eq. 8]:

$$
V\, \frac{dp}{dt} = -N_{\mathrm{ports}}\; S_{\mathrm{eff}}\; p + Q_{\mathrm{dwell}}
$$

::source[Teichmann 2024, eq. 8]{status=verified}

Stage speed from parallel pumps [Schwenzer 2024, Sec. 5.2.3]:

$$
S_{\mathrm{tot}} = n\, S
$$

::source[Schwenzer 2024, section 5.2.3]{status=verified}

Required effective speed per port during burn; it gives 6.3 m³/s from 188 Pa m³/s, 10 ports and 3 Pa [Teichmann 2024, Eq. 7]:

$$
S_{\mathrm{eff,port}} = \frac{Q_{\mathrm{INTL}}}{N_{\mathrm{ports}}\; p_{\mathrm{burn}}}
$$

::source[Teichmann 2024, eq. 7]{status=verified}

Capture coefficient: pumped particle flow over the kinetic wall flux onto the inlet area. This is the second equality of [Teichmann 2024, Eq. 1], with the factor 4 moved into the denominator:

$$
\varsigma = \frac{\dot N}{A_{\mathrm{in}}\; \dfrac{p_{\mathrm{in}}}{k_B T}\; \dfrac{v_{\mathrm{th}}}{4}}
$$

::source[Teichmann 2024, eq. 1]{status=verified}

Thermal velocity, from the symbol list of Eq. 1 [Teichmann 2024, Sec. II.A]:

$$
v_{\mathrm{th}} = \sqrt{\frac{8\, k_B\, T}{\pi\, m}}
$$

::source[Teichmann 2024, p. 400]{status=verified}

Pumping speed from capture coefficient, the first equality of [Teichmann 2024, Eq. 1] solved for S:

$$
S = \varsigma\; A_{\mathrm{in}}\; \frac{v_{\mathrm{th}}}{4}
$$

::source[Teichmann 2024, eq. 1]{status=verified}

Dwell pump-down time from the start pressure p_0 to the terminal pressure p_1, by integrating the pressure balance with constant gas load [Teichmann 2024, Eq. 9]:

$$
\Delta t = -\frac{V}{N_{\mathrm{ports}}\, S_{\mathrm{eff}}}\, \ln\!\left( \frac{p_1\, N_{\mathrm{ports}}\, S_{\mathrm{eff}} - Q_{\mathrm{dwell}}}{p_0\, N_{\mathrm{ports}}\, S_{\mathrm{eff}} - Q_{\mathrm{dwell}}} \right)
$$

::source[Teichmann 2024, eq. 9]{status=verified}

Largest gas load at which the terminal pressure can still be reached, from the steady state of the pressure balance. [Teichmann 2024, Sec. IV.D] describes this in words and does not print it:

$$
Q_{\mathrm{crit}} = N_{\mathrm{ports}}\; S_{\mathrm{eff}}\; p_1
$$

::source[own construction, built on Teichmann 2024 eq. 8]{status=own}

Gaseous tritium hold-up of a pump stage, ideal gas at the mean of inlet and outlet pressure. [Schwenzer 2022, Sec. II.B] states the assumptions in words; the formula is written out here:

$$
m_T = n\; \frac{V_{\mathrm{pump}}\; \tfrac{1}{2}\left(p_{\mathrm{in}} + p_{\mathrm{out}}\right)}{R\, T}\; x_{T_2}\; M_{T_2}
$$

::source[own construction, built on Schwenzer 2022 section II.B]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| Q | torus throughput during burn | 430 Pa m³/s at 273.15 K (envelope 265 to 430; up to 450 in Haertl) | [Day 2022; Schwenzer 2022; Haertl 2022] |
| Q_INTL | flow left after 80 % direct recycling | 90 Pa m³/s at 273.15 K; 188 Pa m³/s at 570 K | [Teichmann 2024, Sec. IV.C] |
| p_burn | sub-divertor pressure during burn | 3 Pa assumed; 1 to 10 Pa indicative range | [Teichmann 2024; Haertl 2022] |
| p_1 | terminal dwell pressure | 2e-3 Pa | [Teichmann 2024, Sec. IV.D] |
| Δt target | dwell pump-down time | under 600 s | [Teichmann 2024; Day 2022] |
| V | torus volume | about 6400 m³ (6000 m³ in the simulator) | [Teichmann 2024; Schwenzer 2024, Table A.1] |
| N_ports | pumping ports | 10 of 16 lower ports (±2) | [Schwenzer 2024, Sec. 3.1.4; Haertl 2022] |
| S_eff,port required | required effective speed per port, INTL train | 6.3 m³/s | [Teichmann 2024, Sec. IV.C] |
| S_eff,port achieved | hybrid-model result at 570 K, large-tube configurations B and D | about 28 and 25 m³/s | [Teichmann 2024, Sec. IV.C] |
| ς_eff | effective system capture coefficient for DT | 0.003 to 0.013 depending on configuration | [Teichmann 2024, Table IV] |
| ς_LDP | linear diffusion pump capture coefficient | 0.20 to 0.22 in burn (0.5 Pa inlet); 0.24 to 0.26 in dwell | [Teichmann 2024, Table III] |
| κ_LDP | diffusion pump compression ratio | about 17 in burn; about 4400 to 4800 in dwell | [Teichmann 2024, Table III] |
| S_LDP,stage | diffusion pump stage effective speed used in the simulator | 31.14 m³/s | [Schwenzer 2024, Table A.1] |
| V_ring | ring line volumes, DIRL / INTL | 52.5 m³ / 21.4 m³ | [Schwenzer 2024, Table A.1] |
| Q_outgas | first-wall protium outgassing, lower limit | 0.15 Pa m³/s at 573.15 K | [Day 2022; Teichmann 2024] |
| Q_crit | critical dwell gas load, configurations B and D | about 0.58 and 0.51 Pa m³/s | [Teichmann 2024, Sec. IV.D] |
| n, V_pump, LDP | diffusion pumps: number, volume, pressures | 18 pumps, 0.86 m³ each, 3 Pa to 105 Pa, 1.0 g tritium | [Schwenzer 2022, Table I] |
| T | gas temperature in mercury pumps | 300 K | [Schwenzer 2022, Sec. II.B] |
| x_T2 | tritium molar fraction in pumped gas | 0.49 | [Schwenzer 2022, Sec. II.B] |
| I_total | all torus vacuum pumps including foil pumps and ring pumps | 76 to 78 g tritium | [Schwenzer 2022, Sec. II.B] |
| τ_vp | residence time used by L0 models | 600 s | [Meschini 2023, Table 4] |

Pumping speed scales with the inverse square root of molecular mass, which makes the speed species dependent [Teichmann 2024, Sec. IV.C]. In the integrated train this is damped: the T2 to D2 difference in effective capture coefficient is at most 2.5 % [Teichmann 2024, Sec. IV.A].

What it shows that a residence time cannot: divertor pressure as a function of throughput, the 600 s pump-down and whether it is reached, the limit set by outgassing, species-dependent pumping (which feeds the TBE closure of FC-1), and an inventory that scales with pressure rather than with flow.

Main limitation: constant speed assumes free molecular flow; during burn the flow is transitional to viscous, so real speeds are likely higher [Teichmann 2024]. Capture coefficients come from Monte Carlo runs for one geometry.

### Candidate B: Batch cryopump with staggered regeneration (ITER type)

Each cryopump accumulates everything it pumps and releases it in a short regeneration. Several pumps are phased so that the torus sees near-constant speed. I found no published 0-D equations for this; the model below is my own construction from the published cycle descriptions.

State variables: accumulated inventory I_k per pump (per species), and a mode per pump from a schedule (pumping, warm-up and release, cool-down).

Accumulation while pump k is pumping (own construction; pumped flow shared among the open pumps):

$$
\frac{dI_{k,i}}{dt} = \frac{S_k}{\sum_{j \in \mathrm{open}} S_j}\; F_{i,\mathrm{exhaust}}
$$

::source[own construction]{status=own}

Release to the foreline during regeneration, here as a first-order desorption over the warm-up time (own construction):

$$
\frac{dI_{k,i}}{dt} = -\frac{I_{k,i}}{\tau_{\mathrm{rel}}}
$$

::source[own construction]{status=own}

Speed seen by the torus (own construction):

$$
S_{\mathrm{torus}}(t) = \sum_{k \in \mathrm{open}(t)} S_{\mathrm{eff},k}
$$

::source[own construction]{status=own}

Peak and mean tritium inventory of one pump for constant flow (own algebra from the accumulation equation):

$$
I_{k,\max} = \frac{\dot m_T}{N_{\mathrm{open}}}\; t_{\mathrm{pump}}
$$

::source[own construction]{status=own}

Number of installed pumps from the pumping-to-regeneration time ratio, as argued in words in [Haertl 2022, Sec. 3.3.2] (own algebra):

$$
N_{\mathrm{installed}} = N_{\mathrm{open}} \left( 1 + \frac{t_{\mathrm{regen}}}{t_{\mathrm{pump}}} \right)
$$

::source[own construction, built on Haertl 2022 section 3.3.2]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | ITER torus cryopumps | 6, on six direct pumping ports | [Giegerich 2016, Sec. 2.3.3, citing Pearce 2012] |
| S_k | ITER pump speed for hydrogen | about 80 m³/s per pump | [Giegerich 2016, citing Hauer 2007] |
| t_regen | one ITER regeneration cycle: valve closes, warm-up to 100 K, gas release, cool-down to 4.5 K, valve opens | about 600 s | [Giegerich 2016, citing Hauer 2007] |
| earlier ITER pattern | 8 pumps, 4 pumping and 4 regenerating, four regeneration stages of 150 s, one pump taken off-line every 150 s | as stated | [Kalinine 2004, abstract] |
| T_panel, T_regen | sorption panel and partial regeneration temperature | 4.5 K; 80 to 100 K | [Kalinine 2004, abstract; Giegerich 2016] |
| I_limit | tritium administrative limit, all ITER torus cryopumps open to the vessel | 120 g | [Wykes 2005, abstract] |
| deflagration limit | hydrogen inventory per pump must stay below the amount giving 0.2 MPa on ignition | 0.2 MPa | [Wykes 2005, abstract] |
| ITER throughput | average / peak | 200 / 400 Pa m³/s | [Haertl 2022, Sec. 3.3.4] |
| DEMO cryopump inventory | steady-state cryopump inventory for a 3 GW machine | order of 700 g | [Abdou 2021, Sec. 9.1] |
| DEMO cycle | pumping and regeneration times | 20 to 30 min each | [Abdou 2021, Sec. 9.1] |
| S, multi-stage DEMO cryopump | DSMC result, pressure dependent | 33 m³/s at 0.1 Pa up to 110 m³/s at 10 Pa | [Haertl 2022, Sec. 3.3.2] |
| t_pump : t_regen | DEMO multi-stage cryopump | 1/1 up to 1/3 | [Haertl 2022, Sec. 3.3.2] |
| N_open, DEMO | cryopumps pumping simultaneously | at least 8 | [Haertl 2022, Sec. 3.3.2] |
| cryoplant | ITER cryopumps: cooling at 4.5 K / electrical power | under 15 kW / up to 5 MW | [Haertl 2022, Sec. 3.3.4] |

What it shows that a residence time cannot: the sawtooth inventory, the pulsed gas load on the roughing pumps and tritium plant, the inventory limit as a constraint on the pumping time, and the count of installed pumps.

Main limitation: my own construction. Real capacity, speed loss with loading, and temperature-staged release (which separates helium from hydrogen) are not included. Cycle times must be supplied.

### Candidate C: Series flow resistances (Oatley) for the effective speed

The effective capture coefficient of duct, foil pump section, baffle and diffusion pump is combined analytically from the parts, like resistors in series with corrections for area changes. Teichmann 2024 does this with the generalised "Ansatz of Oatley", for an isothermal system of N - 1 subsystems connected to a pump (subsystem N) [Teichmann 2024, Eq. 3]:

$$
\frac{1}{A_{1,\mathrm{in}}}\left(\frac{1}{\varsigma_{\mathrm{eff}}} - 1\right) = \sum_{i=1}^{N-1} \frac{1}{A_{i,\mathrm{in}}}\left(\frac{1}{\omega_i} - 1\right) + \frac{1}{A_{N,\mathrm{in}}}\left(\frac{1}{\varsigma_N} - 1\right) + \sum_{i=2}^{N} \frac{1}{A_{i-1,\mathrm{out}}}\left(\max\left\{\frac{A_{i-1,\mathrm{out}}}{A_{i,\mathrm{in}}},\, 1\right\} - 1\right)
$$

::source[Teichmann 2024, eq. 3]{status=verified}

Here ς_eff is the effective capture coefficient at the inlet of the system, ω_i the transmission probability of subsystem i (including its inflow resistance), ς_N the capture coefficient of the pump, and A_i,in, A_i,out the inlet and outlet cross sections of subsystem i. The first two terms on the right are the flow resistances of the parts; the last treats reductions of cross section in the flow direction as orifices. The effective speed follows from ς_eff with the capture-coefficient relation of Candidate A.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| ω_1 | transmission probability, duct plus foil pump tubes | 0.0036 to 0.031 depending on tube number and diameter | [Teichmann 2024, Table I] |
| ω_2 | transmission probability, mercury baffle | 0.052 to 0.056 | [Teichmann 2024, Table II] |
| A_2,in / A_3,in | baffle inlet / diffusion pump inlet cross sections | 3.04 m² / 1.68 m² | [Teichmann 2024, Tables II and III] |
| sensitivity | gain in ς_eff if the diffusion pump were perfect (ς = 1) | only 14 to 16 % | [Teichmann 2024, Sec. IV.B] |

What it shows: which part limits the pumping (the foil pump section, not the diffusion pump) and how speed changes with geometry. Limitation: free molecular flow only; it supplies S_eff to Candidate A rather than being a dynamic model itself.

**Start with Candidate A**, because one pressure state per volume with a constant effective speed already reproduces burn pressure and dwell pump-down, and Candidate B is the same block with a schedule and an accumulator added.

## Unverified leads

- Teichmann 2024 Eq. 1, 3, 7, 8 and 9 have been read in the paper. Eq. 4 (hybrid model) is not reproduced.
- ITER cryopump figures (6 pumps, about 80 m³/s, about 600 s regeneration) are second-hand from Giegerich 2016, who cites Hauer 2007 and R. J. H. Pearce et al., "Gas species, their evolution and segregation through the ITER vacuum systems", Vacuum 86 (2012) 1725-1730. Hauer 2007 has since been read (see References); Pearce 2012 was not opened.
- C. Day et al., "R&D and design for the cryogenic and mechanical vacuum pumping systems of ITER", Vacuum 81 (2007) 738-747, is listed in Meschini 2023 as the cryopump reference; not opened.
- A 2016 SOFT abstract describes a dynamic model of the ITER torus subsystem with 6 cold valve boxes and staggered 100 K regeneration (https://indico.ipp.cas.cz/event/4/contributions/1243); seen only as a search hit.
- The multi-stage DEMO cryopump is described in C. Day and M. Scannapiego, "A multi-stage cryopump for fuel separation in the ..." (reference 34 of Day 2022, title truncated in my extraction); not opened.
- Cryosorption capacity per unit charcoal area and speed loss with loading would be needed to replace the schedule by a physical regeneration trigger; I did not find numbers in what I read.
- T. Giegerich et al., "Preliminary configuration of the torus vacuum pumping system installed in the DEMO lower port", Fusion Eng. Des. 146 (2019) 2180, DOI 10.1016/j.fusengdes.2019.03.147, seen in a reference list only.

## References

- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Giegerich 2016] T. Giegerich, "Novel vacuum pumping concepts for fusion power plants", dissertation, Karlsruhe Institute of Technology, 2016. https://doi.org/10.5445/IR/1000056126
- [Giegerich 2014] T. Giegerich, C. Day, "The KALPUREX-process - A new vacuum pumping process for exhaust gases in fusion power plants", Fusion Engineering and Design 89 (2014) 1476. https://doi.org/10.1016/j.fusengdes.2014.03.082 (full text read)
- [Kalinine 2004] V. Kalinine, R. Haange, N. Shatil, F. Millet, L. Guillemet, M. Wykes, C. Day, A. Mack, "Cryogenic Subsystem to Provide for Nominal Operation and Fast Regeneration of the ITER Primary Cryo-sorption Vacuum Pumps", AIP Conference Proceedings 710 (2004). https://doi.org/10.1063/1.1774681 (abstract at https://www.osti.gov/biblio/20653148)
- [Wykes 2005] M. Wykes, "Minimisation of the Hydrogenic Inventory of the ITER Neutral Beamline and Torus Cryo-Sorption Pumps", Fusion Science and Technology 48(1) (2005). https://www.osti.gov/biblio/20854097 (abstract only; pages and DOI not shown on the record)
- [Hauer 2007] V. Hauer et al., "Design of the ITER torus prototype cryopump", Fusion Engineering and Design 82 (2007) 2113-2119. https://doi.org/10.1016/j.fusengdes.2007.07.039 (full text read: eight torus cryopumps, four pumping and four regenerating, 600 s pumping time and 600 s total regeneration time; the 6 pumps and 80 m³/s are from Giegerich 2016)
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
