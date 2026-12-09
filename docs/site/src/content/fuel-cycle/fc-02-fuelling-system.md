---
id: FC-2
title: "Fuelling system"
order: 20
status: notes
summary: "The fuelling system puts the right amount and mix of fuel into the vacuum vessel at the right time. It sets the plasma density, the D:T ratio and, through seeding gases, part of the radiation control."
receives: "Mixed D-T gas from storage and gas distribution (FC-8, FC-7)"
sends: "Frozen pellets and gas to the plasma (FC-1); rejected pellet mass back to the feed"
---
## What it is

The fuelling system puts the right amount and mix of fuel into the vacuum vessel at the right time. It sets the plasma density, the D:T ratio and, through seeding gases, part of the radiation control. It holds one of the largest tritium inventories of the inner fuel cycle [Schwenzer 2022].

Mixed D-T gas comes in from gas distribution and storage. Frozen pellets and gas streams go out to the torus. Rejected pellets and pellet mass lost on the way are pumped off and returned to the feed [Schwenzer 2024].

Pellet injection liquefies the gas at about 14 to 20 K, freezes and extrudes it into a rod, and cuts pellets from it. A centrifuge or gas gun accelerates them through a guide tube, ideally from the magnetic high-field side [Schwenzer 2024; Ploeckl 2021]. Gas puffing simply meters gas through valves, but the gas ionises at the plasma edge and hardly fuels the core [Ploeckl 2021; Abdou 2021].

## L1 candidates

### Candidate A: Hold-up chain of the pellet line (Schwenzer pellet system model)

The pellet system is a short chain of hold-ups: a gas manifold, a well-mixed liquid volume, a plug-flow solid volume, and a splitter that returns rejected pellets and losses. The KIT EU-DEMO simulator models it this way [Schwenzer 2024, Sec. 5.2.2]. The thesis describes the model in words; the equations below are my transcription.

State variables: manifold gas content N_m,i (per species), liquefier content N_l,i, and the composition history of the extruder (a transport delay).

Inlet manifold gas balance, with the feed controlled to hold constant pressure (my rendering of [Schwenzer 2024, Sec. 5.2.2]):

$$
\frac{dN_{m,i}}{dt} = F_{\mathrm{feed}}\, z_{i,\mathrm{feed}} + F_{\mathrm{ret}}\, x_{i,\mathrm{ret}} - F_{\mathrm{liq}}\, \frac{N_{m,i}}{N_m}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Liquefier as an ideally mixed constant hold-up (my rendering):

$$
N_l\, \frac{dx_{l,i}}{dt} = F_{\mathrm{liq}} \left( \frac{N_{m,i}}{N_m} - x_{l,i} \right)
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Extruder as pure dead time set by the solid inventory and the extrusion rate (my rendering):

$$
x_{e,i}(t) = x_{l,i}\!\left(t - \tau_e\right)
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Extruder dead time (my rendering):

$$
\tau_e = \frac{N_e}{F_{\mathrm{liq}}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Selector, centrifuge and guide tube as one flow splitter driven by the torus demand, with the recoverable loss fraction returned to the manifold (my rendering):

$$
F_{\mathrm{torus}} = \left(1 - f_{\mathrm{loss}}\right) u(t)\, F_{\mathrm{liq}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Return flow of rejected pellets and recoverable losses (my rendering):

$$
F_{\mathrm{ret}} = F_{\mathrm{liq}} - F_{\mathrm{torus}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Gas puffing and gas injection are passed straight through from gas distribution with no hold-up in the simulator [Schwenzer 2024, Sec. 5.2.2]. For an inventory, the gas line can be given a reserve-time volume [Schwenzer 2022, Sec. II.A, stated in words there; the equation is own construction]:

$$
I_{\mathrm{puff}} = \dot m_{T,\mathrm{puff}}\; t_{\mathrm{reserve}}
$$

::source[own construction, built on Schwenzer 2022 section II.A]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V_m | inlet manifold gas volume | 0.1 m³ | [Schwenzer 2024, Table A.1] |
| p_m, T_m | manifold pressure and temperature | 600 mbar, 300 K | [Schwenzer 2024, Table A.1] |
| V_l | liquefier liquid volume | 2.0 litre | [Schwenzer 2024, Table A.1] |
| V_e | extruder solid volume | 2.0 litre | [Schwenzer 2024, Table A.1] |
| f_loss | recoverable pellet loss fraction | 20 % | [Schwenzer 2024, Table A.1] |
| T_liq | liquefier temperature | 14 to 20 K | [Schwenzer 2024, Sec. 3.1.3] |
| F_torus | pellet throughput to torus, flat-top | 380 Pa m³/s DT at 273.15 K (602 mol/h) | [Schwenzer 2022, Sec. II.A] |
| F_puff | gas puffing throughput | 50 Pa m³/s (80 mol/h) | [Schwenzer 2022, Sec. II.A] |
| t_reserve | gas puff reserve time | 5 min, giving 20 g tritium | [Schwenzer 2022, Sec. II.A] |
| I_pellet | pellet system tritium inventory, EU-DEMO | about 401 g, linear scale-up of the 50 g ITER extruder share at 75 mol/h; stated as very conservative | [Schwenzer 2022, Sec. II.A, citing Gouge 1992] |
| I_ITER | ITER pellet system inventory limit | 150 g, of which 100 g gas-gun propellant | [Schwenzer 2022, Sec. II.A, citing Gouge 1992] |
| share of torus input | pellets / gas puffing | 88.4 % / 11.6 % | [Schwenzer 2024, Table 3.5] |
| processing time | fuelling system time in older L0 models | 20 min (Day) and 30 min (Coleman) | [Abdou 2021, Table 2] |

Molar hold-ups N_l and N_e need the liquid and solid DT molar densities. I did not look these up; Schwenzer 2022 takes hydrogen property data from Souers (1986).

Derived check (my arithmetic): pellets carry 0.884 × 0.57 g/s = 0.50 g/s of tritium, so 401 g corresponds to a mean residence time near 13 minutes.

What it shows that a residence time cannot: a composition step at the feed reaches the torus as a dead time followed by an exponential, exactly as in [Schwenzer 2024, Fig. 5.4]. The recycle of rejected pellets, the dwell behaviour (extruder keeps running, all pellets returned) and the split between gaseous, liquid and solid inventory are explicit.

Main limitation: the loss fraction and the hold-up volumes are estimates for a design that does not yet exist. There is no thermal model, so cool-down and extruder start-up are missing.

### Candidate B: Efficiency flow-split with freeze delay (Coleman model)

Fuelling is a set of algebraic flow splits. Injection must exceed the burn rate by the burn fraction and the fuelling efficiency. Lost pellet mass is partly recovered by dedicated fuel-line pumps. One delay, the freeze time, represents pellet production. Equations are the flow definitions of [Coleman 2019, Table 1].

State variables: none beyond a transport delay t_freeze.

Flow leaving the pellet injector toward the plasma [Coleman 2019, Table 1]:

$$
\dot m_1 = \frac{\dot m_b}{f_b\, \eta_f}
$$

::source[Coleman 2019, Table 1]{status=verified}

Flow that actually fuels the core [Coleman 2019, Table 1]:

$$
\dot m_2 = \frac{\dot m_b}{f_b}
$$

::source[Coleman 2019, Table 1]{status=verified}

Lost pellet mass recovered by the fuel-line pumps and returned [Coleman 2019, Table 1]:

$$
\dot m_3 = \eta_{f,\mathrm{pump}} \left(1 - \eta_f\right) \dot m_1
$$

::source[Coleman 2019, Table 1]{status=verified}

Lost pellet mass that enters the vessel as gas and cannot fuse [Coleman 2019, Table 1]:

$$
\dot m_4 = \left(1 - \eta_{f,\mathrm{pump}}\right)\left(1 - \eta_f\right) \dot m_1
$$

::source[Coleman 2019, Table 1]{status=verified}

Unburnt fuel leaving the core [Coleman 2019, Table 1]:

$$
\dot m_6 = \dot m_b \left( \frac{1}{f_b} - 1 \right)
$$

::source[Coleman 2019, Table 1]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| η_f | fuelling efficiency | HFS pellets potentially 25 to 50 %; DEMO expected < 25 %, called highly uncertain | [Abdou 2021, Sec. 4.2.1 and abstract] |
| η_f, gas | gas fuelling efficiency | DIII-D: under 1 % of injected gas explains the density rise | [Abdou 2021, Sec. 7.2] |
| η_f, deep pellets | DIII-D pellets beyond the pedestal, no ELM mitigation | well below 50 % | [Abdou 2021, Sec. 7.2] |
| f_b η_f | product used for EU-DEMO | 0.006 | [Schwenzer 2022; Day 2022] |
| η_f,pump | recovery efficiency of fuel-line pumps | 0.6 default, range ± 0.3 | [Coleman 2019, Table 2] |
| t_freeze | pellet production delay | 0.5 h default, range ± 0.25; 30 min fuelling time per Abdou's table | [Coleman 2019, Table 2; Abdou 2021, Table 2] |

What it shows that a residence time cannot: it separates the three fates of injected tritium (burnt, lost before the core, lost from the core) and shows how fuel-line recovery reduces torus pump load.

Main limitation: purely algebraic plus one delay. No inventory physics, and Abdou notes that cutting and firing losses are recirculated to the extruder and do not reduce the overall tritium fuelling efficiency [Abdou 2021, Sec. 7.3].

### Candidate C: Discrete pellet train with interface efficiencies and penetration check

The pellet flow is pellet size times frequency. Delivery efficiency is the product of the efficiencies of all interfaces between storage and plasma [Ploeckl 2021, Sec. II.A]. A scaling law tells whether a pellet penetrates deep enough to fuel at all.

State variables: none required; optionally a pellet counter or phase for discrete events.

Particle flux from pellet content and repetition rate (definition, own construction):

$$
\Gamma_{\mathrm{pel}} = m_p\, f_p
$$

::source[own construction]{status=own}

Overall delivery efficiency as the product of interface efficiencies. [Ploeckl 2021, Sec. II.A] states this in words and prints no equation:

$$
\eta_{\mathrm{overall}} = \prod_k \eta_k
$$

::source[own construction, built on Ploeckl 2021 Sec. II.A]{status=own}

Penetration depth scaling from the international pellet ablation database, valid for low-field-side injection only [Baylor 1997, as reproduced in Ploeckl 2021, Sec. III.A]:

$$
\frac{\lambda}{a} = 0.079\; T_e[\mathrm{keV}]^{-0.51}\; n_e[10^{20}\,\mathrm{m^{-3}}]^{-0.03}\; m_p[10^{20}\,\mathrm{atoms}]^{0.12}\; v_p[\mathrm{m/s}]^{0.32}
$$

::source[Baylor 1997, scaling form on p. 449 with Table II, row "All databases"]{status=verified}

(The exponents, including the minus signs on temperature and density, were read in Table II of Baylor 1997; T_e and n_e are central values.)

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| m_p | pellet content, EU-DEMO design | 2e21 atoms (reduced from the ITER-like 6e21 for burn control) | [Ploeckl 2021, Sec. II.B] |
| m_p, ITER | ITER-size pellet | 6e21 D/T atoms, a 4.6 mm cube | [Ploeckl 2021, Sec. II] |
| f_p | repetition rate for the ITER-size pellet | 4 to 16 Hz depending on deposition profile | [Ploeckl 2021, Sec. II] |
| v_p | pellet speed classes | 300 m/s blower gun; 1200 m/s centrifuge or single-stage gas gun; 3000 m/s two-stage gas gun | [Ploeckl 2021, Sec. II.B] |
| λ/a window | useful penetration | 0.1 to 0.5; below 0.1 much of the pellet is rejected at the pedestal | [Ploeckl 2021, Sec. III.A] |
| ramp-up gas flow | gas injection before pellets take over | 5e21 to 7e21 /s (9.4 to 13.2 Pa m³/s) within 70 s | [Ploeckl 2021, Sec. III.A] |
| hand-over in ramp-down | gas takes over from pellets | at 1e21 atoms/s | [Ploeckl 2021, Sec. III.A] |
| ITER pellet | maximum size and mix | cylinders up to 5.3 mm, DT up to 90 % tritium | [Abdou 2021, Sec. 7.3] |
| guide tube limit | intact delivery through ITER-type curved tube | only below 300 m/s | [Abdou 2021, Sec. 7.3] |

What it shows that a residence time cannot: discretised fuelling (density perturbation per pellet), the link between injector technology (speed, size) and fuelling efficiency, and a criterion for when gas must replace pellets during ramps.

Main limitation: the scaling is for low-field-side launch and present-day plasmas; EU-DEMO uses high-field-side launch [Ploeckl 2021]. Individual interface efficiencies are not published as a table.

**Start with Candidate A**, because it is the only one with a complete published parameter set and it reproduces the dead-time-plus-lag response that a single residence time cannot.

## Unverified leads

- A search snippet attributed to Ploeckl/Lang says the overall technological efficiency from supply to plasma core "can be as low as about 0.1". I could not open the source (P. T. Lang et al., "Considerations on the DEMO pellet fuelling system", Fusion Eng. Des. 96 (2015) 123; the MPG repository returned 403).
- Implied pellet rate: 380 Pa m³/s of DT is about 2e23 atoms/s, which with 2e21-atom pellets means about 100 pellets per second in total. This is my arithmetic and sits well above the 4 to 16 Hz quoted for ITER-size pellets, so the published throughput and pellet parameters may refer to different scenarios or include losses. Not resolved.
- Liquid and solid D-T densities (needed for molar hold-ups) should come from P. C. Souers, "Hydrogen Properties for Fusion Energy", University of California Press, 1986, which I did not consult.
- ITER pellet injector throughput figures (for example 120 Pa m³/s for two injectors, quoted in Meschini 2023 from Combs et al., Fusion Eng. Des. 87 (2012) 634-640) were seen only second-hand.

## References

- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Ploeckl 2021] B. Ploeckl, P. T. Lang, A. Frattolillo, Y. Igitkhanov, B. Pégourié, E. Fable, C. Day, C. Gliss, "Matter Injection in EU-DEMO: The Preconceptual Design", Fusion Science and Technology 77 (2021) 266-278. https://doi.org/10.1080/15361055.2021.1903784 (full text read)
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141 (2019) 79-90. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read)
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Baylor 1997] L. R. Baylor et al., "An International Pellet Ablation Database", Nuclear Fusion 37 (1997) 445. https://doi.org/10.1088/0029-5515/37/4/I02 (full text read)
- [Gouge 1992] M. J. Gouge et al., "Pellet Fueling System for ITER", Fusion Engineering and Design 19 (1992) 53. https://doi.org/10.1016/0920-3796(92)90063-A (seen as reference 8 of Schwenzer 2022; not opened)
- [Baylor 2007] L. R. Baylor, P. B. Parks, T. C. Jernigan, J. B. Caughman, S. K. Combs, C. R. Foust, W. A. Houlberg et al., "Pellet fuelling and control of burning plasmas in ITER", Nuclear Fusion 47 (2007) 443-448. https://impact.ornl.gov/en/publications/pellet-fuelling-and-control-of-burning-plasmas-in-iter/ (record and abstract only)
- [Lang 2020] P. T. Lang et al., "Optimizing the EU-DEMO Pellet Fuelling Scheme", Fusion Engineering and Design 156 (2020) 111591 (seen as reference 10 of Ploeckl 2021; not opened)
