---
id: FC-1
title: "Plasma"
aka: "as seen by the fuel cycle"
order: 10
status: notes
summary: "The plasma is the only consumer of fuel in the plant. For the fuel cycle it is a converter that burns a small part of the injected tritium."
receives: "Deuterium and tritium as pellets and gas, with small amounts of seeding gases"
sends: "Unburnt fuel, helium ash, seeding gases and impurities to the fusion chamber pump (FC-3)"
---
## What it is

The plasma is the only consumer of fuel in the plant. For the fuel cycle it is a converter that burns a small part of the injected tritium. Everything else comes back out as exhaust gas and must be pumped and reprocessed.

Deuterium and tritium go in as pellets and gas, plus small amounts of seeding gases such as argon and xenon. Out come unburnt D and T, helium ash, the seeding gases, protium from the walls and trace impurities [Day 2022]. Neutrons and heat leave to the blanket and are not part of this block.

Injected fuel is ionised, confined for a while, and lost to the divertor, where it is neutralised and either pumped or returned to the plasma. Each fusion reaction makes one helium atom, which must also be pumped to avoid diluting the fuel. The fraction of injected tritium that burns is the tritium burn efficiency (TBE), also written as fuelling efficiency times burn fraction [Meschini 2023; Abdou 2021].

## L1 candidates

### Candidate A: Algebraic TBE exhaust map with divertor closure

The plasma has no inventory. Injection, burn and exhaust are linked by steady-state balances, and TBE is not a free number but follows from helium enrichment, the pumping-speed ratio and the allowed ash fraction. This is the Whyte/Meschini formulation.

State variables: none (algebraic block). Inputs: fusion power or tritium burn rate, and the divertor parameters below.

Definition of TBE [Meschini 2023, Eq. 4]:

$$
\mathrm{TBE} \equiv \frac{\dot N_{T,\mathrm{burn}}}{\dot N_{T,\mathrm{in}}}
$$

::source[Meschini 2023, eq. 4]{status=verified}

Vessel tritium balance at constant vessel inventory [Meschini 2023, Eq. 5]:

$$
\dot N_{T,\mathrm{in}} = \dot N_{T,\mathrm{burn}} + \dot N_{T,\mathrm{div}}
$$

::source[Meschini 2023, eq. 5]{status=verified}

Helium exhaust equals burn rate at steady state [Meschini 2023, Eq. 11]:

$$
\dot N_{T,\mathrm{burn}} = \dot N_{\alpha} = \dot N_{He,\mathrm{div}}
$$

::source[Meschini 2023, eq. 11]{status=verified}

Pumped flow of species x from neutral density and effective pumping speed [Meschini 2023, Eq. 14]:

$$
\dot N_{x,\mathrm{div}} = n_{x,\mathrm{div}}\, S_x
$$

::source[Meschini 2023, eq. 14]{status=verified}

TBE from the divertor helium-to-fuel fraction and the pumping-speed ratio, for 50/50 DT [Meschini 2023, Eq. 16]:

$$
\mathrm{TBE} = \left( \frac{1}{2 f_{He,\mathrm{div}}\,\Sigma} + 1 \right)^{-1}
$$

::source[Meschini 2023, eq. 16]{status=verified}

Same, written with the core helium-to-fuel fraction and the helium enrichment [Meschini 2023, Eq. 19]:

$$
\mathrm{TBE} = \left( \frac{1}{2\,\eta_{He}\, f_{\alpha,\mathrm{core}}\,\Sigma} + 1 \right)^{-1}
$$

::source[Meschini 2023, eq. 19]{status=verified}

Ash dilution fraction from the core helium-to-fuel fraction [Meschini 2023, Eq. 9]:

$$
f_{\mathrm{dil}} = \frac{n_\alpha}{n_e} = \frac{f_{\alpha,\mathrm{core}}}{1 + 2 f_{\alpha,\mathrm{core}}}
$$

::source[Meschini 2023, eq. 9]{status=verified}

Fusion power penalty of ash dilution [Meschini 2023, Eq. 10]:

$$
\frac{P_f}{P_{f,\max}} = \left(1 - 2 f_{\mathrm{dil}}\right)^2
$$

::source[Meschini 2023, eq. 10]{status=verified}

Relation to the older Abdou notation [Meschini 2023, Sec. 1.1]:

$$
\mathrm{TBE} = \eta_f\, f_b
$$

::source[Meschini 2023, section 1.1, p. 3]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| TBE | tritium burn efficiency | 0.02 baseline, range 0.005 to 0.1 (ARC-class) | [Meschini 2023, Table 3] |
| f_b η_f | burn-up fraction times fuelling efficiency | 0.006 (EU-DEMO design point, 0.6 mol% He in exhaust) | [Schwenzer 2022, Sec. III.A; Day 2022, Sec. 4.15.1] |
| f_b | burn fraction, ITER at full pellet capacity, 50/50 DT | 0.36 % | [Abdou 2021, abstract; Meschini 2023, Sec. 1] |
| η_f | fuelling efficiency, HFS pellets | 25 % reference; "potentially 25 to 50 %" | [Abdou 2021, Table 1 and Sec. 4.2.1] |
| Σ = S_He / S_Q | He-to-fuel effective pumping speed ratio | 1 (reference); 3 to 5 judged a "modest increase" | [Meschini 2023, Sec. 1.1; Whyte 2023, p. 9] |
| η_He | helium enrichment, divertor over core | 0.5 to 1 measured (JET, C-Mod, JT-60U); 0.1 gives TBE = 1 % | [Meschini 2023, Sec. 1.1] |
| f_α,core | core helium-to-fuel fraction | 5.5 % (f_dil = 5 %) | [Meschini 2023, Sec. 1.1] |
| core He limit | helium ash concentration limit | "of the order of 7 %" | [Day 2022, Sec. 2.2] |
| Ṅ_T,burn | tritium burn rate at 525 MW fusion | 9.3e-7 kg/s | [Meschini 2023, Table 3] |
| He production at 2 GW | helium exhaust flow | 7.2e20 /s, equal to 2.6 Pa m³/s | [Day 2022, Sec. 2.2] |
| total exhaust, EU-DEMO | gas to be pumped during flat-top | envelope 265 to 430 Pa m³/s | [Day 2022, Sec. 2.2] |

What it shows that a residence time cannot: TBE becomes an output of divertor and pump properties (FC-3 supplies S_He and S_Q). It exposes the trade between TBE and fusion power through ash dilution.

Main limitation: steady state only. No pulse, no dwell pump-down, no composition lag, and η_He and Σ are still inputs that hide all edge physics.

### Candidate B: Single-volume torus with species balances (Schwenzer torus model)

The torus is one well-mixed gas balance volume. Fuelling and outgassing are sources; burn, wall implantation and pumping are sinks. The outlet neutral pressure follows from the particle content and the divertor gas temperature. This is the torus model of the KIT EU-DEMO fuel cycle simulator, which the thesis describes in words [Schwenzer 2024, Sec. 5.2.2]. The equations below are my transcription of that description using the ideal gas law; the thesis does not print them.

State variables: molar content N_i of each species i in the vessel (T2, DT, D2, H-bearing species, He, Ar, Xe).

Species balance (my rendering of [Schwenzer 2024, Sec. 5.2.2]):

$$
\frac{dN_i}{dt} = F_{i,\mathrm{pellet}} + F_{i,\mathrm{puff}} + F_{i,\mathrm{inj}} + F_{i,\mathrm{outgas}} - F_{i,\mathrm{implant}} + \nu_i\, R_{\mathrm{fus}}(t) - F_{i,\mathrm{pump}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Fusion source/sink term set by the imposed fusion power profile, with ν = -1 for D and T atoms and +1 for He (standard stoichiometry, my construction):

$$
R_{\mathrm{fus}}(t) = \frac{P_{\mathrm{fus}}(t)}{E_{DT}\, N_A}
$$

::source[own construction]{status=own}

Outlet neutral pressure from average particle density and divertor gas temperature (ideal gas, as stated in [Schwenzer 2024, Sec. 5.2.2]):

$$
p_{\mathrm{div}} = \frac{R\, T_{\mathrm{div}}}{V_{\mathrm{torus}}} \sum_i N_i
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Pumped flow, coupling to FC-3 (my construction from the definition of pumping speed):

$$
F_{i,\mathrm{pump}} = \frac{N_i}{\sum_j N_j}\; \frac{S_{\mathrm{eff}}\; p_{\mathrm{div}}}{R\, T_{\mathrm{div}}}
$$

::source[own construction]{status=own}

The thesis also re-equilibrates the hydrogen isotopologues leaving the volume at the divertor temperature, so the exhaust is a near-statistical T2/DT/D2 mixture [Schwenzer 2024, Sec. 5.2.2].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V_torus | torus total volume | 6000 m³ (6400 m³ in Teichmann) | [Schwenzer 2024, Table A.1; Teichmann 2024] |
| T_div | gas temperature in divertor | 573 K | [Schwenzer 2024, Table A.1] |
| p_div | sub-divertor pressure during burn | 3 Pa (indicative range 1 to 10 Pa) | [Schwenzer 2024, Sec. 5.2.2; Haertl 2022] |
| p_1 | terminal dwell pressure | 2e-3 Pa (≤ 1.5e-3 Pa in Haertl) | [Teichmann 2024; Haertl 2022] |
| F_pellet | flat-top pellet fuelling, Q2 | 380 Pa m³/s at 273.15 K, with 0.045 mol% Xe | [Schwenzer 2024, Table 3.1] |
| F_puff | flat-top gas puffing, Q2 | 50 Pa m³/s, with 0.9 mol% Ar | [Schwenzer 2024, Table 3.1] |
| D/T, H | fuelling isotope ratio; protium limit | 1.0; 1 mol% | [Schwenzer 2024, Table 3.1] |
| tritium / deuterium fuelled | mass flow at flat-top | 0.57 g/s T and 0.38 g/s D | [Schwenzer 2024, Sec. 3.2] |
| P_fus | flat-top fusion power | 2 GW | [Schwenzer 2024, Sec. 3.1.1] |
| pulse | flat-top / dwell / ramps | 7200 s / 600 s / 100 s each (8000 s reference pulse) | [Schwenzer 2024, Sec. 3.1.1] |
| pellet dead time | delay of pellets in ramp-up; pellets off in ramp-down | 50 s; off after 50 s | [Schwenzer 2024, Sec. 3.1.1] |
| F_implant | fuel implantation rate during burn | 1e-4 mol/s | [Schwenzer 2024, Table A.1] |
| F_outgas | total outgassing rate, 1 % H2 and 99 % DT | 1e-4 mol/s | [Schwenzer 2024, Table A.1] |
| protium outgassing, tungsten wall | lower-limit estimate | 0.15 Pa m³/s at 573.15 K | [Day 2022, Sec. 4.15.1; Teichmann 2024] |
| exhaust composition | He / Q2 / Xe / Ar in exhaust | 2.68 / 427.3 (of which 4.30 protium) / 0.17 / 0.45 Pa m³/s | [Schwenzer 2024, Sec. 3.1.1] |

Derived check (my arithmetic, not from a paper): gas content p V = 3 Pa × 6000 m³ = 1.8e4 Pa m³; throughput 430 Pa m³/s referred to 573 K is about 900 Pa m³/s; neutral-gas residence time is therefore about 20 s. The 1000 s that L0 models assign to in-vessel components is a wall time, not a gas time.

What it shows that a residence time cannot: pulse and dwell transients, pump-down, the helium fraction in the exhaust, D:T drift after a composition step in the feed, protium build-up, and a neutral pressure that feeds the pump and DIR models.

Main limitation: no distinction between confined plasma and neutral gas. Burn is imposed from the power profile, so TBE is still an input (take it from Candidate A).

### Candidate C: Two-reservoir core plus divertor particle balance (own construction)

The literature I opened has no ready 0-D dynamic core model aimed at fuel cycle codes. The simplest physically based one is a core reservoir with particle confinement times feeding the Candidate B gas volume. The equations below are my own construction from standard particle balances. The helium confinement-time ratio is an established burn-condition parameter [Reiter 1990; Whyte 2023].

State variables: core contents N_D, N_T, N_He; divertor/vessel gas contents as in Candidate B.

Core fuel balance for tritium (own construction):

$$
\frac{dN_{T,c}}{dt} = \eta_f\, F_{T,\mathrm{in}} + R\,\frac{N_{T,c}}{\tau_p} - \frac{N_{T,c}}{\tau_p} - R_{\mathrm{fus}}
$$

::source[own construction]{status=own}

Core helium balance with the global (recycling-inclusive) helium confinement time (own construction; τ*_He is defined as n_α / ṅ_α with the core helium density in [Whyte 2023, Eq. 29]):

$$
\frac{dN_{He,c}}{dt} = R_{\mathrm{fus}} - \frac{N_{He,c}}{\tau^{*}_{He}}
$$

::source[own construction, built on Whyte 2023 eq. 29]{status=own}

Volumetric DT burn rate for equal temperatures (textbook reactivity form, own construction):

$$
R_{\mathrm{fus}} = n_D\, n_T\, \langle \sigma v \rangle\, V_p
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| τ*_He / τ_E | global He confinement over energy confinement | projected ≤ 10; JT-60U raised from about 3 to about 10 | [Whyte 2023, p. 9] |
| τ*_He / τ_E | burn-condition bound | ρ = τ*_α / τ_E must stay well below a critical value of 7 to 15 for D-T burning | [Reiter 1990, p. 2155] |
| R | edge recycling coefficient | 0.95 assumed in older studies; recent work argues recycled neutrals fuel poorly (R ~ 0) | [Abdou 2021, Sec. 3.4] |
| η_f | fuelling efficiency | see FC-2 | [Abdou 2021] |
| n τ_E multiplier | extra confinement needed to raise TBE from 0.2 to 0.3 | about a factor 2 | [Whyte 2023, p. 8] |

What it shows that a residence time cannot: TBE and ash fraction become outputs of confinement and pumping; power responds to D:T ratio and dilution; unequal D and T transport or pumping can be explored [Parisi 2024].

Main limitation: τ_p, τ*_He, R and η_f are poorly known and strongly coupled to edge physics. It is easy to build and hard to validate.

**Start with Candidate B**, because it conserves every species through pulse and dwell, gives the neutral pressure that FC-3 and FC-4 need, and has published parameters; use Candidate A to set its burn fraction.

## Unverified leads

- Abdou 2021 Eq. 3.6 and 3.7 give the burn fraction as a function of density, reactivity and an effective confinement time τ* built from τ and the recycling coefficient R. The printed forms, read in the paper, are f_b = ⟨σv⟩ n τ* / (2 + ⟨σv⟩ n τ*) and τ* ≅ τ / (1 - R). Jackson 2013 derives a similar analytic expression; only its abstract was read.
- The printed forms of Whyte 2023 Eq. 20 to 28 (power density, gain condition) were not read. Eq. 29 and the numbers quoted from Whyte were checked in the paper.
- Schwenzer 2024 states that 2.68 Pa m³/s of helium corresponds to 3.55e20 fusion reactions per second at 2 GW, while Day 2022 gives 7.2e20 /s for 2.6 Pa m³/s. The two differ by a factor of two in the particle count; I did not resolve which convention the thesis uses.
- The EU-DEMO plasma scenario paper cited by the thesis (Siccinio et al., Fusion Eng. Des. 176 (2022) 113047, DOI 10.1016/j.fusengdes.2022.113047) was seen only in a reference list.

## References

- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read from https://iris.polito.it/handle/11583/2995586)
- [Whyte 2023] D. G. Whyte, R. Delaporte-Mathurin, S. E. Ferry, S. Meschini, "Tritium burn efficiency in deuterium-tritium magnetic fusion", Nuclear Fusion 63 (2023) 126019; corrigendum Nucl. Fusion 64 (2024) 099501. https://doi.org/10.1088/1741-4326/acf3fb (full text read)
- [Abdou 2021] M. Abdou, M. Riva, A. Ying, C. Day, A. Loarte, L. R. Baylor, P. Humrickhouse, T. F. Fuerst, S. Cho, "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Reiter 1990] D. Reiter, G. H. Wolf, H. Kever, "Burn condition, helium particle confinement and exhaust efficiency", Nuclear Fusion 30 (1990) 2141-2155. https://doi.org/10.1088/0029-5515/30/10/012 (full text read)
- [Jackson 2013] G. L. Jackson, V. S. Chan, R. D. Stambaugh, "An Analytic Expression for the Tritium Burnup Fraction in Burning-Plasma Devices", Fusion Science and Technology 64 (2013) 8-12. https://doi.org/10.13182/FST13-A17042 (abstract only)
- [Parisi 2024] J. F. Parisi, S. Meschini, A. Rutkowski, A. Diallo, "Tritium-Lean Fusion Power Plants with Asymmetric Deuterium-Tritium Transport and Pumping", arXiv:2410.05238 (2024). https://arxiv.org/abs/2410.05238 (abstract only)
