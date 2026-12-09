---
id: FC-4
title: "Direct internal recycling"
aka: "DIR"
order: 40
status: notes
summary: "Direct internal recycling is a short-cut in the fuel cycle. It pulls pure hydrogen isotopes out of the torus exhaust right at the pump and sends them back to fuelling."
receives: "Torus exhaust from the fusion chamber pump (FC-3)"
sends: "Pure hydrogen isotopes back to fuelling; a helium-enriched remainder to exhaust processing (FC-5)"
---
## What it is

Direct internal recycling is a short-cut in the fuel cycle. It pulls pure hydrogen isotopes out of the torus exhaust right at the pump and sends them back to fuelling. The tritium plant then only sees the remainder, so it can be much smaller and hold less tritium [Day 2013; Day 2022].

Torus exhaust goes in: mostly unburnt D and T, with helium, seeding gases and impurities. A pure hydrogen-isotope stream (the permeate) goes to gas distribution and fuelling. A helium-enriched remainder (the retentate) goes on to exhaust processing [Schwenzer 2024]. The share recycled is the DIR ratio or DIR fraction [Day 2022].

The leading technology is the metal foil pump. A cold plasma makes atomic hydrogen in front of a thin niobium, vanadium or palladium-alloy foil. Atoms enter the metal without the usual surface barrier and leave on the other side, even against a higher pressure; helium cannot pass. This is superpermeation [Peters 2017; Li 2024]. The alternative is a multi-stage cryopump with stage-wise regeneration [Day 2022].

## L1 candidates

### Candidate A: Parametric splitter with pressure cut-off and Sieverts hold-up

The foil pump is a hold-up-free separator with a fixed recovery fraction for each hydrogen isotopologue. Below a threshold pressure the plasma source goes out and recovery drops to zero. This is how the KIT simulator models it [Schwenzer 2024, Sec. 5.2.3]. An inventory is added from gas volumes and hydrogen dissolved in the foil [Schwenzer 2022, Sec. II.B].

State variables: none in the simulator form. Optionally one inventory per species if the hold-up below is made dynamic.

Permeate flow of hydrogen species i, as described in words in [Schwenzer 2024, Sec. 5.2.3] (my rendering):

$$
F_{i,\mathrm{perm}} = \begin{cases} \eta_i\; F_{i,\mathrm{in}} & p_{\mathrm{in}} \ge p_{\mathrm{low}} \\ 0 & p_{\mathrm{in}} < p_{\mathrm{low}} \end{cases}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.3]{status=own}

DIR ratio as defined in words in [Day 2022, Sec. 3.1] (my rendering):

$$
R_{\mathrm{DIR}} = \frac{F_{Q_2,\mathrm{recycled}}}{F_{Q_2,\mathrm{exhaust}}}
$$

::source[own construction, built on Day 2022 section 3.1]{status=own}

Dissolved tritium concentration in the foil, bounded by the downstream partial pressure because permeation is surface limited and the profile is flat [Schwenzer 2022, Sec. II.B]:

$$
c_T = K\; p_{T_2}^{\,0.5}
$$

::source[Schwenzer 2022, p. 668]{status=verified}

Dissolved foil inventory (own algebra from the line above):

$$
I_{\mathrm{foil}} = c_T\; A_{\mathrm{foil}}\; d_{\mathrm{foil}}\; M_T
$$

::source[own construction, built on Schwenzer 2022 section II.B]{status=own}

Effective inner-loop processing time with DIR, from a tritium balance over DIR loop, fuel clean-up and isotope separation [Meschini 2023, Eq. 41]:

$$
\dot m_{\mathrm{tot}}\; t_{p,\mathrm{eff}} = \dot m_{\mathrm{DIR}}\,\tau_{\mathrm{DIR}} + \dot m_{fc}\,\tau_{fc} + \dot m_{\mathrm{ISS}}\,\tau_{\mathrm{ISS}}
$$

::source[Meschini 2023, eq. 41]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| η_i | recovery fraction, all Q2 species | 0.8 | [Schwenzer 2024, Table A.1] |
| R_DIR | target DIR ratio, EU-DEMO | 0.8, argued to be an optimum between inner and outer loop loads | [Day 2022, Sec. 3.1 and 4.15.1] |
| f_DIR | DIR fraction in ARC-class study | 0.3 baseline, range 0.1 to 0.9 | [Meschini 2023, Table 3] |
| p_low | lower operating pressure of the foil pump plasma source | about 1 Pa | [Schwenzer 2024, Sec. 3.1.4 and Table A.1] |
| p_low,DIRL | ring line pressure held by the dwell bypass | 100 Pa | [Schwenzer 2024, Table A.1] |
| streams | torus to separation / recycled / to exhaust processing, as % of torus tritium input | 99.4 / 79.5 / 19.9 % | [Schwenzer 2024, Table 3.5] |
| K_Nb, K_V | Sieverts constants for tritium at 1000 K | 19.39 and 13.78 mol m⁻³ Pa⁻⁰·⁵ | [Schwenzer 2022, Sec. II.B, citing Peters 2020] |
| p_T2,down | tritium partial pressure downstream | 53 Pa (downstream total 105 Pa) | [Schwenzer 2022, Sec. II.B] |
| foil, per pump | area and thickness | 2.83 m², 0.1 mm | [Schwenzer 2022, Sec. II.B] |
| pumps | number and size | 54 tubular pumps, 2 m long, 0.45 m diameter, in 9 casks | [Schwenzer 2022, Sec. II.B] |
| I_foil | dissolved tritium, all pumps | 4.6 g (V) or 6.4 g (Nb) | [Schwenzer 2022, Sec. II.B] |
| I_gas | gaseous tritium in all foil pumps, 3 Pa upstream, 500 K | 2.8 g | [Schwenzer 2022, Sec. II.B] |
| I_MFP, other estimate | 200 m² foil at 700 °C: dissolved / gas / total | about 10 g / 1.5 g / 11.5 g | [Haertl 2022, Sec. 3.2] |
| loop residence times | DIRL / INTL / OUTL | 0.25 h / 1.7 h / 38 h | [Day 2022, Table 13] |
| TBR benefit | required TBR at η_f f_b = 1 %: no DIR / 80 % DIR | 1.120 / 1.075 | [Abdou 2021, Sec. 4.2.3] |

What it shows that a residence time cannot: the split of the exhaust into a fast loop and a slow loop, the loss of DIR during dwell (all gas goes to the tritium plant path), and helium and protium enrichment in the retentate.

Main limitation: recovery is an input. The model cannot say how much foil area or plasma power 80 % needs, and it assumes equal recovery for all isotopologues.

### Candidate B: Flux-limited foil area model

The permeate flow is limited by the superpermeation flux density times the foil area. The flux density is set by the atomic hydrogen supply (plasma power), not by the pressure difference. The DIR fraction then follows from area, flux and exhaust flow. The flux numbers are published; the min-form closure is my own construction.

State variables: none (algebraic), or the Candidate A hold-ups.

Permeate flow capped by foil capacity (own construction using published flux densities):

$$
F_{Q_2,\mathrm{perm}} = \min\!\left( \eta_{\max}\, F_{Q_2,\mathrm{in}},\;\; j_{\mathrm{SP}}\, A_{\mathrm{foil}}\, \phi_{\mathrm{cap}} \right)
$$

::source[own construction]{status=own}

DIR fraction as measured for a 1 % He in H2 feed [Li 2024, Eq. 1]:
DIR fraction as measured for a 1 % He in H2 feed, written here as a fraction where the paper multiplies by 100 % [Li 2024, Eq. 1]:
$$
\mathrm{DIR}_f = \frac{n_{\mathrm{permeate}}}{0.99\; n_{\mathrm{feed}}}
$$

::source[Li 2024, eq. 1]{status=verified}

Helium concentration (in %) leaving in the retentate for a 1 % He feed, with DIR_f as a fraction [Li 2024, Eq. 2]:

$$
C_{He} = \frac{100}{100 - 99\; \mathrm{DIR}_f}
$$

::source[Li 2024, eq. 2]{status=verified}

Semi-batch DIR fraction from integrated flows [Li 2024, Eq. 3]:

$$
\mathrm{DIR}_f = \frac{\int n_{\mathrm{permeate}}\, dt}{0.99 \int n_{\mathrm{feed}}\, dt}
$$

::source[Li 2024, eq. 3]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| j_SP, Nb | plasma-driven permeation flux, Nb foil, 15 to 60 Pa upstream | 4 to 6 Pa m³ s⁻¹ m⁻²; scales linearly with microwave power (1 to 3 kW, 0.3 m source) | [Haertl 2022, Sec. 3.2.1] |
| j_SP, measured | H2 / D2 flux; highest so far | 4.3 / 4.4 Pa m³ s⁻¹ m⁻²; 6.6 for H2 | [Day 2022, Sec. 4.3.2] |
| j_SP, PdCu | PdCu foil at 75 °C, 10 Pa, RF plasma | about 5e-3 mol(H) m⁻² s⁻¹; about 4e-3 at DIR_f = 92 % | [Li 2024, Sec. 3] |
| flux decline | drop in flux as DIR fraction rises to about 90 % | about 13 % | [Li 2024, Sec. 4] |
| A_foil, PdCu | area for 100 Pa m³/s exhaust at about 90 % DIR | about 22 m² | [Li 2024, abstract and Sec. 4] |
| A_foil, EU-DEMO | total foil surface, 10 ports, 6 pumps each | about 200 m² | [Haertl 2022, Sec. 3.2.3] |
| φ_cap | capacity factor: continuous / semi-batch | 90 % / 50 % assumed | [Li 2024, Sec. 4] |
| η_max | continuous DIR fraction demonstrated / semi-batch | 92 % / above 99.8 % | [Li 2024, abstract] |
| optimum pressure | upstream pressure for maximum atomic flux (PdCu rig) | 10 Pa | [Li 2024, Sec. 3] |
| compression | measured compression ratio across the foil | 70 (2 Pa to 140 Pa); up to 100 | [Peters 2017; Day 2022] |
| downstream pressure | flux maintained while compressing to | above 1000 Pa | [Li 2024, Sec. 1] |
| isotope effect | H versus D flux | nominally identical | [Li 2024, Sec. 1; Day 2022] |
| He effect, Nb | flux attenuated as He fraction rises 0 to 30 % at 807 °C | "significantly" | [Li 2024, Sec. 1, citing earlier work] |
| Q_DIRL | pure Q2 separated at 80 % DIR, EU-DEMO | about 341 Pa m³/s | [Teichmann 2024, Sec. IV.C] |

Derived check (my arithmetic): 341 Pa m³/s over 200 m² is 1.7 Pa m³ s⁻¹ m⁻², about a third of the measured flux density, so the EU-DEMO layout carries area margin.

What it shows that a residence time cannot: DIR fraction as a design output of foil area and plasma power; saturation when exhaust flow rises; the weak isotope dependence; the trade between DIR fraction and helium content of the retentate.

Main limitation: laboratory fluxes on square-centimetre to small-tube samples, mostly with protium and deuterium. Magnetic field, helium ion effects and long-term surface stability are open [Day 2022; Li 2024; Peters 2017].

### Candidate C: Surface-limited superpermeation balance (own construction)

For a physics-based flux, treat the foil as one well-mixed concentration node. Atomic hydrogen is absorbed from the plasma side; dissolved hydrogen leaves by recombination on both surfaces. The published descriptions give the ingredients: flux independent of diffusivity and thickness, near-uniform concentration across the foil, recombination on both sides with different rates [Li 2024, Sec. 1; Peters 2017, Sec. 2]. The equations are my own construction in the standard recombination-limited form; the underlying surface model is attributed in Li 2024 to Pick and Sonnenberg (1985) and Livshits et al. (1990), which I did not open.

State variable: mean dissolved concentration c in the foil (per isotope).

Foil balance with atomic absorption and two-sided recombination (own construction):

$$
d_{\mathrm{foil}}\; \frac{dc}{dt} = \xi\; \Gamma_H - 2 K_{r,u}\, c^2 - 2 K_{r,d}\, c^2 + 2 K_{d,d}\; p_{\mathrm{down}}
$$

::source[own construction]{status=own}

Steady-state fraction of absorbed atoms that permeates, for negligible downstream re-absorption (own algebra):

$$
\chi = \frac{K_{r,d}}{K_{r,u} + K_{r,d}}
$$

::source[own construction]{status=own}

Arrhenius solubility used for the hold-up [Peters 2017, Eq. 2]:

$$
S = S_0\, \exp\!\left( \frac{-E_{\mathrm{sol}}}{k T} \right)
$$

::source[Peters 2017, eq. 2]{status=verified}

Arrhenius diffusivity, which must stay fast enough not to limit the flux [Peters 2017, Eq. 1]:

$$
D = D_0\, \exp\!\left( \frac{-E_D}{k T} \right)
$$

::source[Peters 2017, eq. 1]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| ξ Γ_H | absorbed atomic flux | fit to measured j_SP of Candidate B | [Haertl 2022; Li 2024] |
| K_r,u / K_r,d | upstream / downstream recombination coefficients | not found in what I read; asymmetry is what gives compression | — |
| T_foil | operating temperature | Nb up to 1000 °C; V at 290 °C in HERMES; PdCu at 75 °C | [Haertl 2022; Peters 2017; Li 2024] |
| minimum T | lower temperature bound for V | above 200 °C to stay in the α phase and avoid hydrides | [Peters 2017, Sec. 2.2] |
| compression limit | theoretical maximum compression | up to 1e10 | [Peters 2017, Sec. 2.3] |

What it shows that a residence time cannot: foil inventory transients at start-up and dwell, isotope exchange inside the foil, and the downstream pressure at which back-flow sets in.

Main limitation: my own construction with unsourced surface coefficients. It is a place-holder for a FESTIM-derived surrogate rather than a validated model.

**Start with Candidate B**, because it keeps the simple splitter of Candidate A but makes the DIR fraction depend on foil area and measured flux density, which are the quantities the designers actually vary.

## Unverified leads

- The content of Day and Giegerich 2013 (the spreadsheet fuel cycle model and its inventory numbers) was not read; only the DIR description in the paper, and its description in Giegerich 2016 and Peters 2017, were seen.
- B. J. Peters, "Development of a Hydrogen-Selective Vacuum Pump on the Basis of Superpermeation", PhD thesis, KIT, 2020, DOI 10.5445/IR/1000122305: source of the Sieverts constants used above, seen only as reference 10 of Schwenzer 2022. It likely contains a proper foil pump model.
- S. Hanke et al., "Progress of the R&D programme to develop a metal foil pump for DEMO", Fusion Engineering and Design 161 (2020) 111890: seen as reference 40 of Schwenzer 2024; DOI not confirmed.
- M. A. Pick, K. Sonnenberg, J. Nucl. Mater. 131 (1985) 208-220, DOI 10.1016/0022-3115(85)90459-3, and A. I. Livshits, M. E. Notkin, A. A. Samartsev, J. Nucl. Mater. 170 (1990) 79-94, DOI 10.1016/0022-3115(90)90329-L: seen in the reference list of Li 2024 only. Recombination coefficients for Candidate C should come from these or from the Peters thesis.
- C. Li et al., "Low temperature hydrogen plasma permeation in palladium and its alloys for fuel recycling in fusion systems", J. Nucl. Mater. 582 (2023) 154484, DOI 10.1016/j.jnucmat.2023.154484: reference list only.
- A 2025 SSRN preprint, "Analysis and Modelling of Inner Fuel Cycle Dynamics Using Exhaust Bypass and Direct Internal Recycling" (Hattab, Giegerich and co-authors per a search snippet; https://papers.ssrn.com/abstract=5398054), returned 403 and was not read.
- Kathage et al., "Experimental Progress in the Development of a Metal Foil Pump for DEMO", Plasma 6 (2023), and Luo et al., "Assessment of Metal Foil Pump Configurations for EU-DEMO", Energies (2024): search hits only.

## References

- [Day 2013] C. Day, T. Giegerich, "The Direct Internal Recycling concept to simplify the fuel cycle of a fusion power plant", Fusion Engineering and Design 88 (2013) 616-620. https://doi.org/10.1016/j.fusengdes.2013.05.026 (full text held; the DIR description was read, the inventory model and its numbers were not)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Peters 2017] B. J. Peters, C. Day, "Analysis of low pressure hydrogen separation from fusion exhaust gases by the means of superpermeability", Fusion Engineering and Design 124 (2017) 696-699. https://doi.org/10.1016/j.fusengdes.2017.05.124 (full text read, open copy at https://doi.org/10.5445/IR/1000071242)
- [Li 2024] C. Li, J. D. Way, T. F. Fuerst, C. A. Wolden, "Direct internal recycling fractions approaching unity", Fusion Engineering and Design 209 (2024) 114705. https://doi.org/10.1016/j.fusengdes.2024.114705 (full text read, open copy at https://www.osti.gov/pages/biblio/2496607)
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141 (2019) 79-90. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read; models the foil pumps as a separation fraction f_DIR)
- [Gomez-Perez 2026] C. A. Gomez-Perez, M. van Berkel, L. Ozkan, "Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO", arXiv:2607.10866 (2026). https://arxiv.org/abs/2607.10866 (preprint, full text read; a control-oriented dynamic model of the DIR loop)
