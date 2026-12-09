# Fusion tritium fuel cycle modelling: synthesis

Basis: the 80 papers tabulated in [the paper lists](landscape-papers.md) (50 top-cited, 30 recent), plus the near-miss list where named. Citation counts are from OpenAlex, 2026-11-25. Classifications come from abstracts only.

## 1. What is being modelled

The literature asks five recurring questions.

1. **Can the plant breed enough?** Required TBR and self-sufficiency. This is the oldest question (Vogelsang 1972, Abdou 1986) and still the most cited.
2. **How much tritium is needed to start, and how fast can it double?** Start-up inventory and doubling time (Asaoka 1996, Kuan 1999, Coleman 2019, Meschini 2023).
3. **Where does the inventory sit, and how can it be cut?** Operational inventories per sub-system (TRIMO, CFTSIM, Schwenzer 2022, Flynn 2022).
4. **How much tritium reaches the coolant and the environment?** Blanket permeation and loss studies (FUS-TPC, EcosimPro models, Santucci 2020).
5. **How does a sub-system behave in operation?** Column dynamics, pulsed operation and control (Busigin 1995, Park 2021, Gómez-Pérez 2026).

Counts by keyword match on title and abstract (a paper can count more than once):

| Question | Top 50 | Recent 30 |
|---|---|---|
| Inventory size or minimisation | 31 | 20 |
| Permeation, losses, release (safety) | 26 | 13 |
| Required TBR or self-sufficiency | 19 | 12 |
| Operational dynamics (pulsed, transient, time-dependent) | 14 | 12 |
| Start-up inventory | 9 | 8 |
| Doubling time | 8 | 5 |
| Control or optimisation of operation | 8 | 7 |
| Accountancy | 1 | 3 |

Model types across the 80 papers, from abstracts: 27 do not state the method; 12 are equilibrium-stage or process-engineering models; about 10 are lumped physics-based ODE models; 7 name residence time explicitly; about 6 couple spatial transport to a system model; 3 are steady-state balances or spreadsheets; 2 use surrogates; the rest are analytic or other.

## 2. Component by model type

Papers are cited as first author and year. "Parameter only" means the component appears as an efficiency or fraction, not a model.

| Component | Model types seen | Representative papers |
|---|---|---|
| Plasma / burn | Parameter only (burn fraction) in most system models; analytic particle balance; 0-D multispecies balance; diffusive core-edge model; plasma codes coupled to flow code | Abdou 2021; Whyte 2023; Jackson 2013; Morandi 2026; Parisi 2024; Ananyev 2023 |
| Fuelling | Parameter only (fuelling efficiency); puffing versus core fuelling flows in a system model; supply scenario analysis | Abdou 2021; Meschini 2026 (arXiv); Chang 2014 |
| Vacuum pumping / DIR | Spreadsheet or steady flow split; residence time with DIR fraction; simplified hybrid pump-train model; control-oriented ODE | Day 2013; Coleman 2019; Flynn 2022; Teichmann 2023; Hattab 2026; Gómez-Pérez 2026 |
| Exhaust processing | Residence time or hold-up inside system codes; multi-component mass balance ODE | Kuan 1995; Busigin 1998 (CFTSIM); Dai 2026 (TSAP, not tabulated) |
| Isotope separation | Equilibrium-stage steady and dynamic; rigorous dynamic packed column with optimal control; Aspen Plus; Gaussian-process surrogate; lumped absorption column model | Kinoshita 1981; Busigin 1988, 1995; Iwai 2002; Park 2021; Wang 2022; Somers 2025; Barrow 2026; Neugebauer 2020 |
| Storage | Reserve-time parameter; hold-up in system codes; bed and tank scenario analysis | Abdou 2021; Cristescu 2007 (TRIMO); Chang 2014 |
| Breeding blanket | Residence time; lumped physics-based ODE; multi-D FEM coupled to system model; 2-D FEM component model; neutronics with PID control | Vogelsang 1972; Carella 2017; Urgorri 2017; Ying 2018; Dark 2021; Morgan 2013 |
| Tritium extraction | Efficiency parameter; analytical mass transfer; Modelica lumped model with uncertainty propagation; 1-D ODE bubble column; process design | Humrickhouse 2015; Alberghi 2022; Bonifetto 2023; Delaporte-Mathurin 2026; Garcinuño 2018 |
| Coolant purification | Bypass fraction and efficiency in system permeation codes | Franza 2013; Demange 2014; Santucci 2020; Carella 2017 |
| Heat exchanger / permeation | System permeation code (surface or diffusion limited); 2-D FEM; 1-D permeation in thermal-hydraulic code | Franza 2012; Farabolini 2006; Wang 2024 (RELAP5) |
| Plasma facing components | Loss fraction; steady particle balance; 1-D diffusion-trapping (stand-alone); trapping ODE inside system model; residence time with wall-loss data; surrogate | Doerner 2018; Arredondo 2021; Meschini 2025; Schmid 2025; Yang 2026 |
| Detritiation | Equilibrium-stage column design (CECE, water distillation); hold-up in TRIMO | Iwai 1996, 2000; Boniface 2017; Cristescu 2005 |
| Stack / release | Loss terms in system permeation codes; room and coolant-loop activity model | Franza 2013; Farabolini 2006; Hattab 2025 (SAETTA, near miss) |

## 3. Codes and tools

Availability is given only where an abstract or title states it. Groups come from abstracts or OpenAlex author affiliations.

| Tool | Group | Availability | Approach |
|---|---|---|---|
| Abdou-family model (Kuan 1995, Abdou 2021) | UCLA | not stated | Modular dynamic system model |
| Meschini 2023 model | MIT | not stated; built in Matlab Simulink | Time-dependent system model |
| FLOSHEET, DYNSIM, CFTSIM | Ontario Hydro (FLOSHEET, DYNSIM); CFTSIM group not stated | not stated | Process flowsheet simulators; dynamic ITER cycle with detailed ISS |
| TRIMO | EU ITER participating team | not stated | Dynamic hold-up per ITER sub-system |
| KATRIM | not stated (Gabowitsch 1989, near miss) | not stated | Deterministic and stochastic availability model |
| FUS-TPC | ENEA, Politecnico di Torino | not stated | System-level blanket and coolant permeation |
| EcosimPro models | CIEMAT; Kyoto Fusioneering | commercial platform | Object-oriented lumped physics ODE |
| GETTHEM | Politecnico di Torino | not stated | Modelica lumped thermal-hydraulics plus tritium |
| TRANSFORM | ORNL (Rader 2018, near miss) | not stated | Modelica system library with trace transport |
| TMAP4, TMAP7, MELCOR-TMAP | INL | INL-owned | 1-D transport; coupled to safety thermal-hydraulics |
| TMAP8 | INL | open source | MOOSE multiphysics plus 0-D fuel cycle ODE; surrogates |
| FESTIM | CEA, CNRS (Dark 2021 affiliations) | open source | Finite element diffusion-trapping |
| PathSim / PathView | MIT, UKAEA (author affiliations) | open source | Block-diagram dynamic simulation coupling 0-D, 1-D and FESTIM blocks |
| FFC Sim | Kyoto Fusioneering, CNL | not stated | Dynamic physics-based process simulation |
| MINERVA | Sapienza, KIT, ENEA (author affiliations) | not stated; Julia | Dynamic inner fuel cycle with DIR and bypass |
| FC-FNS (TC-FNS) | Kurchatov Institute | not stated; Excel | Flow and inventory model for DEMO-FNS |
| Aspen Plus, CODFISH | USTC; Surrey and UKAEA; SRNL | commercial; not stated | Distillation cascades |
| STELLA model | Kyoto University, JAEA (Kasada 2015, near miss) | commercial platform | System dynamics stock and flow |

## 4. How the field moved

Top-50 papers by decade: 1970s 1, 1980s 3, 1990s 7, 2000s 7, 2010s 18, 2020s 14.

- **1970s to 1980s.** Analytic and first-order models link breeding ratio, inventory and doubling time. Process simulators for cryogenic distillation appear in parallel.
- **1990s.** ITER drives dynamic plant simulators (Kuan 1995, CFTSIM) and dynamic ISS models with control. Kuan 1999 notes a move away from general residence-time models.
- **2000s.** Work narrows to ITER inventory tracking and accountancy (TRIMO) and detritiation design. Few plant-level studies.
- **2010s.** DEMO shifts attention to the outer cycle: blanket, extraction and coolant permeation at system level. DIR and the three-loop architecture reshape the inner cycle.
- **2020s.** Self-sufficiency studies return for DEMO, ARC, STEP and private designs. Residence-time system models are reused widely. Open-source tools, trapping physics, plasma coupling, control and surrogates arrive after 2023.

## 5. Gaps

- **Two separate traditions.** Inner-cycle process models and outer-cycle permeation models rarely share one framework. TMAP8 and PathSim are the first stated attempts.
- **Fuelling systems.** Pellet and gas injection appear only as an efficiency. No tabulated paper models injector hold-up or dynamics.
- **Storage and delivery.** Beds and buffers are a reserve time or a scenario count. Bed kinetics are not modelled dynamically.
- **Detritiation and stack release.** Water and atmosphere detritiation are designed at steady state. Dynamic release to the stack is absent.
- **Heat exchanger and steam generator.** Treated as a permeation area in steady or quasi-steady codes. Coupled thermal transients are rare (Wang 2024).
- **Isotopic composition.** Most system models track tritium only. Protium build-up and D:T balance appear from 2025 (Hattab 2026, Morandi 2026, Gómez-Pérez 2026).
- **Plasma coupling.** Burn fraction is usually an input. Self-consistent plasma and fuel cycle models are new and few.
- **Uncertainty and validation.** Only Bonifetto 2023 states uncertainty propagation. Validation against plant data is limited to ISS columns and CECE.
- **Availability and failures.** Stochastic outage models date from the 1980s (Abdou 1986, KATRIM) and were not continued.
- **Control.** Closed-loop control exists for ISS columns and, since 2026, the DIR storage loop. Plant-wide control is not modelled.
- **Method transparency.** A third of abstracts do not name the model type. Model equations must be taken from full texts.

## References

- [Abdou 1986] Mohamed Abdou et al.. Deuterium-Tritium Fuel Self-Sufficiency in Fusion Reactors. Fusion Technology (1986). https://doi.org/10.13182/fst86-a24715
- [Abdou 2021] M. Abdou, M. Riva, A. Ying, C. Day, A. Loarte, L. R. Baylor, P. Humrickhouse, T. F. Fuerst, S. Cho, "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Alberghi 2022] Ciro Alberghi et al.. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design (2022). https://doi.org/10.1016/j.fusengdes.2022.113083
- [Ananyev 2023] Sergey S. Ananyev et al.. Calculation of Consistent Plasma Parameters for DEMO-FNS Using Ionic Transport Equations and Simulation of the Tritium Fuel Cycle. Applied Sciences (2023). https://doi.org/10.3390/app13148552
- [Arredondo 2021] Rodrigo Arredondo et al.. Preliminary estimates of tritium permeation and retention in the first wall of DEMO due to ion bombardment. Nuclear Materials and Energy (2021). https://doi.org/10.1016/j.nme.2021.101039
- [Asaoka 1996] Yoshiyuki Asaoka et al.. Requirements of Tritium Breeding Ratio for Early Fusion Power Reactors. Fusion Technology (1996). https://doi.org/10.13182/fst96-a11963044
- [Barrow 2026] Emma A. Barrow et al.. Bayesian Optimisation for Minimising Tritium Losses Within the Hydrogen Isotope Separation System of the Fusion Fuel Cycle. Processes (2026). https://doi.org/10.3390/pr14091373
- [Boniface 2017] Hugh A. Boniface et al.. Water Detritiation System for ITER—Evaluation of Design Parameters. Fusion Science & Technology (2017). https://doi.org/10.1080/15361055.2017.1290970
- [Bonifetto 2023] R. Bonifetto et al.. Modelling the PbLi flow including tritium transport and permeation with GETTHEM. Nuclear Materials and Energy (2023). https://doi.org/10.1016/j.nme.2023.101500
- [Busigin 1988] Anthony Busigin et al.. FLOSHEET - A Computer Program for Simulating Hydrogen Isotope Separation Systems. Fusion Technology (1988). https://doi.org/10.13182/fst88-a25187
- [Busigin 1995] Anthony Busigin et al.. Steady State and Dynamic Simulation of the ITER Hydrogen Isotope Separation System. Fusion Technology (1995). https://doi.org/10.13182/fst95-a30459
- [Busigin 1998] Anthony Busigin et al.. CFTSIM-ITER dynamic fuel cycle model. Fusion Engineering and Design (1998). https://doi.org/10.1016/s0920-3796(98
- [Carella 2017] E. Carella et al.. Tritium modelling in HCPB breeder blanket at a system level. Fusion Engineering and Design (2017). https://doi.org/10.1016/j.fusengdes.2017.01.051
- [Chang 2014] Min Ho Chang et al.. Alternative analysis for fuel storage and delivery in the ITER Tritium Plant. Fusion Engineering and Design (2014). https://doi.org/10.1016/j.fusengdes.2013.12.057
- [Coleman 2019] M. Coleman et al.. DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints. Fusion Engineering and Design (2019). https://doi.org/10.1016/j.fusengdes.2019.01.150
- [Cristescu 2005] Ioana-R. Cristescu et al.. ITER Dynamic Tritium Inventory Modeling Code. Fusion Science & Technology (2005). https://doi.org/10.13182/fst05-a939
- [Cristescu 2007] Ioana-R. Cristescu et al.. Tritium inventories and tritium safety design principles for the fuel cycle of ITER. Nuclear Fusion (2007). https://doi.org/10.1088/0029-5515/47/7/s08
- [Dark 2021] James Dark et al.. Influence of hydrogen trapping on WCLL breeding blanket performances. Nuclear Fusion (2021). https://doi.org/10.1088/1741-4326/ac28b0
- [Day 2013] Christian Day et al.. The Direct Internal Recycling concept to simplify the fuel cycle of a fusion power plant. Fusion Engineering and Design (2013). https://doi.org/10.1016/j.fusengdes.2013.05.026
- [Delaporte-Mathurin 2026] Rémi Delaporte-Mathurin et al.. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv (2026). https://doi.org/10.48550/arxiv.2603.25751
- [Demange 2014] David Demange et al.. Tritium management and anti-permeation strategies for three different breeding blanket options foreseen for the European Power Plant Physics and Technology Demonstration reactor study. Fusion Engineering and Design (2014). https://doi.org/10.1016/j.fusengdes.2014.04.028
- [Doerner 2018] R.P. Doerner et al.. Implications of PMI and wall material choice on fusion reactor tritium self-sufficiency. Nuclear Materials and Energy (2018). https://doi.org/10.1016/j.nme.2018.12.006
- [Farabolini 2006] Wilfrid Farabolini et al.. Tritium control modelling for a helium cooled lithium–lead blanket of a fusion power reactor. Fusion Engineering and Design (2006). https://doi.org/10.1016/j.fusengdes.2005.07.018
- [Flynn 2022] Holly B. Flynn et al.. Investigating the application of Kalman Filters for real-time accountancy in fusion fuel cycles. Fusion Engineering and Design (2022). https://doi.org/10.1016/j.fusengdes.2022.113037
- [Franza 2012] F. Franza et al.. A model for tritium transport in fusion reactor components: The FUS-TPC code. Fusion Engineering and Design (2012). https://doi.org/10.1016/j.fusengdes.2012.01.002
- [Franza 2013] F. Franza et al.. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. Fusion Engineering and Design (2013). https://doi.org/10.1016/j.fusengdes.2013.05.045
- [Gabowitsch 1989] Eugen Gabowitsch et al.. Computer Simulation of Tritium Systems for Fusion Technology. Fusion Technology (1989). https://doi.org/10.13182/fst89-a29143
- [Garcinuño 2018] Belit Garcinuño et al.. The tritium extraction and removal system for the DCLL-DEMO fusion reactor. Nuclear Fusion (2018). https://doi.org/10.1088/1741-4326/aacb89
- [Gómez-Pérez 2026] C.A. Gómez-Pérez et al.. Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO. arXiv (2026). https://doi.org/10.48550/arxiv.2607.10866
- [Hattab 2025] Federico Hattab et al.. Activity assessment in water coolant loops and rooms using the SAETTA tritium transport code. Fusion Engineering and Design (2025). https://doi.org/10.1016/j.fusengdes.2025.115184
- [Hattab 2026] Federico Hattab et al.. Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling. Fusion Engineering and Design (2026). https://doi.org/10.1016/j.fusengdes.2026.115668
- [Humrickhouse 2015] Paul W. Humrickhouse et al.. Vacuum Permeator Analysis for Extraction of Tritium from DCLL Blankets. Fusion Science & Technology (2015). https://doi.org/10.13182/fst14-941
- [Iwai 1996] Yasunori Iwai et al.. Design Study of Feasible Water Detritiation Systems for Fusion Reactor of ITER Scale. Journal of Nuclear Science and Technology (1996). https://doi.org/10.1080/18811248.1996.9732041
- [Iwai 2002] Yasunori Iwai et al.. Numerical Estimation Method of the Hydrogen Isotope Inventory in the Hydrogen Isotope Separation System for Fusion Reactor. Journal of Nuclear Science and Technology (2002). https://doi.org/10.1080/18811248.2002.9715247
- [Jackson 2013] G.L. Jackson et al.. An Analytic Expression for the Tritium Burnup Fraction in Burning-Plasma Devices. Fusion Science & Technology (2013). https://doi.org/10.13182/fst13-a17042
- [Kasada 2015] Ryuta Kasada et al.. A system dynamics model for stock and flow of tritium in fusion power plant. Fusion Engineering and Design (2015). https://doi.org/10.1016/j.fusengdes.2015.03.047
- [Kinoshita 1981] Masahiro Kinoshita et al.. Computer Analysis on Steady State Separation Characteristics of Hydrogen Isotope Separation System by Cryogenic Distillation. Journal of Nuclear Science and Technology (1981). https://doi.org/10.1080/18811248.1981.9733286
- [Kuan 1995] William Kuan et al.. Time-dependent tritium inventories and flow rates in fuel cycle components of a tokamak fusion reactor. Fusion Engineering and Design (1995). https://doi.org/10.1016/0920-3796(95
- [Kuan 1999] William Kuan et al.. A New Approach for Assessing the Required Tritium Breeding Ratio and Startup Inventory in Future Fusion Reactors. Fusion Technology (1999). https://doi.org/10.13182/fst99-a84
- [Meschini 2023] Samuele Meschini et al.. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Meschini 2025] Samuele Meschini et al.. Impact of trapping on tritium self-sufficiency and tritium inventories in fusion power plant fuel cycles. Nuclear Fusion (2025). https://doi.org/10.1088/1741-4326/adacfa
- [Meschini 2026] Samuele Meschini et al.. On the Relationship Between Plasma and Tritium Fuel Cycle Through Matter Injection and Particle Exhaust. arXiv (2026). https://doi.org/10.48550/arxiv.2606.28043
- [Morandi 2026] Alessandro Morandi et al.. Modeling fuel cycle dynamics beyond 50:50 deuterium–tritium operation. Fusion Engineering and Design (2026). https://doi.org/10.1016/j.fusengdes.2026.115982
- [Morgan 2013] Lee Morgan et al.. Tritium breeding control within liquid metal blankets. Fusion Engineering and Design (2013). https://doi.org/10.1016/j.fusengdes.2012.11.011
- [Neugebauer 2020] C. Neugebauer et al.. Technology Development for Isotope Rebalancing and Protium Removal in the EU-DEMO Fuel Cycle. Fusion Science & Technology (2020). https://doi.org/10.1080/15361055.2019.1704139
- [Parisi 2024] J. F. Parisi et al.. Tritium-Lean Fusion Power Plants with Asymmetric Deuterium-Tritium Transport and Pumping. arXiv (2024). https://doi.org/10.48550/arxiv.2410.05238
- [Park 2021] Damdae Park et al.. Dynamic optimization of cryogenic distillation operation for hydrogen isotope separation in fusion power plant. International Journal of Hydrogen Energy (2021). https://doi.org/10.1016/j.ijhydene.2021.04.199
- [Rader 2018] Jordan D. Rader et al.. Verification of Modelica-Based Models with Analytical Solutions for Tritium Diffusion. Nuclear Technology (2018). https://doi.org/10.1080/00295450.2018.1431505
- [Santucci 2020] Alessia Santucci et al.. The issue of Tritium in DEMO coolant and mitigation strategies. Fusion Engineering and Design (2020). https://doi.org/10.1016/j.fusengdes.2020.111759
- [Schmid 2025] K. Schmid. Re-evaluation of the impact of wall retention on Tritium-self-sufficiency in fusion reactors. Nuclear Fusion (2025). https://doi.org/10.1088/1741-4326/ada458
- [Schwenzer 2022] Jonas Caspar Schwenzer et al.. Operational Tritium Inventories in the EU-DEMO Fuel Cycle. Fusion Science & Technology (2022). https://doi.org/10.1080/15361055.2022.2101834
- [Somers 2025] Alex D Somers et al.. An optimization approach for cryogenic distillation-based protium removal systems in magnetic fusion energy fuel cycles. Fusion Engineering and Design (2025). https://doi.org/10.1016/j.fusengdes.2025.115534
- [Teichmann 2023] Tim Teichmann et al.. Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO. Fusion Science & Technology (2023). https://doi.org/10.1080/15361055.2023.2229679
- [Urgorri 2017] F.R. Urgorri et al.. Tritium transport modeling at system level for the EUROfusion dual coolant lithium-lead breeding blanket. Nuclear Fusion (2017). https://doi.org/10.1088/1741-4326/aa7f9d
- [Vogelsang 1972] W.F. Vogelsang. Breeding Ratio, Inventory, and Doubling time in a D-T Fusion Reactor. Nuclear Technology (1972). https://doi.org/10.13182/nt72-a16045
- [Wang 2022] Xiande Wang et al.. Hydrogen isotope inventory evaluation of hydrogen isotopes separation system of CFETR using Aspen Plus simulator. Fusion Engineering and Design (2022). https://doi.org/10.1016/j.fusengdes.2022.113078
- [Wang 2024] Wenjia Wang et al.. Development and verification of tritium transport code based on RELAP5/MOD3.3 with generic model towards COOL blanket. Fusion Engineering and Design (2024). https://doi.org/10.1016/j.fusengdes.2023.114138
- [Whyte 2023] Dennis G. Whyte et al.. Tritium burn efficiency in deuterium–tritium magnetic fusion. Nuclear Fusion (2023). https://doi.org/10.1088/1741-4326/acf3fb
- [Yang 2026] Lin Yang et al.. Multiscale assessment of tritium behavior in preliminary fusion pilot plant design using surrogate models in TMAP8. Nuclear Fusion (2026). https://doi.org/10.1088/1741-4326/ae9965
- [Ying 2018] Alice Ying et al.. Breeding blanket system design implications on tritium transport and permeation with high tritium ion implantation: A MATLAB/Simulink, COMSOL integrated dynamic tritium transport model for HCCR TBS. Fusion Engineering and Design (2018). https://doi.org/10.1016/j.fusengdes.2018.04.093
