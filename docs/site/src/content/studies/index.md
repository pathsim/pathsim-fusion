# Studies

Together the studies show what the package can do. They are studies and code-to-code comparisons: a model is run and compared with a published model, another code or numbers printed in a paper. They are not validation, because none of the references so far is a measurement on a plant. Where a reference is experimental data, the table says so. A study is listed here before it is run, with what it will be compared against and how good that reference is.

## Completed

Each study has a notebook and a PathView model. The model file holds the whole model of the notebook: the blocks, their parameters, the connections and the solver settings. It opens in the browser, or can be downloaded and opened in PathView from the file menu. The comparison with the reference data is in the notebook only. Every model file is rebuilt and run outside PathView and compared with its notebook by `docs/site/scripts/check_models.py`.

### The ARC fuel cycle, against the original model

The residence time model of the ARC fuel cycle of Meschini 2023, built from eleven L0 blocks. Over the first four days the inventories of the breeding blanket, the extraction system, the isotope separation system and the storage agree with the output of the original Simulink model to 6 × 10⁻⁵. A regression test in the repository holds this comparison to 10⁻³.

![Tritium inventories of the breeding blanket, tritium extraction, isotope separation and storage over four days; the line of PathSim-Fusion passes through every reference point.](/figures/arc-meschini.svg)

PathSim-Fusion (line) against the published model output (discs). The lines look thick because the plasma is pulsed. Reference data: Meschini 2023, Fig. 8(a), from the repository of the paper.

[Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/fuel_cycle_arc.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/fuel-cycle-arc.pvm). [Download the model](/models/fuel-cycle-arc.pvm).

### The ARC fuel cycle with a bubble column

The L0 extraction block is replaced by `GasLiquidContactor`, as in Delaporte-Mathurin 2026. The extraction efficiency agrees with the published run within 4 × 10⁻⁶ and the inventories within 3 × 10⁻⁴; the storage reaches its minimum of 0.7766 kg after 1.76 days. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a8_fuel_cycle_arc_glc.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/a8-fuel-cycle-arc-glc.pvm). [Download the model](/models/a8-fuel-cycle-arc-glc.pvm). The model takes minutes to run, because the column solves a boundary value problem at every evaluation.

:::note[The published run is reproduced as it was run]
In the published script the splitter after the heat exchanger has no fractions, so all of the heat exchanger outflow returns to the blanket. The study reproduces the run as published, not the flowsheet as drawn.
:::

### The ARC fuel cycle, against TMAP8

The same model against the TMAP8 benchmark of the Meschini 2023 case, over 20 days. PathSim-Fusion matches the original model to 10⁻⁴. TMAP8 differs from it by up to 5 %, which comes from its taking one implicit Euler step per plasma phase. TMAP8 uses the mean values of Table 5 of the paper, not the baseline of Tables 3 and 4. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a9_fuel_cycle_arc_tmap8.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/a9-fuel-cycle-arc-tmap8.pvm). [Download the model](/models/a9-fuel-cycle-arc-tmap8.pvm).

### The fuel cycle of Abdou 2021

The model of Abdou 2021 rebuilt from L0 blocks and run for 30 years, in about 100 s. A direct solve of the same equations with SciPy's Radau method agrees with PathSim-Fusion to 5 × 10⁻⁵. The TMAP8 benchmark differs by up to 16 % in the extraction system and 4 % in the final storage inventory (1256 against 1312 kg), from its growing implicit Euler steps. The result is within 12 % of the digitised Fig. 3 of the paper. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a15_fuel_cycle_abdou.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/a15-fuel-cycle-abdou.pvm). [Download the model](/models/a15-fuel-cycle-abdou.pvm). The 30 years take minutes to run.

### Plant power balance through pulse and dwell

The balance of plant at L0 with a lossless thermal store, against the cycle efficiencies of Szogradi 2021 (37.6 % in the pulse, 21.9 % in the dwell). Real tanks are to follow. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/plant_power_balance_l0.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/plant-power-balance-l0.pvm). [Download the model](/models/plant-power-balance-l0.pvm). The model holds the three runs of the notebook side by side: direct coupling and a store of 600 s and 3000 s.

## Examples

The examples show one block or one small loop each. They are not compared with another code. Each has a notebook and a PathView model with the whole model of the notebook.

### A minimal tritium fuel cycle

Storage, plasma, breeding blanket and tritium extraction in one loop, the four blocks the ARC model is built up from. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/fuel_cycle_basic.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/fuel-cycle-basic.pvm). [Download the model](/models/fuel-cycle-basic.pvm).

### Pulse and dwell power schedule

`PulsedPowerSource` over seven cycles, with the thermal energy it delivers. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/pulsed_power_source.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/pulsed-power-source.pvm). [Download the model](/models/pulsed-power-source.pvm).

### Turbine-generator shaft

`ShaftGenerator` in a load rejection with three inertia constants, and in a load step with damping. The notebook runs two simulations, so there are two models. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/shaft_generator.ipynb).

- Load rejection: [open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/shaft-generator.pvm), [download the model](/models/shaft-generator.pvm).
- Load step: [open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/shaft-generator-load-step.pvm), [download the model](/models/shaft-generator-load-step.pvm).

### Steam turbine governor

`TurbineGovernor` after a step in the load reference, and on a rotating mass after a step in the load. The notebook runs two simulations, so there are two models. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/turbine_governor.ipynb).

- Load reference step: [open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/turbine-governor.pvm), [download the model](/models/turbine-governor.pvm).
- Frequency response: [open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/turbine-governor-frequency-response.pvm), [download the model](/models/turbine-governor-frequency-response.pvm).

### Tritium sampling with a bubbler

`Bubbler4` on a constant stream over 30 days, with the vials replaced every 10 days. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/bubbler.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/bubbler.pvm). [Download the model](/models/bubbler.pvm).

### Tritium detection with an ionisation chamber

Three `IonisationChamber` blocks on the same release pulse: ideal, with a detection limit, and saturating. [Notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/ionisation_chamber.ipynb). [Open in PathView](https://view.pathsim.org/?model=https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/site/public/models/ionisation-chamber.pvm). [Download the model](/models/ionisation-chamber.pvm).

## How to read the tables

The Reference column says what there is to compare against.

| Key | Meaning |
|---|---|
| code+data | An open code that can be run, with the input for this case |
| data | Numerical data files available (repository, supplement, or already in the tests) |
| numbers | Values printed in a paper's text or tables; enough for a pass or fail check |
| figure | Only curves in a figure; comparison by eye or by digitising |
| none | Nothing published; the study is new, checked by conservation and limits only |

Numbers quoted in the tables come from the literature review. Each is checked
against the source before it becomes a test target. Which codes and data sets
are open is detailed under [code availability](/state-of-the-art/code-availability/).

## A. Whole fuel cycle on the L0 blocks

| | Study | Compared against | Reference | Status |
|---|---|---|---|---|
| A1 | ARC residence-time model, inventories over time | Meschini 2023 model output | code+data: Meschini's repository (MIT, MATLAB/Simulink) with 174 CSV files behind the paper figures, also on Zenodo; 4 days already in `tests/tritium/data/` | Done: [notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/fuel_cycle_arc.ipynb), and a regression test against four days of the published inventories |
| [A0](https://github.com/pathsim/pathsim-fusion/issues/115) | Analytic three-box case: storage inventory turns around at 2.7 days | Meschini 2023 pp. 9 to 11 (burn 9e-7 kg/s, burn efficiency 1 %, TBR 1.08, 1.5 kg start-up, 4 h and 24 h) | numbers; closed form | Planned |
| [A2](https://github.com/pathsim/pathsim-fusion/issues/116) | ARC model to steady state and doubling time, full run length | Meschini 2023 results; Morandi 2026 quotes 1.63 kg start-up inventory and 229 d doubling time from Meschini's code | data (CSV) | Planned |
| [A3](https://github.com/pathsim/pathsim-fusion/issues/117) | Start-up inventory and required TBR against tritium burn efficiency | Meschini 2023 Table 6: baseline 1.067 and 1.14 kg; burn efficiency 0.1 gives 1.017 and 0.33 kg; Table 11 worst case 1.35 and 5.4 kg | data (figure CSVs in Meschini's repository) | Planned |
| [A4](https://github.com/pathsim/pathsim-fusion/issues/118) | Required TBR with and without direct recycling | Abdou 2021: 1.120 without, 1.075 at 80 %; Coleman 2019: little gain above 0.6 | numbers. Note: The recycle split sits in a different place in Abdou, Coleman and Peters; match it | Planned |
| [A5](https://github.com/pathsim/pathsim-fusion/issues/119) | Sensitivity of start-up inventory and doubling time to each residence time | Meschini 2023 sensitivity study | data (figure CSVs, to check which figures are covered) | Planned |
| [A6](https://github.com/pathsim/pathsim-fusion/issues/120) | STEP-class residence-time case | Meschini 2023 Table 10: 1.068 and 8.94 kg; 1.070 and 9.15 kg | numbers; Note: no STEP residence-time table in the paper, take inputs from the repository | Planned |
| [A7](https://github.com/pathsim/pathsim-fusion/issues/121) | Extraction outage: blanket inventory build-up and recovery | Delaporte-Mathurin 2026 bubble column downtime case | data: `PathView_Paper` repository (MIT) has `.npz` results and generated Python for the bubble column cases | Planned |
| [A8](https://github.com/pathsim/pathsim-fusion/issues/122) | ARC model with `GasLiquidContactor` in place of the L0 extraction block | Delaporte-Mathurin 2026: about 10 % efficiency for a 3 m column | data: `PathView_Paper` repository | Done: [notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a8_fuel_cycle_arc_glc.ipynb). Matches the published run: efficiency within 4e-6, inventories within 3e-4, storage minimum 0.7766 kg at 1.76 d |
| [A9](https://github.com/pathsim/pathsim-fusion/issues/123) | Same residence-time model against TMAP8 | TMAP8 Meschini benchmark, 20 days of inventories | data: gold CSV in the TMAP8 repository (LGPL); no need to build TMAP8 | Done: [notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a9_fuel_cycle_arc_tmap8.ipynb). PathSim matches the original model to 1e-4; TMAP8 differs by up to 5 % (one implicit Euler step per plasma phase) |
| [A15](https://github.com/pathsim/pathsim-fusion/issues/124) | Abdou 2021 model rebuilt from L0 blocks | TMAP8 Abdou benchmark: blanket, extraction, separation and storage inventories | data: four gold CSVs in the TMAP8 repository | Done: [notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/a15_fuel_cycle_abdou.ipynb). 30 years in about 100 s. A direct SciPy Radau solve of the same equations agrees with PathSim to 5e-5; TMAP8 differs by up to 16 % in the extraction system and 4 % in final storage (1256 against 1312 kg). Within 12 % of the digitised Fig. 3 |
| [A10](https://github.com/pathsim/pathsim-fusion/issues/125) | Same residence-time model in bluemira's fuel cycle module | Coleman 2019 model as implemented in bluemira | code: open (LGPL, Python, not on PyPI), with an EU-DEMO example script; Note: different fuelling efficiency definition | Planned |
| [A11](https://github.com/pathsim/pathsim-fusion/issues/126) | EU-DEMO three-loop layout at L0 | Day 2022 loop residence times; Schwenzer 2022 inventory table | numbers | Planned |
| [A12](https://github.com/pathsim/pathsim-fusion/issues/127) | Trapping in plasma-facing components: one residence time against mobile plus trapped | Meschini 2025: trapping raises start-up inventory by 30 % | numbers | Planned |
| [A13](https://github.com/pathsim/pathsim-fusion/issues/128) | Inventory closure of the whole plant | Solver tolerance | none needed | Planned |
| [A14](https://github.com/pathsim/pathsim-fusion/issues/129) | Monte Carlo over outage times (reliability) | – | none | Planned |

## B. Single components above L0

| | Study | Compared against | Reference | Status |
|---|---|---|---|---|
| [B1](https://github.com/pathsim/pathsim-fusion/issues/130) | Wall flux: which resistance limits, FLiBe and PbLi tubes | Rader 2018 tube examples | numbers | Planned |
| [B2](https://github.com/pathsim/pathsim-fusion/issues/131) | Permeator against vacuum: efficiency for published geometries | Humrickhouse 2015: 0.7 (niobium, steel), 0.03 with low solubility; Rader 2018: 0.415 FLiBe in nickel | numbers; code: TRIOMA is on PyPI (MIT), steady state | Planned |
| [B3](https://github.com/pathsim/pathsim-fusion/issues/132) | Permeator efficiency across published PbLi solubility sets | Humrickhouse 2015: 3 % to 70 % | numbers | Planned |
| [B4](https://github.com/pathsim/pathsim-fusion/issues/133) | FLiBe heat exchanger loss across published Henry constants | Humrickhouse and Fuerst 2020; Stempien 2016 | numbers | Planned |
| [B4b](https://github.com/pathsim/pathsim-fusion/issues/134) | Steam generator loss, oxidised against clean tubes (regime switch) | Franza 2013: 1.9 against 10 430 Ci/day | numbers | Planned |
| [B4c](https://github.com/pathsim/pathsim-fusion/issues/135) | Double-wall exchanger with swept gap | Colliva 2024: 2.35e-7 mol/s to helium, 8.64e-10 mol/s to water, 99.997 % barrier | numbers | Planned |
| B5 | Blanket well-mixed model against L0 in the ARC loop | Own L0 | none needed | Planned |
| [B6](https://github.com/pathsim/pathsim-fusion/issues/136) | Plasma-facing steady permeation and recycling regime | Doyle and Brice 1985 worked cases; Arredondo 2021 DEMO wall | numbers, figure | Planned |
| [B7](https://github.com/pathsim/pathsim-fusion/issues/137) | Hydride bed delivery pressure and temperature dip | Shugard 2010 fits; Kyoung 2015: dip to 518 K at 20 s (U), 505 K at 70 s (ZrCo); Beloglazov 2008: 10 Pa m³/s average | numbers, figure | Planned |
| [B8](https://github.com/pathsim/pathsim-fusion/issues/138) | Cryopump staggered regeneration: sawtooth inventory against the safety limit | Hauer 2007: 4 + 4 pumps, 600 s, 1.5 mol/m³ limit; Day 2013: 280 g at 600 s | numbers | Planned |
| B8b | Cryopump alternative for DEMO: inventory with 8 or 12 pumps | Haertl 2022: 376 g and 544 g against a 200 g limit | numbers | Planned |
| [B9](https://github.com/pathsim/pathsim-fusion/issues/139) | Vacuum sieve tray extraction efficiency | Okino 2012; Mertens 2016 | figure | Planned |
| [B10](https://github.com/pathsim/pathsim-fusion/issues/140) | Coolant purification sizing: loss against bypass fraction | Franza 2013: 7.94 to 0.15 Ci/day as the bypass goes 0 to 2 %; Narcisi 2023 (water) | numbers | Planned |
| [B11](https://github.com/pathsim/pathsim-fusion/issues/141) | Gas detritiation conversion against temperature and residence time | Longhurst 1989 conversion fit | numbers | Planned |
| [B12](https://github.com/pathsim/pathsim-fusion/issues/142) | Water detritiation factor against column height | Perevezentsev 2009: 0.6 m by 5 m for 1000 m³/h and a factor of 1000; Iwai 2002 design | numbers | Planned |
| [B13](https://github.com/pathsim/pathsim-fusion/issues/143) | Room clean-up after a release: two-slope curve | Kobayashi 2002 experiment; TMAP8 case val-2c | data: TMAP8 `val-2c` has the measured T2 and HTO curves as CSV | Planned |
| [B14](https://github.com/pathsim/pathsim-fusion/issues/144) | Any L1 against its L0: effective residence time | Own L0 (scenario S1) | none needed | Planned |

## C. Multi-species physics

These need flows resolved by species (protium, deuterium, tritium, helium).

| | Study | Compared against | Reference | Status |
|---|---|---|---|---|
| [C1](https://github.com/pathsim/pathsim-fusion/issues/145) | Dwell pump-down time and critical gas load | Teichmann 2024: 0.58 Pa m³/s; about 159 s with no load | numbers | Planned |
| [C2](https://github.com/pathsim/pathsim-fusion/issues/146) | Torus pump-down with foil pump cut-off | Schwenzer 2024 Fig. 5.6: kink at 45 s | figure | Planned |
| [C3](https://github.com/pathsim/pathsim-fusion/issues/147) | Pump train tritium inventory | Schwenzer 2024: 30 g in the lines at flat-top, 9 g at end of dwell; Schwenzer 2022: 76 to 78 g inside pump bodies and foils. Different volumes, both usable | numbers | Planned |
| [C4](https://github.com/pathsim/pathsim-fusion/issues/148) | Torus exhaust composition through a pulse | Schwenzer 2024 Sec. 3.1 | figure | Planned |
| [C5](https://github.com/pathsim/pathsim-fusion/issues/149) | Foil pump compression pressure and transient | Peters thesis Fig. 4.8 and the measured run | figure, numbers | Planned |
| [C6](https://github.com/pathsim/pathsim-fusion/issues/150) | Recycling fraction against inner-loop throughput | Schwenzer 2024: 80 % to 60 % doubles throughput | numbers | Planned |
| [C7](https://github.com/pathsim/pathsim-fusion/issues/151) | Pd-Ag permeator recovery for DEMO feed | Hörstensmeyer 2020: 95.06 %, 95.18 %, 99.76 % combined | numbers | Planned |
| [C8](https://github.com/pathsim/pathsim-fusion/issues/152) | Distillation column step response and inventory | Kinoshita 1986 TSTA test; Busigin 1995: 100 to 130 g, 2 h and 12 h | figure, numbers | Planned |
| [C9](https://github.com/pathsim/pathsim-fusion/issues/153) | Buffer vessel composition control | Schwenzer 2024 test sequence: D/T held within 0.1 % | figure | Planned |
| C10 | Protium build-up against recycling fraction | Gómez-Pérez 2026: 7.75e-5 to 0.067 as recycling goes 0 to 0.8 (recycle loop alone, no rebalancing; no parameter values printed); Hattab 2026 | numbers, weak | Planned |
| [C11](https://github.com/pathsim/pathsim-fusion/issues/154) | Operation away from 50:50 D-T | Morandi 2026; Parisi 2024 | code+data for Morandi (MIT, Python, example notebooks, Zenodo); nothing found for Parisi | Planned |
| C12 | Inner loop from L1 variants with EU-DEMO parameters | Schwenzer 2024 simulator results; Schwenzer 2022 inventory table | numbers, figure. The simulator is not public (commercial platform, no repository found) | Planned |

## D. Balance of plant

| | Study | Compared against | Reference | Status |
|---|---|---|---|---|
| [D1](https://github.com/pathsim/pathsim-fusion/issues/155) | ARC cycle design point: mass and energy closure | Colliva 2024: 645 MW, 344 kg/s, 46 % net, section powers, heater duties | numbers (full tables); TESPy and CoolProp (open, on PyPI) for an independent cycle calculation | Planned |
| D2 | Turbine part load | DEMO dwell: inlet pressure falls to 10 to 28 bar (Szogradi 2021) | numbers | Planned |
| [D3](https://github.com/pathsim/pathsim-fusion/issues/156) | Frequency change after a load step | Worked example: 42 MW lost on 1132 MVA gives 0.111 Hz at 5 % droop; IEEE PES-TR1 ranges | numbers; code: TOPS (MIT) and ANDES (GPL, compare only) have the governor models in Python | Planned |
| [D4](https://github.com/pathsim/pathsim-fusion/issues/157) | Two-tank store through pulse and dwell | Szogradi 2021: 921 t, levels and temperatures; NREL SAM closed form | numbers; code: PySAM (BSD, on PyPI) | Planned |
| [D5](https://github.com/pathsim/pathsim-fusion/issues/158) | Plant power balance through pulse and dwell, with and without storage | Szogradi 2021: 37.6 % pulse, 21.9 % dwell, 30.7 % average | numbers, figure | Partly: [notebook](https://github.com/pathsim/pathsim-fusion/blob/master/docs/source/examples/plant_power_balance_l0.ipynb) at L0 with a lossless store; real tanks to follow |
| D6 | Pump coast-down | Wang 2020 | figure | Planned |
| D7 | Steam generator pulse-dwell transient | Colliva 2025 thesis Tables 3.22 to 3.24: FLiBe outlet 800 to 737 K, water outlet 829 to 727 K, minima 62 to 147 s after the dwell; Szogradi 2021 | numbers | Planned |
| [D8](https://github.com/pathsim/pathsim-fusion/issues/159) | Sweeps over the undecided ARC parameters (intermediate loop flow, storage size, dwell length) | – | none; exploratory | Planned |

## References

- [Abdou 2021] M. Abdou, M. Riva, A. Ying, C. Day, A. Loarte, L. R. Baylor, P. Humrickhouse, T. F. Fuerst, S. Cho, "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Arredondo 2021] R. Arredondo, K. Schmid, F. Subba, G. Spagnuolo. Preliminary estimates of tritium permeation and retention in the first wall of DEMO due to ion bombardment. Nuclear Materials and Energy 28, 101039 (2021). https://doi.org/10.1016/j.nme.2021.101039 (record only, not read)
- [Beloglazov 2008] S. Beloglazov, M. Glugla, E. Fanghänel, A. Perevezentsev, R. Wagner, "Performance of a Full-Scale ITER Metal Hydride Storage Bed in Comparison with Requirements", Fusion Science and Technology 54(1), 22-26 (2008). https://doi.org/10.13182/FST08-A1757 (abstract only)
- [Busigin 1995] A. Busigin, S. K. Sood, "Steady State and Dynamic Simulation of the ITER Hydrogen Isotope Separation System", Fusion Technology 28(3P1), 544 (1995). https://doi.org/10.13182/FST95-A30459 (not opened; cited through Schwenzer 2024)
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141 (2019) 79-90. https://doi.org/10.1016/j.fusengdes.2019.01.150 (equations read from the bluemira documentation extract: https://bluemira.readthedocs.io/en/latest/fuel_cycle/fuel_cycle.html)
- [Colliva 2024] F. Colliva, C. Ciurluini, A. Iaboni, G.V. Centomani, A. Trotta, F. Giannetti. Analysis of Power Conversion System Options for ARC-like Tokamak Fusion Reactor Balance of Plant. Sustainability 16, 7480 (2024). https://doi.org/10.3390/su16177480
- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987 (PDF opened).
- [Day 2013] C. Day, T. Giegerich, "The Direct Internal Recycling concept to simplify the fuel cycle of a fusion power plant", Fusion Engineering and Design 88 (2013) 616-620. https://doi.org/10.1016/j.fusengdes.2013.05.026 (bibliographic records and citing papers only; full text not opened)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751
- [Doyle and Brice 1985] B.L. Doyle, D.K. Brice. Steady state hydrogen transport in solids. Radiation Effects 89, 21-48 (1985). https://doi.org/10.1080/00337578508220694 (abstract at https://www.osti.gov/biblio/5814625)
- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Gómez-Pérez 2026] C. A. Gomez-Perez, M. van Berkel, L. Ozkan, "Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO", arXiv:2607.10866 (2026). https://arxiv.org/abs/2607.10866 (abstract only; a control-oriented dynamic model of the DIR loop)
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Hattab 2026] Federico Hattab et al.. Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling. Fusion Engineering and Design (2026). https://doi.org/10.1016/j.fusengdes.2026.115668
- [Hauer 2007] V. Hauer et al., "Design of the ITER torus prototype cryopump", Fusion Engineering and Design 82 (2007) 2113-2119. https://doi.org/10.1016/j.fusengdes.2007.07.039 (catalogue record only; numbers taken second-hand from Giegerich 2016)
- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (read as preprint INL/CON-14-32207, https://www.osti.gov/servlets/purl/1236843)
- [Humrickhouse and Fuerst 2020] P.W. Humrickhouse, T.F. Fuerst. Tritium Transport Phenomena in Molten-Salt Reactors: Validation Data Needs and Research Plan. Idaho National Laboratory, INL/EXT-20-59927, Revision 0 (2020). https://www.osti.gov/servlets/purl/1777267
- [Hörstensmeyer 2020] Y. N. Hörstensmeyer, S. Tosti, A. Santucci, G. Bruni, "Permeator Simulations for the EU-DEMO Fuel Cycle", Fusion Science and Technology 76(3), 232-237 (2020). https://doi.org/10.1080/15361055.2019.1705690 (abstract only)
- [Iwai 2002] Iwai Y., Misaki Y., Hayashi T., Yamanishi T., Konishi S., Nishi M., Ninomiya R., Yanagimachi S., Senrui S., Yoshida H., "The Water Detritiation System of the ITER Tritium Plant", Fusion Science and Technology 41(3), 1126-1130, 2002. https://doi.org/10.13182/FST02-A22759 (abstract only)
- [Kinoshita 1986] M. Kinoshita, "Drastic Reduction of Computing Time in Dynamic Simulation for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 9(3), 492-498 (1986). https://doi.org/10.13182/FST86-A24736 (abstract only)
- [Kobayashi 2002] Kobayashi K., Hayashi T., Iwai Y., Asanuma N., Nishi M., "Tritium Behavior Study for Detritiation of Atmosphere in a Room", Fusion Science and Technology 41(3), 673-677, 2002. https://doi.org/10.13182/FST02-A22672 (abstract only)
- [Kyoung 2015] S. Kyoung, H. Yoo, H. Ju, "Numerical Comparison of Hydrogen Desorption Behaviors of Metal Hydride Beds Based on Uranium and on Zirconium-Cobalt", Fusion Science and Technology 67(2), 394-399 (2015). https://doi.org/10.13182/FST14-T37 (abstract only; third author's surname was truncated on the page and is inferred from the group's other papers)
- [Longhurst 1989] Longhurst G.R., Jalbert R.A., Rossmassler R.L., "Atmospheric Detritiation System Performance", report EGG-M-88268 (CONF-881031-74), 8th Topical Meeting on Technology of Fusion Energy, 1988; published in Fusion Technology 15(2P2B), 1989. https://doi.org/10.13182/FST89-A39873 ; report scan https://www.osti.gov/servlets/purl/5327095 (scanned report read)
- [Mertens 2016] M. Mertens, D. Demange, L. Frances. Model and simulation of a vacuum sieve tray for T extraction from liquid PbLi breeding blankets. Fusion Engineering and Design 112, 541-547 (2016). https://doi.org/10.1016/j.fusengdes.2016.05.038 (read; text layer only)
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read from https://iris.polito.it/handle/11583/2995586)
- [Meschini 2025] S. Meschini, R. Delaporte-Mathurin, G. Tynan, S. Ferry. Impact of trapping on tritium self-sufficiency and tritium inventories in fusion power plant fuel cycles. Nuclear Fusion 65, 036010 (2025). https://doi.org/10.1088/1741-4326/adacfa
- [Morandi 2026] Alessandro Morandi et al.. Modeling fuel cycle dynamics beyond 50:50 deuterium–tritium operation. Fusion Engineering and Design (2026). https://doi.org/10.1016/j.fusengdes.2026.115982
- [Narcisi 2023] V. Narcisi, A. Quartararo, I. Moscato, A. Santucci. Analysis of coolant purification strategies for tritium control in DEMO water primary coolant. Energies 16, 617 (2023). https://doi.org/10.3390/en16020617 (record only, not read)
- [Okino 2012] F. Okino, K. Noborio, Y. Yamamoto, S. Konishi. Vacuum sieve tray for tritium extraction from liquid Pb-17Li. Fusion Engineering and Design 87, 1014-1018 (2012). https://doi.org/10.1016/j.fusengdes.2012.02.071 (read; text layer only)
- [Parisi 2024] J. F. Parisi, S. Meschini, A. Rutkowski, A. Diallo, "Tritium-Lean Fusion Power Plants with Asymmetric Deuterium-Tritium Transport and Pumping", arXiv:2410.05238 (2024). https://arxiv.org/abs/2410.05238 (abstract only)
- [Perevezentsev 2009] Perevezentsev A.N., Bell A.C., Andreev B.M., Rozenkevich M.B., Pak Yu.S., Ovcharov A.V., "Wet Scrubber Column for Air Detritiation", Fusion Science and Technology 56(4), 1455-1461, 2009. https://doi.org/10.13182/FST56-1455 ; open copy https://scientific-publications.ukaea.uk/wp-content/uploads/Published/FusionSTVOL56P1455.pdf (full text read)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (read as accepted manuscript, https://www.osti.gov/servlets/purl/1454407)
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Shugard 2010] A. D. Shugard, C. R. Tewell, D. F. Cowgill, R. D. Kolasinski, "Uranium for hydrogen storage applications: a materials science perspective", Sandia National Laboratories, SAND2010-5195 (2010). https://doi.org/10.2172/993617 (full text read)
- [Stempien 2016] Stempien, Ballinger, Forsberg. TRIDENT model. Nuclear Engineering and Design 310, 258-272 (2016). https://doi.org/10.1016/j.nucengdes.2016.10.051 (record confirmed; full text not read)
- [Szogradi 2021] M. Szogradi, S. Norrman. Model Development and Transient Analysis of the HCPB BB BOP DEMO Configuration Using the Apros System Code. Energies 14, 7214 (2021). https://doi.org/10.3390/en14217214
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Wang 2020] X. Wang et al., "An Experimental Study on Transient Characteristics of a Nuclear Reactor Coolant Pump in Coast-Down Process Under Power Failure Condition", Frontiers in Energy Research (2020). https://doi.org/10.3389/fenrg.2020.579291
