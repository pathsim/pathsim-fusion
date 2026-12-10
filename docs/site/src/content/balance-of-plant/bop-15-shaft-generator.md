---
id: BoP-15
title: "ShaftGenerator"
order: 150
status: notes
summary: "The turbine sections and the generator rotor are bolted into one long shaft. The generator converts shaft power into three-phase electrical power."
icon: ShaftGenerator
---
## What it is

The turbine sections and the generator rotor are bolted into one long shaft. The generator converts shaft power into three-phase electrical power. In a large plant it is a synchronous machine: its rotor turns in step with the grid frequency (3000 or 3600 rpm for a two-pole machine).

The block takes mechanical power (or torque) from each turbine section and an electrical load from the grid side. It returns shaft speed, hence frequency, and the electrical active and reactive power. The rotating mass stores kinetic energy, which is what limits how fast frequency can change.

The core equation is the "swing equation": the shaft accelerates when mechanical power exceeds electrical power. The stored energy is expressed by the inertia constant H, the seconds for which the rotor's kinetic energy could supply rated power [Fernández-Guillamón 2019]. Models differ in how much of the electrical side they resolve: none (power balance only), a voltage behind a reactance (classical model), or full rotor flux dynamics (for example the sixth-order GENROU).

## L0 model

No states. Speed fixed at synchronous; power passes through with an efficiency.

- Inputs: mechanical powers `P_m,i` (W) from HP, IP, LP.
- Outputs: electrical power `P_e` (W), frequency `f = f_0` (Hz), reactive power prescribed.

$$
P_e = \eta_{gen} \sum_i P_{m,i}
$$

::source[Colliva 2024, eq. 1]{status=verified}

Parameter: `eta_gen` = 99.8 % is the default of the ThermoSysPro `Generator` block, which is exactly this model with up to five mechanical inputs [ThermoSysPro Generator]. The same relation is printed as the gross power of the ARC-like cycle, with `eta_gen` = 0.985 and the sum over the HP, IP and LP turbines [Colliva 2024, eq. 1].

Leaves out: speed and frequency dynamics, synchronism, reactive power, load rejection.

## L1 model options

### L1-A: Single-mass swing equation (speed state only)

Idea: one rotating mass; imbalance between mechanical and electrical power changes speed. Per unit on the machine rating.

State: speed deviation `Δω` (pu).

$$
2H\,\frac{d\,\Delta\omega_r}{dt} = \Delta P_m - \Delta P_L - D\,\Delta\omega_r
$$

::source[Fernández-Guillamón 2019, eqs. 3 and 5 combined, time-domain form of eq. 6 (arXiv version)]{status=verified}

$$
H = \frac{1}{2}\,\frac{J\,\omega_{base}^{2}}{S_{base}}
$$

::source[Fernández-Guillamón 2019, eq. 2 (arXiv version)]{status=verified}

[Fernández-Guillamón 2019, eqs. 1-6]: the paper writes ΔP_e = ΔP_L + D Δω_r (eq. 5), with P_L the load independent of frequency, and gives the result in Laplace form (eq. 6); the line above is its time-domain form. The same integrator `1/(2H)` with damping gain appears in the Dynawo SFR model source [Dynawo SFR].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `H` | inertia constant | thermal units: 2 to 8 s across literature; 4 to 5 s for 1000 MW; 2.5 to 6 s (2-pole), 4 to 10 s (4-pole) | [Fernández-Guillamón 2019, Table 1] |
| `H` | general range | typically 1 to 10 s | [PSERC 2022] |
| `D` | damping factor (load plus machine), pu | 0.5 to 2 in the studies reviewed | [Fernández-Guillamón 2019, Table 2] |
| `D` in TGOV1 (`Dt`) | turbine damping | zero in about 90 % of fleet models | [Overbye 2023] |

Adds over L0: frequency transient, overspeed after load rejection, primary-control interaction with the governor.

Limitation: no rotor angle, so no synchronising torque and no loss-of-synchronism; adequate when the grid is represented as one aggregate (see BoP-17).

### L1-B: Classical model (angle and speed, voltage behind transient reactance)

Idea: add rotor angle `δ`. The machine is a constant internal voltage behind the transient reactance `X'd`; electrical power depends on the sine of the angle to the grid voltage.

States: `δ` (rad), `ω`.

$$
\frac{2H}{\omega_R}\,\ddot\delta + \frac{D}{\omega_R}\,\dot\delta = P_m - P_e
$$

::source[Nishikawa 2015, eq. 8 (arXiv version)]{status=verified}

$$
P_e = \frac{E'\,V}{X'_d + X_e}\,\sin\delta
$$

::source[standard relation, no source read]{status=unverified}

First line: [Nishikawa 2015, eq. 8] (`ω_R` reference angular frequency). Second line: standard power-angle relation, source not opened in clean form (it is the two-node case of the network power equation, eq. 3 of [Nishikawa 2015]). Parameter set as in the PowerWorld `GENCLS` model: `H`, `D`, `Ra`, `Xdp` [PowerWorld GENCLS].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `H`, `D` | as L1-A | as L1-A | as L1-A |
| `X'd` | direct-axis transient reactance, pu | machine data sheet (no value confirmed here) | [PowerWorld GENCLS] lists the parameter |
| `X_e` | external (transformer plus line) reactance | grid data | plant specific |

Adds over L1-A: electromechanical swing mode against the grid, first-swing stability, a meaningful response to grid faults.

Limitation: constant flux, no exciter or voltage regulator, reactive power only approximate. Valid for the first second or so of a disturbance ("first swing analysis" [PSERC 2022]).

### L1-C: Higher-order flux-dynamic machine (GENROU class)

Idea: resolve field and damper winding flux linkages on the d and q axes. GENROU is a sixth-order round-rotor model with saturation, the standard for large turbo-generators in grid codes (description from the GridKit and PowerWorld documentation, seen as search summaries only). States: `δ`, `ω`, `E'q`, `E'd`, `ψ''d`, `ψ''q`. Equations are deliberately not reproduced because no page with them could be opened.

Adds: voltage and reactive power dynamics, exciter and stabiliser interaction, sub-transient fault currents.

Limitation: about fifteen electrical parameters; pointless without an exciter model and a network; time constants down to tens of milliseconds.

### L1-D: Multi-mass torsional shaft (add-on)

Idea: treat HP, IP, LP and generator rotors as separate inertias joined by shaft springs. [Overbye 2023] shows the HP-shaft form and notes that shaft dynamics are usually neglected. Needed only for torsional studies (sub-synchronous resonance, fault torques).

Start with L1-A: with electrical streams defined as active power, reactive power and frequency, a speed-only swing equation gives everything the thermal side needs (frequency, overspeed) and couples cleanly to the governor.

## Unverified leads

- P. Kundur, "Power System Stability and Control", McGraw-Hill, 1994, ISBN 978-0-07-035958-1 (catalogue records confirmed; content not opened). The standard source for the classical, one-axis and full Park models and typical reactances.
- GENROU equations: GridKit documentation (https://gridkit.readthedocs.io, GENROUwS README) and PowerWorld "Machine Model: GENROU" page appeared in search; the GridKit page returned 404 and the PowerWorld page shows equations as images.
- Typical `X'd` of 0.2 to 0.3 pu for turbo-generators: recalled, not confirmed.
- Generator efficiency used in the ARC study: paper not openable.

## References

- [Fernández-Guillamón 2019] A. Fernández-Guillamón, E. Gómez-Lázaro, E. Muljadi, Á. Molina-García, "Power systems with high renewable energy sources: A review of inertia and frequency control strategies over time", Renewable and Sustainable Energy Reviews 115, 109369, 2019. https://doi.org/10.1016/j.rser.2019.109369 (preprint read at https://arxiv.org/pdf/2004.02951).
- [Nishikawa 2015] T. Nishikawa, A. E. Motter, "Comparative analysis of existing models for power-grid synchronization", New Journal of Physics 17, 015012, 2015. https://doi.org/10.1088/1367-2630/17/1/015012 (preprint https://arxiv.org/pdf/1501.06926).
- [PSERC 2022] PSERC education module "Inertia in the Power System", Module 1, 2022. https://documents.pserc.wisc.edu/documents/pserc_education/sloan/module2/1_InertiaInPowerSystems/1_InertiaInPowerSystems_2022_02_7.pdf
- [PowerWorld GENCLS] PowerWorld Simulator help, "Machine Model: GENCLS". https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENCLS.htm
- [ThermoSysPro Generator] ThermoSysPro 4.2 documentation, `ElectroMechanics.Machines.Generator`. https://build.openmodelica.org/Documentation/ThermoSysPro.ElectroMechanics.Machines.Generator.html
- [Dynawo SFR] RTE, Dynawo library, `ReducedOrderSFR.mo`. https://raw.githubusercontent.com/dynawo/dynawo/master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Frequency/SystemFrequencyResponse/ReducedOrderSFR.mo
- [Colliva 2024] F. Colliva, C. Ciurluini, A. Iaboni, G.V. Centomani, A. Trotta, F. Giannetti. Analysis of Power Conversion System Options for ARC-like Tokamak Fusion Reactor Balance of Plant. Sustainability 16, 7480 (2024). https://doi.org/10.3390/su16177480 (full text read)
- [Overbye 2023] T. Overbye, ECEN 667 Lecture 13, Texas A&M, 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
