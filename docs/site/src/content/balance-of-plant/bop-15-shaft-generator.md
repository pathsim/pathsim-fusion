---
id: BoP-15
title: "ShaftGenerator"
order: 150
status: notes
cardTitle: "Shaft generator"
caption: "The generator converts turbine shaft power into three-phase electrical power."
summary: "The turbine sections and the generator rotor are bolted into one long shaft. The generator converts shaft power into three-phase electrical power."
icon: ShaftGenerator
---
## What it is

The turbine sections and the generator rotor are bolted into one long shaft. The generator converts shaft power into three-phase electrical power. In a large plant it is a synchronous machine: its rotor turns in step with the grid frequency (3000 or 3600 rpm for a two-pole machine).

The block takes mechanical power (or torque) from each turbine section and an electrical load from the grid side. It returns shaft speed, hence frequency, and the electrical active and reactive power. The rotating mass stores kinetic energy, which is what limits how fast frequency can change.

The core equation is the "swing equation": the shaft accelerates when mechanical power exceeds electrical power. The stored energy is expressed by the inertia constant H, the seconds for which the rotor's kinetic energy could supply rated power [Fernández-Guillamón 2019]. Models differ in how much of the electrical side they resolve: none (power balance only), a voltage behind a reactance (classical model), or full rotor flux dynamics (for example the sixth-order GENROU).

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

::block{name=ShaftGenerator}

Adds over a fixed speed: frequency transient, overspeed after load rejection, primary-control interaction with the governor.

Limitation: no rotor angle, so no synchronising torque and no loss-of-synchronism; adequate when the grid is represented as one aggregate.

## Unverified leads


## References

- [Fernández-Guillamón 2019] A. Fernández-Guillamón, E. Gómez-Lázaro, E. Muljadi, Á. Molina-García, "Power systems with high renewable energy sources: A review of inertia and frequency control strategies over time", Renewable and Sustainable Energy Reviews 115, 109369, 2019. https://doi.org/10.1016/j.rser.2019.109369 (preprint read at https://arxiv.org/pdf/2004.02951).
- [PSERC 2022] PSERC education module "Inertia in the Power System", Module 1, 2022. https://documents.pserc.wisc.edu/documents/pserc_education/sloan/module2/1_InertiaInPowerSystems/1_InertiaInPowerSystems_2022_02_7.pdf
- [Dynawo SFR] RTE, Dynawo library, `ReducedOrderSFR.mo`. https://raw.githubusercontent.com/dynawo/dynawo/master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Frequency/SystemFrequencyResponse/ReducedOrderSFR.mo
- [Overbye 2023] T. Overbye, ECEN 667 Lecture 13, Texas A&M, 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
