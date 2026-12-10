---
id: BoP-17
title: "GridInterface"
order: 170
status: notes
summary: "The grid interface is the model of everything beyond the generator terminals: step-up transformer, transmission lines, all other generators and all loads. For a plant model it answers one question: when this unit's output changes, what do frequency and electrical load do in return?"
---
## What it is

The grid interface is the model of everything beyond the generator terminals: step-up transformer, transmission lines, all other generators and all loads. For a plant model it answers one question: when this unit's output changes, what do frequency and electrical load do in return?

The block receives the plant's electrical power and returns frequency (and voltage) at the connection point. It also carries the plant's own consumption, the "house load": pumps, cryogenics, magnets, heating systems. In a fusion plant this recirculating power is large; one EU-DEMO helium-cooled concept quotes about 808 MW gross against 659 MW net in pulse [Bubelis 2017].

The modelling options span a range. An "infinite bus" holds frequency and voltage fixed whatever the plant does. A single-machine-infinite-bus (SMIB) model adds a line reactance so the rotor can swing against the grid. An aggregated system frequency response (SFR) model lets the whole grid frequency move, with one equivalent inertia and governor [Anderson 1990]. Special events are load rejection (breaker opens, plant keeps only house load) and, for pulsed fusion, the grid seeing a load swing every pulse unless storage smooths it.

## L0 model

No states. Infinite bus.

- Inputs: generator electrical power `P_gen` (W), house load `P_house` (W).
- Outputs: `f = f_0`, `V = V_0`, net export `P_net` (W).

$$
f = f_0, \qquad P_{net} = P_{gen} - P_{house}
$$

::source[own construction]{status=own}

In grid tools an infinite bus is a classical machine with no dynamics; PowerWorld treats a GENCLS model with `H = 0` and `D = 0` as an infinite bus (statement from the PowerWorld transient-stability overview, seen as a search snippet).

Parameters: `f_0` 50 or 60 Hz. House load as a schedule over pulse and dwell.

Leaves out: any frequency or angle response; islanding; grid strength.

## L1 model options

### L1-A: Single machine against an infinite bus (SMIB)

Idea: the generator (classical model, BoP-15 L1-B) connects through a reactance to a fixed-frequency, fixed-voltage bus. Gives the local electromechanical swing mode.

States: those of the machine (`δ`, `ω`); none in the grid block.

$$
P_e = \frac{E'\,V_\infty}{X'_d + X_T + X_L}\,\sin\delta
$$

::source[standard relation, no source read]{status=unverified}

$$
\frac{2H}{\omega_R}\,\ddot\delta + \frac{D}{\omega_R}\,\dot\delta = P_m - P_e
$$

::source[Nishikawa 2015, eq. 8 (arXiv version)]{status=verified}

Second line from [Nishikawa 2015]; the first is the standard two-node power-angle relation (source not opened in this exact form; it is the special case of the network power-flow sum in [Nishikawa 2015, eq. 3]).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `X_T + X_L` | transformer plus line reactance (pu) | grid study data | plant specific |
| `H`, `D` | see BoP-15 | 2 to 8 s; 0.5 to 2 pu | [Fernández-Guillamón 2019] |

Adds over L0: rotor-angle swings after a disturbance, stability limit of power transfer.

Limitation: frequency of the grid itself cannot move, so it says nothing about the unit's effect on system frequency.

### L1-B: Aggregated system frequency response (SFR) model

Idea: collapse the whole synchronous area into one equivalent inertia with one equivalent reheat-turbine governor. Neglects nonlinearities and all but the largest time constants; assumes generation is dominated by reheat steam units, so inertia and reheat time constants dominate [Anderson 1990, abstract]. Structure below is read from the open Dynawo implementation of the model.

States: speed deviation `Δω`, reheat lag state `x`.

$$
T_R\,\frac{dx}{dt} = (1 - F_H)\,u - x, \qquad u = P_{sp} - \frac{\Delta\omega}{R}
$$

::source[Dynawo SFR, not held (source code, not a publication)]{status=unverified}

$$
P_m = K_m\,(F_H\,u + x)
$$

::source[Dynawo SFR, not held (source code, not a publication)]{status=unverified}

$$
2H\,\frac{d\,\Delta\omega}{dt} = P_m - P_e - D\,\Delta\omega, \qquad f = f_0\,(1 + \Delta\omega)
$$

::source[Dynawo SFR, not held (source code, not a publication)]{status=unverified}

[Dynawo SFR] (blocks: gain `1/R`, gain `Fh` in parallel with first-order lag of gain `1-Fh` and time constant `Tr`, gain `Km`, integrator `1/(2H)`, damping gain `DPu`). The sign convention for `P_e` follows the swing equation of BoP-15.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `H` | system inertia constant | 2 to 8 s for thermal-dominated systems | [Fernández-Guillamón 2019] |
| `R` | droop | 0.05 | [Overbye 2023] |
| `F_H` | HP power fraction | about 0.3 (fleet average `T2/T3` = 0.34) | [Overbye 2023] |
| `T_R` | reheat time constant | 6 s average; about 10 s measured | [Overbye 2023], [PES-TR1 2013] |
| `D` | load damping | 0.5 to 2 pu | [Fernández-Guillamón 2019] |
| `K_m` | mechanical power gain (fraction of capacity that responds) | below 1; system specific | [Dynawo SFR] defines it |

Useful magnitudes for sanity checks [PES-TR1 2013, sec. 1]: large interconnections deviate at most about ±1 % in frequency with initial rate up to 0.3 Hz/s; small island systems up to ±5 % and 1 to 1.5 Hz/s. Final frequency is set by droop, the speed of the dip by inertia [Overbye 2023].

Adds over L0: grid frequency nadir and recovery after a step in plant output, for example an unplanned plasma termination; lets one size how much storage smoothing the grid needs.

Limitation: one average frequency, no network, linear, no load shedding; parameters must represent the grid, not the plant.

### L1-C: Load rejection and house-load (island) operation (own construction)

Idea: a switch on top of L1-B or the plant's own swing equation. When the breaker opens, electrical load steps from full export to house load only and the grid-side inertia disappears; the unit's own `H` and governor then decide the overspeed. Assembled here from the swing equation and governor models; not taken from one source.

$$
2H_{unit}\,\frac{d\,\Delta\omega}{dt} = P_m - P_{house}\quad\text{(breaker open)}
$$

::source[own construction]{status=own}

Initial acceleration follows directly (own arithmetic from the swing equation): with full mechanical power and near-zero load, `dΔω/dt = 1/(2H)` pu/s, i.e. 12.5 %/s for `H = 4 s`. This is why governor closing-rate limits (BoP-16) matter.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `P_house` | recirculating power | EU-DEMO HCPB example: gross/net 808/659 MW in pulse, 730/713 MW in dwell | [Bubelis 2017] |
| minimum turbine load in dwell | to stay synchronised | about 10 % of pulse steam load in "small ESS" variants | [Barucca 2022] |

Adds: overspeed transient, feasibility of riding through on house load, the dwell-time requirement to keep the generator synchronised.

Limitation: no voltage or reactive power; resynchronisation not modelled.

Start with L1-B: two states turn the electrical stream (P, Q, f) into a closed loop with the shaft and governor, and it directly answers how a pulsed or tripped fusion unit disturbs grid frequency.

## Unverified leads

- Anderson's closed-form results (natural frequency, damping ratio, time of nadir) were not seen; the transfer function above is consistent with the Dynawo block structure only.
- Susanto et al., "Closed-Form Solutions for a Low-Order System Fast Frequency Response Model", arXiv:2010.13401 (opened): gives an alternative first-order SFR ODE with primary response as a prescribed time function; useful if a governor-free grid model is wanted.
- Kundur (1994) chapters on SMIB small-signal stability: book not opened.
- House load of an ARC-class plant: no source opened.

## References

- [Anderson 1990] P. M. Anderson, M. Mirheydar, "A low-order system frequency response model", IEEE Trans. Power Systems 5(3), 720-729, 1990. https://doi.org/10.1109/59.65898 (Crossref record and abstract confirmed; full text not opened).
- [Dynawo SFR] RTE, Dynawo, `ReducedOrderSFR.mo` ("based on the proposition by Anderson in 1990"). https://raw.githubusercontent.com/dynawo/dynawo/master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Frequency/SystemFrequencyResponse/ReducedOrderSFR.mo ; documentation https://build.openmodelica.org/Documentation/Dynawo.Electrical.Controls.Frequency.SystemFrequencyResponse.ReducedOrderSFR.html (source code, not a publication; not held)
- [Nishikawa 2015] T. Nishikawa, A. E. Motter, New Journal of Physics 17, 015012, 2015. https://doi.org/10.1088/1367-2630/17/1/015012
- [Fernández-Guillamón 2019] A. Fernández-Guillamón et al., Renewable and Sustainable Energy Reviews 115, 109369, 2019. https://doi.org/10.1016/j.rser.2019.109369 (https://arxiv.org/pdf/2004.02951)
- [PES-TR1 2013] IEEE PES Technical Report PES-TR1, 2013. https://site.ieee.org/fw-pes/files/2013/01/PES_TR1.pdf
- [Overbye 2023] T. Overbye, ECEN 667 Lecture 13, Texas A&M, 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, EUROfusion preprint WPBOP-CPR(17) 17230. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf
- [Barucca 2022] L. Barucca et al., Fusion Eng. Des. 179, 113096, 2022. https://doi.org/10.1016/j.fusengdes.2022.113096
