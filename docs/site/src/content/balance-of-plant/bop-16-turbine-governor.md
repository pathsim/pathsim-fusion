---
id: BoP-16
title: "TurbineGovernor"
order: 160
status: notes
cardTitle: "Turbine governor"
caption: "The governor adjusts steam flow to control turbine speed and power output."
summary: "The governor is the controller that positions the turbine steam valves. It keeps shaft speed, and therefore grid frequency, near its set point and sets how much power the unit delivers."
icon: TurbineGovernor
---
## What it is

The governor is the controller that positions the turbine steam valves. It keeps shaft speed, and therefore grid frequency, near its set point and sets how much power the unit delivers. When frequency falls it opens the valves; when the generator loses its load it must close them fast to prevent overspeed.

Inputs are measured speed (or frequency), a speed/load reference from the operator or plant controller, and sometimes measured electrical power. The output is valve position, which the turbine block turns into steam flow.

The basic law is "droop": valve opening changes in proportion to speed error. A 5 % droop means a 5 % frequency change moves the valve through its full range [Overbye 2023]. Standard grid-study models bundle this law with the valve servo and a simplified turbine. TGOV1 is the simplest; IEEEG1 is the recommended general steam model [PES-TR1 2013]. A fusion plant with storage adds one consideration: the load reference must be coordinated with the storage controller so the turbine load stays steady through dwell.

## L1 model options

### L1-A: TGOV1 (droop, valve lag with limits, one lead-lag)

Idea: droop `R`; main control valve as a first-order lag `T1` with position limits; one lead-lag `T2/T3` for the reheater, where `T2/T3` is the HP power fraction and `T3` the reheater time constant; turbine damping `Dt` [PES-TR1 2013, sec. 2.2]. Equations below are a state-space form of the block diagram of Fig. 2-1, which was read; the report prints block diagrams, not equations.

States: valve position `x_1`, lead-lag state `x_2`.

$$
T_1 \frac{dx_1}{dt} = \frac{1}{R}\,(P_{ref} - \Delta\omega) - x_1, \qquad V_{min} \le x_1 \le V_{max}
$$

::source[own construction: state-space form of the TGOV1 block diagram, PES-TR1 2013 Fig. 2-1 (the report prints diagrams, not equations)]{status=own}

$$
T_3 \frac{dx_2}{dt} = x_1 - x_2, \qquad
P_m = \frac{T_2}{T_3}\,x_1 + \left(1 - \frac{T_2}{T_3}\right) x_2 - D_t\,\Delta\omega
$$

::source[own construction: state-space form of the TGOV1 block diagram, PES-TR1 2013 Fig. 2-1 (the report prints diagrams, not equations)]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `R` | droop | about 0.05 | [Overbye 2023] |
| `T1` | valve (steam chest) time constant | less than 0.5 s in fleet data | [Overbye 2023] |
| `T3` | reheater time constant | average 6 s; order 10 s in a field test | [Overbye 2023], [PES-TR1 2013] |
| `T2/T3` | HP power fraction | average 0.34 | [Overbye 2023] |
| `Dt` | turbine damping | zero about 90 % of the time | [Overbye 2023] |

::block{name=TurbineGovernor}

Adds over a static droop: realistic power response shape (fast HP share, slow reheat share).

Limitation: "a very simple model", legacy; no rate limits; assumes constant steam pressure and temperature [PES-TR1 2013].

## Unverified leads

- NERC "Reliability Guideline: Application Guide for Turbine-Governor Modeling" (https://www.nerc.com/comm/RSTC_Reliability_Guidelines/Reliability_Guideline-Application_Guide_for_Turbine-Governor_Modeling.pdf): appeared in search, not opened.
- EU-DEMO PCS control (about 40 control loops in a MATLAB-Simulink PCS model) is reported in Barucca et al. 2022 (https://doi.org/10.1016/j.fusengdes.2022.113096); governor details are not given there.

## References

- [PES-TR1 2013] IEEE PES Power System Dynamic Performance Committee, Task Force on Turbine-Governor Modeling (chair P. Pourbeik), "Dynamic Models for Turbine-Governors in Power System Studies", Technical Report PES-TR1, January 2013. https://site.ieee.org/fw-pes/files/2013/01/PES_TR1.pdf
- [Overbye 2023] T. Overbye, ECEN 667 Power System Stability, Lecture 13 "Governors", Texas A&M University, Fall 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
