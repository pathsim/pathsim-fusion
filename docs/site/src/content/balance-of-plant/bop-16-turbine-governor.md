---
id: BoP-16
title: "TurbineGovernor"
order: 160
status: notes
summary: "The governor is the controller that positions the turbine steam valves. It keeps shaft speed, and therefore grid frequency, near its set point and sets how much power the unit delivers."
icon: TurbineGovernor
---
## What it is

The governor is the controller that positions the turbine steam valves. It keeps shaft speed, and therefore grid frequency, near its set point and sets how much power the unit delivers. When frequency falls it opens the valves; when the generator loses its load it must close them fast to prevent overspeed.

Inputs are measured speed (or frequency), a speed/load reference from the operator or plant controller, and sometimes measured electrical power. The output is valve position, which the turbine block turns into steam flow.

The basic law is "droop": valve opening changes in proportion to speed error. A 5 % droop means a 5 % frequency change moves the valve through its full range [Overbye 2023]. Standard grid-study models bundle this law with the valve servo and a simplified turbine. TGOV1 is the simplest; IEEEG1 is the recommended general steam model [PES-TR1 2013]. A fusion plant with storage adds one consideration: the load reference must be coordinated with the storage controller so the turbine load stays steady through dwell (BoP-21).

## L0 model

No states. Static droop with limits.

- Inputs: speed deviation `Δω` (pu), load reference `P_ref` (pu).
- Output: valve position / power demand `P_v` (pu), limited to `[V_min, V_max]`.

$$
P_v = P_{ref} - \frac{\Delta\omega}{R}
$$

::source[Fernández-Guillamón 2019, eq. 10 (arXiv version), printed there as ΔP = -Δf/R for wind-turbine droop control that emulates a governor]{status=verified}

The droop law is printed as ΔP = -Δf/R in [Fernández-Guillamón 2019, eq. 10]; the form with a load reference follows the lecture notes [Overbye 2023]. Worked check from [Overbye 2023]: loss of 42 MW on 1132 MVA of responding machines with `R = 0.05` gives `Δf = -0.05 x 42/1132 = -0.00186` pu, i.e. -0.111 Hz on 60 Hz.

Parameters: `R` = 0.05 (5 % droop) [Overbye 2023]; a field-tested large unit also showed 5 % [PES-TR1 2013, sec. 2.3]. ERCOT's maximum droop setting is 5 % (4 % for combined-cycle gas turbines) [Overbye 2023].

Leaves out: valve servo lag, rate limits, deadband, turbine lags, steam pressure effects.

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

Adds over L0: realistic power response shape (fast HP share, slow reheat share).

Limitation: "a very simple model", legacy; no rate limits; assumes constant steam pressure and temperature [PES-TR1 2013].

### L1-B: IEEEG1 (rate-limited servo, up to four steam stages)

Idea: governor gain `K = 1/R` with lead-lag `T2/T1`; valve servo `T3` with opening and closing rate limits `Uo`, `Uc` and position limits `Pmax`, `Pmin`; then four cascaded steam-volume lags `T4..T7`, each feeding power fractions `K1..K8` to an HP and an LP shaft. First described in [IEEE 1973]; recommended in [PES-TR1 2013], which lists the parameters in its Appendix A. Equations written from the Appendix A parameter definitions.

States: lead-lag state, valve position `P_{GV}`, four stage flows `x_4..x_7`.

$$
\frac{dP_{GV}}{dt} = \mathrm{sat}_{[U_c,\,U_o]}\!\left(\frac{u - P_{GV}}{T_3}\right), \qquad P_{min} \le P_{GV} \le P_{max}
$$

::source[own construction, built on PES-TR1 2013 App. A]{status=own}

$$
T_4\dot x_4 = P_{GV} - x_4,\quad T_5\dot x_5 = x_4 - x_5,\quad T_6\dot x_6 = x_5 - x_6,\quad T_7\dot x_7 = x_6 - x_7
$$

::source[own construction, built on PES-TR1 2013 App. A]{status=own}

$$
P_{m,HP} = K_1 x_4 + K_3 x_5 + K_5 x_6 + K_7 x_7, \qquad
P_{m,LP} = K_2 x_4 + K_4 x_5 + K_6 x_6 + K_8 x_7
$$

::source[own construction, built on PES-TR1 2013 App. A]{status=own}

Here `u` is the lead-lag output of `K (P_ref - Δω)`, with an optional speed-error deadband `db1`.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `K` | governor gain, 1/droop | 20 for 5 % droop | [PES-TR1 2013, App. A] with [Overbye 2023] |
| `Uo`, `Uc` | max opening / closing rate, pu/s | see [IEEE 1973] (not opened) | [PES-TR1 2013, App. A] |
| `T4..T7` | steam inlet and "boiler pass" (reheater, crossover) time constants | see [IEEE 1973]; reheater about 10 s measured | [PES-TR1 2013] |
| `K1..K8` | HP/LP power fractions | sum to 1 for a tandem unit | [PES-TR1 2013, App. A] |
| deadband | intentional frequency deadband | ±0.034 Hz (mechanical governors), ±0.017 Hz (others) in ERCOT | [Overbye 2023] |

Adds over TGOV1: valve rate limits (essential for load rejection and fast valving), several steam volumes, deadband. Fleet usage: about 12 to 16 % of WECC/EI governors [Overbye 2023].

Limitation: valid for small frequency deviations, about ±0.5 %; assumes constant steam pressure and an unlimited steam source [PES-TR1 2013, sec. 2.2-2.3]. Deadband type matters: type 1 causes a jump in response on leaving the band [PES-TR1 2013, App. B].

### L1-C: IEEEG1 plus outer loops (LCBF1 MW controller, pressure effects)

Idea: add the slow plant-level loops that reshape governor action. LCBF1 is an outer-loop MW controller that trims the load reference with an integral term. PES-TR1 also shows that with coordinated boiler control the valve first opens on droop, throttle pressure drops, and the controller then partly recloses the valve; fitting such a unit needs simple boiler pressure dynamics added to IEEEG1 [PES-TR1 2013, sec. 2.3, Fig. 2-7].

State added: integrator of MW error.

$$
\frac{dI}{dt} = K_i\,\mathrm{clip}(P_{set} - P_{e,meas} + f_b\,\Delta\omega,\ \pm e_{max}), \qquad P_{ref} = P_{ref,0} + \mathrm{clip}(K_p e + I,\ \pm l_{r,max})
$$

::source[own construction, built on PES-TR1 2013 sec. 2.3]{status=own}

(Written from the LCBF1 parameter list; structure not checked against a diagram.)

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `Ki` | integral gain | 0.005 to 0.2 pu/pu/s | [PES-TR1 2013, App. A] |
| `Kp` | proportional gain | 0 | [PES-TR1 2013, App. A] |
| `Tpelec` | power transducer time constant | 2 to 5 s | [PES-TR1 2013, App. A] |
| `emax`, `lrmax` | error and output limits | 0.1; 0.025 to 0.05 pu | [PES-TR1 2013, App. A] |

Adds: realistic sustained response (many units withdraw primary response within tens of seconds). In the fusion plant this is the place to couple the governor to the steam-generator pressure and the storage controller, since the "unlimited steam source" assumption is replaced by an explicit salt-to-steam model.

Limitation: gains are plant specific; pressure-loop structure differs between boiler-follow, turbine-follow and coordinated modes.

### L1-D: Overspeed protection logic (own construction)

Idea: a discrete supervisor on top of A or B. If speed exceeds a first threshold, close control and intercept valves at the closing rate limit `Uc`; if it exceeds the trip threshold, latch all valves shut. The logic is this document's construction; thresholds were not confirmed in a primary source (see leads).

Start with L1-B (IEEEG1) using one HP and one reheat lag: it is the model the IEEE task force recommends, its rate limits are needed for load-rejection cases, and it collapses to TGOV1 by zeroing parameters. When the thermal turbine model of BoP-9 is used, keep only the governor and servo part and drop the turbine lags to avoid double counting.

## Unverified leads

- Typical IEEEG1 values from [IEEE 1973] and Kundur (1994): recalled as `T3` about 0.1 to 0.3 s, `Uo` about 0.1 pu/s, `Uc` about -1 pu/s, `T4` 0.1 to 0.4 s, `T5` 4 to 11 s, `T6` 0.3 to 0.5 s, fractions about 0.3/0.4/0.3. Not confirmed in this session.
- Overspeed trip at about 110 % of rated speed, with an overspeed protection controller acting below it: seen only in a patent text returned by search (US combined-cycle control patent); no standard (API 612, IEC 60045, NRC SRP 10.2) was opened.
- NERC "Reliability Guideline: Application Guide for Turbine-Governor Modeling" (https://www.nerc.com/comm/RSTC_Reliability_Guidelines/Reliability_Guideline-Application_Guide_for_Turbine-Governor_Modeling.pdf): appeared in search, not opened.
- EU-DEMO PCS control (about 40 control loops in a MATLAB-Simulink PCS model) is reported in Barucca et al. 2022 (https://doi.org/10.1016/j.fusengdes.2022.113096); governor details are not given there.

## References

- [PES-TR1 2013] IEEE PES Power System Dynamic Performance Committee, Task Force on Turbine-Governor Modeling (chair P. Pourbeik), "Dynamic Models for Turbine-Governors in Power System Studies", Technical Report PES-TR1, January 2013. https://site.ieee.org/fw-pes/files/2013/01/PES_TR1.pdf
- [Fernández-Guillamón 2019] A. Fernández-Guillamón, E. Gómez-Lázaro, E. Muljadi, Á. Molina-García, "Power systems with high renewable energy sources: a review of inertia and frequency control strategies over time", Renewable and Sustainable Energy Reviews 115 (2019) 109369. arXiv:2004.02951 (arXiv version read; equation numbers may differ from the journal version).
- [Overbye 2023] T. Overbye, ECEN 667 Power System Stability, Lecture 13 "Governors", Texas A&M University, Fall 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
- [IEEE 1973] IEEE Committee Report, "Dynamic Models for Steam and Hydro Turbines in Power System Studies", IEEE Trans. Power Apparatus and Systems PAS-92(6), 1904-1915, 1973. https://doi.org/10.1109/TPAS.1973.293570 (Crossref record and abstract confirmed; full text not opened).
