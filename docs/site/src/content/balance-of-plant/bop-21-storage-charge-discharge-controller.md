---
id: BoP-21
title: "StorageChargeDischargeController"
order: 210
status: notes
summary: "A tokamak with inductive current drive produces heat in pulses. EU-DEMO assumes about two hours of burn, then a dwell of 10 to 30 minutes with only decay heat, about 1 to 3 % of nominal power."
---
## What it is

A tokamak with inductive current drive produces heat in pulses. EU-DEMO assumes about two hours of burn, then a dwell of 10 to 30 minutes with only decay heat, about 1 to 3 % of nominal power [Bubelis 2017; Barucca 2022]. A steam turbine dislikes this: repeated load swings fatigue the rotor and the generator may lose synchronism. This controller decides how salt flows are split between reactor, storage and steam generator so the turbine sees a steady load.

Its inputs are the plasma power state (pulse, ramp, dwell), tank levels and temperatures, and the turbine load demand. Its outputs are salt flow set points (to the heat source, out of the hot tank, into the cold tank) and, in some schemes, electric heater power and the turbine load reference.

Three strategies appear in the literature. Full storage: the steam generator is fed from the hot tank at constant flow, so the power cycle never sees the pulse. Small storage: the turbine follows the pulse but is held at about 10 % load in dwell by a small electrically heated salt store. Auxiliary boiler: a fired boiler supplies the dwell steam [Barucca 2022]. Whether an ARC-class plant runs pulsed or steady was not confirmed from an opened source; the block is needed for pulsed operation and for load-following with storage.

## L0 model

No states of its own (storage energy lives in BoP-20). Ideal smoothing: the power cycle takes a constant heat rate; storage absorbs the difference.

- Inputs: source power `Q_src(t)` (W), cycle demand `Q_cyc` (W).
- Outputs: storage charge (+) or discharge (-) power `Q_sto` (W).

$$
Q_{sto}(t) = Q_{src}(t) - Q_{cyc}
$$

::source[own construction]{status=own}

$$
Q_{cyc} = \frac{\int_0^{t_p + t_d} Q_{src}\,dt}{t_p + t_d} \quad\text{(constant load over a full cycle)}
$$

::source[own construction]{status=own}

(Energy bookkeeping; own formulation.) Published instance: with pulse/dwell of 2.0/0.5 h the EU-DEMO helium-cooled plant "can operate permanently under about 80 % power" [Bubelis 2017], consistent with 2.0/2.5 = 0.8.

Parameters: pulse about 7200 s; dwell 1800 s in 2017 designs, 600 s in later ones; ramps about 100 s [Bubelis 2017; Barucca 2022].

Leaves out: tank limits, flow and temperature control loops, ramp-rate limits on the turbine.

## L1 model options

### L1-A: Full two-tank buffering with constant steam-generator flow (indirect coupling)

Idea: two decoupled loops. The source-side loop sends salt from the cold tank through the reactor heat exchanger to the hot tank, with flow modulated to hold the hot-tank inlet temperature. The cycle-side loop draws from the hot tank at constant flow. In dwell, source-side flow drops to decay-heat level while the cycle side carries on [Barucca 2022].

States: integrators of the PI loops (two to three).

Source-side flow from an energy balance on the intermediate heat exchanger (own formulation of the stated control objective):

$$
\dot m_{src} = \frac{Q_{src}(t)}{c_p\,(T_{hot,set} - T_{cold})}, \qquad \dot m_{sg} = \frac{Q_{cyc}}{c_p\,(T_{hot} - T_{sg,out})}
$$

::source[own construction]{status=own}

$$
\dot m_{src}^{cmd} = \dot m_{src} + K_p\,(T_{hx,out} - T_{hot,set}) + K_i \int (T_{hx,out} - T_{hot,set})\,dt
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `m_src` in pulse | hot-tank inflow | 7871 kg/s | [Barucca 2018, Table 3] |
| `m_sg` | hot-tank outflow, pulse and dwell | 6209 kg/s | [Barucca 2018, Table 3] |
| `T_hot`, `T_cold` | tank temperatures, "kept constant using the corresponding solar salt flow regulators" | 480 / 268 C | [Bubelis 2017] |
| source power, pulse/dwell | blanket loop | 2389 / 21.4 MW | [Bubelis 2017, Table 1] |
| gross electric, pulse/dwell | result of the scheme | about 808 / 730 MW | [Bubelis 2017, Table 3] |
| salt freezing constraint | minimum feedwater temperature into salt-heated exchangers | solar salt freezes near 220 C | [Bubelis 2017] |

Residual disturbance: divertor and vacuum-vessel heat goes directly to the feedwater train and vanishes in dwell (feedwater mostly bypassed), so turbine output still changes somewhat [Bubelis 2017; Barucca 2022].

Adds over L0: real actuators (two salt pumps), temperature regulation, tank-level limits, the feedwater-heating disturbance.

Limitation: needs the full-size store (about 11 300 t for 30 min dwell [Barucca 2018]); PI gains are not published.

### L1-B: Availability-limited dispatch (SAM logic)

Idea: at each step compute the salt flow that storage can actually deliver or accept from tank levels, then meet cycle demand in priority order: source first, storage second, auxiliary heater third [SAM manual, sec. 4.4].

States: none (algebraic supervisor over the tank states).

$$
V_{active} = \left(1 - \frac{2 H_{min}}{H_{tank}}\right) V_{tot}
$$

::source[SAM manual, eq. 4.42]{status=verified}

$$
\dot m_{A,dis} = \bigl(V_{hot} - V_{active}\,f_{tou}\bigr)\frac{\rho_{hot}}{\Delta t}, \qquad
\dot m_{A,chg} = V_{cold}\,\frac{\rho_{cold}}{\Delta t}
$$

::source[SAM manual, eqs. 4.43 and 4.44]{status=verified}

[SAM manual, eqs. 4.40-4.44], where `V_hot`, `V_cold` are tank volumes above minimum level and `f_tou` is a dispatch fraction reserved by schedule.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `H_min` | minimum tank level | user input | [SAM manual] |
| `f_tou` | fraction of active volume held back | 0 to 1 by time-of-use period | [SAM manual] |
| `Δt` | controller time step | hourly in SAM; choose seconds to minutes here | [SAM manual] for the hourly origin |

Adds over L1-A: graceful behaviour at empty or full tanks (curtail source, cut turbine load, or start heater) instead of violating limits.

Limitation: written for hourly energy dispatch; as a continuous controller the `1/Δt` terms act as flow limiters and need care to avoid chatter.

### L1-C: Small storage with electric heater; turbine cycles 100 % to 10 % to 100 %

Idea: direct coupling. The steam generator is on the primary loop, so steam production follows the plasma. During the pulse an electric heater charges a small HITEC store; in dwell a small molten-salt steam generator feeds about 10 % steam load to keep the turbine hot and the generator synchronised [Barucca 2022].

States: ramp generator for the turbine load reference; heater on/off logic.

$$
L_{ref}(t) = \begin{cases} 1 & \text{pulse} \\ 0.1 & \text{dwell} \end{cases}
\quad\text{with}\quad \left|\frac{dL_{ref}}{dt}\right| \le \frac{0.9}{100\ \mathrm{s}}
$$

::source[own construction, built on Barucca 2022]{status=own}

(Own encoding of the published profile.)

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| dwell steam load | fraction of pulse value | about 10 % | [Barucca 2022] |
| load ramp | pulse-dwell and dwell-pulse transitions | 100 % to 10 % to 100 %, each in 100 s | [Barucca 2022] |
| store and heater | HCPB variant | 400 m3 HITEC, 41 MWe heater | [Barucca 2022] |
| WCLL variant | gross output pulse/dwell | 791.6 / 62.9 MW; heater 41.2 MW | [Barucca 2022, Table 5] |
| rotor fatigue | with constant inlet steam temperature | at least 200 000 pulse-dwell-pulse cycles without fatigue damage | [Barucca 2022] |
| dwell duration | | 10 min | [Barucca 2022] |
| dwell steam flow limits | steam-generator outlet must not exceed design dwell flow (10.1 kg/s) by more than 6 % | case specific | [Barucca 2022] |

Adds: a much smaller store; captures the deep turbine cycling and grid power swing.

Limitation: the grid sees almost the full pulse; LP last-stage "ventilation" at 10 % load and once-through steam generator stability at 1 % power are open issues in the source [Barucca 2022]; these cannot be judged with 0-D blocks.

### L1-D: Auxiliary boiler in dwell

Idea: as L1-C, but a gas-fired boiler provides dwell steam. For about 10 % steam load a boiler of roughly 200 MWth (HCPB) or 250 MW (WCLL) is needed; both were judged unattractive [Barucca 2022]. An Apros study of this configuration exists [Szogradi 2020]; a search summary reports the boiler supplying 50 % of nominal output in dwell with fusion power ramped to 1 % in 100 s (not read in full).

Start with L1-A: it matches the molten-salt intermediate loop of the reference plant, needs only two flow set points and one or two PI loops, and has published flow and temperature data to test against; add the L1-B availability limits once tank sizes are being varied.

## Unverified leads

- M. Szogradi, S. Norrman, "Model Development and Transient Analysis of the HCPB BB BOP DEMO Configuration Using the Apros System Code", Energies 14(21), 7214, 2021, https://doi.org/10.3390/en14217214 (full text now held, p. 2 read). Two consecutive pulse-dwell phases: pulse 7200 s with fusion power 100 %, molten-salt electrical heater 100 % and molten-salt steam generator about 5 %; dwell 600 s with fusion power 1 %, heater about 38 % and steam generator 100 %. Plasma ramps run between 1 % and 100 % in under 100 s, and turbine unloading starts 500 s before the ramp-down at -10 %/min. The control logic was not extracted.
- Colliva et al., Sustainability 16(17), 7480, 2024 (https://doi.org/10.3390/su16177480): abstract read via RePEc only; a related PhD thesis abstract (Colliva, Sapienza 2025) mentions pulse-dwell transient assessment of a double-wall heat exchanger for ARC. No controller details seen.
- Controller gains and turbine ramp-rate limits (%/min) for commercial units: not sourced.
- Malinowski et al. and Lewandowska et al. on DEMO pulsed-operation storage and turbine studies: recalled; not searched.

## References

- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179, 113096, 2022. https://doi.org/10.1016/j.fusengdes.2022.113096 (open-access PDF read at https://publikationen.bibliothek.kit.edu/1000144540/148603793).
- [Barucca 2018] L. Barucca et al., "Status of EU DEMO heat transport and power conversion systems", Fusion Eng. Des. 136, 1557-1566, 2018. https://doi.org/10.1016/j.fusengdes.2018.05.057 (preprint read at https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_18520_submitted-4.pdf).
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, "Conceptual Designs of PHTS, ESS and PCS Components for DEMO BoP with Helium Cooled BB Concept", EUROfusion preprint WPBOP-CPR(17) 17230 (ISFNT-13). https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf (journal version not located).
- [SAM manual] M. J. Wagner, P. Gilman, "Technical Manual for the SAM Physical Trough Model", NREL/TP-5500-51825, 2011. https://www.osti.gov/biblio/1016437
- [Szogradi 2020] M. Szógrádi, S. Norrman, E. Bubelis, "Dynamic modelling of the helium-cooled DEMO fusion power plant with an auxiliary boiler in Apros", Fusion Eng. Des. 160, 111970, 2020. https://doi.org/10.1016/j.fusengdes.2020.111970 (record confirmed at https://cris.vtt.fi and Crossref; full text not read).
