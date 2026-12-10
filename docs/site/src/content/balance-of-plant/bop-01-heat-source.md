---
id: BoP-1
title: "HeatSource"
aka: "first wall / blanket / divertor as heat sources"
order: 10
status: notes
summary: "The heat source block turns fusion power into hot coolant. In ARC the coolant is the FLiBe salt itself."
icon: PulsedPowerSource
---
## What it is

The heat source block turns fusion power into hot coolant. In ARC the coolant is the FLiBe salt itself. Neutrons deposit heat inside the salt and the metal walls (volumetric heating). The plasma also heats the wall surface by radiation and particles (surface heat flux).

Cold FLiBe at about 800 K enters. Hot FLiBe at about 908 K leaves. Inputs are the fusion power waveform and the coolant inlet stream. Outputs are the outlet stream and the wall temperatures. In ARC, pumped channels cool the vacuum vessel and divertor, then discharge into a large FLiBe tank that surrounds the vessel [Kuang 2018].

The block matters for dynamics because the plasma is pulsed. Power ramps up, holds, ramps down and nearly vanishes during the dwell. The salt inventory and the metal walls store heat and smooth this waveform before it reaches the heat exchanger. Options differ mainly in how many thermal masses are resolved.

## L0 model

Static energy balance with a prescribed power waveform. No states.

Inputs: fusion power P_f(t) [W]; inlet stream (m_dot [kg/s], h_in [J/kg], p_in [Pa]). Outputs: outlet stream (m_dot, h_out, p_out).

$$
P_{th}(t) = P_{nuclear} + P_{FLiBe} + P_{\alpha} + P_{aux}
$$

::source[Kuang 2018, Table 8 (arXiv version)]{status=verified}

$$
h_{out} = h_{in} + \frac{P_{th}(t)}{\dot{m}}, \qquad p_{out} = p_{in} - \Delta p_{nom}
$$

::source[own construction]{status=own}

The power sum is the ARC definition in Table 8 of [Kuang 2018]. Trapezoidal waveform (form given in words in [Colliva 2025]; the piecewise formula below is my own transcription of that description): **Checked 2026-11-30 against thesis Fig. 2.7, 3.16 and Table 3.23:** ramps are outside the 1800 s flat-top, t_cycle = 2120 s; the 500 s steady phase + 7 cycles ends at 15340 s as printed.

$$
P_{th}(t) = P_{nom}\,\max\!\big(f_{dwell},\; \min(1,\; t_{r}/t_{ramp},\; (t_{pulse}+2t_{ramp}-t_{r})/t_{ramp})\big), \quad t_r = t \bmod t_{cycle}
$$

::source[own construction, built on Colliva 2025 Sec. 2.4 and 3.2]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| P_f | fusion power | 525 MW | [Sorbom 2015] Table 1; [Kuang 2018] Table 8 |
| P_nuclear | nuclear heating of vacuum vessel | 227 MW | [Kuang 2018] Table 8 |
| P_FLiBe | nuclear heating of bulk FLiBe | 257 MW | [Kuang 2018] Table 8 |
| P_alpha | alpha heating, P_f/5 | 105 MW | [Kuang 2018] Table 8 |
| P_aux | auxiliary heating, P_f/Q | 38.6 MW | [Kuang 2018] Table 8 |
| P_th | total thermal power | 630 MW ([Kuang 2018]); 645 MW used for the power cycle in [Colliva 2025] | as stated |
| T_in, T_out | FLiBe inlet / outlet | 800 K / 908 K | [Kuang 2018] Sec. 5.5 |
| t_pulse, t_dwell, t_ramp | ARC-like cycle | 1800 s, 120 s, 100 s | [Colliva 2025] Sec. 2.4 and 3.2 |
| f_dwell | power fraction in dwell | 0.01 | [Colliva 2025] |
| (DEMO comparison) | pulse / dwell / ramp | about 2 h / 10 min / about 100 s; decay heat about 2 % one second after shutdown | [Barucca 2022] Sec. 1 |

Own check: 645 MW over 108 K with c_p = 2.4 kJ/kg/K [Sorbom 2015, Table 5] gives about 2490 kg/s. [Colliva 2025] uses three loops of 815 kg/s at 210 MW each, which agrees.

Leaves out: all thermal storage, so the outlet follows the plasma instantly, which is wrong by minutes.

## L1 model options

### L1-A: Single mixed volume with wall node (two-state lump)

Idea: treat all FLiBe in the blanket as one stirred tank and all structure as one metal node. This is the "lumped BB model" level used in the RELAP5-3D study of [Colliva 2025], which retains "BB thermal inertia and FLiBe inventory (250 m3)". The equations below are my own construction of such a lump; they are plain energy balances.

States: T_f (bulk salt temperature, K), T_w (wall temperature, K).

$$
M_f c_{p,f} \frac{dT_f}{dt} = \dot{m} c_{p,f}(T_{in}-T_f) + (1-f_w)\,P_{vol}(t) + hA\,(T_w - T_f)
$$

::source[own construction]{status=own}

$$
M_w c_{p,w} \frac{dT_w}{dt} = f_w\,P_{vol}(t) + P_{surf}(t) - hA\,(T_w - T_f)
$$

::source[own construction]{status=own}

$$
T_{out} = T_f
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| M_f | salt mass | 241 m3 bulk tank x 1940 kg/m3 = 4.7e5 kg | volume [Kuang 2018] Table 7; density [Sorbom 2015] Table 5; product is my calculation |
| c_p,f | FLiBe specific heat | 2.4 kJ/kg/K | [Sorbom 2015] Table 5 |
| P_vol | volumetric (neutron + photon) heating | 227 + 257 MW | [Kuang 2018] Table 8 |
| P_surf | surface heating (alpha + aux) | 105 + 38.6 MW | [Kuang 2018] Table 8 |
| f_w | fraction of P_vol deposited in metal | about 0.3 (8.4+39.6+22.4+78.9 MW of 484 MW) | my ratio from [Kuang 2018] Table 7 |
| hA | wall-to-salt conductance | from Dittus-Boelter, Nu = 0.023 Re^0.8 Pr^0.4 | correlation used for the ARC channel in [Sorbom 2015] Eq. 32 |
| M_w c_p,w | wall heat capacity | from volumes: W 0.35 m3, inner VV Inconel 3.5 m3, Be 3.55 m3, outer VV 10.7 m3 | [Kuang 2018] Table 7; material c_p not sourced here |

Own estimate of the dominant time constant: M_f c_p / (m_dot c_p) = 4.7e5 / 2490 = about 190 s. This is longer than the 120 s dwell, so the tank filters the dwell strongly.

Adds over L0: thermal storage in salt and wall; outlet temperature lags and smooths the pulse.
Limitation: one stirred tank over-smooths; it has no transport delay and cannot give a peak wall temperature.

### L1-B: Channel-plus-tank zone model following the ARC flow path

Idea: follow the real ARC flow scheme. Pumped channels (divertor, main chamber) heat part of the flow, a bypass goes straight to the tank, and everything mixes in the bulk tank where neutrons heat it further [Kuang 2018, Sec. 5 and 5.5]. Each zone is a lump as in L1-A.

States: T_div, T_mc (channel salt), T_w,div, T_w,mc (walls), T_tank.

$$
M_k c_p \frac{dT_k}{dt} = \dot{m}_k c_p (T_{in}-T_k) + P_k(t) + (hA)_k (T_{w,k}-T_k), \quad k \in \{div, mc\}
$$

::source[own construction]{status=own}

$$
M_{tank} c_p \frac{dT_{tank}}{dt} = \sum_k \dot{m}_k c_p (T_k - T_{tank}) + \dot{m}_{byp} c_p (T_{in} - T_{tank}) + P_{FLiBe}(t)
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| P_div, V_dot_div | divertor exhausted power, flow | 129 MW, 0.37 m3/s | [Kuang 2018] Table 11 |
| P_mc, V_dot_mc | main chamber power, flow | 241 MW, 0.69 m3/s | [Kuang 2018] Table 11 |
| V_dot_byp | bypass flow direct to tank | 0.19 m3/s | [Kuang 2018] Sec. 5.5 |
| channel temperature rise | design limit | 75 K | [Kuang 2018] Sec. 5.2 |
| P_FLiBe | bulk tank heating | 257 MW (255 MW in Table 7) | [Kuang 2018] |
| T_tank at exit | to heat exchanger | 908 K | [Kuang 2018] Sec. 5.5 |
| channel salt volume | cooling channel FLiBe | 7.04 m3 | [Kuang 2018] Table 7 |

Own steady-state check: channels leave at 875 K, mixing with bypass gives 864 K, tank heating adds 44 K, giving 907 K. This reproduces the published 908 K.

Adds over L1-A: two very different time scales (channels of a few seconds, tank of minutes); separate divertor and first-wall outlet temperatures; a place to hang wall temperature limits.
Limitation: flow split is prescribed; tank still assumed perfectly mixed although [Kuang 2018] warns of stagnant hot spots.

### L1-C: N-node channel with internal heat generation

Idea: discretise the cooling channel and its wall axially into N volumes, each with internal heat generation, as done for the MSRE downcomer ("10 vertical nodes with internal heat generation profiles for the fluid and vessel walls") in the TRANSFORM model [de Wet 2019]. The fluid equation per node is the finite-volume enthalpy balance of ThermoPower `Flow1DFV` [ThermoPower source].

States: N-1 node enthalpies, N wall temperatures.

$$
A\,l\,\bar{\rho}_j \frac{d\tilde{h}_j}{dt} + \bar{w}_j (h_{j+1}-h_j) = Q_j + q'''_j A\,l
$$

::source[own construction, built on ThermoPower source Flow1DFV]{status=own}

The left side and Q_j are the ThermoPower single-state-medium energy balance [ThermoPower source]; the volumetric source term is my addition.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | axial nodes | 10 | [de Wet 2019] |
| q''' | volumetric heating in channel FLiBe | 11.0 MW/m3 (VV average), 4.3 MW/m3 (divertor) | [Kuang 2018] Table 7 |
| q''' in walls | W / inner Inconel | 24.1 / 11.3 MW/m3 | [Kuang 2018] Table 7 |
| v | channel velocity | 2 m/s | [Kuang 2018] Sec. 5.2 |

Adds over L1-B: transport delay and axial temperature profile; local wall temperatures.
Limitation: many states; needs channel geometry that is only conceptual for ARC.

Fusion-specific points: the source is pulsed, so the block must accept a time-varying power; FLiBe heat transfer in a magnetic field may be reduced by MHD effects, and [Kuang 2018] derates the coefficient by 30 % (citing a 24 % reduction measured for a FLiBe simulant); tritium is bred in the same salt, so this block is also the tritium source for the transport model.

Start with L1-B: it matches the published ARC flow scheme, reproduces the 908 K outlet with five states, and separates the fast channel and slow tank dynamics.

## Unverified leads

- Szogradi and Norrman, "Model Development and Transient Analysis of the HCPB BB BOP DEMO Configuration Using the Apros System Code", Energies 14 (2021) 7214, DOI 10.3390/en14217214. Full text now held and pp. 1-2 and 9 read: the blanket is remodelled by separate Apros process components for the first wall and breeding zone, and the transient covers two consecutive pulse-dwell cycles (pulse 7200 s including the two plasma ramps, dwell 600 s, fusion power 1 % in dwell). The blanket model equations were not extracted.
- Decay-heat curves after plasma shutdown (time dependence beyond the single 1-2 % figures above) were not found in an opened source.
- Wall material heat capacities (tungsten, Inconel 718, beryllium) are needed for M_w c_p and were not sourced in this session.

## References

- [Sorbom 2015] B. N. Sorbom et al., "ARC: A compact, high-field, fusion nuclear science facility and demonstration power plant with demountable magnets", Fusion Eng. Des. 100 (2015) 378-405. Read at https://ar5iv.labs.arxiv.org/html/1409.3540 (arXiv:1409.3540). DOI 10.1016/j.fusengdes.2015.07.008 (as listed in [Colliva 2025]).
- [Kuang 2018] A. Q. Kuang et al., "Conceptual design study for heat exhaust management in the ARC fusion pilot plant", Fusion Eng. Des. 137 (2018) 221-242. Read at https://arxiv.org/pdf/1809.10555 . DOI 10.1016/j.fusengdes.2018.09.007.
- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987 (PDF opened).
- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179 (2022) 113096. https://doi.org/10.1016/j.fusengdes.2022.113096 (PDF opened via https://publikationen.bibliothek.kit.edu/1000144540/148603793).
- [de Wet 2019] D. de Wet, M. S. Greenwood, "Status Report on the MSRE TRANSFORM Model for Thermal-Hydraulic Benchmarking", ORNL/TM-2019/1359, 2019. https://info.ornl.gov/sites/publications/Files/Pub133245.pdf
- [ThermoPower source] F. Casella et al., ThermoPower Modelica library, file `ThermoPower/Water.mo`, model `Flow1DFV`. https://github.com/casella/ThermoPower (raw source opened).
