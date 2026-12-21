---
id: BoP-1
title: "HeatSource"
aka: "first wall / blanket / divertor as heat sources"
order: 10
status: notes
cardTitle: "Heat source"
caption: "The coolant absorbs heat from the blanket, first wall and divertor."
summary: "The heat source block turns fusion power into hot coolant. In ARC the coolant is the FLiBe salt itself."
icon: PulsedPowerSource
---
## What it is

The heat source block turns fusion power into hot coolant. In ARC the coolant is the FLiBe salt itself. Neutrons deposit heat inside the salt and the metal walls (volumetric heating). The plasma also heats the wall surface by radiation and particles (surface heat flux).

Cold FLiBe at about 800 K enters. Hot FLiBe at about 908 K leaves. Inputs are the fusion power waveform and the coolant inlet stream. Outputs are the outlet stream and the wall temperatures. In ARC, pumped channels cool the vacuum vessel and divertor, then discharge into a large FLiBe tank that surrounds the vessel [Kuang 2018].

The block matters for dynamics because the plasma is pulsed. Power ramps up, holds, ramps down and nearly vanishes during the dwell. The salt inventory and the metal walls store heat and smooth this waveform before it reaches the heat exchanger. Options differ mainly in how many thermal masses are resolved.

## L0 model

A prescribed thermal power waveform. No states, no inputs; outputs the thermal power P_th(t) [W] and the plasma state.

$$
P_{th}(t) = P_{nuclear} + P_{FLiBe} + P_{\alpha} + P_{aux}
$$

::source[Kuang 2018, Table 8 (arXiv version)]{status=verified}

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

::block{name=PulsedPowerSource}

Own check: 645 MW over 108 K with c_p = 2.4 kJ/kg/K [Sorbom 2015, Table 5] gives about 2490 kg/s. [Colliva 2025] uses three loops of 815 kg/s at 210 MW each, which agrees.

Leaves out: all thermal storage, so the outlet follows the plasma instantly, which is wrong by minutes.

## Unverified leads

- Szogradi and Norrman, "Model Development and Transient Analysis of the HCPB BB BOP DEMO Configuration Using the Apros System Code", Energies 14 (2021) 7214, DOI 10.3390/en14217214. Full text now held and pp. 1-2 and 9 read: the blanket is remodelled by separate Apros process components for the first wall and breeding zone, and the transient covers two consecutive pulse-dwell cycles (pulse 7200 s including the two plasma ramps, dwell 600 s, fusion power 1 % in dwell). The blanket model equations were not extracted.
- Decay-heat curves after plasma shutdown (time dependence beyond the single 1-2 % figures above) were not found in an opened source.
- Wall material heat capacities (tungsten, Inconel 718, beryllium) are needed for M_w c_p and were not sourced in this session.

## References

- [Sorbom 2015] B. N. Sorbom et al., "ARC: A compact, high-field, fusion nuclear science facility and demonstration power plant with demountable magnets", Fusion Eng. Des. 100 (2015) 378-405. Read at https://ar5iv.labs.arxiv.org/html/1409.3540 (arXiv:1409.3540). DOI 10.1016/j.fusengdes.2015.07.008 (as listed in [Colliva 2025]).
- [Kuang 2018] A. Q. Kuang et al., "Conceptual design study for heat exhaust management in the ARC fusion pilot plant", Fusion Eng. Des. 137 (2018) 221-242. Read at https://arxiv.org/pdf/1809.10555 . DOI 10.1016/j.fusengdes.2018.09.007.
- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987 (PDF opened).
- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179 (2022) 113096. https://doi.org/10.1016/j.fusengdes.2022.113096 (PDF opened via https://publikationen.bibliothek.kit.edu/1000144540/148603793).
