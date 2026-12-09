---
id: FC-9
title: "Secondary pump"
aka: "backing / roughing pumps"
order: 90
status: notes
summary: "The secondary pumps take the gas delivered by the torus pumps at low pressure and compress it to roughly atmospheric pressure. Only then can the tritium plant process it."
receives: "Gas at a few hundred pascal from the fusion chamber pumps (FC-3)"
sends: "Gas slightly below ambient pressure to exhaust processing (FC-5), or to gas distribution for the recycled stream"
---
## What it is

The secondary pumps take the gas delivered by the torus pumps at low pressure and compress it to roughly atmospheric pressure. Only then can the tritium plant process it. They also provide the fore-vacuum that the high-vacuum pumps need to work at all [Giegerich 2016].

Gas at a few hundred pascal goes in from the primary pumps or their ring lines. Gas slightly below ambient pressure goes out to exhaust processing, or to gas distribution for the directly recycled stream [Schwenzer 2024].

In the EU-DEMO KALPUREX process these are liquid ring pumps with mercury as the working fluid, preceded by mercury booster pumps. A rotating liquid ring traps and compresses the gas, and mercury is used because it is tritium compatible [Giegerich 2014; Schwenzer 2024]. ITER instead uses a cryogenic viscous compressor, which condenses the gas, followed by mechanical pumps [Giegerich 2016].

## L1 candidates

I found no dedicated 0-D model of a tritium roughing pump in the literature I opened. What exists is the constant-speed stage model inside the KIT fuel cycle simulator and an ideal-gas inventory estimate. Candidates B and C are my own constructions from standard relations.

### Candidate A: Cascade of constant-speed stages with interstage volumes (Schwenzer vacuum network)

Each pump stage moves gas at a fixed volumetric speed taken at its inlet pressure. Stages are separated by gas volumes (ring line, transfer line) whose pressures are the states. Sequential ring pump stages that sit together are merged into one unit with the speed of the first stage [Schwenzer 2024, Sec. 5.2.3]. The thesis describes this in words; the balance below is my transcription.

State variables: pressure (or species content) in each interstage volume; all volumes isothermal at 300 K.

Interstage volume balance (my rendering of [Schwenzer 2024, Sec. 5.2.3]):

$$
\frac{V_k}{R\,T}\, \frac{dp_k}{dt} = \frac{S_{k-1}\; p_{k-1}}{R\,T} - \frac{S_k\; p_k}{R\,T} + F_{k,\mathrm{bypass}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.3]{status=own}

Stage speed from the number of parallel pumps [Schwenzer 2024, Sec. 5.2.3]:

$$
S_{\mathrm{tot}} = n\, S
$$

::source[Schwenzer 2024, section 5.2.3]{status=verified}

Gaseous tritium hold-up of a stage at the mean of its inlet and outlet pressure. [Schwenzer 2022, Sec. II.B] states the assumptions in words; the formula is written out here:

$$
m_T = n\; \frac{V_{\mathrm{pump}}\; \tfrac{1}{2}\left(p_{\mathrm{in}} + p_{\mathrm{out}}\right)}{R\, T}\; x_{T_2}\; M_{T_2}
$$

::source[own construction, built on Schwenzer 2022 section II.B]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| S, LRP 1-3, DIRL | effective speed of merged ring pump stages 1 to 3, recycle loop | 1.197 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 4-6, DIRL | stages 4 to 6, recycle loop | 0.532 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 1-3, INTL | stages 1 to 3, tritium plant loop | 0.532 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 4-6, INTL | stages 4 to 6, tritium plant loop | 0.266 m³/s | [Schwenzer 2024, Table A.1] |
| V_ring | ring line volume, DIRL / INTL | 52.5 m³ / 21.4 m³ | [Schwenzer 2024, Table A.1] |
| V_transfer | transfer line volume, DIRL / INTL | 5.4 m³ / 2.3 m³ | [Schwenzer 2024, Table A.1] |
| p_low,DIRL | ring line pressure held by the dwell bypass | 100 Pa | [Schwenzer 2024, Table A.1] |
| T | gas temperature | 300 K | [Schwenzer 2024, Sec. 5.2.3; Schwenzer 2022] |
| x_T2 | tritium molar fraction in pumped gas | 0.49 | [Schwenzer 2022, Sec. II.B] |
| booster pumps | 54 pumps, 0.1 m³ each, 105 Pa to 280 Pa | 1.2 g tritium | [Schwenzer 2022, Table I] |
| LRP stage 1 | 13 pumps, 0.1 m³, 280 to 1 000 Pa | 1.0 g | [Schwenzer 2022, Table I] |
| LRP stage 2 | 9 pumps, 0.1 m³, 1 000 to 2 700 Pa | 2.0 g | [Schwenzer 2022, Table I] |
| LRP stage 3 | 9 pumps, 0.1 m³, 2 700 to 8 000 Pa | 5.7 g | [Schwenzer 2022, Table I] |
| LRP stage 4 | 6 pumps, 0.1 m³, 8 000 to 22 000 Pa | 10.7 g | [Schwenzer 2022, Table I] |
| LRP stage 5 | 3 pumps, 0.1 m³, 22 000 to 75 000 Pa | 17.2 g | [Schwenzer 2022, Table I] |
| LRP stage 6 | 3 pumps, 0.1 m³, 75 000 to 95 000 Pa | 30.2 g | [Schwenzer 2022, Table I] |
| tritium in mercury | concentration found in mercury used 25 years in Sprengel pumps; judged negligible | 8.5 Ci/kg; under 1 g T2 per ton of mercury | [Giegerich 2016, Sec. 4.5] |
| τ_vp | single vacuum pump residence time in L0 models (primary and secondary together) | 600 s | [Meschini 2023, Table 4] |

Derived checks (my arithmetic): the six ring pump stages sum to 66.8 g and the booster adds 1.2 g, so the secondary pumps hold about 68 g of the 76 to 78 g quoted for all torus vacuum pumps. At 0.57 g/s tritium throughput this is a residence time near two minutes. The last two stages hold 70 % of it, because hold-up scales with pressure. The stage 6 entry reproduces from the hold-up formula: 3 × 0.1 m³ × 85 000 Pa at 300 K is 10.2 mol of gas, 49 % T2, 30.2 g.

What it shows that a residence time cannot: inventory set by pressure level and pump volume rather than by flow, the pressure staircase through the train, the response of the ring lines during dwell (including the bypass that keeps the pumps loaded), and the pulsed load passed on to exhaust processing.

Main limitation: constant speed and unlimited compression per unit. Ultimate pressure, speed roll-off and mercury vapour are ignored; tritium dissolved in mercury is negligible [Giegerich 2016, Sec. 4.5]. Pump numbers and volumes are preliminary [Schwenzer 2022].

### Candidate B: Liquid ring stage with ultimate pressure (own construction)

A positive displacement stage loses speed as its inlet approaches the ultimate pressure it can reach against a given outlet pressure. The simplest closure uses a fixed stage compression ratio. This is my own construction from the standard behaviour of displacement pumps; I did not confirm a textbook source for the formula. The measured anchor points are from the mercury ring pump tests at KIT.

State variables: as Candidate A.

Stage speed with roll-off toward the ultimate pressure (own construction):

$$
S(p_{\mathrm{in}}, p_{\mathrm{out}}) = S_0 \left( 1 - \frac{p_{\mathrm{out}}}{K_0\; p_{\mathrm{in}}} \right)
$$

::source[own construction]{status=own}

Ultimate inlet pressure of the stage at zero throughput (own algebra from the line above):

$$
p_{\mathrm{ult}} = \frac{p_{\mathrm{out}}}{K_0}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| S_0 | single-stage mercury ring pump speed at 412 rpm rotor speed | about 100 m³/h | [Giegerich 2016, Sec. 5.4.3] |
| p_ult, one stage | ultimate pressure against atmosphere, mercury | about 6 mbar | [Giegerich 2016, Sec. 5.4.3] |
| p_ult, simulated two-stage | ultimate pressure with exhaust held at 15 mbar | 0.65 mbar | [Giegerich 2016, Sec. 5.4.3] |
| p_ult, water | water ring pump for comparison | about 30 mbar | [Giegerich 2016, Sec. 5.4.3] |
| K_0 | zero-flow compression ratio implied by the two mercury tests | about 170 and about 23 (my arithmetic from the rows above, taking atmosphere as 1013 mbar) | derived |
| start-up | time for the drive to reach full speed | 32 s | [Giegerich 2016, Sec. 5.4.3] |
| size range | commercial liquid ring pumps | up to more than 10 000 m³/h | [Giegerich 2016, Sec. 2.2] |
| DEMO need | roughing speed (pump-down in 24 h) / dwell pump time | several 1000 m³/h / about 20 min | [Giegerich 2016, Sec. 6.1.1, Table 14] |

The two K_0 values differ by a factor of seven, so a single constant compression ratio is a crude fit; K_0 depends on the pressure level.

What it shows that a residence time cannot: the lowest fore-vacuum pressure the train can offer the diffusion pumps, and loss of throughput when a downstream stage is throttled or lost.

Main limitation: own construction, two test points, one small pump, no tritium. An analytic ideal-pump calculation exists in the German literature cited by Giegerich but was not opened.

### Candidate C: Batch cryogenic roughing stage (ITER type, own construction)

ITER roughs with a cryogenic viscous compressor: gas released by the torus cryopumps is pre-cooled at 80 K and condensed with 4.5 K supercritical helium, then regenerated to a few hundred pascal where piston pumps take over [Giegerich 2016, Sec. 2.3.3]. For a system model this is an accumulator with a regeneration schedule, the same structure as FC-3 Candidate B. The equations are my own construction.

State variables: condensed inventory I_i per species; mode (collecting or regenerating).

Accumulation while collecting (own construction):

$$
\frac{dI_i}{dt} = F_{i,\mathrm{in}}
$$

::source[own construction]{status=own}

Release during regeneration into the mechanical pumps (own construction):

$$
\frac{dI_i}{dt} = -\frac{I_i}{\tau_{\mathrm{rel}}}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| T_baffle / T_cond | pre-cooling baffle / condensing surface | 80 K / 4.5 K | [Giegerich 2016, Sec. 2.3.3] |
| p_handover | pressure at which piston pumps take over | some hundred Pa | [Giegerich 2016, Sec. 2.3.3] |
| cycle times, capacity | not found in what I read | — | — |

What it shows: a second batch inventory downstream of the cryopumps and a doubly pulsed feed to the tritium plant. Limitation: no published parameters were found; only the structure is sourced.

**Start with Candidate A**, because it is the published simulator model, all its parameters are tabulated, and its ideal-gas hold-up already reproduces the EU-DEMO inventory table.

## Unverified leads

- T. Giegerich, C. Day, M. Jäger, "Mercury ring pump proof-of-principle testing in the THESEUS facility", Fusion Engineering and Design 124 (2017) 809-813: seen as reference 56 of Meschini 2023; not opened. It should hold the primary version of the ring pump test numbers quoted from the thesis.
- T. Giegerich, C. Day, "Conceptuation of a continuously working vacuum pump train for fusion power plants", Fusion Engineering and Design 88 (2013) 2206-2209: seen as reference 55 of Meschini 2023; not opened.
- Analytic liquid ring pump performance calculation: C. Lauer, PhD thesis, University of Karlsruhe (2008), and H. Bannwarth, "Flüssigkeitsring-Vakuumpumpen, -Kompressoren und -Anlagen", Wiley-VCH (1994). Both are cited in Giegerich 2016 (references 72 and 73); neither was opened. These are where a sourced speed-versus-pressure relation for Candidate B should come from.
- L. R. Baylor et al., "Cryogenic Viscous Compressor Development and Modeling for the ITER Vacuum System", Proc. 24th IEEE/NPSS Symposium on Fusion Engineering (2011): cited in Giegerich 2016 (reference 30); not opened. It may contain a lumped model for Candidate C.
- T. Giegerich et al., "Advanced design of the Mechanical Tritium Pumping System for JET DTE2", Fusion Engineering and Design 109-111 (2016) 359, DOI 10.1016/j.fusengdes.2016.02.098: reference list only; a source for all-metal mechanical pump data.
- Mercury vapour carry-over and its effect on downstream systems were not quantified in what I read. The mass-percent figure printed next to the mercury solubility value in Giegerich 2016 (8.8e-11 mass%) does not match the 8.5 Ci/kg and "less than 1 g per ton" statements beside it; I used the latter two.
- The interstage pressures in Schwenzer 2022 Table I come from a preliminary configuration attributed there to a KALPUREX test stand; the cited source (reference 11 of that paper) appears mismatched in the reference list, so the origin of the per-pump speeds is unclear.

## References

- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Giegerich 2016] T. Giegerich, "Novel vacuum pumping concepts for fusion power plants", dissertation, Karlsruhe Institute of Technology, 2016. https://doi.org/10.5445/IR/1000056126
- [Giegerich 2014] T. Giegerich, C. Day, "The KALPUREX-process - A new vacuum pumping process for exhaust gases in fusion power plants", Fusion Engineering and Design 89 (2014) 1476. https://doi.org/10.1016/j.fusengdes.2014.03.082 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679 (context for the backing-pump interface)
