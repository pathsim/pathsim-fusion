---
id: BoP-10
title: "MoistureSeparatorReheater"
order: 100
status: notes
summary: "Steam leaving the HP turbine is cooler and, in saturated-steam plants, wet. Water droplets erode LP blades and cost efficiency."
---
## What it is

Steam leaving the HP turbine is cooler and, in saturated-steam plants, wet. Water droplets erode LP blades and cost efficiency. A moisture separator reheater (MSR) first removes the liquid mechanically, then reheats the dry steam before it enters the next turbine section.

Wet steam goes in. Dry, superheated steam comes out, plus a drain of separated water that goes to a feedwater heater. The reheater part is a heat exchanger. In fission plants it is heated by live or extraction steam. In a molten-salt fusion plant the natural heat source is hot salt: the EU-DEMO helium-cooled design reheats with hot solar salt from the storage system [Bubelis 2017].

Scope note for the ARC-class reference plant: a supercritical cycle with 540 C steam has a dry HP exhaust, so the "separator" half is normally unnecessary and the block reduces to a salt-heated reheater. The full MSR is relevant if a lower-temperature, DEMO-like saturated cycle is modelled. In both cases the reheater steam volume is the largest steam store in the turbine train and sets its slowest time constant [Kulkowski 2015].

## L0 model

No states. Ideal separation with a fixed efficiency, then a prescribed reheat temperature.

- Inputs: wet steam `m_in` (kg/s), `h_in` (J/kg), `p` (Pa); reheat outlet temperature set point `T_rh` (K).
- Outputs: dry steam `m_v`, `h_v`; drain `m_l`, `h_l`; reheat duty `Q_rh` (W).

Separator, as documented for the ThermoSysPro `SteamDryer` (`x_in` inlet quality, `eta` separator efficiency) [ThermoSysPro SteamDryer]:

$$
\dot m_{v} = \dot m_{in}\,\bigl(1 - \eta\,(1 - x_{in})\bigr), \qquad \dot m_{l} = \dot m_{in} - \dot m_{v}
$$

::source[ThermoSysPro SteamDryer, not held (library documentation, not a publication)]{status=unverified}

$$
0 = \dot m_{in} h_{in} - \dot m_{l}\, h_l^{sat}(p) - \dot m_{v}\, h_{v}
$$

::source[ThermoSysPro SteamDryer, not held (library documentation, not a publication)]{status=unverified}

Reheater (energy balance; standard relation, own arrangement):

$$
Q_{rh} = \dot m_{v}\,\bigl(h(p_{out}, T_{rh}) - h_{v}\bigr)
$$

::source[own construction]{status=own}

Parameters: `eta` = 1 by default (perfect separation) [ThermoSysPro SteamDryer]. [Kulkowski 2015] instead fixes the outlet vapour fraction at 0.9999. Pressure loss neglected in both.

Leaves out: reheater heat-transfer limits, steam storage (pressure lag), metal thermal mass, salt-side freezing limit.

## L1 model options

### L1-A: Separator plus lumped reheater pressure volume (Kulkowski)

Idea: algebraic separator followed by one steam volume with a pressure state; outlet flow follows the cone law of the downstream LP turbine. Outlet temperature is a fitted function of reheater pressure.

State: normalised reheater pressure `p_p / p_{p,n}`.

$$
\dot m_{MS,out} = \frac{x_{in}}{x_{out}}\,\dot m_{MS,in}
$$

::source[Kulkowski 2015, eq. 10]{status=verified}

$$
\tau_p \frac{d}{dt}\left(\frac{p_p}{p_{p,n}}\right) = \frac{\dot m_{p1}}{\dot m_{p,n}} - \frac{\dot m_{p2}}{\dot m_{p,n}}, \qquad
\tau_p = \frac{V_p}{\kappa_{p}\,\dot m_{p,n}\,v_{p}}
$$

::source[Kulkowski 2015, eqs. 45 and 46]{status=verified}

$$
\frac{\dot m_{p2}}{\dot m_{p,n}} = \frac{p_p}{p_{p,n}}\sqrt{\frac{T_{p,n}}{T_p}}, \qquad
\frac{T_p}{T_{p,n}} = A_{Tp} + B_{Tp}\frac{p_p}{p_{p,n}} - C_{Tp}\left(\frac{p_p}{p_{p,n}}\right)^{2}
$$

::source[Kulkowski 2015, eqs. 48 and 50]{status=verified}

[Kulkowski 2015, eqs. 10, 45, 46, 48, 50].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `x_out` | vapour fraction after separator | 0.9999 (assumed) | [Kulkowski 2015] |
| `V_p` | reheater accumulation volume | plant geometry | [Kulkowski 2015] |
| `tau_p` | reheater time constant | order of 10 s (field test, fossil unit); fleet average 6 s (TGOV1 `T3`) | [PES-TR1 2013, sec. 2.3], [Overbye 2023] |
| `A, B, C` | temperature fit coefficients | from factory data (not published in general form) | [Kulkowski 2015] |

Adds over L0: the pressure (and hence LP flow and power) lag behind the HP section.

Limitation: outlet temperature is an empirical fit, so the heating-side stream is not energy-consistent; validated for a WWER-440 machine only.

### L1-B: Separator plus effectiveness-NTU reheater with wall thermal mass (own construction)

Idea: keep the pressure state of L1-A but replace the temperature fit by a real heat exchanger: salt (or heating steam) on one side, reheat steam on the other, one lumped tube-wall temperature between them. Built from standard energy balances; labelled as this document's own assembly, with component relations from the sources noted.

States: reheater pressure `p_p` (as L1-A), wall temperature `T_w`, optionally outlet steam enthalpy.

$$
M_w c_w \frac{dT_w}{dt} = (UA)_{hot}\,(\bar T_{hot} - T_w) - (UA)_{st}\,(T_w - \bar T_{st})
$$

::source[own construction]{status=own}

$$
\dot m_{st}\,(h_{out} - h_{in}) = (UA)_{st}\,(T_w - \bar T_{st})
$$

::source[own construction]{status=own}

(Standard lumped wall balance; the same "energy accumulation in the wall" term is listed in the ThermoSysPro two-phase cavity model [ThermoSysPro TwoPhaseCavity].) Separator from the L0 equation.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `eta` | separator efficiency | 1 (default) | [ThermoSysPro SteamDryer] |
| salt freezing limit | minimum salt-side temperature | solar salt freezes near 220 C; feedwater/steam inlet must respect this | [Bubelis 2017] |
| `UA`, `M_w` | conductances, wall mass | from design duty and geometry | plant specific |

Adds over L1-A: energy-consistent coupling to the salt loop, thermal lag of the tube bundle, a hook for a freezing-margin check.

Limitation: single-node wall gives only first-order thermal response; `UA` scaling with flow must be supplied.

### L1-C: Single lag in the governor-turbine model

Idea: represent the whole MSR as the reheater time constant in the turbine transfer function (TGOV1 `T3`, or one of IEEEG1 `T5..T7`) [PES-TR1 2013]. No states beyond the one lag; no thermodynamics.

Adds over L0: correct electrical power response. Limitation: carries no steam state; assumes constant steam conditions [PES-TR1 2013, sec. 2.3].

Start with L1-B without the separator for the ARC-class supercritical cycle, because the salt-heated reheater must exchange energy consistently with the molten-salt loop; add the L0 separator only if a saturated cycle is studied.

## Unverified leads

- Manabe and Kasahara, "Moisture separator reheater for NPP turbines", Journal of Power and Energy Systems 3(2), 368, 2009 (https://www.jstage.jst.go.jp/article/jpes/3/2/3_2_368/_article/-char/en): found by search, not opened; likely source for real separator efficiencies.
- Saaymans, UCT MSc thesis 2020 on a validated steady-state MSR model (https://open.uct.ac.za/items/f9047ac2-415e-41cd-9860-a2c8c3fae20d): search result only.
- The statement that a 540 C / 250 bar cycle has a dry HP exhaust is the author's engineering judgement, not checked against the ARC heat balance (paper not openable).

## References

- [ThermoSysPro SteamDryer] B. El Hefni, D. Bouskela, ThermoSysPro 4.2 documentation, `WaterSteam.Junctions.SteamDryer` (book sect. 14.9). https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Junctions.SteamDryer.html (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [ThermoSysPro TwoPhaseCavity] ThermoSysPro 4.2 documentation, `WaterSteam.Volumes.TwoPhaseCavity`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Volumes.TwoPhaseCavity.html
- [Kulkowski 2015] K. Kulkowski, A. Kobylarz, M. Grochowski, K. Duzinkiewicz, "Dynamic model of nuclear power plant steam turbine", Archives of Control Sciences 25(1), 65-86, 2015. https://doi.org/10.1515/acsc-2015-0005
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, "Conceptual Designs of PHTS, ESS and PCS Components for DEMO BoP with Helium Cooled BB Concept", EUROfusion preprint WPBOP-CPR(17) 17230 (ISFNT-13). https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf
- [PES-TR1 2013] IEEE PES, "Dynamic Models for Turbine-Governors in Power System Studies", PES-TR1, 2013. https://site.ieee.org/fw-pes/files/2013/01/PES_TR1.pdf
- [Overbye 2023] T. Overbye, ECEN 667 Lecture 13 "Governors", Texas A&M, 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
