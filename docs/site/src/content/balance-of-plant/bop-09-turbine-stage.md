---
id: BoP-9
title: "TurbineStage"
aka: "HP / IP / LP"
order: 90
status: notes
summary: "A turbine stage group turns the enthalpy of steam into shaft power. Steam expands from a high pressure to a lower one and pushes the blades."
---
## What it is

A turbine stage group turns the enthalpy of steam into shaft power. Steam expands from a high pressure to a lower one and pushes the blades. A large machine is split into high, intermediate and low pressure sections (HP, IP, LP) on one shaft.

The block takes steam in (mass flow, specific enthalpy, pressure) and a downstream pressure. It returns the outlet steam state, any extraction flows to the feedwater heaters, and mechanical power to the shaft. The key fact for a system model is that a turbine does not set its own flow freely. Flow and inlet pressure are tied together by the "Stodola ellipse" (also called the cone law).

Two questions define the model. How much steam passes for given pressures (the flow law)? How much of the ideal enthalpy drop becomes work (the isentropic efficiency)? Dynamics come from steam stored in the casings, pipes and reheater between sections. A fusion plant differs only in its duty: pulse and dwell operation forces frequent, deep load changes (down to about 10 % steam load in some EU-DEMO variants [Barucca 2022]).

## L0 model

No states. Fixed isentropic efficiency, flow imposed from upstream.

- Inputs: mass flow `m` (kg/s), inlet enthalpy `h_in` (J/kg), inlet pressure `p_in` (Pa), outlet pressure `p_out` (Pa).
- Outputs: outlet enthalpy `h_out` (J/kg), shaft power `P_m` (W).

$$
h_{is} = h(p_{out},\, s(p_{in}, h_{in}))
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
h_{out} = h_{in} - \eta_{is}\,(h_{in} - h_{is})
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
P_m = \eta_{mech}\, \dot m \,(h_{in} - h_{out})
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

These three relations are exactly the ones coded in ThermoPower `SteamTurbineUnit` (`hin - hout = eta_iso*(hin - hiso)`, `Pm = eta_mech*w*(hin - hout)`) [ThermoPower Water.mo].

Parameters: `eta_is` default 0.92 in ThermoPower `SteamTurbineStodola`; `eta_mech` default 0.98 in ThermoPower `SteamTurbineUnit` [ThermoPower Water.mo]. ThermoSysPro uses a more conservative default nominal isentropic efficiency of 0.8 [ThermoSysPro StodolaTurbine]. These are library defaults, not plant data.

Leaves out: the flow-pressure coupling, part-load efficiency loss, moisture loss and all storage dynamics.

## L1 model options

### L1-A: Stodola ellipse with efficiency map (quasi-static stage group)

Idea: each stage group (between two extraction points) is an algebraic flow element obeying the Stodola law, with an efficiency that depends on load. Pressures between groups then follow from the network, so "sliding pressure" behaviour appears by itself.

States: none in the block (dynamics come from neighbouring volumes, see L1-B).

Flow law as coded in ThermoPower (partial arc opening `theta`, pressure ratio `PR = p_in/p_out`) [ThermoPower Water.mo]:

$$
\dot m = K_t\,\theta\,\sqrt{p_{in}\,\rho_{in}}\;\sqrt{1 - \left(\frac{p_{out}}{p_{in}}\right)^{2}}
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

Equivalent temperature form as coded in ThermoSysPro (`x_i` is inlet steam quality, used for wet inlet) [ThermoSysPro StodolaTurbine]:

$$
\dot m = C_s\,\sqrt{\frac{p_{in}^{2} - p_{out}^{2}}{x_i\,T_{in}}}
$$

::source[ThermoSysPro StodolaTurbine, not held (library documentation, not a publication)]{status=unverified}

Ratio form referenced to a design point (subscript n), as used per stage by [Kulkowski 2015, eq. 4] and stated as Flügel's simplified form in [Wikipedia Stodola]:

$$
\frac{\dot m}{\dot m_n} = \sqrt{\frac{T_{in,n}}{T_{in}}}\;\sqrt{\frac{p_{in}^{2} - p_{out}^{2}}{p_{in,n}^{2} - p_{out,n}^{2}}}
$$

::source[Kulkowski 2015, eq. 4]{status=verified}

For a condensing section with very low back pressure this reduces to flow proportional to inlet pressure [Wikipedia Stodola]; ThermoPower `SteamTurbineUnit` uses exactly that: `w = Kv*inlet.p` with `Kv = partialArc*wnom/pnom` [ThermoPower Water.mo].

Efficiency versus load, ThermoSysPro quadratic characteristic in relative flow `q = m/m_max`, limited below by `eta_is_min` [ThermoSysPro StodolaTurbine]:

$$
\eta_{is} = a\,q^{2} + b\,q + c
$$

::source[ThermoSysPro StodolaTurbine, not held (library documentation, not a publication)]{status=unverified}

Wet-steam outlet enthalpy and power as given by ThermoSysPro (`x_m` mean steam quality, last term is leaving kinetic energy) [ThermoSysPro StodolaTurbine]:

$$
h_{out} = h_{in} + \eta_{is}\,x_m\,(h_{is} - h_{in}) + \frac{(1-\eta_{nz})\,v_{out}^{2}}{2}
$$

::source[ThermoSysPro StodolaTurbine, not held (library documentation, not a publication)]{status=unverified}

$$
W = \eta_{sta}\,\dot m\,(h_{in} - h_{out})\left(1 - \frac{W_{fric}}{100}\right)
$$

::source[ThermoSysPro StodolaTurbine, not held (library documentation, not a publication)]{status=unverified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `K_t` | Stodola coefficient (an effective flow area, m2) | fitted at design point: `K_t = m_n / (sqrt(p_n rho_n) sqrt(1-(1/PR_n)^2))` | [ThermoPower Water.mo]; "effective flow area" reading from TRANSFORM docs (search snippet) |
| `eta_is,nom` | nominal isentropic efficiency | 0.92 (ThermoPower default); 0.8 (ThermoSysPro default) | [ThermoPower Water.mo], [ThermoSysPro StodolaTurbine] |
| `eta_is,min` | floor on efficiency | 0.35 (default) | [ThermoSysPro StodolaTurbine] |
| `a, b, c` | efficiency curve coefficients | -1.3889, 2.6944, -0.5056 (defaults) | [ThermoSysPro StodolaTurbine] |
| moisture loss | efficiency loss per 1 % average stage moisture | 0.8 to 1.2 % | [Neerputh thesis], citing its ref. [12] |

Note (own check): with the default a, b, c the curve gives 0.80 at q = 1 and peaks near q = 0.97, so it is a generic shape, not a fitted machine.

Adds over L0: flow-pressure coupling, sliding pressure at part load, extraction pressures that move with load, part-load and wetness efficiency loss.

Limitation: the ellipse assumes unchoked multistage flow; a choked or controlled first stage needs separate treatment [Wikipedia Stodola]. [Neerputh thesis] reports that a general empirical law using inlet conditions and the volume form of Stodola were the most accurate forms on four turbine trains. Efficiency curve must be fitted to a heat balance.

### L1-B: Stage groups plus inter-stage steam volumes (pressure states)

Idea: put a lumped steam volume (inlet "dead space", crossover pipe, reheater) between Stodola elements. Each volume has one pressure state. This is the physical origin of the time constants in the IEEE turbine models.

States: one normalised pressure per volume.

$$
\tau_i \frac{d}{dt}\left(\frac{p_i}{p_{i,n}}\right) = \frac{\dot m_{in}}{\dot m_{in,n}} - \frac{\dot m_{out}}{\dot m_{out,n}}
$$

::source[Kulkowski 2015, eq. 20]{status=verified}

$$
\tau_i = \frac{V_i}{\kappa_i\, \dot m_{n}\, v_i}
$$

::source[Kulkowski 2015, eq. 21]{status=verified}

[Kulkowski 2015, eqs. 20-21 and 45-46]. `V` is the accumulation volume, `v` the specific volume, `kappa` the adiabatic exponent. The same paper reports that the time constant stays constant from 43 to 100 % of turbine power. Downstream of each volume the flow follows the cone law of L1-A [Kulkowski 2015, eq. 22].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `V_i` | steam volume of chest, crossover or reheater | from geometry (plant specific) | [Kulkowski 2015] |
| `tau` reheater | resulting time constant | "of the order of 10 seconds" in a field test of a large unit | [PES-TR1 2013, sec. 2.3] |
| `tau` reheater | fleet statistic: TGOV1 `T3` | average 6 s in 2022 EI/WECC data | [Overbye 2023] |

Adds over L1-A: correct lag of IP/LP power behind HP power after a valve move; extraction pressure transients.

Limitation: needs volumes; [Kulkowski 2015] is validated on a WWER-440 saturated-steam machine, not a supercritical reheat unit.

### L1-C: IEEE-style transfer-function turbine (power fractions and lags)

Idea: skip thermodynamics. Valve position gives steam flow; shaft power is a weighted sum of first-order lags, one per steam volume. This is the turbine half of IEEEG1 (see BoP-16).

States: one per lag (ThermoPower uses two: `P_HP`, `P_LP`).

$$
T_{HP}\,\frac{dP_{HP}}{dt} = f_{HP}\,P_m - P_{HP}, \qquad
T_{LP}\,\frac{dP_{LP}}{dt} = (1-f_{HP})\,P_m - P_{LP}
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

[ThermoPower Water.mo, `SteamTurbineUnit`]. In TGOV1 the same idea is one lead-lag `(1+sT2)/(1+sT3)`, where `T2/T3` is the HP power fraction and `T3` the reheater time constant [PES-TR1 2013, sec. 2.2]. IEEEG1 allows four steam stages with fractions K1..K8 and time constants T4..T7 [PES-TR1 2013, App. A].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `f_HP` (= T2/T3) | fraction of power from HP section | average 0.34 in 2022 EI/WECC TGOV1 data | [Overbye 2023] |
| `T_LP` (= T3) | reheater time constant | average 6 s; about 10 s in one field test | [Overbye 2023], [PES-TR1 2013] |

Adds over L0: correct power response shape for grid studies at almost no cost.

Limitation: assumes constant steam pressure and temperature and an unlimited steam source; [PES-TR1 2013, sec. 2.3] shows this fails when throttle pressure moves. It carries no enthalpy, so it cannot feed heaters or a condenser.

### L1-D: Spencer-Cotton-Cannon efficiency corrections (add-on to A)

Idea: replace the generic efficiency curve by the classic GE method: a base expansion-line efficiency corrected for volumetric flow, pressure ratio, initial conditions and governing stage, plus leaving loss, leakage, mechanical and generator losses [Neerputh thesis, citing Spencer, Cotton and Cannon 1963]. The correlations themselves were not opened in this session, so no coefficients are given here.

Start with L1-A plus L1-B volumes only at the reheater and HP inlet: it keeps enthalpy streams consistent, reproduces sliding pressure, and yields the IEEE time constants from geometry instead of assuming them.

## Unverified leads

- IEEE Committee Report 1973 (https://doi.org/10.1109/TPAS.1973.293570, Crossref record confirmed) is said to tabulate typical values; recalled but not confirmed here: steam chest 0.1-0.4 s, reheater 4-11 s, crossover 0.3-0.5 s, HP/IP/LP fractions about 0.3/0.4/0.3.
- Spencer, Cotton, Cannon, "A Method for Predicting the Performance of Steam Turbine-Generators 16,500 kW and Larger", J. Eng. Power 85(4), 249-298, 1963: cited by [Neerputh thesis]; DOI not confirmed.
- Baumann rule (about 1 % efficiency loss per 1 % wetness): consistent with the 0.8-1.2 % range above; TRANSFORM library documents `eta_is = eta_is_nom*(1 - a_Baumann*(1 - x))` (seen through a page summary only).
- ARC reference cycle numbers (540 C / 250 bar, 344 kg/s) are confirmed in [Colliva 2024, Table 2] (steam generator outlet 540 C and 250 bar, mass flow 344 kg/s; full text read).

## References

- [ThermoPower Water.mo] F. Casella et al., ThermoPower Modelica library, `ThermoPower/Water.mo` (models `SteamTurbineStodola`, `SteamTurbineUnit`). Source read at https://raw.githubusercontent.com/casella/ThermoPower/master/ThermoPower/Water.mo (repository https://github.com/casella/ThermoPower). (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [ThermoSysPro StodolaTurbine] B. El Hefni, D. Bouskela, ThermoSysPro 4.2 documentation, `WaterSteam.Machines.StodolaTurbine`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Machines.StodolaTurbine.html (documents sect. 10.2 of the ThermoSysPro book, Springer 2019, https://doi.org/10.1007/978-3-030-05105-1). (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [Kulkowski 2015] K. Kulkowski, A. Kobylarz, M. Grochowski, K. Duzinkiewicz, "Dynamic model of nuclear power plant steam turbine", Archives of Control Sciences 25(1), 65-86, 2015. https://doi.org/10.1515/acsc-2015-0005 (PDF read at https://journals.pan.pl/Content/84355/PDF/5.pdf).
- [Wikipedia Stodola] "Stodola's cone law", https://en.wikipedia.org/wiki/Stodola%27s_cone_law (opened; square roots restored from context because the page extraction dropped them).
- [Cooke 1985] D. H. Cooke, "On Prediction of Off-Design Multistage Turbine Pressures by Stodola's Ellipse", J. Eng. Gas Turbines Power 107(3), 596-606, 1985. https://doi.org/10.1115/1.3239778 (Crossref record confirmed; full text not opened, not used for any number).
- [Neerputh thesis] R. L. Neerputh, "Development of appropriate steam turbine models in Flownex", MSc dissertation, University of Cape Town (year not captured). https://open.uct.ac.za/bitstreams/599c0ebb-bf17-47ae-8a9a-3fa540a35949/download
- [PES-TR1 2013] IEEE PES Task Force on Turbine-Governor Modeling, "Dynamic Models for Turbine-Governors in Power System Studies", Technical Report PES-TR1, Jan. 2013. https://site.ieee.org/fw-pes/files/2013/01/PES_TR1.pdf
- [Overbye 2023] T. Overbye, ECEN 667 Power System Stability, Lecture 13 "Governors", Texas A&M University, Fall 2023. https://overbye.engr.tamu.edu/wp-content/uploads/sites/146/2023/10/ECEN667_Fall2023_Lect13.pdf
- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179, 113096, 2022. https://doi.org/10.1016/j.fusengdes.2022.113096 (open-access copy read at https://publikationen.bibliothek.kit.edu/1000144540/148603793).
- [Colliva 2024] F. Colliva, C. Ciurluini, A. Iaboni, G.V. Centomani, A. Trotta, F. Giannetti. Analysis of Power Conversion System Options for ARC-like Tokamak Fusion Reactor Balance of Plant. Sustainability 16, 7480 (2024). https://doi.org/10.3390/su16177480
