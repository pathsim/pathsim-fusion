---
id: BoP-12
title: "FeedwaterHeater"
aka: "closed"
order: 120
status: notes
summary: "A feedwater heater warms the water returning to the steam generator using steam bled from the turbine. This 'regeneration' raises cycle efficiency."
---
## What it is

A feedwater heater warms the water returning to the steam generator using steam bled from the turbine. This "regeneration" raises cycle efficiency. A closed heater is a shell-and-tube exchanger: feedwater flows in the tubes, extraction steam condenses on the shell side, and the two never mix.

Inputs are feedwater, extraction steam, and drains cascading from the next higher-pressure heater. Outputs are hotter feedwater and a condensate drain. The drain flows through a level-control valve to the next lower-pressure heater (the "drain cascade"), ending in the deaerator or condenser.

Inside the shell there can be three zones: desuperheating, condensing, and drain subcooling [El Hefni 2012]. Performance is quoted with two numbers. The terminal temperature difference (TTD) compares steam saturation temperature with feedwater outlet temperature. The drain cooler approach (DCA) compares drain outlet with feedwater inlet [le Grange 2018]. Shell pressure floats with the turbine extraction pressure, so heater temperatures fall at part load. In EU-DEMO studies, divertor and vacuum-vessel heat is also injected into the feedwater train [Bubelis 2017].

## L0 model

No states. Fixed TTD and DCA; extraction flow follows from the energy balance.

- Inputs: feedwater `m_fw`, `h_fw,in`; shell pressure `p_s` (from turbine extraction); incoming drain `m_d,in`, `h_d,in`.
- Outputs: `h_fw,out`, extraction flow `m_ex`, drain flow and enthalpy.

$$
T_{fw,out} = T_{sat}(p_s) - \mathrm{TTD}
$$

::source[le Grange 2018, eq. 2.1, rearranged]{status=verified}

$$
T_{drain,out} = T_{fw,in} + |\mathrm{DCA}|
$$

::source[le Grange 2018, eq. 2.2, rearranged (DCA is negative in the thesis convention)]{status=verified}

$$
\dot m_{ex}\,(h_{ex} - h_{drain,out}) + \dot m_{d,in}\,(h_{d,in} - h_{drain,out}) = \dot m_{fw}\,(h_{fw,out} - h_{fw,in})
$$

::source[own construction]{status=own}

Definitions from [le Grange 2018, eqs. 2.1-2.2]: TTD = saturation temperature of extracted steam minus exit feedwater temperature; DCA = inlet feedwater temperature minus drain outlet temperature. The energy balance is the standard steady balance (own arrangement).

Parameters: TTD typically "around 3 C or less"; it can be negative for heaters with a desuperheating zone. DCA "usually in the range of -12 C" with the sign convention above [le Grange 2018]. An increasing DCA magnitude indicates falling shell level.

Leaves out: shell inventory and level, tube-metal thermal lag, variation of TTD with load.

## L1 model options

### L1-A: Equilibrium shell volume plus tube-side effectiveness (own assembly)

Idea: shell is a saturated two-phase vessel with states pressure and liquid volume; tube side is quasi-static with a conductance that scales with feedwater flow. Drain valve under level control. Vessel equations from ThermoPower `DrumEquilibrium`; using them for a heater shell is this document's adaptation.

States: shell `p`, `V_l`; optionally tube-wall temperature `T_w`.

$$
\frac{dM}{dt} = \dot m_{ex} + \dot m_{d,in} - \dot m_{d,out}, \qquad
\frac{dE}{dt} = \dot m_{ex} h_{ex} + \dot m_{d,in} h_{d,in} - \dot m_{d,out} h_l - Q
$$

::source[own construction, built on ThermoPower Water.mo DrumEquilibrium]{status=own}

$$
M = \rho_l V_l + \rho_v V_v, \quad E = \rho_l V_l h_l + \rho_v V_v h_v - pV + M_m c_m T_s
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
Q = \dot m_{fw} c_p \left(T_s - T_{fw,in}\right)\left(1 - e^{-UA/(\dot m_{fw} c_p)}\right)
$$

::source[own construction, built on ThermoSysPro StaticCondenser]{status=own}

[ThermoPower Water.mo, `DrumEquilibrium`] for the first two lines; the third is the condensing-side effectiveness relation, the same form as the ThermoSysPro static condenser law [ThermoSysPro StaticCondenser]. Extraction flow comes from the pressure difference to the turbine extraction port through a line resistance (own choice).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `UA` | overall conductance | sized so design TTD is about 3 C | [le Grange 2018] for TTD |
| `UA` vs flow | part-load scaling | fitted against feedwater flow | approach of [le Grange 2018] |
| `M_m c_m` | shell and tube metal heat capacity | geometry | [ThermoPower Water.mo] |
| level controller | PI on `V_l` acting on drain valve | tuning plant specific | (control practice; no number sourced) |

Adds over L0: shell pressure and level dynamics, drain-cascade interactions, correct part-load TTD.

Limitation: no separate drain-cooler zone, so DCA is not predicted; equilibrium shell.

### L1-B: Three-zone heater with two-phase cavity (ThermoSysPro / El Hefni)

Idea: the validated EDF model. A non-equilibrium two-phase cavity exchanges heat with three tube-bundle segments: subcooling (drowned tubes), condensing, and desuperheating. Tube side is discretised in cells with mass and energy balances.

States: cavity `p`, `V_l`, `h_l`, `h_v`, wall temperature, plus tube-cell enthalpies.

$$
h_{cond} = 0.728\,\mathrm{COP_v}\left[\frac{g\,\rho_l(\rho_l - \rho_v)\,\lambda_l^{3}\,h_{fg}}{N_{tn}\,\mu_l\,(T_{sat} - T_w)\,D_e}\right]^{0.25} \quad\text{(horizontal)}
$$

::source[ThermoSysPro TwoPhaseCavity, not held (library documentation); El Hefni 2012 names the Nusselt correlation without printing it]{status=unverified}

$$
\dot m_{cond} = \max\bigl(C_{cond}\rho_v V_v (X_{vo} - x_v), 0\bigr), \qquad
\dot m_{evap} = \max\bigl(C_{evap}\rho_l V_l (x_l - X_{lo}), 0\bigr)
$$

::source[El Hefni 2012, p. 750]{status=verified}

Condensation coefficient from [ThermoSysPro TwoPhaseCavity] ([El Hefni 2012] names the Nusselt correlation without printing it); phase-change rates as printed in [El Hefni 2012] (p. 750). Vertical heaters use the factor 1.13 with zone length. Architecture and validation against measured feedwater temperature in [El Hefni 2012].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `C_cond`, `C_evap` | phase-change rate coefficients | 0.01, 0.09 1/s (defaults) | [ThermoSysPro TwoPhaseCavity] |
| `X_vo`, `X_lo` | quality thresholds | 0.9975, 0.0025 | [ThermoSysPro TwoPhaseCavity] |
| `COP_v` | fouling/correction factor on condensation | 1 nominal | [ThermoSysPro TwoPhaseCavity] |

Adds over L1-A: DCA and its dependence on level (the level-DCA effect documented by [le Grange 2018]), flashing of drains, desuperheating.

Limitation: many states per heater; six heaters make this the stiffest part of the plant model.

### L1-C: Transient heater component with fitted heat transfer (le Grange, Flownex)

Idea: a network-code component that represents heater performance, level control and transient inertia, with heat transfer fitted against feedwater flow from plant data [le Grange 2018]. The thesis is a worked example of calibrating a lumped heater to a real coal plant.

Adds: a calibration recipe and validation data. Limitation: equations are tied to Flownex components; coefficients are plant specific.

Start with L1-A: two states per shell capture level and pressure, it shares the equilibrium-vessel block with the condenser and deaerator, and six instances stay cheap.

## Unverified leads

- ThermoSysPro `NTUWaterHeater` and `DynamicWaterHeater` pages returned no content at the URLs tried; they exist in the library per the book.
- SAS4A/SASSYS-1 manual, chapter 7.4 "Component Models" (https://sas-doc.nse.anl.gov/5.7.1/Part02/Ch07/7.4.html) describes lumped heater, drain cooler and deaerator models; page blocked (HTTP 403), known from a search summary only.
- A three-region dynamic heater model in a West Virginia University dissertation (2019) appeared in search results; not opened.
- Six heaters and 320 C final feedwater for ARC are from the task brief, not from an opened source.

## References

- [le Grange 2018] W. le Grange, "Component development for a high fidelity transient simulation of a coal-fired power plant using Flownex SE", MSc dissertation, University of Cape Town, January 2018. https://open.uct.ac.za/bitstreams/c7658b2d-86d6-401c-b771-d0550ce12a6d/download
- [El Hefni 2012] B. El Hefni, D. Bouskela, G. Gentilini, "Dynamic modelling of a Condenser/Water Heater with the ThermoSysPro Library", Proc. 9th Int. Modelica Conference, 745-758, 2012. https://doi.org/10.3384/ecp12076745
- [ThermoSysPro TwoPhaseCavity] ThermoSysPro 4.2 documentation, `WaterSteam.Volumes.TwoPhaseCavity`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Volumes.TwoPhaseCavity.html (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [ThermoSysPro StaticCondenser] ThermoSysPro 4.2 documentation. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.HeatExchangers.StaticCondenser.html
- [ThermoPower Water.mo] F. Casella et al., ThermoPower library, model `DrumEquilibrium`. https://raw.githubusercontent.com/casella/ThermoPower/master/ThermoPower/Water.mo (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, EUROfusion preprint WPBOP-CPR(17) 17230. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf
