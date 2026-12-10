---
id: BoP-11
title: "Condenser"
order: 110
status: notes
summary: "The condenser turns the LP turbine exhaust steam back into water so it can be pumped again. It is a large shell-and-tube heat exchanger."
---
## What it is

The condenser turns the LP turbine exhaust steam back into water so it can be pumped again. It is a large shell-and-tube heat exchanger. Steam condenses on the outside of tubes; cooling water flows inside them [ThermoSysPro SimpleDynamicCondenser].

Inputs are exhaust steam, drains from heaters, and cooling water (flow and inlet temperature). Outputs are condensate collected in the "hotwell" at the bottom, warmed cooling water, and, most importantly, the condensing pressure. That pressure is the turbine back pressure and directly sets how much work the LP turbine extracts.

The condenser pressure is not chosen; it is an equilibrium. For a given heat load it rises if cooling water flow falls, if the inlet water warms, if tubes foul, or if air leaks in faster than the vacuum pumps remove it [EPRI 2000]. For a pulsed fusion plant the heat load swings between pulse and dwell, so the pressure and hotwell level swing too unless storage holds turbine load.

## L0 model

No states. The steam side sits at saturation; pressure follows from a fixed heat-transfer conductance.

- Inputs: steam and drain flows with enthalpies, cooling water `m_c` (kg/s), `T_c,in` (K).
- Outputs: condensing pressure `p_cond` (Pa), condensate flow and enthalpy (saturated liquid), `T_c,out`.

$$
W = \sum_k \dot m_k\,(h_k - h_l^{sat}), \qquad W = \dot m_c\,(h_{c,out} - h_{c,in})
$$

::source[ThermoSysPro StaticCondenser, not held (library documentation, not a publication)]{status=unverified}

$$
T^{sat} - T_{c,out} = (T^{sat} - T_{c,in})\,\exp\!\left(\frac{h_{cond} A\,(T_{c,in} - T_{c,out})}{W}\right)
$$

::source[ThermoSysPro StaticCondenser, not held (library documentation, not a publication)]{status=unverified}

$$
p_{cond} = p_{sat}(T^{sat})
$$

::source[ThermoSysPro StaticCondenser, not held (library documentation, not a publication)]{status=unverified}

[ThermoSysPro StaticCondenser]. The exponential relation is the constant-temperature-condensing form of the log-mean temperature difference; equivalently `U_eff = Q / (A LMTD)` with `LMTD = (T_out - T_in)/ln((T_v - T_in)/(T_v - T_out))` [EPRI 2000, eq. 2-1].

Parameters: `U A` from design. HEI method: `U_HEI = U1 x FW x FM x FC` with corrections for inlet water temperature, tube material and cleanliness; design cleanliness factor `FC` usually about 85 %, up to 95 % [EPRI 2000, sec. 2.1.2.1]. Example design point: 2.5 inHgA (8.5 kPa) with 32 C cooling water for a 500 MW unit [EPRI 2000].

Leaves out: hotwell inventory, pressure dynamics, air, subcooling.

## L1 model options

### L1-A: Equilibrium saturated volume with hotwell (two states)

Idea: treat shell steam and hotwell water as one vessel in thermodynamic equilibrium. Two states, pressure and liquid volume, follow from total mass and energy balances. Heat removal uses the L0 conductance law. The vessel equations are those of the ThermoPower `DrumEquilibrium` model; applying them to a condenser (heat flow negative, steam entering instead of leaving) is this document's adaptation.

States: `p`, `V_l` (hotwell level = `V_l / A_hw`).

$$
M = \rho_l V_l + \rho_v V_v, \qquad V_l + V_v = V
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
E = \rho_l V_l h_l + \rho_v V_v h_v - p V + M_m c_m T_s
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
\frac{dM}{dt} = \sum \dot m_{in} - \dot m_{cond,out}, \qquad
\frac{dE}{dt} = \sum \dot m_{in} h_{in} - \dot m_{cond,out}\, h_l - W
$$

::source[own construction, built on ThermoPower Water.mo DrumEquilibrium]{status=own}

[ThermoPower Water.mo, `DrumEquilibrium`, adapted]. All saturation properties are functions of `p`.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `V` | shell volume | geometry | plant specific |
| `M_m c_m` | metal heat capacity in equilibrium with fluid | geometry | [ThermoPower Water.mo] |
| `FC` | cleanliness factor on `U` | about 0.85 design | [EPRI 2000] |

Adds over L0: pressure and level dynamics during load swings; a level signal for the extraction pump controller.

Limitation: no subcooling, no air; equilibrium assumption gives slightly too fast pressure response.

### L1-B: Two-phase non-equilibrium cavity (ThermoSysPro SimpleDynamicCondenser)

Idea: separate mass and energy balances for the liquid and the vapour zone at a common pressure, linked by condensation and evaporation flows. The liquid may be subcooled.

States: `p`, `V_l`, `h_l`, `h_v`.

$$
\rho_l \frac{dV_l}{dt} + V_l\left[\left(\frac{\partial \rho_l}{\partial P}\right)_h \frac{dP}{dt} + \left(\frac{\partial \rho_l}{\partial h_l}\right)_P \frac{dh_l}{dt}\right] = \dot m_{cond} - \dot m_{evap} - \dot m_{l,o}
$$

::source[ThermoSysPro SimpleDynamicCondenser, not held (library documentation); El Hefni 2012 p. 749 prints the unexpanded balance d(ρ_l V_l)/dt]{status=unverified}

$$
W_{vl} = K_{vl} A_{vl}\,(T_v - T_l)
$$

::source[El Hefni 2012, p. 750]{status=verified}

$$
W_{out} = \dot m_{v,i}\,(h_{v,i} - h_l)
$$

::source[ThermoSysPro SimpleDynamicCondenser, not held (library documentation)]{status=unverified}

$$
\dot m_{cond} = \max\bigl(C_{cond}\,\rho_v V_v\,(X_{vo} - x_v),\,0\bigr)
$$

::source[El Hefni 2012, p. 750]{status=verified}

[ThermoSysPro SimpleDynamicCondenser] for the balances; the condensation-rate closure and the phase-to-phase heat flow W_vl are printed in [El Hefni 2012] (p. 750), which writes the liquid mass balance as d(ρ_l V_l)/dt without expanding it. The simple model assumes 100 % of incoming steam is condensed and neglects energy storage in the tubes.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `C_cond` | condensation rate coefficient | 0.01 1/s (default) | [ThermoSysPro TwoPhaseCavity] |
| `C_evap` | evaporation rate coefficient | 0.09 1/s (default) | [ThermoSysPro TwoPhaseCavity] |
| `X_vo`, `X_lo` | quality thresholds | 0.9975, 0.0025 (defaults) | [ThermoSysPro TwoPhaseCavity] |
| `h_cond` | film condensation coefficient | Nusselt form, factor 0.728 (horizontal tubes) or 1.13 (vertical) | [ThermoSysPro TwoPhaseCavity] |

Adds over L1-A: hotwell subcooling, flashing on fast pressure drops, a path to the validated multi-zone heater model of [El Hefni 2012].

Limitation: four stiff states and tuning coefficients (`C_cond`, `C_evap`) without direct physical measurement.

### L1-C: Air in-leakage extension (own construction on L1-A)

Idea: add one state, the mass of non-condensable air in the shell. Air enters at a leak rate and leaves through the vacuum pump. Total pressure is steam saturation pressure plus air partial pressure (Dalton), and air degrades `U`. The balance below is this document's own construction; the sources give the mechanism and magnitudes only.

State: `m_air`.

$$
\frac{dm_{air}}{dt} = \dot m_{leak} - \dot m_{vac}(p), \qquad
p = p_{sat}(T_s) + \frac{m_{air} R_{air} T_s}{V_v}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `m_leak` design | design air leakage for venting equipment | 30 SCFM for a 500 MW unit, two shells (HEI Table 9B) | [EPRI 2000] |
| tight system | measured leakage, example | 2.5 to 5 SCFM per probe location | [EPRI 2000] |

Adds: back-pressure rise when leak exceeds exhauster capacity, which [EPRI 2000] identifies as the mechanism; distinguishes air from fouling.

Limitation: the effect of air on `U` needs an empirical factor not quantified in the sources opened.

Start with L1-A: two states give the pressure and hotwell-level behaviour the rest of the loop needs, and it reuses the same equilibrium-vessel block as the deaerator and heater shells.

## Unverified leads

- HEI Standards for Steam Surface Condensers (the `U1`, `FW`, `FM` tables): cited by [EPRI 2000]; not opened.
- ThermoSysPro `Fluid.HeatExchangers.DynamicCondenser` (book sect. 9.5.4) is a fuller dynamic model; page opened but equations not read.
- Typical condensing pressure for the ARC cycle: not available (paper not openable).

## References

- [ThermoSysPro StaticCondenser] B. El Hefni, D. Bouskela, ThermoSysPro 4.2 documentation, `WaterSteam.HeatExchangers.StaticCondenser` (book sect. 9.7.1). https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.HeatExchangers.StaticCondenser.html (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [ThermoSysPro SimpleDynamicCondenser] same documentation, `WaterSteam.HeatExchangers.SimpleDynamicCondenser` (book sect. 9.5.3). https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.HeatExchangers.SimpleDynamicCondenser.html (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [ThermoSysPro TwoPhaseCavity] same documentation, `WaterSteam.Volumes.TwoPhaseCavity`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Volumes.TwoPhaseCavity.html
- [El Hefni 2012] B. El Hefni, D. Bouskela, G. Gentilini, "Dynamic modelling of a Condenser/Water Heater with the ThermoSysPro Library", Proc. 9th Int. Modelica Conference, 745-758, 2012. https://doi.org/10.3384/ecp12076745
- [ThermoPower Water.mo] F. Casella et al., ThermoPower library, model `DrumEquilibrium`. https://raw.githubusercontent.com/casella/ThermoPower/master/ThermoPower/Water.mo (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [EPRI 2000] "Condenser In-Leakage Guideline", EPRI, Palo Alto, CA, TR-112819, January 2000 (public). https://restservice.epri.com/publicdownload/TR-112819/0/Product
