---
id: BoP-7
title: "Tank / Accumulator"
aka: "surge, expansion, drain tank, pressuriser"
order: 70
status: notes
summary: "A tank holds a variable amount of liquid under a gas blanket. In a salt loop it absorbs the volume change when the salt heats and expands."
---
## What it is

A tank holds a variable amount of liquid under a gas blanket. In a salt loop it absorbs the volume change when the salt heats and expands. It also sets the loop pressure, because the gas above the liquid acts as a spring.

Liquid flows in and out at the bottom. Cover gas may be added or vented at the top. The block reports level, pressure and liquid temperature. Storage and drain tanks do the same job on a larger scale and also lose heat slowly to the surroundings.

Options differ in how the gas is handled. An ideal expansion tank just holds pressure constant. A gas-cushion accumulator lets pressure rise as gas is compressed. A controlled pressuriser adds and vents gas through valves. For ARC, a nitrogen-blanketed FLiBe pressuriser has been proposed [Colliva 2025].

## L0 model

Ideal expansion tank: prescribed pressure, liquid mass balance, perfect mixing. States: liquid mass M [kg], enthalpy h [J/kg].

Inputs: inlet and outlet streams. Outputs: pressure p [Pa], level, outlet enthalpy.

$$
\frac{dM}{dt} = \dot{m}_{in} - \dot{m}_{out}, \qquad M\frac{dh}{dt} = \dot{m}_{in}(h_{in} - h), \qquad p = p_{set}
$$

::source[own construction]{status=own}

Plain balances. ThermoPower provides this component as `ExpansionTankIdeal` ("Ideal expansion tank with prescribed pressure") [ThermoPower source]; its equations were not read, so the form above is mine.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| primary FLiBe inventory | blanket, exchanger shells, pipes | 280 m3 | [Colliva 2025] Sec. 3.2.1 |
| expansion volume, pulse to dwell | - | 3.5 m3 | [Colliva 2025] |
| total pressuriser volume | 4 x expansion volume | about 14 m3, height = 4 x diameter | [Colliva 2025] |
| fill fraction | start-up / dwell / pulse | 1/4, about 1/2, 3/4 | [Colliva 2025] |
| leg temperatures | start-up; dwell; pulse (hot/cold) | 760/760 K; 850/760 K; 908/800 K | [Colliva 2025] Table 3.16 |
| cover gas | - | nitrogen | [Colliva 2025] |
| p_set | FLiBe outlet pressure | 10 bar | [Colliva 2025] Table 3.18 |

Own check: with density 2413 - 0.488 T kg/m3 [Sohal 2013, Eq. 2.13] the expansion coefficient is about 2.4e-4 per K; 280 m3 times a 49 K change in mean loop temperature gives about 3.3 m3, consistent with the 3.5 m3 quoted.

Leaves out: pressure change with level, gas temperature, heat loss.

## L1 model options

### L1-A: Gas-cushion accumulator (liquid plus ideal-gas volume)

Idea: liquid level and gas mass are both states; the gas is ideal and exchanges heat with the liquid surface. Pressure follows from gas mass, temperature and remaining volume. This is the ThermoPower `Accumulator` model, quoted below with its own variable names.

States: z_l (level), h_l (liquid enthalpy), M_g (gas mass), T_g (gas temperature); p_g follows algebraically.

$$
\rho A \frac{dz_l}{dt} = w_{l,in} + w_{l,out}, \qquad V_l = V_{l0} + A z_l, \qquad V_g = V - V_l
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
p_g = \rho_g R^{*} T_g, \qquad M_g = V_g\,\rho_g, \qquad \frac{dM_g}{dt} = w_{g,in} + w_{g,out}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\rho_g V_g c_{p,g} \frac{dT_g}{dt} = w_{g,in}\,c_{p,g}(T_{g,in} - T_g) + V_g\frac{dp_g}{dt} + Q_p, \qquad Q_p = \gamma_{ex} A\,(T_l - T_g)
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
p_f = p_g + \rho g\,(z_l + z_{l0}), \qquad w_{g,out} = -\,\theta\,K\,p_g\sqrt{T_g}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

All from the `Accumulator` equation section [ThermoPower source]; flows are positive into the component, θ is the vent-valve opening. The liquid energy balance in that model has the form ρ V_l dh_l/dt - V_l dp_g/dt - p_g dV_l/dt = (inflow enthalpy terms); its right-hand side was truncated in my extract.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V | total volume | about 14 m3 | [Colliva 2025] |
| A | cross-section | from H = 4D: D about 1.65 m, A about 2.1 m2 | my calculation from [Colliva 2025] |
| gamma_ex | liquid-gas heat transfer coefficient | user parameter | [ThermoPower source] |
| gas | "ideal bi-atomic" in the library; N2 for ARC | - | [ThermoPower source]; [Colliva 2025] |

Adds over L0: pressure rises when salt expands into the tank; gas inventory control by feed and vent valves, as in the ARC concept ("two control valves ... injecting or releasing the inert gas") [Colliva 2025].
Limitation: uniform gas temperature; no salt vapour, no gas dissolution in the salt.

### L1-B: Well-mixed storage / drain tank with heat loss

Idea: large tank, perfectly mixed, cover gas at near-constant pressure, heat loss through insulation to ambient. This is the tank treatment in a validated solar salt storage model: "Tanks are ideally mixed", one insulation layer, and a convective coefficient on the outer surface [Lappalainen 2019]. Equations are my writing of those assumptions.

States: M, T.

$$
\frac{dM}{dt} = \dot{m}_{in} - \dot{m}_{out}, \qquad M c_p \frac{dT}{dt} = \dot{m}_{in} c_p (T_{in} - T) - \frac{T - T_{amb}}{R_{ins} + 1/(h_{o}A_o)} + Q_{heater}
$$

::source[own construction, built on Lappalainen 2019]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| h_o | outer convective coefficient | 20 W/m2/K | [Lappalainen 2019] |
| radiation loss | - | neglected | [Lappalainen 2019] |
| insulation | mineral wool, single layer; electric heaters fitted | - | [Lappalainen 2019] |
| cover gas | nitrogen in the facility (air used in the model) | - | [Lappalainen 2019] |
| M | ARC bulk blanket tank, if modelled as a tank | 241 m3 | [Kuang 2018] Table 7 |

Adds over L0: slow cool-down during outages; heater duty; basis for an energy-storage tank pair.
Limitation: ignores stratification and local losses, which [Lappalainen 2019] notes can be significant.

### L1-C: Pump-bowl / surge volume with overflow to drain tank

Idea: in MSR practice the free surface sits in the pump bowl, with a gas space, a small bypass spray flow, and an overflow line to a drain tank [Robb 2016; Greenwood 2020]. Model as L1-A plus a weir-type overflow. Own construction; the sources describe the arrangement only.

States: as L1-A, plus drain-tank mass.

$$
\dot{m}_{ovf} = \begin{cases} C_{ovf}\,(z_l - z_{ovf})^{3/2}, & z_l > z_{ovf} \\ 0, & \text{otherwise} \end{cases}
$$

::source[standard relation, no source read]{status=unverified}

Weir exponent 3/2 is the standard form, source not opened.

Adds over L1-A: level-limited behaviour and drain/fill sequences.
Limitation: coefficients unknown for any fusion design.

Fusion-specific points: the cover gas is where volatile tritium species collect, so the gas-space model is also a tritium sink or off-gas source; every dwell produces a level swing (3.5 m3 for ARC), so the pressure-control valves cycle continuously; freeze protection needs the heat-loss term.

Start with L1-A: its equations are fully documented in open source and it matches the ARC gas-pressuriser concept.

## Unverified leads

- Steam-water pressuriser models (heaters, spray, two-region non-equilibrium) from PWR practice: relevant to water-cooled DEMO loops, which [Barucca 2022] says have pressurisers comparable to or smaller than PWR ones; no model source opened.
- Bonilla et al. (2018) and Li et al. (2017) lumped two-tank storage models: search snippets only.
- Gas solubility in FLiBe and salt vapour pressure: not researched.

## References

- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo` (`Accumulator`, `ExpansionTankIdeal`). https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Lappalainen 2019] J. Lappalainen, E. Hakkarainen, T. Sihvonen, M. M. Rodríguez-García, V. Alopaeus, "Modelling a molten salt thermal energy system - A validation study", Applied Energy (2019). https://doi.org/10.1016/j.apenergy.2018.10.009 (open copy: https://acris.aalto.fi/ws/portalfiles/portal/32305295/CHEM_Lappalainen_et_al_Modelling_a_molten_salt_Applied_energy_2019.pdf)
- [Sohal 2013] M. S. Sohal et al., INL/EXT-10-18297 Rev. 1, 2013. https://doi.org/10.2172/1086824
- [Robb 2016] K. R. Robb et al., ORNL/TM-2016/199. https://info.ornl.gov/sites/publications/files/Pub62809.pdf
- [Greenwood 2020] M. S. Greenwood et al., Nuclear Technology 206(3) (2020). https://www.osti.gov/servlets/purl/1543221
- [Kuang 2018] A. Q. Kuang et al., Fusion Eng. Des. 137 (2018) 221-242. https://arxiv.org/pdf/1809.10555
- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179 (2022) 113096. https://doi.org/10.1016/j.fusengdes.2022.113096 (PDF opened via https://publikationen.bibliothek.kit.edu/1000144540/148603793).
