---
id: BoP-8
title: "Valve"
aka: "control, bypass, isolation, trip"
order: 80
status: notes
summary: "A valve is an adjustable restriction. Closing it raises the pressure drop for a given flow, or lowers the flow for a given pressure drop."
---
## What it is

A valve is an adjustable restriction. Closing it raises the pressure drop for a given flow, or lowers the flow for a given pressure drop. Valves control feedwater flow, turbine steam flow, turbine bypass to the condenser, and cover-gas pressure.

A stream and an opening signal go in. The same stream comes out at lower pressure and, to a good approximation, the same enthalpy. The size of a valve is given by a flow coefficient: Kv (metric), Cv (US) or Av (SI area).

How flow varies with stem position is the "characteristic": linear, quadratic or equal-percentage. For gas and steam, flow stops increasing once the pressure ratio is large enough (choked flow). For liquids near saturation, flashing causes a similar limit. An actuator moves the stem with a finite speed.

## L0 model

Static liquid valve, linear characteristic, isenthalpic. No states.

Inputs: opening θ in [0, 1]; inlet stream (h_in, p_in); outlet pressure p_out. Outputs: m_dot [kg/s], outlet stream.

$$
\dot{m} = \theta\,A_v\,\sqrt{\rho}\,\sqrt{\Delta p}, \qquad h_{out} = h_{in}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
A_v = 27.7\times10^{-6}\,K_v = 24.0\times10^{-6}\,C_v
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

Flow equation and conversion constants (Av in m2, Kv in m3/h, Cv in US gal/min) from `ValveIncompressible` and `PartialValve` in [MSL source], which follow IEC 534 / ISA S.75.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| A_v | flow coefficient | sized from nominal m_dot, Δp, ρ | [MSL source] |
| valid for gases if | Δp < 0.2 x inlet absolute pressure | - | [MSL source] documentation |
| leakage opening | numerical floor on θ | 1e-3 | [MSL source] |

Leaves out: characteristic shape, choking, actuator dynamics.

## L1 model options

### L1-A: Liquid valve with characteristic, flashing limit and actuator lag

Idea: add an inherent characteristic, a choked-flow limit for liquids close to saturation, and a filtered opening.

State: actuator position (two states for the second-order filter).

$$
\dot{m} = \phi(\theta)\,A_v\,\sqrt{\rho}\,\sqrt{\Delta p_{eff}}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
\phi_{lin} = \theta, \qquad \phi_{quad} = \theta^2, \qquad \phi_{eq\%} = R^{\,\theta - 1}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
F_F = 0.96 - 0.28\sqrt{p_{sat}/p_{crit}}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
\Delta p_{eff} = \begin{cases} F_L^2\,(p_{in} - F_F\,p_{sat}), & p_{out} < (1 - F_L^2)\,p_{in} + F_F F_L^2\,p_{sat} \\ p_{in} - p_{out}, & \text{otherwise} \end{cases}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

All from `ValveVaporizing` and `ValveCharacteristics` in [MSL source]. Below a small opening the library closes the equal-percentage curve linearly. The opening filter there is a 2nd-order critical-damping filter whose rise time is the time to reach 99.6 % of a step. A critically damped second-order lag has the form below (standard form, source not opened; the mapping from rise time to τ_a is not given here):

$$
\tau_a^2\,\ddot{\theta} + 2\tau_a\,\dot{\theta} + \theta = \theta_{cmd}
$$

::source[standard relation, no source read]{status=unverified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| R | rangeability (max/min useful coefficient) | 20 default | [MSL source] |
| F_L | liquid pressure recovery factor | 0.9 default | [MSL source] |
| rise time | actuator | 1 s default | [MSL source] |
| built-in check valve | optional, stops reverse flow | - | [MSL source] |

Adds over L0: realistic control gain over the stroke; feedwater-valve flashing limit; finite stroke time.
Limitation: quasi-static flow; F_L and R are vendor data.

### L1-B: Compressible (steam / gas) valve with choked flow

Idea: for steam and gas, use the expansion factor Y and limit the pressure-drop ratio at its critical value. Needed for turbine control valves, turbine bypass and cover-gas valves.

State: actuator position as L1-A.

$$
x = \frac{p_{in} - p_{out}}{p_{in}}, \qquad x_s = \min(x,\;F_{xt}), \qquad Y = 1 - \frac{|x_s|}{3\,F_{xt}}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
\dot{m} = \phi(\theta)\,A_v\,Y\,\sqrt{\rho_{in}}\,\sqrt{p_{in}\,x_s}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

From `ValveCompressible` in [MSL source]; F_xt = F_k x_t, the critical pressure-drop ratio. When x exceeds F_xt the flow no longer depends on outlet pressure (choked) and Y = 2/3.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| F_xt | critical ratio at full opening | 0.5 default | [MSL source] |
| turbulence threshold | Re for fully open valve | 4000 default | [MSL source] |
| gas vent law (simpler alternative) | w = θ K p_g sqrt(T_g) | - | [ThermoPower source], `Accumulator` |

Adds over L1-A: correct steam flow at large pressure ratios; flow proportional to upstream pressure when choked, which is the usual turbine-inlet behaviour.
Limitation: no two-phase or wet-steam treatment; F_xt varies with opening in real valves.

### L1-C: Event-driven trip / bypass logic around a valve

Idea: a valve block plus discrete logic. A turbine trip closes the stop valve fast and opens the bypass; a pump trip closes a check valve. Fusion BoP studies rely on this: in DEMO dwell operation "most of the feedwater is bypassed" [Barucca 2022]. The logic below is my own construction.

States: actuator positions; discrete trip flag.

$$
\theta_{cmd}(t) = \begin{cases} \theta_{ctrl}(t), & \text{no trip} \\ \max\!\big(0,\; \theta(t_{trip}) - (t - t_{trip})/t_{close}\big), & \text{trip} \end{cases}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| t_close | stop-valve closing time | not sourced | - |
| steam load in dwell (DEMO small-storage variant) | about 10 % of nominal | - | [Barucca 2022] |

Adds over L1-B: protection sequences and dwell-phase bypass operation.
Limitation: timings are plant-specific; none verified here.

Fusion-specific points: valves on the gas side of the salt pressuriser regulate primary pressure every pulse [Colliva 2025]; molten-salt service valves are a known development item for DEMO storage loops ("MS pumps and valves") [Barucca 2022]; freeze valves used in MSRs are a different device and are not covered.

Start with L1-B for steam and gas valves and L1-A for feedwater; both are closed-form and fully documented.

## Unverified leads

- IEC 60534-2-1 / ISA-75.01.01 sizing standards: the Modelica library states it follows them; the standards themselves were not opened.
- Emerson "Control Valve Handbook": a free vendor handbook with typical Cv, F_L and x_T tables; not opened.
- Typical turbine stop-valve closing times (fractions of a second) and bypass capacities: not confirmed.
- Freeze-valve (frozen salt plug) thaw models from MSRE practice: not researched.

## References

- [MSL source] Modelica Association, Modelica Standard Library, `Modelica/Fluid/Valves.mo` (`ValveIncompressible`, `ValveVaporizing`, `ValveCompressible`, `BaseClasses.PartialValve`, `ValveCharacteristics`). https://github.com/modelica/ModelicaStandardLibrary (raw source opened); documentation pages at https://build.openmodelica.org/Documentation/Modelica.Fluid.Valves.ValveIncompressible.html (source code, not a publication; not held)
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo`. https://github.com/casella/ThermoPower
- [Barucca 2022] L. Barucca et al., "Maturation of critical technologies for the DEMO balance of plant systems", Fusion Eng. Des. 179 (2022) 113096. https://doi.org/10.1016/j.fusengdes.2022.113096
- [Colliva 2025] F. Colliva, PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
