---
id: BoP-14
title: "FeedPump / ExtractionPump"
order: 140
status: notes
summary: "Pumps raise the water pressure around the cycle. The condensate extraction pump lifts water from the condenser hotwell (a few kPa) to deaerator pressure."
---
## What it is

Pumps raise the water pressure around the cycle. The condensate extraction pump lifts water from the condenser hotwell (a few kPa) to deaerator pressure. The feed pump then raises it to steam-generator pressure, about 250 bar in the reference supercritical cycle. The feed pump is the largest auxiliary load in the plant.

The block takes liquid water in (mass flow, enthalpy, suction pressure) and a speed or a pressure/flow demand. It returns the outlet state and the shaft or electrical power consumed. Most of the work goes into pressure; the inefficiency appears as a small enthalpy rise.

A centrifugal pump is described by a characteristic curve: head falls as flow rises, at a given speed. Changing speed scales the curve by the affinity laws. Flow control is by variable speed (motor drive or a small steam turbine) or by a throttle valve. The pump needs enough suction pressure above saturation (NPSH), which the deaerator elevation provides.

## L0 model

No states. Flow is imposed; fixed efficiency.

- Inputs: `m` (kg/s), `h_in` (J/kg), `p_in`, `p_out` (Pa).
- Outputs: `h_out` (J/kg), power `W` (W).

$$
W = \frac{\Delta p\; q}{\eta}, \qquad q = \frac{\dot m}{\rho}
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
h_{out} = h_{in} + \frac{W}{\dot m}
$$

::source[standard relation, no source read]{status=unverified}

The first relation is coded in ThermoPower `PumpBase` (`W_single = dp*q_single/eta`) [ThermoPower Water.mo]. The second is the energy balance for an adiabatic pump (standard relation; ThermoPower includes an optional heat-loss term set to zero).

Parameters: hydraulic efficiency 0.8 (default of ThermoPower `constantEfficiency`) [ThermoPower Water.mo]; product of mechanical and electrical efficiencies 0.85 (ThermoSysPro default `rm`) [ThermoSysPro StaticCentrifugalPump]. Library defaults, not plant data.

Leaves out: the head-flow curve, speed, NPSH, start-up and trip behaviour.

## L1 model options

### L1-A: Characteristic curve with affinity-law speed scaling (ThermoPower)

Idea: a head-flow curve given at nominal speed `n0` is scaled to any speed. Flow then results from the intersection with the system pressure, not from a prescription.

States: none (quasi-static); fluid enthalpy holdup optional.

$$
H = \left(\frac{n}{n_0}\right)^{2} f_H\!\left(q\,\frac{n_0}{n}\right), \qquad H = \frac{\Delta p}{\rho g}
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

$$
W = \left(\frac{n}{n_0}\right)^{3}\frac{\rho}{\rho_0}\, f_W\!\left(q\,\frac{n_0}{n}\right)
\quad\text{or}\quad
W = \frac{\Delta p\,q}{\eta\!\left(q\,n_0/n\right)}
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

[ThermoPower Water.mo, `PumpBase`]. With `Np` identical pumps in parallel, total flow is `Np` times the single-pump flow. A check-valve option sets flow to zero when the head curve cannot overcome back pressure.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `f_H` | head characteristic at `n0` | from vendor curve or three points | [ThermoPower Water.mo] |
| `eta` | hydraulic efficiency | 0.8 constant by default | [ThermoPower Water.mo] |
| `n0`, `w0`, `dp0` | nominal speed, flow, pressure rise | design point | plant specific |
| `rho0` | nominal density | 1000 kg/m3 default | [ThermoPower Water.mo] |

Adds over L0: flow responds to system pressure and speed; correct power at part load; parallel pump staging.

Limitation: quasi-static; needs a curve. No cavitation.

### L1-B: Quadratic head and efficiency polynomials (ThermoSysPro static pump)

Idea: same physics with an explicit parametrisation: head and hydraulic efficiency are quadratics in volume flow, scaled by reduced speed `R = n/n0`.

$$
h_n = a_1 q^{2} + a_2 q R + a_3 R^{2}, \qquad
r_h = b_1 \frac{q^{2}}{R^{2}} + b_2 \frac{q}{R} + b_3
$$

::source[ThermoSysPro StaticCentrifugalPump, not held (library documentation, not a publication)]{status=unverified}

The coefficient names, units and defaults are from [ThermoSysPro StaticCentrifugalPump]; the placement of `R` in the two polynomials is written here from the affinity laws (the page equations did not extract), so treat the exact form as "standard relation, source form not confirmed".

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `a1, a2, a3` | head curve coefficients | -88.67 s2/m5, 0, 43.15 m (defaults) | [ThermoSysPro StaticCentrifugalPump] |
| `b1, b2, b3` | efficiency curve coefficients | -3.7751, 3.61, -0.0075464 (defaults) | [ThermoSysPro StaticCentrifugalPump] |
| `rm` | mechanical times electrical efficiency | 0.85 | [ThermoSysPro StaticCentrifugalPump] |

Adds over L1-A: efficiency falls away from the best-efficiency point; three numbers per curve are easy to fit.

Limitation: defaults describe a small generic pump; refit for a 250 bar feed pump.

### L1-C: Pump with shaft dynamics and NPSH check

Idea: add rotor inertia so speed is a state driven by motor or drive-turbine torque, and compute available NPSH as an output for a trip logic. ThermoPower provides `PumpMech` ("centrifugal pump with mechanical connector for the shaft") and `PumpNPSH` variants [ThermoPower Water.mo].

State: shaft speed `omega`.

$$
J \frac{d\omega}{dt} = \tau_{drive} - \frac{W}{\omega}
$$

::source[standard relation, no source read]{status=unverified}

(Standard rotor balance, source not opened for this exact form; `W` from L1-A.)

Adds: coast-down after a trip, realistic speed-control lag, cavitation margin linked to deaerator pressure decay (see BoP-13).

Limitation: `J` and drive torque curve needed; four-quadrant behaviour (reverse flow) not covered.

Start with L1-A: it is algebraic, makes feed flow a result of speed and system pressure, and is the form every level and pressure controller in the loop expects.

## Unverified leads

- Feed pump power as a share of gross output for a 250 bar cycle (recalled as a few percent): not confirmed in any opened source.
- ARC feed pump efficiency assumed in [Colliva 2024]: paper not openable (HTTP 403).
- Homologous four-quadrant pump curves as used in RELAP5: not searched.

## References

- [ThermoPower Water.mo] F. Casella et al., ThermoPower library, models `PumpBase`, `Pump`, `PumpMech`, `PumpNPSH`. https://raw.githubusercontent.com/casella/ThermoPower/master/ThermoPower/Water.mo (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [ThermoSysPro StaticCentrifugalPump] B. El Hefni, D. Bouskela, ThermoSysPro 4.2 documentation, `WaterSteam.Machines.StaticCentrifugalPump`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Machines.StaticCentrifugalPump.html (library documentation, not a publication; not held. Published equivalent: B. El Hefni, D. Bouskela, "Modeling and Simulation of Thermal Power Plants with ThermoSysPro", Springer, 2019, paywalled)
- [Colliva 2024] F. Colliva, C. Ciurluini, A. Iaboni, G.V. Centomani, A. Trotta, F. Giannetti. Analysis of Power Conversion System Options for ARC-like Tokamak Fusion Reactor Balance of Plant. Sustainability 16, 7480 (2024). https://doi.org/10.3390/su16177480
