---
id: BoP-2
title: "FluidPipe"
aka: "hot and cold legs"
order: 20
status: notes
summary: "Pipes carry coolant between components. The hot leg takes FLiBe from the blanket tank to the heat exchanger."
---
## What it is

Pipes carry coolant between components. The hot leg takes FLiBe from the blanket tank to the heat exchanger. The cold leg brings it back. On the water side, pipes carry feedwater and steam.

A stream goes in and, some seconds later, the same fluid comes out. On the way it loses a little heat through the insulation and some pressure to friction. The steel wall soaks up or releases heat when the fluid temperature changes.

For system dynamics a pipe does three things: it delays temperature changes, it blurs them, and it sets part of the loop pressure drop. Model choices are a pure delay, a chain of mixed volumes, or a discretised one-dimensional pipe.

## L0 model

Pure transport delay with fixed pressure drop. State: the delay buffer only.

Inputs: inlet stream (m_dot [kg/s], h_in [J/kg], p_in [Pa]). Outputs: outlet stream.

$$
\tau = \frac{\rho A L}{\dot{m}} = \frac{L}{v}, \qquad h_{out}(t) = h_{in}(t-\tau), \qquad p_{out} = p_{in} - \Delta p_{nom}
$$

::source[own construction, built on ThermoPower source Flow1DFV]{status=own}

The residence-time definition (fluid mass over flow) is the variable `Tr` in ThermoPower `Flow1DFV` [ThermoPower source].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| L | primary pipe length | 30 m (estimate) | [Colliva 2025] Sec. 3.2 |
| D | primary pipe diameter | 0.4 m | [Colliva 2025] |
| v | FLiBe velocity limit | 3 m/s ([Colliva 2025]); about 2 m/s ([Kuang 2018]) | as stated |
| wall | Inconel 718 pipe wall | 10 mm | [Kuang 2018] Sec. 5.5 |
| tau | transit time | about 10 s for 30 m at 3 m/s | my calculation |

Leaves out: heat loss, wall inertia, flow-dependent pressure drop, variable delay under changing flow.

## L1 model options

### L1-A: Plug-flow pipe with exponential heat loss and lumped wall

Idea: track each fluid parcel through the pipe (Lagrangian view). Its temperature decays exponentially toward ambient during its residence time. Wall heat capacity is lumped into a mixing volume at the outlet [van der Heijde 2017].

States: delay buffer; one outlet mixing-volume temperature.

$$
T_{out} = T_b + (T_{in} - T_b)\,\exp\!\left(-\frac{t_{out}-t_{in}}{R\,C}\right)
$$

::source[van der Heijde 2017, eq. 5]{status=verified}

$$
C = c_v\,\rho\,A
$$

::source[van der Heijde 2017, Sec. 2.1, text above eq. 3]{status=verified}

$$
\frac{\partial z(x,t)}{\partial t} + v(t)\,\frac{\partial z(x,t)}{\partial x} = 0
$$

::source[van der Heijde 2017, eq. 6]{status=verified}

The first is Eq. 5, the second the heat capacity per metre, the third the advection equation (Eq. 6) of [van der Heijde 2017]. The wall is "represented as an equivalent water mixing volume" located at the pipe outlet in that paper; written out (my transcription of that sentence):

$$
(M_{wall} c_{wall})\,\frac{dT_{mix}}{dt} = \dot{m} c_p \,(T_{out} - T_{mix})
$$

::source[own construction, built on van der Heijde 2017]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| R | thermal resistance fluid to surroundings per metre | from insulation geometry | [van der Heijde 2017] Sec. 2.1 |
| T_b | surroundings temperature | room temperature | - |
| speed-up | versus finite-volume pipe | 1.7 to 68 times faster | [van der Heijde 2017], abstract |
| pipe wall | 0.4 m bore, 10 mm Inconel | see L0 | [Colliva 2025], [Kuang 2018] |

Adds over L0: variable delay under varying flow; heat loss that grows with residence time; wall thermal inertia; no numerical diffusion.
Limitation: validated for water district-heating pipes; no pressure wave or compressibility; needs a variable-delay buffer.

### L1-B: N-node finite-volume pipe

Idea: split the pipe into N-1 volumes. One pressure state, optionally one flow state, and N-1 enthalpy states. This is ThermoPower `Flow1DFV` [ThermoPower source] and, with a staggered grid for momentum, the TRANSFORM pipe [Greenwood 2020].

States: p, optionally w, h_2..h_N; wall temperatures if a wall model is attached.

$$
A\,l\,\bar{\rho}_j \frac{d\tilde{h}_j}{dt} + \bar{w}_j (h_{j+1}-h_j) - A\,l\,\frac{dp}{dt} = Q_j
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\frac{L}{A}\frac{dw}{dt} + (p_{out} - p_{in}) + \Delta p_{stat} + \Delta p_{fric} = 0
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\Delta p_{fric} = K_f\, w^2\, \bar{v}, \qquad K_f = C_f\,\frac{\omega_{hyd} L}{2A^3}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

All from the `Flow1DFV` equation section [ThermoPower source]; C_f is the Fanning friction factor, omega_hyd the wetted perimeter, v-bar the mean specific volume. Friction factor (Darcy f) from Haaland, valid for 0 <= eps/D <= 0.05 and 4000 <= Re <= 1e8 [Lienhard 2024, Eq. 7.50]:

$$
f = \left\{ 1.8 \log_{10}\!\left[ \frac{6.9}{Re_D} + \left(\frac{\varepsilon/D}{3.7}\right)^{1.11} \right] \right\}^{-2}
$$

::source[Lienhard 2024, eq. 7.50]{status=verified}

ARC pipe losses were computed as [Kuang 2018, Sec. 5.5]:

$$
\Delta p = k\,\rho v^2/2
$$

::source[Kuang 2018, Sec. 5.5 (arXiv version, p. 37)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | nodes | 2 or more; 10 used per MSRE section | [ThermoPower source]; [de Wet 2019] |
| eps | Inconel roughness | 10 micrometres | [Kuang 2018] Sec. 5.5 |
| friction default | TRANSFORM | Colebrook-White turbulent, Hagen-Poiseuille laminar, smoothed | [Greenwood 2020] |
| Re | FLiBe, 0.4 m, 3 m/s | about 3.9e5 | my calculation with [Sorbom 2015] Table 5 properties |
| pumping power, tank to heat exchanger | ARC | 0.11 MW | [Kuang 2018] Table 12 |

Adds over L0: friction that scales with flow; fluid mass storage; wall coupling; consistent with the heat-exchanger model.
Limitation: first-order upwind volumes smear a sharp front (numerical diffusion); `Flow1DFV` does not support reverse flow.

### L1-C: Mixed tanks in series (delay approximation)

Idea: approximate the delay by n equal stirred volumes. This is L1-B with only the energy balance kept and constant density. Own construction.

States: T_1..T_n.

$$
\frac{\tau}{n}\frac{dT_i}{dt} = T_{i-1} - T_i - \frac{T_i - T_b}{\dot{m} c_p R_i}, \quad i = 1..n
$$

::source[own construction]{status=own}

Adds over L0: pure ODE form with no delay buffer; smooth under flow changes.
Limitation: needs large n to keep a step sharp; n is a tuning parameter.

Fusion-specific points: FLiBe freezes at 732 K [Kuang 2018, Table 9], so heat loss and trace heating matter at low flow and during dwell; hot-leg walls are a tritium permeation path, which couples wall temperature to the tritium model.

Start with L1-A: it gives the variable delay and wall inertia exactly with one extra state, and avoids numerical diffusion.

## Unverified leads

- Colebrook-White equation itself: named in [Kuang 2018], [Greenwood 2020] and ThermoPower, but no opened page printed the formula. Haaland (above) is the verified explicit substitute.
- Insulation conductivity and heat-loss figures for high-temperature salt piping were not sourced.

## References

- [van der Heijde 2017] B. van der Heijde et al., "Dynamic equation-based thermo-hydraulic pipe model for district heating and cooling systems", Energy Conversion and Management 151 (2017) 158-169. DOI 10.1016/j.enconman.2017.08.072. PDF opened at https://lirias.kuleuven.be/retrieve/466206
- [ThermoPower source] F. Casella et al., ThermoPower Modelica library, `ThermoPower/Water.mo`, model `Flow1DFV`. https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Greenwood 2020] M. S. Greenwood et al., "Demonstration of the Advanced Dynamic System Modeling Tool TRANSFORM in a Molten Salt Reactor Application via a Model of the Molten Salt Demonstration Reactor", Nuclear Technology 206(3) (2020). Accepted manuscript opened at https://www.osti.gov/servlets/purl/1543221
- [de Wet 2019] D. de Wet, M. S. Greenwood, ORNL/TM-2019/1359. https://info.ornl.gov/sites/publications/Files/Pub133245.pdf
- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", 6th ed., v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
- [Kuang 2018] A. Q. Kuang et al., Fusion Eng. Des. 137 (2018) 221-242. https://arxiv.org/pdf/1809.10555
- [Colliva 2025] F. Colliva, PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [Sorbom 2015] B. N. Sorbom et al., Fusion Eng. Des. 100 (2015) 378-405. https://ar5iv.labs.arxiv.org/html/1409.3540
