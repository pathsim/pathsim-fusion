---
id: BoP-4
title: "HeatExchanger"
aka: "generic counterflow / intermediate heat exchanger"
order: 40
status: notes
summary: "A heat exchanger moves heat from a hot stream to a cold stream through a metal wall, without mixing them. The intermediate heat exchanger takes heat from primary FLiBe and gives it to a secondary fluid or directly to water."
---
## What it is

A heat exchanger moves heat from a hot stream to a cold stream through a metal wall, without mixing them. The intermediate heat exchanger takes heat from primary FLiBe and gives it to a secondary fluid or directly to water.

Two streams go in and two come out. The hot stream leaves cooler, the cold stream leaves hotter. In counterflow the streams run in opposite directions, which gives the most heat transfer for a given area.

The common type is shell-and-tube: one fluid inside many tubes, the other around them. For a fusion plant the wall is also a tritium barrier. One ARC study therefore uses double-walled tubes with a helium-swept gap, accepting extra thermal resistance to cut permeation [Colliva 2025].

## L0 model

Fixed-effectiveness static exchanger. No states.

Inputs: hot stream (m_h, h_h,in, p_h), cold stream (m_c, h_c,in, p_c). Outputs: both outlet streams, duty Q [W].

$$
\varepsilon = \frac{C_h (T_{h,in}-T_{h,out})}{C_{min}(T_{h,in}-T_{c,in})} = \frac{C_c (T_{c,out}-T_{c,in})}{C_{min}(T_{h,in}-T_{c,in})}
$$

::source[Lienhard 2024, eq. 3.16]{status=verified}

$$
Q = \varepsilon\, C_{min}\,(T_{h,in} - T_{c,in})
$$

::source[Lienhard 2024, eq. 3.17]{status=verified}

$$
h_{h,out} = h_{h,in} - \frac{Q}{\dot{m}_h}, \qquad h_{c,out} = h_{c,in} + \frac{Q}{\dot{m}_c}
$$

::source[own construction]{status=own}

Eqs. 3.16 and 3.17 of [Lienhard 2024]; C = m_dot c_p and C_min is the smaller of the two. For fluids with strongly varying c_p, write the same thing with enthalpies (my restatement).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| Q | duty per loop / total | 210 MW per loop, three loops; 645 MW to the power cycle | [Colliva 2025] |
| FLiBe side | in / out / flow per loop | 908.15 K / 800.15 K / 815 kg/s, 10 bar outlet | [Colliva 2025] Table 3.18 |
| water side | in / out / flow per loop | 593.15 K / 853.15 K / 105 kg/s, 250 bar | [Colliva 2025] Table 3.18 |
| intermediate-loop option | hot / cold / flow | 565 C / 505 C / 4500 kg/s | [Colliva 2025] Table 3.1 |
| ε | implied by the above | about 0.83 on the water side (260 K of 315 K) | my calculation |

Leaves out: dependence on flow, thermal inertia, pressure drop.

## L1 model options

### L1-A: Quasi-static ε-NTU with flow-dependent UA, plus a first-order lag

Idea: compute effectiveness from UA and the capacity rates each step, so part-load behaviour is right. Add one lag for metal and fluid heat capacity. The lag is my own addition; the rest is textbook.

State: Q_lag (or one lumped wall temperature).

$$
NTU \equiv \frac{UA}{C_{min}}, \qquad \varepsilon = \frac{1 - \exp[-(1 - C_{min}/C_{max})\,NTU]}{1 - (C_{min}/C_{max})\exp[-(1 - C_{min}/C_{max})\,NTU]}
$$

::source[Lienhard 2024, eqs. 3.18 and 3.21]{status=verified}

$$
Q = UA\,\frac{\Delta T_a - \Delta T_b}{\ln(\Delta T_a/\Delta T_b)}
$$

::source[Lienhard 2024, eq. 3.12]{status=verified}

$$
\frac{1}{UA} = \frac{1}{h_h A_h} + R_{wall} + R_{gap} + \frac{1}{h_c A_c}, \qquad \tau\,\frac{dQ_{lag}}{dt} = Q - Q_{lag}
$$

::source[own construction, built on Lienhard 2024 Sec. 2.4 (UA = 1/R_t,equiv, resistances in series); the lag is added]{status=own}

NTU definition and counterflow formula are Eqs. 3.18 and 3.21, the duty is Eq. 3.12 with the LMTD defined in Eq. 3.13 of [Lienhard 2024]. The resistance sum applies UA = 1/R_t,equiv for resistances in series [Lienhard 2024, Sec. 2.4] to this wall; the expression with a gap resistance is not printed there. Film coefficients:

$$
Nu_D = 0.023\,Re_D^{0.8} Pr^{1/3}\left(\frac{\mu_b}{\mu_w}\right)^{0.14}
$$

::source[Lienhard 2024, eq. 7.40]{status=verified}

$$
Nu_D = \frac{(f/8)(Re_D - 1000)\,Pr}{1 + 12.7\sqrt{f/8}\,(Pr^{2/3}-1)}, \qquad f = \frac{1}{(1.82\log_{10}Re_D - 1.64)^2}
$$

::source[Lienhard 2024, eqs. 7.41 and 7.42]{status=verified}

Sieder-Tate (Eq. 7.40) and Gnielinski with Filonenko friction (Eqs. 7.41, 7.42), the latter valid for 2300 <= Re <= 5e6 and 0.6 <= Pr <= 1e5 and reproducing over 90 % of liquid data within ±20 % [Lienhard 2024].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| U | overall coefficient, double-wall FLiBe/He/water | 235.2 W/m2/K average | [Colliva 2025] Table 3.19 |
| geometry | tubes / height | 4000 tubes, 18.3 m, pitch/diameter 1.2 | [Colliva 2025] Table 3.19 |
| tubes | inner / outer OD, walls, gap | 19.05 / 25.40 mm, 4.25 / 1.88 mm, 1.30 mm He | [Colliva 2025] Table 3.18 |
| tube material | - | Hastelloy N | [Colliva 2025] |
| salt correlations | applicability to fluoride salts | data "well predicted by established correlations"; residual scatter traced mostly to uncertain salt properties | [Britsch 2019] conclusions |
| salt transition regime | Hausen-type relation | recommended up to Re about 10 000 | [Britsch 2019] Sec. V.B |
| FLiBe Pr | at 700 C | 13.5 | [Williams 2006] table of heat transfer properties at 700 C; same value in [Sohal 2013] Table 1.1 |

Adds over L0: correct off-design duty when either flow changes; physical sizing parameters.
Limitation: profiles assumed quasi-steady; a single lag cannot reproduce the different delays of the two outlets.

### L1-B: Lumped multi-node model (MSR practice)

Idea: split each fluid into a few well-mixed lumps along the flow and the tube metal into nodes between them. The MSBR dynamic model uses 11 nodes for the fuel-salt exchanger, "which include two heat exchanger tube metal nodes and a mixing node", and 5 nodes for a smaller one [Singh 2017]. The node equations below are my own writing of that standard form; the paper's own equations were not extracted.

States: T_h,i, T_c,i (fluid lumps), T_m,k (metal nodes).

$$
M_{h,i} c_{p,h} \frac{dT_{h,i}}{dt} = \dot{m}_h c_{p,h}(T_{h,i-1} - T_{h,i}) - (hA)_{h,i}(T_{h,i} - T_{m,k})
$$

::source[own construction, built on Singh 2017]{status=own}

$$
M_{m,k} c_m \frac{dT_{m,k}}{dt} = \sum_i (hA)_{h,i}(T_{h,i}-T_{m,k}) - \sum_j (hA)_{c,j}(T_{m,k} - T_{c,j})
$$

::source[own construction, built on Singh 2017]{status=own}

$$
M_{c,j} c_{p,c} \frac{dT_{c,j}}{dt} = \dot{m}_c c_{p,c}(T_{c,j-1} - T_{c,j}) + (hA)_{c,j}(T_{m,k} - T_{c,j})
$$

::source[own construction, built on Singh 2017]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| nodes | fuel-salt exchanger | 11 (incl. 2 metal, 1 mixing) | [Singh 2017] |
| FLiBe inventory, primary circuit | incl. blanket, shell side, pipes | 280 m3 | [Colliva 2025] Sec. 3.2.1 |
| MSRE check | overall coefficient stability | unchanged over 22 000 h of salt circulation | quoted in [Williams 2006] Sec. 2.2.2 |

Adds over L1-A: separate outlet dynamics for each side; metal inertia explicit; pure ODE.
Limitation: with few lumps the steady-state duty depends on node count; coefficients are usually tuned.

### L1-C: Finite-volume counterflow with wall (N nodes per side)

Idea: two 1-D finite-volume pipes coupled through a discretised tube wall. This is the ThermoPower pattern (`Flow1DFV` plus metal tube and counter-current connection), and the RELAP5-3D representation in [Colliva 2025]: equivalent pipes for the bundle, "thermally coupled by two heat structures simulating the inner and outer tube walls".

States: per side one pressure and N-1 enthalpies; N wall temperatures per wall.

$$
A\,l\,\bar{\rho}_j \frac{d\tilde{h}_j}{dt} + \bar{w}_j (h_{j+1}-h_j) - A\,l\,\frac{dp}{dt} = Q_j
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
Q_j = \gamma_j\,\omega\,l\,(T_{wall,j} - \bar{T}_j)
$$

::source[standard relation, no source read]{status=unverified}

The first is the `Flow1DFV` energy balance [ThermoPower source]; the second is the generic convective closure (my notation: γ film coefficient, ω heated perimeter, l node length).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| He gap flow (double wall) | mass flow, pressure, in/out | 34.7 kg/s, 50 bar, 695.8 K / 880.7 K | [Colliva 2025] Table 3.19 |
| pulse-dwell response | FLiBe inlet drop / outlet drop | about 100 K / about 60 K | [Colliva 2025] Sec. 3.2.2 |
| response delays after end of dwell | FLiBe in / He / water / FLiBe out minima | +62 s / +96 s / +134 s / +147 s | [Colliva 2025] Table 3.23 |

Adds over L1-B: steady state converges with N; local property variation; natural link to the steam-generator model.
Limitation: many states; upwind scheme smears fronts.

Fusion-specific points: salt freezing (732 K) limits how cold the secondary inlet may be; in the [Colliva 2025] transient the FLiBe outlet dips to 737 K, only 5 K above freezing; tritium permeation through the tube wall scales with wall temperature and area, so the wall temperatures of L1-B/C are the inputs a permeation block needs. [Colliva 2025] cites a design in which a helium gap removes about 65 % of the tritium.

Start with L1-B (three to five lumps per side): it is the form validated in MSR dynamics, stays cheap, and exposes wall temperature for permeation.

## Unverified leads

- Colliva et al., "Conceptual design and supporting analysis of a double wall heat exchanger for an ARC-class fusion reactor primary cooling system", Fusion Eng. Des. 201 (2024) 114261, DOI 10.1016/j.fusengdes.2024.114261: the journal version of the thesis chapter; listed in the thesis, not opened.
- The thesis prints its salt/helium correlation as Nu = 0.012 (Re^0.87 - 280) Pr^0.4 (mu_b/mu_w)^0.11 and calls it Gnielinski; [Lienhard 2024] Eq. 7.43b prints Nu_D = 0.012 (Re_D^0.87 - 280) Pr^0.4 as Gnielinski's simpler fit for 1.5 <= Pr <= 500, in good agreement with Eq. 7.41 for 2300 <= Re_D <= 5e6, so the attribution holds; the (mu_b/mu_w)^0.11 factor is the liquid property correction for T_w > T_b [Lienhard 2024, Sec. 7.3].
- Kerlin, Ball and Steffy, MSRE dynamics reports (ORNL-TM-1070, ORNL-TM-2571): the scanned ORNL-TM-2571 PDF was downloaded but its text could not be read.
- Tritium permeation correlations for Hastelloy N / Inconel walls: not covered here.

## References

- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", 6th ed., v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf (full text read; equation numbers are those of v6.00)
- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [Britsch 2019] K. Britsch, M. Anderson, "A Critical Review of Fluoride Salt Heat Transfer", Nuclear Technology 206(11) (2020) 1625-1641, DOI 10.1080/00295450.2019.1682418. Accepted manuscript opened at https://www.osti.gov/servlets/purl/1579204
- [Singh 2017] V. Singh, M. R. Lish, O. Chvála, B. R. Upadhyaya, "Dynamics and control of molten-salt breeder reactor", Nuclear Engineering and Technology 49 (2017) 887-895. http://dx.doi.org/10.1016/j.net.2017.06.003
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo`. https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Sohal 2013] M. S. Sohal et al., "Engineering Database of Liquid Salt Thermophysical and Thermochemical Properties", INL/EXT-10-18297 Rev. 1, 2013. https://doi.org/10.2172/1086824
- [Williams 2006] D. F. Williams, L. M. Toth, K. T. Clarno, "Assessment of Candidate Molten Salt Coolants for the Advanced High-Temperature Reactor (AHTR)", ORNL/TM-2006/12. https://info.ornl.gov/sites/publications/Files/Pub57476.pdf
