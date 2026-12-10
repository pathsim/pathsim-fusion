---
id: BoP-6
title: "Reheater"
order: 60
status: notes
summary: "After steam expands through the high-pressure turbine it is cooler and close to condensing. The reheater warms it again before the next turbine."
---
## What it is

After steam expands through the high-pressure turbine it is cooler and close to condensing. The reheater warms it again before the next turbine. This raises efficiency and keeps the last turbine stages drier.

Cool medium-pressure steam goes in on one side. A hotter fluid goes in on the other. Reheated steam comes out. The steam side is single-phase gas, so its heat transfer is poor and its pressure drop matters.

There are two heating options. In the ARC cycle study the heating fluid is live steam taken from the steam generator, bypassing the HP turbine [Colliva 2025]. In solar salt plants the reheater is a salt-heated section in parallel with the superheater [Maioli 2015]. A fusion plant with a salt loop could use either.

## L0 model

Fixed outlet temperature with energy balance. No states.

Inputs: cold reheat steam (m_rh, h_in, p_in), heating stream (m_hot, h_hot,in). Outputs: hot reheat steam, cooled heating stream.

$$
Q_{rh} = \dot{m}_{rh}\,\big(h(T_{rh,set},\,p_{out}) - h_{in}\big), \qquad h_{hot,out} = h_{hot,in} - \frac{Q_{rh}}{\dot{m}_{hot}}, \qquad p_{out} = p_{in}(1 - \xi)
$$

::source[own construction]{status=own}

Plain energy balance; ξ is a fractional pressure loss (my notation).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| T_rh,set | reheater outlet, tube side | 500 C | [Colliva 2025] Table 3.2 |
| p at HP turbine outlet | reheat pressure | 60 bar | [Colliva 2025] Table 3.3 |
| heating fluid (ARC study) | live steam from steam generator, shell side; afterwards sent to feedwater preheater no. 6 | 540 C, 250 bar | [Colliva 2025] Sec. 3.1.1 |
| heating fluid (solar) | molten salt, parallel to superheater | salt supply 565 C | [Maioli 2015] |
| ξ | steam-side pressure loss | neglected in the ARC study | [Colliva 2025] |

Leaves out: dynamics, part-load approach temperature, pressure drop.

## L1 model options

### L1-A: ε-NTU exchanger with lumped tube-wall capacitance

Idea: same structure as BoP-4 L1-A, with the steam side treated as a gas whose film coefficient controls UA. One wall state gives the thermal lag. The wall-state arrangement is my own construction.

State: T_wall.

$$
\varepsilon = \frac{1 - \exp[-(1 - C_r)\,NTU]}{1 - C_r\exp[-(1 - C_r)\,NTU]}, \qquad NTU = \frac{UA}{C_{min}}
$$

::source[Lienhard 2024, eqs. 3.21 and 3.18]{status=verified}

$$
M_w c_w \frac{dT_{wall}}{dt} = (hA)_{hot}(\bar{T}_{hot} - T_{wall}) - (hA)_{rh}(T_{wall} - \bar{T}_{rh})
$$

::source[own construction]{status=own}

$$
Nu_D = \frac{(f/8)(Re_D - 1000)\,Pr}{1 + 12.7\sqrt{f/8}\,(Pr^{2/3}-1)}
$$

::source[Lienhard 2024, eq. 7.41]{status=verified}

ε-NTU counterflow (Eq. 3.21) and Gnielinski (Eq. 7.41; stated as "even more accurate for gases") from [Lienhard 2024]. For gases a temperature-ratio property correction (T_b/T_w)^n replaces the viscosity ratio [Lienhard 2024, Sec. 7.3]. Flow scaling of the gas-side coefficient at part load (follows from Re^0.8 in the Dittus-Boelter form, my statement):

$$
(hA)_{rh} = (hA)_{rh,0}\left(\frac{\dot{m}_{rh}}{\dot{m}_{rh,0}}\right)^{0.8}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| C_r | capacity ratio C_min/C_max | from stream data | - |
| UA | sized to give 500 C outlet at design | design-specific | [Colliva 2025] for the target |
| M_w c_w | tube metal heat capacity | design-specific | - |

Adds over L0: reheat temperature falls naturally at part load; first-order thermal lag.
Limitation: no steam mass storage, so no pressure dynamics in the reheat volume.

### L1-B: Finite-volume steam side with volume storage

Idea: model the reheat steam path as a 1-D finite-volume pipe (ThermoPower `Flow1DFV`), so that the steam stored in the reheater and its piping delays the IP turbine flow after an HP valve movement.

States: p, h_2..h_N (steam); wall temperatures; heating-side states.

$$
A\,l\,\bar{\rho}_j \frac{d\tilde{h}_j}{dt} + \bar{w}_j (h_{j+1}-h_j) - A\,l\,\frac{dp}{dt} = Q_j, \qquad \frac{dM_j}{dt} = A\,l\left(\overline{\rho_h}\,\frac{d\tilde{h}_j}{dt} + \overline{\rho_p}\,\frac{dp}{dt}\right)
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\Delta p_{fric} = K_f\,w^2\,\bar{v}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

From [ThermoPower source]; ρ_h and ρ_p are the density derivatives with respect to enthalpy and pressure.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | nodes | 2 or more | [ThermoPower source] |
| usage | reheater section modelled with `Flow1DFV` in a salt steam-generator train | - | [Maioli 2015] Sec. 2.4 |

Adds over L1-A: reheat-volume pressure dynamics (the classic reheater lag in turbine response); pressure drop that scales with flow.
Limitation: more states; needs volume and geometry data not available for ARC.

### L1-C: Single well-mixed steam volume plus static heat transfer

Idea: the minimum model that still has the reheater lag: one steam volume with mass and energy balance, heat input from L1-A. Own construction.

States: M (steam mass), U (internal energy).

$$
\frac{dM}{dt} = \dot{m}_{in} - \dot{m}_{out}, \qquad \frac{dU}{dt} = \dot{m}_{in} h_{in} - \dot{m}_{out} h + Q_{rh}, \qquad p = p(M/V,\,U/M)
$$

::source[own construction]{status=own}

Adds over L1-A: pressure state between HP and IP turbines.
Limitation: no temperature profile.

Fusion-specific points: with a pulsed source the reheater sees flow and temperature swings each cycle. A steam-heated reheater takes no heat from the salt loop, so it adds no tritium permeation path into the steam; a salt-heated reheater adds one more salt-to-steam wall. This comparison is my inference from the two layouts.

Start with L1-A, and add the single volume of L1-C when turbine dynamics are modelled.

## Unverified leads

- Colliva et al., Sustainability 16(17) (2024) 7480, DOI 10.3390/su16177480: journal version of the cycle study; only the abstract was seen (publisher page returned HTTP 403).
- Typical reheater steam-side pressure loss (a few percent of inlet pressure) and reheat time constants of several seconds are common power-plant figures; no opened source confirmed them.
- Moisture separator reheaters used in fission plants are a third technology; not researched here.

## References

- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [Maioli 2015] T. Maioli, "Dynamic analysis and control of a once through steam generator for a concentrated solar power plant", MSc thesis, Politecnico di Milano, 2014-2015. https://www.politesi.polimi.it/retrieve/a81cb05b-c37d-616b-e053-1605fe0a889a/Dyn_sim_and_contr_of_a_OTSG_for_CSP_Maioli.pdf
- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo`. https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
