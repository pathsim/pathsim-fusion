---
id: BoP-1b
title: "DivertorChannel"
aka: "high-heat-flux cooling channel"
order: 15
status: notes
summary: "The divertor is where the plasma exhaust lands. Its wall receives the highest surface heat flux in the machine."
---
## What it is

The divertor is where the plasma exhaust lands. Its wall receives the highest surface heat flux in the machine. A cooling channel sits a few millimetres behind the plasma-facing tungsten and carries that heat away.

Heat flux and neutron heating go in, along with cold coolant. Warm coolant comes out. The block also reports the peak wall temperature and the pressure drop, because these set the operating limits. In ARC the coolant is FLiBe at 800 K in tungsten swirl tubes, on a separately pumped circuit that empties into the blanket tank [Kuang 2018].

In water-cooled designs (ITER, DEMO) the limit is the critical heat flux (CHF), where boiling blankets the wall with vapour. FLiBe boils near 1700 K at 1 atm, so ARC runs single-phase and unpressurised [Kuang 2018]. The limit then becomes material temperature and stress, with a freezing limit at 732 K on the cold side.

## L0 model

Static energy balance plus an effective heat transfer coefficient. No states.

Inputs: surface heat flux q'' [W/m2], heated area S [m2], volumetric power P_vol [W], inlet stream (m_dot, h_in, p_in). Outputs: outlet stream, channel wall temperature T_cw [K], margin.

$$
h_{out} = h_{in} + \frac{q'' S + P_{vol}}{\dot{m}}
$$

::source[own construction]{status=own}

$$
T_{cw} = T_{b} + \frac{q''}{h_{eff}}, \qquad p_{out} = p_{in} - \left(\frac{dP}{dx}\right) L
$$

::source[own construction, built on the definition h_eff = q/ΔT of Kuang 2018 Sec. 5.3]{status=own}

h_eff = q/ΔT is the definition used in [Kuang 2018, Sec. 5.3].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| S | divertor surface, both divertors | 66 m2 | [Kuang 2018] Table 8 |
| P_div | power to divertor surfaces | 93 MW | [Kuang 2018] Table 8 |
| P_vol | nuclear heating of divertors | 36 MW | [Kuang 2018] Table 8 |
| q'' average / design | surface heat flux | 1.4 MW/m2 average; 12 MW/m2 design specification | [Kuang 2018] Sec. 5.2 |
| tube | swirl tube | 12 mm inner diameter, 0.4 mm tape, 20 mm pitch | [Kuang 2018] Sec. 5.3 |
| v | FLiBe velocity | 2 m/s (1-6 m/s scanned) | [Kuang 2018] |
| T_cw | channel wall temperature at 12 MW/m2 | 856 K | [Kuang 2018] Table 10 |
| h_eff | effective coefficient | 233 kW/m2/K | [Kuang 2018] Table 10 |
| dP/dx | pressure gradient | 350 kPa/m | [Kuang 2018] Table 10 |
| ΔT limit | coolant rise per channel | 75 K or less | [Kuang 2018] Sec. 5.2 |
| V_dot | divertor coolant flow | 0.37 m3/s for 129 MW | [Kuang 2018] Table 11 |

Caution (my own check): h_eff is referenced to the plasma-side heat flux in a 3-D CFD model. A plain-tube Dittus-Boelter estimate at the same conditions (Re about 7800, Pr about 14) gives roughly 7 kW/m2/K. The two are not comparable, so use h_eff only with the definition above.

Leaves out: wall thermal inertia, temperature gradient through the tungsten, any limit check beyond a single wall temperature.

## L1 model options

### L1-A: Series thermal-resistance channel (steady wall profile, lumped coolant)

Idea: the analytic model used for the ARC vacuum-vessel channel. Coolant temperature from an energy balance, a film temperature jump from a Nusselt correlation, and conduction through the wall [Sorbom 2015, Eqs. 30-33].

States: none in the published form; add one coolant state if dynamics are needed (own extension).

$$
T_{channel,outlet} = T_{channel,inlet} + \frac{\tfrac{1}{2}P_{tot}}{\dot{m} C_p}
$$

::source[Sorbom 2015, eq. 30 (arXiv version)]{status=verified}

$$
Nu = 0.023\,Re^{0.8} Pr^{0.4}, \qquad \Delta T_{interface} = \frac{(2\Delta t)\,\dot{q}}{\kappa_{channel}\,Nu}
$$

::source[Sorbom 2015, eqs. 32 and 33 (arXiv version)]{status=verified}

$$
T_{VV,outlet} = T_{channel,outlet} + \Delta T_{interface} + \dot{q}\,\frac{\Delta t}{\kappa_{VV}}
$$

::source[Sorbom 2015, eq. 31 (arXiv version)]{status=verified}

All three are quoted from [Sorbom 2015] Sec. 5.4. For a swirl tube in a magnetic field, multiply the film coefficient by an MHD factor:

$$
h_{MHD} = (1 - f_{MHD})\,h
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| f_MHD | heat transfer reduction | 0.30 assumed (0.24 measured for a FLiBe simulant, as cited) | [Kuang 2018] Sec. 5.3 |
| kappa_channel | FLiBe conductivity | 1 W/m/K | [Sorbom 2015] Table 5 |
| W armour | thickness | 3 mm | [Kuang 2018] Sec. 5.2 |
| T_W,max | peak tungsten temperature at 12 MW/m2 | about 1320 K (recrystallisation about 1500 K) | [Kuang 2018] Sec. 5.4 |
| T_freeze | FLiBe freezing point | 732 K | [Kuang 2018] Table 9 |
| result check | VV channel outlet, peak Inconel | 823 K and 1030 K analytic; 826 K and 1034 K COMSOL | [Sorbom 2015] Sec. 5.4.3 |

Adds over L0: wall temperature from physical resistances; scales with flow, flux and thickness; gives temperature margins.
Limitation: steady conduction; 1-D; swirl enhancement must be supplied as a multiplier.

### L1-B: Two-node transient (armour node plus coolant node)

Idea: add the thermal inertia of the tungsten and of the coolant in the tube, so that power transients (ramp, reattachment) give a time-dependent wall temperature. Own construction from energy balances; parameters as in L1-A.

States: T_w (armour, K), T_c (coolant, K).

$$
M_w c_w \frac{dT_w}{dt} = q''(t)\,S + f_w P_{vol}(t) - \frac{T_w - T_c}{R_w + R_f}
$$

::source[own construction]{status=own}

$$
M_c c_p \frac{dT_c}{dt} = \dot{m} c_p (T_{in} - T_c) + (1-f_w) P_{vol}(t) + \frac{T_w - T_c}{R_w + R_f}
$$

::source[own construction]{status=own}

$$
R_w = \frac{\Delta t}{\kappa_W S}, \qquad R_f = \frac{1}{h_{MHD}\,S_{wet}}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| q'''_W, q'''_FLiBe | volumetric heating, divertor | 9.6 and 4.3 MW/m3 | [Kuang 2018] Table 7 |
| V_W, V_channel | divertor volumes (one divertor) | 0.08 m3 tungsten, 1.66 m3 channel FLiBe | [Kuang 2018] Table 7 |
| kappa_W, c_w | tungsten properties | not sourced in this session | - |

Own estimate: channel transit time is short (volume 1.66 m3 over 0.185 m3/s per divertor, about 9 s), so the coolant node is fast compared with the plant.

Adds over L1-A: transient wall temperature and a margin signal for control and trips.
Limitation: one node cannot resolve the steep gradient through the armour; peak surface temperature is underestimated during fast transients.

### L1-C: Water-cooled channel with CHF margin (comparison technology)

Idea: for ITER/DEMO-type pressurised water divertors the governing limit is CHF under one-sided heating. The margin is the ratio of CHF to the wall heat flux at the tube.

States: as L1-B.

$$
M_{CHF} = \frac{q''_{CHF}(G,\,p,\,\Delta T_{sub},\,\text{geometry})}{f_{peak}\; q''_{wall}}
$$

::source[standard relation, no source read]{status=unverified}

This ratio is the standard definition, source not opened for the formula itself.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| q''_CHF | critical heat flux | Gunther correlation (smooth tube), Nariai-Inasaka (swirl tube) recommended | [Inasaka 1996], abstract only |
| f_peak | peaking factor from one-sided heating | depends on conductivity and geometry | [Inasaka 1996], abstract only |
| ITER monoblock capability | 6 mm tungsten to channel | up to 15 MW/m2 steady state | as cited in [Kuang 2018] Sec. 5.2 |

Adds over L1-B: the correct limit for water cooling.
Limitation: correlation coefficients were not opened in this session; do not implement from memory.

Fusion-specific points: the load is highly non-uniform and can jump if the plasma reattaches; [Kuang 2018] notes an unmitigated parallel flux near 170 MW/m2. Corrosion sets a minimum wall thickness and a velocity limit. The 233 kW/m2/K and 350 kPa/m values come from one CFD point at 2 m/s.

Start with L1-B using h_eff and MHD derating from [Kuang 2018]; it is two states and gives the temperature margin that replaces CHF margin for FLiBe.

## Unverified leads

- Raffray et al., "Critical heat flux analysis and R&D for the design of the ITER divertor", Fusion Eng. Des. (1999): search snippet reports a CHF margin of about 1.4 or more for the ITER reference design. Not opened.
- Modified Tong-75 CHF correlation for swirl tubes, and the Manglik-Bergles twisted-tape heat transfer and friction correlations: known to exist, coefficients not confirmed.
- Nakaharai et al., Exp. Therm. Fluid Sci. 32 (2007) 23, on MHD heat transfer reduction in a FLiBe simulant: cited by [Kuang 2018], not opened.
- Resolved: the arXiv PDF of [Sorbom 2015] (v2, Sec. 5.4) reads that the channel velocity "was limited to be 2 m/s"; the "22 m/s" of the ar5iv rendering was a duplication.

## References

- [Kuang 2018] A. Q. Kuang et al., "Conceptual design study for heat exhaust management in the ARC fusion pilot plant", Fusion Eng. Des. 137 (2018) 221-242. Read at https://arxiv.org/pdf/1809.10555 . DOI 10.1016/j.fusengdes.2018.09.007.
- [Sorbom 2015] B. N. Sorbom et al., "ARC: A compact, high-field, fusion nuclear science facility and demonstration power plant with demountable magnets", Fusion Eng. Des. 100 (2015) 378-405. Read at https://ar5iv.labs.arxiv.org/html/1409.3540 .
- [Inasaka 1996] F. Inasaka, H. Nariai, "Critical heat flux of subcooled flow boiling in swirl tubes relevant to high-heat-flux components", Fusion Technology 29(4) (1996). Record and abstract only: https://www.osti.gov/biblio/374456
