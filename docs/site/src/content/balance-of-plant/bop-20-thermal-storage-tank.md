---
id: BoP-20
title: "ThermalStorageTank"
order: 200
status: notes
summary: "A thermal storage tank holds hot liquid so that heat can be delivered later. In a pulsed fusion plant it sits between the reactor heat source and the steam generator."
---
## What it is

A thermal storage tank holds hot liquid so that heat can be delivered later. In a pulsed fusion plant it sits between the reactor heat source and the steam generator. It absorbs the surplus during the plasma pulse and supplies the steam cycle during the dwell, when fusion power is almost zero.

The standard technology comes from concentrated solar power: two tanks of molten nitrate salt. Hot salt from the heat source goes to the hot tank; salt returning from the steam generator goes to the cold tank. Each tank simply fills and empties [SAM manual]. The alternative is one "thermocline" tank, hot on top and cold below, usually filled with cheap rock so less salt is needed [Fernández-Torrijos 2017].

Inputs and outputs are salt streams (mass flow, enthalpy) plus heat loss to ambient. The states are how much salt each tank holds and how hot it is. EU-DEMO helium-cooled designs use exactly this: a two-tank system of about 11 300 t of solar salt between 268 C and 480 C to cover a 30 minute dwell [Bubelis 2017; Barucca 2018].

## L0 model

One state: stored energy. No temperatures, no tanks.

- Inputs: charging power `Q_in` (W), discharging power `Q_out` (W).
- Output: stored energy `E` (J), state of charge.

$$
\frac{dE}{dt} = Q_{in} - Q_{out} - Q_{loss}, \qquad 0 \le E \le E_{max}
$$

::source[own construction]{status=own}

$$
E_{max} = M_{salt}\,c_p\,(T_{hot} - T_{cold})
$$

::source[own construction]{status=own}

Sizing rule from SAM: thermal capacity equals design cycle thermal input times storage hours, `E_tes = W_des Δt_tes / η_cycle,des`, and volume `V = E_tes / (ρ c f_hx ΔT)` [SAM manual, eqs. 4.1-4.2].

Parameters (60 % NaNO3 / 40 % KNO3 "solar salt", T in C, valid 300 to 600 C) [Zavoico 2001]:

$$
\rho = 2090 - 0.636\,T \ \ [\mathrm{kg/m^3}], \qquad c_p = 1443 + 0.172\,T \ \ [\mathrm{J/(kg\,K)}]
$$

::source[Zavoico 2001, Sec. 1.6.3]{status=verified}

Usable range 260 C to about 621 C; solidifies at 221 C, starts to crystallise at 238 C [Zavoico 2001].

Illustration for the reference plant (own arithmetic, assumed values): 645 MW for a 600 s dwell is 387 GJ; with `c_p` about 1520 J/(kg K) at 450 C and an assumed 100 K swing this needs about 2500 t of salt.

Leaves out: tank temperatures, levels, salt flow limits, mixing, freezing.

## L1 model options

### L1-A: Two fully mixed variable-volume tanks (SAM model)

Idea: each tank is a stirred volume whose mass changes with inflow minus outflow. Outlet temperature equals tank temperature. Heat loss through a UA to ambient. This is the System Advisor Model formulation, itself based on TRNSYS Type 39 [SAM manual, sec. 4.1.2].

States per tank: mass `m`, temperature `T` (four states total).

$$
\frac{dm}{dt} = \dot m_{in} - \dot m_{out}
$$

::source[SAM manual, eqs. 4.6 and 4.9, printed in integrated form]{status=verified}

$$
\frac{d\,(m\,u)}{dt} = \dot m_{in}\,h(T_{in}) - \dot m_{out}\,h(T) - UA\,(T - T_{amb}), \qquad u = h = c_{htf}\,(T - T_{ref})
$$

::source[SAM manual, eqs. 4.7, 4.8, 4.10 and 4.11]{status=verified}

$$
UA = \gamma_{tank}\left(\frac{V_{tes}}{H\,n_{pairs}} + \pi D H\right) n_{pairs}
$$

::source[SAM manual, unnumbered expression under eq. 4.16]{status=verified}

[SAM manual, eqs. 4.6-4.12, 4.16]. SAM also gives the closed-form solution over a time step for constant flows (eqs. 4.13-4.15), handy for verification. Level: `H_liq = m / (ρ(T) A)`.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `T_hot`, `T_cold` | tank design temperatures | 565 / 290 C (solar tower); 480 / 268 C (EU-DEMO HCPB); 320 / 280 C (EU-DEMO WCLL variant with HITEC) | [Zavoico 2001], [Bubelis 2017], [Barucca 2018] |
| salt inventory | EU-DEMO HCPB, 30 min dwell | about 11 300 t; hot plus cold tank volume about 12 000 m3 | [Barucca 2018] |
| salt flows | EU-DEMO HCPB | hot tank in 7871 kg/s (pulse), out 6209 kg/s (pulse and dwell) | [Barucca 2018, Table 3] |
| `H_min` | minimum liquid level (pump submergence) | user input; active volume is `(1 - 2 H_min/H_tank) V_tot` | [SAM manual, eq. 4.42] |
| `gamma_tank` | area-specific loss coefficient | user input in SAM (no default confirmed here) | [SAM manual] |
| `rho`, `c_p` | salt properties | correlations in L0 | [Zavoico 2001] |

Consistency check (own arithmetic): (7871 - 6209) kg/s over a 7200 s pulse is about 12 000 t, and 6209 kg/s over an 1800 s dwell is about 11 200 t, matching the quoted 11 300 t.

Adds over L0: tank levels and temperatures, level limits that cap charge and discharge flow, temperature drift from heat loss or off-design inlet, a freezing-margin signal.

Limitation: perfect mixing; no tank wall or foundation thermal mass; heater for freeze protection must be added (SAM adds heat to hold a set point [SAM manual, sec. 4.1.3]).

### L1-B: Single-tank thermocline, 1-D two-temperature packed bed

Idea: one tank with rock filler. Discretise the height into N nodes; each node has a salt temperature and a rock temperature exchanging heat. Plug flow moves the hot-cold front up or down.

States: `T_f,i` and `T_s,i` for N nodes (2N states).

$$
\frac{\partial}{\partial t}(\varepsilon \rho_f c_{p,f} T_f) + \frac{\partial}{\partial x}(\rho_f u\, c_{p,f} T_f) = \frac{\partial}{\partial x}\!\left(k_{f,x}\frac{\partial T_f}{\partial x}\right) + h_i a_p (T_s - T_f) + h_w a_w (T_w - T_f)
$$

::source[Fernández-Torrijos 2017, eq. 4 (postprint)]{status=verified}

$$
\frac{\partial}{\partial t}\bigl(\rho_s (1-\varepsilon) c_{p,s} T_s\bigr) = \frac{\partial}{\partial x}\!\left(k_{s,x}\frac{\partial T_s}{\partial x}\right) - h_i a_p (T_s - T_f)
$$

::source[Fernández-Torrijos 2017, eq. 5 (postprint)]{status=verified}

$$
a_p = \frac{6(1-\varepsilon)}{d_p}, \qquad Nu = 2 + 1.1\,Pr^{1/3} Re^{0.6}
$$

::source[Fernández-Torrijos 2017, eq. 9 and the text under eq. 5 (postprint)]{status=verified}

[Fernández-Torrijos 2017, eqs. 4, 5, 9]; the Nusselt correlation is Wakao and Kaguei (1982) as used there.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `epsilon` | bed porosity | 0.22 | [Fernández-Torrijos 2017] |
| `d_p` | filler effective diameter | 5 cm (quartzite rock, 12 m bed case) | [Fernández-Torrijos 2017] |
| validation tank | Sandia 2.3 MWh pilot | 6.1 m tall, 3 m diameter, 5.2 m bed, quartzite rock and silica sand, salt velocity about 0.436 mm/s | [Fernández-Torrijos 2017], describing [Pacheco 2002] |
| sensitivity | interstitial coefficient and effective conductivity | results insensitive to the choice of correlation; raising `h_i` 10 to 100 times changes little | [Fernández-Torrijos 2017], citing Xu et al. 2012 |

Adds over L1-A: one tank instead of two; outlet temperature that degrades as the thermocline reaches the outlet, which is the behaviour that matters for the steam generator.

Limitation: 2N states (numerical diffusion smears the front if N is small; a suitable N was not sourced and must be found by a convergence test); repeated partial cycles thicken the thermocline; thermal ratcheting of the wall is outside a 0-D model. EU-DEMO studies mention replacing two tanks by a thermocline as an option under investigation [Bubelis 2017].

### L1-C: Two-tank model with indirect heat exchanger

Idea: when the primary coolant is not the storage fluid (for example a FLiBe primary with nitrate storage; an assumption, not sourced), add a counter-flow exchanger between loop and store. SAM derates the usable temperature difference by the approach temperatures [SAM manual, eq. 4.3]:

$$
f_{hx} = 1 - \frac{\Delta T_{hx,top} + \Delta T_{hx,bot}}{T_{sf,out} - T_{sf,in}}
$$

::source[SAM manual, eq. 4.3]{status=verified}

States: as L1-A. Adds: realistic loss of temperature level on charge and discharge. Limitation: quasi-static exchanger; approach temperatures are inputs.

Start with L1-A: four states, a published and widely used formulation with an analytic check solution, and direct correspondence to the EU-DEMO two-tank design data.

## Unverified leads

- HITEC salt (53 % KNO3, 40 % NaNO2, 7 % NaNO3) property functions: composition confirmed in [Fernández-Torrijos 2017]; correlations (Flueckiger et al. 2011) not extracted.
- Typical tank loss coefficient (recalled as about 0.4 W/m2K in SAM defaults) and typical minimum level (about 1 m): not confirmed.
- Modi and Pérez-Segarra, "Thermocline thermal storage systems for concentrated solar power plants: one-dimensional numerical model and comparative analysis" (DTU postprint downloaded, not read).
- Storage medium for an ARC-class plant (FLiBe itself versus a nitrate salt): no source found; the ΔT in the L0 illustration is an assumption.

## References

- [SAM manual] M. J. Wagner, P. Gilman, "Technical Manual for the SAM Physical Trough Model", NREL/TP-5500-51825, June 2011. https://www.osti.gov/biblio/1016437 (PDF read at https://docs.nlr.gov/docs/fy11osti/51825.pdf, the address the OSTI link redirected to).
- [Zavoico 2001] A. B. Zavoico, "Solar Power Tower Design Basis Document, Revision 0", Sandia report SAND2001-2100, July 2001. https://www.osti.gov/biblio/786629 (PDF read at https://digital.library.unt.edu/ark:/67531/metadc723553/m2/1/high_res_d/786629.pdf).
- [Fernández-Torrijos 2017] M. Fernández-Torrijos, C. Sobrino, J. A. Almendros-Ibáñez, "Simplified model of a dual-media molten-salt thermocline tank with a multiple layer wall", Solar Energy 151, 146-161, 2017. https://doi.org/10.1016/j.solener.2017.04.072 (postprint read at https://e-archivo.uc3m.es/bitstream/10016/31519/3/simplified_fernandez_SE_2017_ps.pdf).
- [Pacheco 2002] J. E. Pacheco, S. K. Showalter, W. J. Kolb, "Development of a Molten-Salt Thermocline Thermal Storage System for Parabolic Trough Plants", J. Solar Energy Eng. 124(2), 153-159, 2002. https://doi.org/10.1115/1.1464123 (Crossref record confirmed; not read; numbers taken from the secondary description above).
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, EUROfusion preprint WPBOP-CPR(17) 17230. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf
- [Barucca 2018] L. Barucca et al., "Status of EU DEMO heat transport and power conversion systems", Fusion Eng. Des. 136, 1557-1566, 2018. https://doi.org/10.1016/j.fusengdes.2018.05.057 (preprint read at https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_18520_submitted-4.pdf).
