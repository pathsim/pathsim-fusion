---
id: BoP-5
title: "SteamGenerator"
aka: "once-through, supercritical"
order: 50
status: notes
summary: "The steam generator turns high-pressure feedwater into steam for the turbine, using heat from the salt. 'Once-through' means water passes through the tubes a single time. There is no drum and no recirculation."
---
## What it is

The steam generator turns high-pressure feedwater into steam for the turbine, using heat from the salt. "Once-through" means water passes through the tubes a single time. There is no drum and no recirculation.

Hot salt and feedwater go in. Cooler salt and steam come out. In the reference plant, water enters at 320 C and leaves at 540 C and 250 bar [Colliva 2025]. At 250 bar water is above its critical pressure, so it never boils. It changes smoothly from liquid-like to gas-like.

That change is concentrated near the pseudo-critical temperature, about 385 C at 25 MPa. Within about ±25 C of it, density, specific heat and viscosity change sharply [Mokry 2010]. A model must therefore work in enthalpy, not temperature. The main choices are fixed nodes along the tube or zones with moving boundaries.

## L0 model

Static duty with prescribed outlet steam state. No states.

Inputs: salt stream (m_s, h_s,in), feedwater stream (m_w, h_w,in, p). Outputs: salt outlet, steam outlet.

$$
Q = \dot{m}_w\,(h_{steam}(T_{set}, p) - h_{w,in}), \qquad h_{s,out} = h_{s,in} - \frac{Q}{\dot{m}_s}
$$

::source[own construction]{status=own}

Plain energy balance. Alternatively fix the effectiveness as in BoP-4 L0.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| feedwater in / steam out | temperature | 320 C / 540 C (text); 360 C inlet in the GateCycle input table | [Colliva 2025] Sec. 3.1.1 and Table 3.2 (the two values differ in the source) |
| p | steam pressure | 250 bar | [Colliva 2025] |
| m_w | steam flow | 344 kg/s | [Colliva 2025] |
| Q | duty | 645 MW | [Colliva 2025] |
| cycle efficiency | net / gross | 46 % / 47.6 % | [Colliva 2025] Table 3.15 |
| T_pc | pseudo-critical temperature at 25 MPa | 384.9 C | [Mokry 2010] |

Own check: 645 MW / 344 kg/s gives an enthalpy rise of about 1875 kJ/kg.

Leaves out: all dynamics, the pinch near the pseudo-critical point, flow dependence.

## L1 model options

### L1-A: Fixed-node finite-volume enthalpy model

Idea: divide the tube into N nodes and solve an enthalpy balance in each, with water properties evaluated from (p, h). One pressure state for the whole tube. This is ThermoPower `Flow1DFV`, and it is what was used for a molten-salt once-through steam generator in a solar plant study [Maioli 2015].

States: p, h_2..h_N (water side); salt-side enthalpies; wall temperatures.

$$
A\,l\,\bar{\rho}_j \frac{d\tilde{h}_j}{dt} + \bar{w}_j (h_{j+1}-h_j) - A\,l\,\frac{dp}{dt} = Q_j
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\frac{dM_j}{dt} = A\,l\left(\overline{\frac{\partial\rho}{\partial h}}\bigg|_j \frac{d\tilde{h}_j}{dt} + \overline{\frac{\partial\rho}{\partial p}}\bigg|_j \frac{dp}{dt}\right), \qquad \sum_j \frac{dM_j}{dt} = \dot{m}_{in} - \dot{m}_{out}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

Both from the `Flow1DFV` equation section [ThermoPower source]. Water-side heat transfer at supercritical pressure:

$$
Nu_b = 0.023\,Re_b^{0.8} Pr_b^{0.4}
$$

::source[Colliva 2025, eq. 3.7]{status=verified}

$$
Nu_b = 0.0069\,Re_b^{0.9}\,\overline{Pr}_b^{0.66}\left(\frac{\rho_w}{\rho_b}\right)^{0.43}\left(1 + 2.4\,\frac{D}{x}\right)
$$

::source[Mokry 2010, eq. 3]{status=verified}

Dittus-Boelter form and the Bishop et al. correlation as printed in [Mokry 2010] (Eqs. 2 and 3); the Dittus-Boelter form was read as Eq. 3.7 of [Colliva 2025]. Bishop: fit ±15 %, obtained at 22.8-27.6 MPa, bulk temperature 282-527 C, mass flux 651-3662 kg/m2/s, heat flux 0.31-3.46 MW/m2. [Mokry 2010] states that Dittus-Boelter can give unrealistic results near the critical and pseudo-critical points.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | nodes | enough to resolve ±25 C around T_pc; not stated in sources | - |
| geometry | tubes / height / U | 4000 tubes, 18.3 m, 235 W/m2/K (double wall) | [Colliva 2025] Table 3.19 |
| water-side correlation used for ARC | - | Dittus-Boelter | [Colliva 2025] Eq. 3.7 |
| salt inlet (solar practice) | - | 565 C | [Maioli 2015] |
| ramp rates studied (solar) | load change | 10 MW in 15 min, up to 10 MW/min | [Maioli 2015] |
| ARC pulse-dwell result | water outlet steady / minimum | 829.4 K / 726.8 K at constant water flow | [Colliva 2025] Table 3.22 |

Adds over L0: correct handling of the property spike because the state is enthalpy; outlet temperature dynamics; steam mass storage and pressure dynamics.
Limitation: many nodes are needed around the pseudo-critical point; stiff; `Flow1DFV` assumes one-phase fluid and no flow reversal, and treats pressure as uniform.

### L1-B: Moving-boundary (zone) model

Idea: use a few zones whose lengths are states, instead of many fixed nodes. For subcritical boilers the zones are liquid, two-phase and vapour. The general formulation of [Jensen 2002] is a 7th-order model with those three regions (from the repository record; the paper text could not be extracted). At supercritical pressure there is no phase boundary; using a fixed enthalpy near the pseudo-critical point as the zone boundary is my own adaptation, not from a source.

States: zone lengths L_1, L_2; pressure; outlet enthalpy; one wall temperature per zone.

$$
\frac{d}{dt}\int_{0}^{L_1(t)} \rho A\, dz = \dot{m}_{in} - \dot{m}_{12} + \rho(L_1) A \frac{dL_1}{dt}
$$

::source[standard relation, no source read]{status=unverified}

Generic Leibniz-rule mass balance for a zone with a moving end (standard relation, source not opened).

Adds over L1-A: very few states; boundaries move smoothly, so no chattering as a front crosses node faces.
Limitation: zone switching is awkward at low load or start-up; pseudo-critical adaptation is unvalidated; equations were not verified from an opened text.

### L1-C: Three fixed sections with ε-NTU each (economiser / pseudo-critical / superheater)

Idea: split the unit into three lumped exchangers at fixed enthalpy cuts, each with its own mean properties and UA, each modelled as BoP-4 L1-B with one or two lumps. Own construction, motivated by the sectioned layout of salt steam generators (preheater, evaporator sections, superheater) in [Maioli 2015].

States: about two fluid and one wall temperature per section.

$$
Q_k = \varepsilon_k(NTU_k, C_r)\; C_{min,k}\,(T_{s,in,k} - T_{w,in,k}), \qquad \bar{c}_{p,k} = \frac{h_{out,k} - h_{in,k}}{T_{out,k} - T_{in,k}}
$$

::source[own construction, built on Lienhard 2024 Eq. 3.21]{status=own}

ε-NTU from [Lienhard 2024] Eq. 3.21; the enthalpy-averaged c_p is my device for the property spike.

Adds over L0: captures the pinch and part-load behaviour with under ten states.
Limitation: section boundaries are fixed while the real pseudo-critical zone moves with load.

Fusion-specific points: the pulsed source forces the unit through a large transient every cycle. In [Colliva 2025], holding water flow constant gives about 100 K swings in steam temperature; shaping the water flow steadies temperature but increases the power swing at the turbine. Salt freezing at 732 K against 593 K feedwater is a real constraint: the simulated FLiBe outlet reached 737 K.

Start with L1-A at modest N: it is directly documented in an open library and has been applied to a salt-heated once-through unit.

## Unverified leads

- Mokry et al. correlation for supercritical water (Nucl. Technol. 172 (2010) 60-70, DOI 10.13182/NT10-A10882): reported fit ±25 % for heat transfer coefficient (search snippet). Coefficients not confirmed.
- Jackson (2002) and Swenson (1965) correlations appear in [Mokry 2010] but the extracted text was garbled; not reproduced.
- Kim and Choi, "Dynamic simulation of the water-steam flow in a supercritical once-through boiler": 1-D cell model validated on a 500 MWe unit (search snippet only).
- Deteriorated heat transfer at high heat flux to mass flux ratio: mentioned in the supercritical literature; no criterion verified here.

## References

- [Colliva 2025] F. Colliva, PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo`, `Flow1DFV`. https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Maioli 2015] T. Maioli, "Dynamic analysis and control of a once through steam generator for a concentrated solar power plant", MSc thesis, Politecnico di Milano, 2014-2015 (supervisor F. Casella). https://www.politesi.polimi.it/retrieve/a81cb05b-c37d-616b-e053-1605fe0a889a/Dyn_sim_and_contr_of_a_OTSG_for_CSP_Maioli.pdf
- [Mokry 2010] S. Mokry, A. Farah, S. Gupta, K. King, I. Pioro, "Comparative study and advancement on a supercritical-water heat-transfer correlation for vertical bare tubes", 2nd Canada-China Joint Workshop on Supercritical Water-Cooled Reactors (CCSC-2010), Toronto, 2010. https://proceedings.cns-snc.ca/index.php/pcns/article/download/4222/4221/4257
- [Jensen 2002] J. M. Jensen, H. Tummescheit, "Moving boundary models for dynamic simulations of two-phase flows", Proc. 2nd Int. Modelica Conference, 2002, pp. 235-244. Record: https://lup.lub.lu.se/record/537723 (PDF downloaded, text not extractable).
- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
