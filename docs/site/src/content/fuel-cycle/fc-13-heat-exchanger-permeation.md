---
id: FC-13
title: "Heat exchanger permeation"
order: 130
status: notes
summary: "The heat exchanger moves blanket heat to the power cycle. Its tubes are thin, hot and have a huge area."
receives: "Primary fluid carrying the tritium that extraction left behind (FC-11)"
sends: "Most of the tritium back to the blanket with the primary fluid; a small part through the tube walls to the secondary side"
---
## What it is

The heat exchanger moves blanket heat to the power cycle. Its tubes are thin, hot and have a huge area. That makes them the main path for tritium into the secondary side [Rader 2018].

Primary fluid carrying leftover tritium goes in. Most tritium stays in the primary fluid and returns to the blanket. A small part permeates the tube walls into the secondary fluid or steam.

Tritium crosses a boundary layer in the primary fluid, dissolves in the tube metal, diffuses, and leaves the far surface. Any of these steps can limit the rate. Mitigation options are permeation barriers (oxide or tungsten layers) and double-wall tubes with a sweep gas or getter [Forsberg 2017]. For ARC, a double-walled exchanger with sweep gas is one assumed option [Meschini 2023].

## L1 candidates

A heat exchanger is, for tritium, a permeator with a coolant instead of vacuum on the far side [Rader 2018]. The FC-11 relations therefore carry over.

### Candidate A - Gas primary side: membrane flux with regime switch and PRF

**Idea.** For a helium primary coolant there is no liquid boundary-layer resistance. The wall flux is diffusion-limited or surface-limited, selected by the permeation parameter W. A permeation reduction factor (PRF) scales the diffusion-limited flux.

**State variables.** None in the exchanger itself (quasi-steady flux). The coolant HT partial pressure comes from the coolant node (FC-12).

**Equations.** Steam-generator permeation, diffusion-limited and surface-limited options, with secondary-side concentration neglected [Franza 2013, eqs. 3.23-3.24]:

$$
\Phi_{perm}^{SG}\Big|_{diff} = \frac{1}{PRF_{SG}} \, \frac{P_{SG}(T_{av,w}^{SG}) \, A_{perm}^{SG}}{\Delta x_{SG}} \, \sqrt{p_{HT}^{c}}
$$

::source[Franza 2013, eq. 3.23]{status=verified}

$$
\Phi_{perm}^{SG}\Big|_{surf} = \frac{\sigma k_2^{SG}(T_{av,w}^{SG}) \left( K_S^{SG}(T_{av,w}^{SG}) \right)^2 A_{perm}^{SG}}{2} \, p_{HT}^{c}
$$

::source[Franza 2013, eq. 3.24]{status=verified}

General steady flux for any W, gas-solid-gas wall with vacuum downstream and equal recombination constants on both faces [Alberghi 2022, p. 2 and eqs. 6, 8-10]. Fluxes are scaled by D K_s sqrt(p_g) / t:

$$
W = \frac{K_r K_s \, t \, \sqrt{p_g}}{D}
$$

::source[Alberghi 2022, p. 2, defined in the text (PoliTO postprint)]{status=verified}

$$
W^2 c^{*4} + 2 W c^{*3} + 2 c^{*2} = 1
$$

::source[Alberghi 2022, eq. 8 (PoliTO postprint)]{status=verified}

$$
J^* = W c^{*2}
$$

::source[Alberghi 2022, eq. 6 (PoliTO postprint)]{status=verified}

$$
J^* = \tfrac{1}{2} W \quad (W \ll 1)
$$

::source[Alberghi 2022, eq. 9 (PoliTO postprint)]{status=verified}

$$
J^* = 1 \quad (W \gg 1)
$$

::source[Alberghi 2022, eq. 10 (PoliTO postprint)]{status=verified}

Here c* is the dimensionless downstream-face concentration.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| W bounds | surface-limited below about 7e-2; diffusion-limited above about 4e2 | - | [Alberghi 2022] |
| PRF | permeation reduction factor, oxide layer on helium channels | 10 used; 1-100 in earlier assessments | [Franza 2013] |
| SG regime | assumed for oxidised steam-generator tubes | surface-limited | [Franza 2013, Table 4-3] |
| p_HT | allowed HT pressure in EU-DEMO helium coolant | 0.04 Pa | [Narcisi 2024] |
| tau_HX | L0 heat-exchanger residence time, ARC, for comparison | 1000 s | [Meschini 2023, Table 4] |

**What it shows that a residence time cannot.** Losses scale with p^0.5 or with p depending on regime. That decides whether adding H2 to the coolant or lowering the tritium level is effective. Franza notes that applying a PRF to a surface-limited model has no physical meaning; the model makes this explicit [Franza 2013].

**Main limitation.** One wall temperature for the whole exchanger, although permeability varies strongly along a real unit. The origin of W as the regime parameter is [Ali-Khan 1978], as cited by Alberghi; I did not read that paper.

### Candidate B - Liquid primary side: tube bank with series resistance (PbLi or FLiBe)

**Idea.** Add the liquid boundary layer and the solubility jump to the wall. Integrating along the tube gives the fraction of incoming tritium lost to the secondary side, in closed form. Using the vacuum-permeator solutions for a heat exchanger is **my own transfer**, valid while the secondary-side tritium pressure is negligible.

**State variables.** None for the loss fraction (algebraic); optional hold-up inventory with transit time L/v.

**Equations, Sieverts liquid (PbLi)** [Humrickhouse 2015, eqs. 8, 9, 19, 20]:

$$
J = K_T C_B \frac{\zeta}{1 + \zeta}
$$

::source[Humrickhouse 2015, eq. 8 (INL preprint)]{status=verified}

$$
\zeta = \frac{2 \Phi_s}{K_T K_l \, d \ln(d_o / d)}
$$

::source[Humrickhouse 2015, eq. 9 (INL preprint)]{status=verified}

$$
f_{perm} = 1 - \exp\left( - \frac{\tau \zeta}{1 + \zeta} \right)
$$

::source[Humrickhouse 2015, eq. 19 (INL preprint)]{status=verified}

$$
\tau = \frac{4 K_T L}{v d}
$$

::source[Humrickhouse 2015, eq. 20 (INL preprint)]{status=verified}

Limits [Humrickhouse 2015, eqs. 10, 12]: liquid-limited J = K_T C_B for large zeta; wall-limited for small zeta:

$$
J = \frac{2 \Phi_s}{K_l \, d \ln(d_o / d)} \, C_B
$$

::source[Humrickhouse 2015, eq. 12 (INL preprint)]{status=verified}

**Equations, Henry liquid (FLiBe)** [Rader 2018, eqs. 9-11, 15, 18, 19; the first is the left-hand equality of eq. 9]:

$$
J = K_T \left( C_B - C_{w,l} \right)
$$

::source[Rader 2018, eq. 9 (OSTI accepted manuscript)]{status=verified}

$$
C_{w,l} = C_B + \alpha \left( 2 - 2 \sqrt{\frac{C_B}{\alpha} + 1} \right)
$$

::source[Rader 2018, eq. 10 (OSTI accepted manuscript)]{status=verified}

$$
\alpha = \frac{1}{K_h} \left( \frac{D_s K_s}{K_T \, d \ln(d_o / d)} \right)^2
$$

::source[Rader 2018, eq. 11 (OSTI accepted manuscript)]{status=verified}

$$
\xi = \frac{\alpha}{C_0}
$$

::source[Rader 2018, eq. 15 (OSTI accepted manuscript)]{status=verified}

$$
f_{perm} = 1 - e^{-\tau} \quad (\xi \gg 1)
$$

::source[Rader 2018, eq. 18 (OSTI accepted manuscript)]{status=verified}

$$
f_{perm} = 1 - \left( 1 - \tau \sqrt{\xi} \right)^2 \quad (\sqrt{\xi} \ll 1, \ \tau < 1/\sqrt{\xi})
$$

::source[Rader 2018, eq. 19 (OSTI accepted manuscript)]{status=verified}

**Liquid-side coefficient** [Humrickhouse 2015, eqs. 22, 23]:

$$
\mathrm{Sh} = \frac{d K_T}{D_l} = \alpha_c \, \mathrm{Re}^{\beta} \, \mathrm{Sc}^{\gamma}
$$

::source[Humrickhouse 2015, eqs. 22, 23 (INL preprint)]{status=verified}

**Surface limit and barriers.** With a recombination-limited outer surface, the local flux for plane geometry becomes [Alberghi 2022, eqs. 28, 32], scaled by D K_{s,s} sqrt(p_l) / t:

$$
J^* = \frac{\left( \sqrt{1 + 4 W (\zeta + 1)} - 1 \right)^2}{4 W (\zeta + 1)^2}
$$

::source[Alberghi 2022, eq. 32 (PoliTO postprint)]{status=verified}

$$
\zeta = \frac{D}{K_t} \frac{K_{s,s}}{K_{s,l}} \frac{1}{t}
$$

::source[Alberghi 2022, eq. 28 (PoliTO postprint)]{status=verified}

A barrier enters the diffusion-limited branch by replacing Phi_s with Phi_s / PRF. This is **my own combination** of the PRF definition in [Franza 2013] with the zeta of [Humrickhouse 2015]; zeta then falls by the same factor.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| alpha_c, beta, gamma | Sherwood coefficients, turbulent tube flow | 0.023, 0.83, 1/3 (Linton-Sherwood); 0.0096, 0.913, 0.346 (Harriott-Hamilton, 430 < Sc < 100000) | [Humrickhouse 2015, Table I] |
| Phi_s (RAFM) | wall permeability | 8.72e-8 exp(-41800/RT) mol m-1 s-1 Pa-0.5 | [Humrickhouse 2015, eq. 28] |
| K_l, D_l (PbLi) | bounds, see FC-10 table | 1.26e-3 exp(-1350/RT) to 5.86e-2 mol m-3 Pa-0.5 | [Humrickhouse 2015, Table II] |
| FLiBe / nickel properties | K_h, D_l, K_s, D_s, rho, mu | see FC-10 table | [Rader 2018, Table II] |
| FLiBe tube example | d = 25.4 mm, wall 0.25 mm, v = 2.5 m/s, 973.15 K | Re = 20616, Sc = 595, Sh = 837, K_T = 0.171 mm/s, xi = 174 | [Rader 2018, Table III] |
| PbLi tube example | d = 10 mm, wall 0.5 mm, v = 1.768 m/s, 743.15 K | Re = 1.385e5, Sc = 40.35, Sh = 1310, K_T = 0.414 mm/s, zeta = 0.503 | [Rader 2018, Table III] |
| size reference | PWR steam generator: about 15000 tubes of 20.74 m | - | [Humrickhouse 2015, Table III] |
| W, zeta regime map | liquid-limited if zeta well above 1 and W above 1/zeta | - | [Alberghi 2022, Table 1] |

**What it shows that a residence time cannot.** The lost fraction depends on flow speed, tube size, temperature and wall material. For FLiBe the example gives xi = 174, so the salt boundary layer limits the loss and a barrier helps little until PRF is large. For PbLi the regime depends on which solubility data are right [Humrickhouse 2015]. The model also shows the trade stated by Humrickhouse: properties that make extraction easy make exchanger losses high.

**Main limitation.** Secondary-side back-pressure is zero. Isothermal tube. Tube-side turbulent correlations only, so shell-side or printed-circuit geometries need other correlations. Barrier performance in large systems is much poorer than laboratory values because of microcracks [Forsberg 2017].

### Candidate C - Double-wall tube with swept annulus

**Idea.** Two walls in series with a swept gap between them. The gap is a third well-mixed node whose tritium is carried to detritiation. No ready 0-D model was found; this is **my own construction** from the wall-flux relations above.

**State variable.** Tritium partial pressure p_gap in the annulus (gas amount n_gap).

**Equations (own construction).** Inner-wall flux J_1 from candidate B with back-pressure neglected. Outer wall from the diffusion-limited form of [Franza 2013, eq. 3.23]:

$$
\frac{dn_{gap}}{dt} = A_1 J_1(C_B) - \frac{P_2 A_2}{PRF_2 \, \Delta x_2} \sqrt{p_{gap}} - \dot n_{sweep} \, \frac{p_{gap}}{p_{tot}}
$$

::source[own construction, built on Franza 2013 eq. 3.23]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| sweep options | vacuum, solid getter, or flowing fluid in the gap | qualitative | [Forsberg 2017] |
| HX to detritiation path | present in the ARC fuel-cycle layout if the exchanger has active removal | qualitative | [Meschini 2023] |

**What it shows that a residence time cannot.** The split of permeated tritium between recovered sweep stream and true loss, as a function of sweep rate.

**Main limitation.** No published validation or parameter set located. Extra wall adds a temperature drop that the tritium model does not see [Forsberg 2017].

**Recommendation.** Start with candidate B, because the reference plant has a liquid primary side and the closed forms for PbLi and FLiBe already exist and are numerically verified.

## Unverified leads

- Stempien, Ballinger, Forsberg, TRIDENT, Nucl. Eng. Des. 310, 258-272 (2016), https://doi.org/10.1016/j.nucengdes.2016.10.051: record confirmed. I recall it treats FHR heat-exchanger permeation with Sherwood correlations and Henry/Sieverts interfaces, but the full text was not read.
- Fuerst, Taylor, Humrickhouse, INL/EXT-21-63108 (2021), https://www.osti.gov/servlets/purl/1777267: downloaded but unreadable text layer. Search results say it reports hydrogen and deuterium permeation through Hastelloy N.
- Causey, Karnesky, San Marchi, "Tritium barriers and tritium diffusion in fusion reactors", Comprehensive Nuclear Materials 4, 511-549 (2012): seen only in the Rader 2018 reference list. It is the usual source for barrier PRF values; none were taken from it.
- Measured PRF values for specific coatings (alumina, erbia, aluminide) were not checked in this session.
- A Sherwood correlation for shell-side or compact (printed-circuit) exchangers in molten salt was not searched.
- The Ohio State double-wall exchanger tritium code mentioned in Forsberg 2017 may be a ready model for candidate C; its publication was not located.

## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (full text read as preprint INL/CON-14-32207, https://www.osti.gov/servlets/purl/1236843; equation numbers may differ from the journal version)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (full text read as accepted manuscript, https://www.osti.gov/servlets/purl/1454407; equation numbers may differ from the journal version)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083 (full text read as postprint, https://iris.polito.it/handle/11583/2957914; equation numbers may differ from the journal version)
- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Forsberg 2017] C. Forsberg, S. Lam, D. Carpenter, D. Whyte, R. Scarlat, C. Contescu, L. Wei, J. Stempien, et al. Tritium control and capture in salt-cooled fission and fusion reactors: status, challenges, and path forward. Nuclear Technology 197, 119-139 (2017). https://doi.org/10.13182/NT16-101 (read at https://www.osti.gov/pages/servlets/purl/1394392)
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Narcisi 2024] V. Narcisi, A. Santucci. Analysis of the integral zeolite molecular sieve process for helium CPS application. Fusion Engineering and Design 202, 114321 (2024). Read at https://iris.enea.it/bitstream/20.500.12079/82808/1/Analysis%20of%20the%20integral%20zeolite%20molecular%20sieve%20process%20for%20helium%20CPS%20application.pdf
- [Ali-Khan 1978] I. Ali-Khan, K.J. Dietz, F.G. Waelbroeck, P. Wienhold. The rate of hydrogen release out of clean metallic surfaces. Journal of Nuclear Materials 76-77, 337-343 (1978). https://doi.org/10.1016/0022-3115(78)90167-8 (record only; cited via Alberghi 2022)
- [Urgorri 2017] F.R. Urgorri, C. Moreno, E. Carella, D. Rapisarda, I. Fernandez-Berceruelo, I. Palermo, A. Ibarra. Tritium transport modeling at system level for the EUROfusion dual coolant lithium-lead breeding blanket. Nuclear Fusion 57, 116045 (2017). https://doi.org/10.1088/1741-4326/aa7f9d (models the heat exchanger as a steel membrane between PbLi and water; publisher page)
