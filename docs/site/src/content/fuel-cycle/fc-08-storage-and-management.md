---
id: FC-8
title: "Storage and management / storage and delivery system"
aka: "SDS"
order: 80
status: notes
summary: "The storage and delivery system holds the plant's tritium and deuterium reserve and supplies gas to fuelling on demand. It holds the start-up inventory and the tritium later exported to new plants."
receives: "Hydrogen isotopes from isotope separation and exhaust processing (FC-6, FC-5)"
sends: "Gas of set composition and flow rate to fuelling (FC-2)"
---
## What it is

The storage and delivery system holds the plant's tritium and deuterium reserve and supplies gas to fuelling on demand. It holds the start-up inventory and the tritium later exported to new plants [Meschini 2023]. In ITER it receives product from isotope separation and exhaust processing and delivers set compositions and flow rates [ITER PDD 2001].

Hydrogen isotopes go in as gas and come out as gas. Between those steps they sit as a solid metal hydride at very low pressure [Shugard 2010]. Helium-3 from tritium decay builds up in the beds and must be removed periodically [ITER PDD 2001]. Decay heat allows the stored tritium to be measured by in-bed calorimetry [ITER PDD 2001; Beloglazov 2008].

The beds contain a getter metal that absorbs hydrogen when cool and releases it when heated. Depleted uranium is the classic choice: below 0.1 Pa at room temperature, above 1 bar at 400-450 C [Shugard 2010]. ZrCo was proposed as a non-nuclear, less pyrophoric substitute and became the ITER reference material [Nagasaki 1986, from abstract; ITER PDD 2001]. ZrCo can disproportionate into ZrCo2 and ZrH2 at high temperature and hydrogen pressure [Konishi 1994, from abstract]. EU-DEMO stores outer-loop product on depleted-uranium beds and keeps the inner loop in gas vessels [Schwenzer 2024].

## L1 candidates

Published bed models are 3-D transient heat and mass transfer simulations [Kyoung 2015; Yun 2020, from abstract]. I found no published lumped bed model with a full parameter set. Candidate A assembles one from confirmed relations and is labelled where it is my own construction. Candidate B is a published control-oriented simplification.

### Candidate A: lumped thermal hydride bed with van 't Hoff equilibrium

Idea: one bed is a solid hold-up, a small gas hold-up and one temperature. The equilibrium pressure follows the van 't Hoff relation, and exchange between gas and solid is first-order in the pressure difference. Heating raises the equilibrium pressure and drives gas out.

State variables: hydrogen atoms in the solid n_s (per isotope if needed), gas pressure p in the bed free volume, bed temperature T, accumulated helium-3 n_He.

Plateau pressure of uranium hydride [Shugard 2010, quoting Mallet via Manchester's review]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4590}{T\,(\mathrm{K})} + 11.52
$$

::source[Shugard 2010, not read]{status=unverified}

Least-squares fits to the literature data for uranium, absorption branch [Shugard 2010]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4701}{T\,(\mathrm{K})} + 11.81
$$

::source[Shugard 2010, not read]{status=unverified}

Desorption branch [Shugard 2010]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4216}{T\,(\mathrm{K})} + 11.08
$$

::source[Shugard 2010, not read]{status=unverified}

Generic van 't Hoff form for other getters such as ZrCo [Schwenzer 2024, eq. 4.18], printed there with constants a and b and the pressure in Pa; [Kyoung 2015, eq. 17] writes the reference pressure explicitly (1 bar). For the reference pressure of the ZrCo data see the table:

$$
\ln\!\left(\frac{p^{*}}{p_{\mathrm{ref}}}\right) = -\frac{\Delta H}{R T} + \frac{\Delta S}{R}
$$

::source[Schwenzer 2024, eq. 4.18]{status=verified}

Exchange rate between gas and solid, the first-order law used for hydride columns in [Schwenzer 2024, eq. 4.22], applied here to the whole bed:

$$
\Phi = k\,V_{\mathrm{bed}}\left(p - p^{*}(T)\right)
$$

::source[own construction, built on Schwenzer 2024 eq. 4.22]{status=own}

Solid hold-up of tritium (own construction; absorption positive, decay removes tritium):

$$
\frac{dn_{s,T}}{dt} = 2\,\Phi_{T_2} - \lambda\,n_{s,T}
$$

::source[own construction]{status=own}

Gas hold-up in the bed free volume, ideal gas as in the gas-volume model of [Schwenzer 2024, section 4.3.7] (balance is my own):

$$
\frac{V_g}{R T}\,\frac{dp}{dt} = F_{\mathrm{in}} - F_{\mathrm{out}} - \Phi
$$

::source[own construction, built on Schwenzer 2024 section 4.3.7]{status=own}

Lumped energy balance (own construction; Delta H is the heat released per mole of gas absorbed):

$$
C_{\mathrm{bed}}\,\frac{dT}{dt} = Q_{\mathrm{heater}} + \Delta H\,\Phi + q_{\mathrm{decay}}\,n_{T_2} - UA\left(T - T_{\mathrm{amb}}\right)
$$

::source[own construction]{status=own}

Helium-3 born in the bed and the part released to the gas phase (own construction; f_rel is an empirical release fraction):

$$
\frac{dn_{He}}{dt} = \lambda\,n_{s,T}, \qquad \dot n_{He,\mathrm{gas}} = f_{\mathrm{rel}}\,\lambda\,n_{s,T}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| p* (U, 300 K) | room-temperature plateau pressure | below 0.1 Pa | [Shugard 2010] |
| T_del (U) | delivery temperature | 400-450 C gives more than 1e5 Pa | [Shugard 2010] |
| - | U isotope effect | UD3 dissociation pressure about twice UH3 at 400 C; separation factor 1.3 | [Shugard 2010] |
| - | U stoichiometry and swelling | 2U + 3H2 -> 2UH3; about 75 % volume expansion; breaks into sub-micron powder | [Shugard 2010] |
| k_des (U) | decomposition rate constant | Arrhenius, E_a = 18.9 +/- 1.8 kcal/mol, pre-factor 1860 min^-1; the rate expression itself was garbled in my extraction | [Shugard 2010] |
| Delta H, Delta S (ZrCo) | desorption enthalpy and entropy | 83.7 +/- 3.9 kJ/mol H2; 122 +/- 4 J/mol H2/K, from isotherms at 524-624 K | [Jat 2013] |
| p_ref (ZrCo) | reference pressure | 1 bar; not stated in the paper, but its plateau fit log10(P/Pa) = -4369.4/T + 11.39 gives 122 J/mol/K only with a 1 bar reference (own check). It gives about 0.75 bar at 673 K and about 6e-4 Pa at 300 K | own evaluation of [Jat 2013, eq. 1] |
| - | ZrCo against U | ZrCo plateau pressures one to two orders above uranium between 130 and 400 C, with strong hysteresis | [Nagasaki 1986, from abstract] |
| - | ZrCo disproportionation | forms ZrCo2 + ZrH2; reversed in vacuum above 500 C in several hours; ITER quotes reproportionation at 450 C | [Konishi 1994, from abstract]; [ITER PDD 2001] |
| m_bed | tritium per bed | 70 g T2 limit (ITER, 2008); below 100 g in the 2001 design | [Beloglazov 2008]; [ITER PDD 2001] |
| F_del | design delivery rate per bed | 20 Pa m^3/s | [ITER PDD 2001] |
| - | ITER fuelling demand | 200 Pa m^3/s total in the analysed pulse cases | [ITER PDD 2001] |
| - | long-term storage capacity, ITER | 1000 g, about 200 mol at 90 % tritium | [ITER PDD 2001] |
| m_U | uranium for a 70 g bed | 1.86 kg depleted uranium in a copper-foam bed | [Yun 2020, from abstract] |
| q_decay | tritium decay heat | 1.95 W per mol T2 (0.32 W/g and about 23 W for a 70 g bed, my arithmetic) | [Schwenzer 2024] citing [Pillinger 1961] |
| - | calorimetry accuracy | 3 % within a shift, 1 % over longer periods; requirement 1 g | [ITER PDD 2001]; [Beloglazov 2008] |
| - | isotopic drift during delivery | within about 2 % | [ITER PDD 2001] |
| f_rel (U) | helium-3 release fraction | below 2 % for the first 280 days, then rising toward the generation rate by about 1000 days | [Shugard 2010] citing Malinowski and Coronado |
| k | bed-scale rate coefficient | not found; fit so that a heated full bed delivers the design rate | - |
| C_bed, UA | heat capacity and heat loss | not found; take from a bed design | - |

What it shows that a residence time cannot: delivery is limited by heating time and by the pressure the hydride can generate, not by a fixed time constant. The model gives the temperature needed for a demanded flow, the fall in delivery rate as the bed empties off the plateau, the standby pressure, and the heat a loaded bed must reject. It tracks helium-3 that will blanket the bed or pressurise a sealed one. Pump capacity and pre-heating conditions affect the real desorption rate [Kang 2015, from abstract], and this model can represent both.

Main limitation: one temperature for the whole bed. Real beds are limited by internal heat conduction, which is why the published models are 3-D [Kyoung 2015; Yun 2020]. The plateau is taken as flat; ZrCo isotherms slope significantly [Beloglazov 2008]. Hysteresis needs separate absorption and desorption constants. The rate coefficient has to be fitted.

### Candidate B: first-order delivery lag with inventory integrator

Idea: the bed answers a flow demand with a first-order lag, because chemisorption is taken to follow first-order kinetics [Gómez-Pérez 2026]. The inventory is the integral of what went in and out. This is the hydride-bed actuator model of a published control study.

State variables: delivered molar flow n_dot, bed inventory I.

Transfer function from demand U to delivered flow [Gómez-Pérez 2026, eqs. 14-15]:

$$
N(s) = \frac{\kappa}{\tau s + 1}\,U(s)
$$

::source[Gómez-Pérez 2026, eq. 15]{status=verified}

Inventory bookkeeping (own construction, L0 form without an outflow time constant):

$$
\frac{dI}{dt} = \dot m_{\mathrm{in}} - \dot m_{\mathrm{del}} - \lambda I
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| kappa | steady-state gain | 1 for a bed that meets its demand (my assumption) | - |
| tau | delivery time constant | not tabulated in the text I read; identified from [Schwenzer 2024] according to the authors | [Gómez-Pérez 2026] |
| F_del,max | saturation of the delivered flow | 20 Pa m^3/s per bed | [ITER PDD 2001] |
| m_bed | capacity limit per bed | 70 g T2 | [Beloglazov 2008] |
| - | make-up flow in the EU-DEMO simulator | 0.05 mol/s, on-off between 0.7 bar and the upper threshold | [Schwenzer 2024, Table A.1] |

What it shows that a residence time cannot: delivery follows demand rather than inventory, with a finite response time and a rate limit. Number of beds on line and bed switching can be added as logic.

Main limitation: no thermodynamics. It cannot say whether a bed can reach the required pressure, and it has no temperature, no decay heat and no helium-3.

### Which to start with

Start with Candidate A, because the van 't Hoff relation and decay heat are the physics that make a getter bed differ from a tank, and the constants for uranium are published.

## Unverified leads

- Tritium decay constant: no source opened in this session printed the half-life (I recall about 12.3 years). Take lambda from the existing L0 library.
- Uranium constants in [Schwenzer 2024, Table B.8] (35.05 kJ/mol and 92.12 J/mol/K, one value for all isotopes) do not reproduce the Shugard pressures in any reading I tried. I did not use them.
- ZrCo activation energy for hydrogen absorption of 120 +/- 5 kJ/mol H2 at 544-603 K is confirmed in [Jat 2013] (abstract and conclusions), from fits of constant-volume kinetic data. Not used above.
- ZrCo helium-3 behaviour: search snippets of Fusion Technology papers from the 1990s reported release fractions under 3 % over 18 months and a threefold rise in equilibrium pressure after three years of ageing. I did not open the papers or identify authors.
- Uranium tritide: a snippet reported about 5 % early helium release and accelerated release from about 0.24 He/U in a 6.7-year study. Source not identified.
- M. Devillers, M. Sirch, S. Bredendiek-Kämper, R.-D. Penzhorn, "Characterization of the ZrCo-hydrogen system in view of its use for tritium storage", Chemistry of Materials 2, 255-262 (1990), is the likely primary source for ZrCo isotherm constants. Seen only in a reference list.
- A Bekris and Sirch paper reportedly advises against ZrCo for the ITER tritium plant. Snippet only; citation not confirmed.
- A 2004 lecture slide set (Cristescu, Erice) reportedly lists about 20 ZrCo beds of nominally 100 g each for ITER. Not opened.
- I recall that the later ITER SDS design moved from ZrCo to depleted uranium, with Korea responsible for the system. A search result confirmed Korean design responsibility and uranium-bed modelling for a 70 g bed [Yun 2020], but I found no statement of the final material choice.
- Longhurst's air-ingress tests on uranium beds are summarised in [Shugard 2010]; the original report was not opened.

## References

- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Shugard 2010] A. D. Shugard, C. R. Tewell, D. F. Cowgill, R. D. Kolasinski, "Uranium for hydrogen storage applications: a materials science perspective", Sandia National Laboratories, SAND2010-5195 (2010). https://doi.org/10.2172/993617 (full text read)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [Gómez-Pérez 2026] C. A. Gómez-Pérez, M. van Berkel, L. Özkan, "Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO", arXiv:2607.10866 (2026). https://arxiv.org/abs/2607.10866 (preprint, full text read)
- [Beloglazov 2008] S. Beloglazov, M. Glugla, E. Fanghänel, A. Perevezentsev, R. Wagner, "Performance of a Full-Scale ITER Metal Hydride Storage Bed in Comparison with Requirements", Fusion Science and Technology 54(1), 22-26 (2008). https://doi.org/10.13182/FST08-A1757 (full text read)
- [Jat 2013] R. A. Jat, S. C. Parida, J. Nuwad et al., "Hydrogen sorption-desorption studies on ZrCo-hydrogen system", Journal of Thermal Analysis and Calorimetry 112, 37-43 (2013). https://doi.org/10.1007/s10973-012-2783-7 (full text read)
- [Nagasaki 1986] T. Nagasaki, S. Konishi, H. Katsuta, Y. Naruse, "A Zirconium-Cobalt Compound as the Material for a Reversible Tritium Getter", Fusion Science and Technology 9(3), 506-509 (1986). https://doi.org/10.13182/FST86-A24739 (abstract only)
- [Konishi 1994] S. Konishi, T. Nagasaki, T. Hayashi, K. Okuno, "Improvements in ZrCo Based Tritium Storage Media", Fusion Science and Technology 26(3), 668-672 (1994). https://doi.org/10.13182/FST94-A40234 (abstract only)
- [Kyoung 2015] S. Kyoung, H. Yoo, H. Ju, "Numerical Comparison of Hydrogen Desorption Behaviors of Metal Hydride Beds Based on Uranium and on Zirconium-Cobalt", Fusion Science and Technology 67(2), 394-399 (2015). https://doi.org/10.13182/FST14-T37 (full text read)
- [Kang 2015] H. G. Kang, S. H. Yun, D. Chung, Y. H. Oh, M. H. Chang, S. Cho, H. Chung, K. M. Song, "Effect of delivery condition on desorption rate of ZrCo metal hydride bed for fusion fuel cycle", Fusion Science and Technology 67(2) (2015). https://doi.org/10.13182/FST14-T38 (abstract only)
- [Yun 2020] S. Yun, G. Gwak, M. Ghasemi, J. Choi, H. Ju, "Analyzing hydriding performance in full-scale depleted uranium beds", Energy 193 (2020). https://doi.org/10.1016/j.energy.2019.116742 (abstract only)
- [Pillinger 1961] W. L. Pillinger, J. J. Hentges, J. A. Blair, "Tritium Decay Energy", Physical Review 121, 232 (1961). https://doi.org/10.1103/PhysRev.121.232 (not opened; value as quoted in Schwenzer 2024)
