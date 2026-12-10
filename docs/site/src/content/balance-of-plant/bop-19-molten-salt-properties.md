---
id: BoP-19
title: "MoltenSaltProperties"
aka: "FLiBe, with PbLi and helium for comparison"
order: 190
status: notes
summary: "Every thermal-fluid block needs fluid properties. Density sets mass and expansion."
---
## What it is

Every thermal-fluid block needs fluid properties. Density sets mass and expansion. Heat capacity links enthalpy to temperature. Viscosity and thermal conductivity set pressure drop and heat transfer.

Temperature (and for gases pressure) goes in. Density, specific heat, conductivity, viscosity and specific enthalpy come out. For a liquid salt at low pressure, pressure dependence is ignored.

FLiBe is the mixture 2LiF-BeF2 (about 67-33 mol %). Its data come mostly from the Oak Ridge molten salt programme of the 1950s to 1970s. Density is known to a few percent. Viscosity and thermal conductivity are much less certain, and that uncertainty passes straight into heat transfer predictions [Britsch 2019]. Lead-lithium (PbLi) and helium are the main alternative fusion coolants.

## L0 model

Constant properties. No states.

Inputs: none. Outputs: ρ, c_p, k, μ; enthalpy from constant c_p.

$$
h(T) = c_p\,(T - T_{ref}), \qquad T(h) = T_{ref} + h/c_p
$$

::source[own construction]{status=own}

| Symbol | Meaning | Value | Source |
|---|---|---|---|
| ρ | FLiBe density | 1940 kg/m3 | [Sorbom 2015] Table 5 (at 950 K); [Williams 2006] (700 C) |
| c_p | specific heat | 2.4 kJ/kg/K (2414 J/kg/K) | [Sorbom 2015]; [Sohal 2013] Table 1.1 |
| k | thermal conductivity | 1.0 W/m/K | [Sorbom 2015]; [Williams 2006] |
| μ | viscosity | 6 mPa s (ARC papers); 5.6 mPa s at 700 C | [Sorbom 2015]; [Williams 2006] |
| Pr | Prandtl number | 13.5 at 700 C | [Williams 2006] |
| T_freeze | melting point | 732 K (733 K; 460 C) | [Kuang 2018] Table 9; [Sohal 2013]; [Williams 2006] |
| T_boil | boiling point, 1 atm | 1700 K | [Kuang 2018] Table 9 |
| σ_el | electrical conductivity | 251 per ohm-metre | [Kuang 2018] Table 9 |

Leaves out: the factor-of-two change of viscosity across the 800-908 K loop; thermal expansion (needed for the pressuriser and natural circulation).

## L1 model options

### L1-A: FLiBe temperature-dependent correlations (INL / ORNL compilation)

Idea: simple closed-form fits in temperature, as collected in the INL engineering database [Sohal 2013] from Janz, Cantor and Williams.

States: none (algebraic functions of T in K).

$$
\rho = 2413 - 0.488\,T \quad [\mathrm{kg/m^3}], \qquad 800 \le T \le 1080\ \mathrm{K}
$$

::source[Sohal 2013, eq. 2.13]{status=verified}

$$
\mu = 0.000116\,\exp(3755/T) \quad [\mathrm{Pa\,s}], \qquad 873 \le T \le 1073\ \mathrm{K}
$$

::source[Sohal 2013, eq. 2.18]{status=verified}

$$
k = 0.629697 + 0.0005\,T \quad [\mathrm{W/m/K}]
$$

::source[Sohal 2013, eq. 2.21]{status=verified}

$$
c_p \approx 2350\text{ to }2416 \quad [\mathrm{J/kg/K}], \ \text{taken constant}
$$

::source[Sohal 2013, Sec. 2.1.2, values in the text (no equation); taking it constant is our choice]{status=verified}

Eqs. 2.13, 2.18 and 2.21 and the heat-capacity discussion of [Sohal 2013, Sec. 2.1.2]. Alternative density fits listed there: 2415.6 - 0.49072 T (Zaghloul, fitted from melting to critical point) and a two-slope fit from Ignat'ev (2518 - 0.406 T below 973 K).

| Property | Stated uncertainty or caveat | Source |
|---|---|---|
| ρ | "to an accuracy better than 5 %" for the additive-volume estimate method | [Williams 2006] Sec. 2 |
| ρ | best reported uncertainty 2 %, Cantor 1968 | [Romatoski 2017], search snippet |
| c_p | Dulong-Petit estimate accurate only to ±20 % (±10 % for BeF2 salts); estimate 2397.7 vs measured 2415.8 J/kg/K at 973 K; plot shows constant value 600-1200 K | [Sohal 2013]; [Williams 2006] |
| μ | older measurements within ±20 % | [Williams 2006] Sec. 2.2.1 |
| k | [Sohal 2013] gives the fit range as 500-650 K, which is below the melting point, so treat the slope as an estimate; single measured point 1.0 W/m/K at 873 K (fit gives 1.066) | [Sohal 2013] |
| k | "the most difficult fluid property to measure"; early values were up to four times too high | [Williams 2006] Sec. 2.2.2 |
| overall | recommended uncertainties for fluoride salt properties range 2 to 20 % | [Romatoski 2017], abstract |
| effect on Nusselt number | -2.5 to +3.1 % typical, ±9 % worst case for FLiBe at 1000 K | [Sohal 2013] Tables 2.1, 2.2 |

Own evaluation of the fits: at 800 K, ρ = 2023 kg/m3 and μ = 12.7 mPa s (extrapolated below the stated 873 K range); at 908 K, ρ = 1970 kg/m3 and μ = 7.3 mPa s; at 973 K, μ = 5.5 mPa s, matching the tabulated 5.6 mPa s.

Note on a discrepancy: the viscosity line in the extracted text of [Williams 2006] reads μ = (0.0116) exp[3755/T] in cP, which gives 0.55 cP at 973 K, a factor of ten below that report's own table (5.6 cP). The [Sohal 2013] form (0.116 cP, i.e. 0.000116 Pa s) is the consistent one.

Adds over L0: thermal expansion; viscosity variation around the loop; consistent Re and Pr.
Limitation: the ARC cold leg (800 K) is below the stated viscosity range; c_p and k are effectively constants; composition and impurity effects ignored.

### L1-B: PbLi (lead-lithium eutectic) correlations

Idea: same structure for the liquid-metal breeder used in WCLL/DCLL blankets. Correlations suggested "provisionally" by a EUROfusion review [Martelli 2019].

$$
\rho = 10520.35 - 1.19051\,T \quad [\mathrm{kg/m^3}], \qquad 508\text{-}880\ \mathrm{K}
$$

::source[Martelli 2019, eq. 3 and Table 1]{status=verified}

$$
c_p = 0.195 - 9.116\times10^{-6}\,T \quad [\mathrm{J/g/K}], \qquad 508\text{-}800\ \mathrm{K}
$$

::source[Martelli 2019, eq. 4 and Table 1]{status=verified}

$$
\lambda = 0.1451 + 1.9631\times10^{-4}\,T_{[^\circ\mathrm{C}]} \quad [\mathrm{W/cm/K}], \qquad 508\text{-}873\ \mathrm{K}
$$

::source[Martelli 2019, eq. 7 and Table 1]{status=verified}

$$
\mu = 0.0061091 - 2.2574\times10^{-5}\,T + 3.766\times10^{-8}\,T^{2} - 2.2887\times10^{-11}\,T^{3} \quad [\mathrm{Pa\,s}], \qquad 508\text{-}873\ \mathrm{K}
$$

::source[Martelli 2019, eq. 9 and Table 1]{status=verified}

All from Table 1 of [Martelli 2019] (published version); T in K unless marked. The viscosity is the Mogahed polynomial the published review selects as reference (its Eq. 9, "valid up to 600 °C"). The Arrhenius fit of Schulz, μ = 0.187 exp(11640/(R T)) mPa s for 16.8 at.% Li (its Eq. 8), which this page gave before from the preprint, is printed but is not the selected correlation.

| Property | Error of chosen fit | Scatter between literature fits | Source |
|---|---|---|---|
| ρ | 0.3 % | 4.39 % | [Martelli 2019] Table 1 |
| c_p | ±3 % | 31.39 % | [Martelli 2019] |
| λ | not given | 37.72 % | [Martelli 2019] |
| μ | not given | 12 % | [Martelli 2019] Table 1 |
| eutectic | 15.7 at.% Li, 235 C | - | [Martelli 2019] |

Adds: lets the same blocks model PbLi loops.
Limitation: all fits end at 800 to 880 K; large scatter in c_p and λ.

### L1-C: Helium ideal-gas-plus-correction correlations

Idea: helium is nearly an ideal gas with constant specific heats; transport properties are power laws in T [Petersen 1970]. Valid 1 to 100 bar and 273 to 1800 K.

$$
c_p = 5195\ \mathrm{J/kg/K}, \qquad c_v = 3117\ \mathrm{J/kg/K}, \qquad \gamma = 1.6667
$$

::source[Petersen 1970, eqs. 4-4 to 4-6]{status=verified}

$$
\rho = 48.14\,\frac{P}{T}\left[1 + 0.4446\,\frac{P}{T^{1.2}}\right]^{-1} \quad [\mathrm{kg/m^3}],\ P\ \text{in bar}
$$

::source[Petersen 1970, eq. 3-19]{status=verified}

$$
\mu = 3.674\times10^{-7}\,T^{0.7} \quad [\mathrm{kg/m/s}]
$$

::source[Petersen 1970, eq. 6-1]{status=verified}

$$
k = 2.682\times10^{-3}\,(1 + 1.123\times10^{-3}P)\,T^{\,0.71\,(1 - 2\times10^{-4}P)} \quad [\mathrm{W/m/K}]
$$

::source[Petersen 1970, eq. 7-1]{status=verified}

Summary equations (3-19, 4-4 to 4-6, 6-1, 7-1) of [Petersen 1970]; dropping the bracket of 3-19 gives the first-order form ρ = 48.14 P/T.

| Property | Stated standard deviation | Source |
|---|---|---|
| ρ, first-order form | better than 1.5 % above 500 K and up to 60 bar | [Petersen 1970] Sec. 3 |
| c_p | 0.05 % at 1 bar, 0.5 % at 100 bar (at 273 K) | [Petersen 1970] |
| μ | 0.4 % at 273 K, 2.7 % at 1800 K | [Petersen 1970] |
| k | 1 % at 273 K, 6 % at 1800 K | [Petersen 1970] |

Adds: properties for helium-cooled blankets, Brayton cycles and the double-wall exchanger gap.
Limitation: the full compressibility correction in the scanned report was not legible and is omitted.

Comparison at about 850 K (own evaluation of the fits above): FLiBe ρ about 2000 kg/m3, c_p 2.4 kJ/kg/K, so about 4.8 MJ/m3/K; helium at 80 bar has ρ about 4.5 kg/m3 and about 0.024 MJ/m3/K. Salt carries roughly 200 times more heat per unit volume and temperature rise, which is why salt pipes and pumps are small.

Fusion-specific points: neutron irradiation changes salt chemistry (transmutation of Li and F is noted in [Sohal 2013]); tritium fluoride and redox control affect corrosion but not, to first order, the bulk properties; magnetic fields act through the electrical conductivity (MHD), not through these four properties.

Start with L1-A, with an explicit uncertainty multiplier on μ and k so that sensitivity runs are easy.

## Unverified leads

- The specific correlations and per-property uncertainties recommended by [Romatoski 2017] (the review the task named first) could not be read; only its abstract-level range of 2-20 % is confirmed. Check it before fixing uncertainty bands.
- MSTDB-TP (ORNL Molten Salt Thermal Properties Database, v4.0, ORNL/TM-2025/4159, OSTI 3002157): the current curated database; access needs registration; not opened.
- MOOSE `FlibeFluidProperties` documentation (cites Richard et al. 2014 with uncertainties of 20 %, 2 % and 15 % for viscosity, specific heat and conductivity, per a search snippet): page returned HTTP 403.
- Cantor et al., ORNL-TM-2316 (1968), the primary source for many FLiBe values: cited by [Colliva 2025], not opened.
- Helium density correction term in [Petersen 1970]: Z = 1 + 0.4446 P / T^1.2 as far as the scan could be read; exponent not legible with confidence.
- Mas de les Valls et al. (2008) PbLi property review, J. Nucl. Mater.: not opened.

## References

- [Sohal 2013] M. S. Sohal, M. A. Ebner, P. Sabharwall, P. Sharpe, "Engineering Database of Liquid Salt Thermophysical and Thermochemical Properties", INL/EXT-10-18297 Rev. 1, Idaho National Laboratory, 2013. https://doi.org/10.2172/1086824 (PDF opened at https://www.osti.gov/servlets/purl/1086824)
- [Williams 2006] D. F. Williams, L. M. Toth, K. T. Clarno, "Assessment of Candidate Molten Salt Coolants for the Advanced High-Temperature Reactor (AHTR)", ORNL/TM-2006/12, 2006. https://info.ornl.gov/sites/publications/Files/Pub57476.pdf (OSTI DOI 10.2172/885975)
- [Romatoski 2017] R. R. Romatoski, L.-W. Hu, "Fluoride salt coolant properties for nuclear reactor applications: A review", Annals of Nuclear Energy 109 (2017) 635-647. DOI 10.1016/j.anucene.2017.05.036. Record and abstract opened at https://dspace.mit.edu/handle/1721.1/123988 ; full text not opened (repository returned HTTP 429).
- [Martelli 2019] D. Martelli, A. Venturini, M. Utili, "Literature review of lead-lithium thermophysical properties", Fusion Eng. Des. 138 (2019) 183-195. Published open-access version read (https://arpi.unipi.it); the EUROfusion preprint read earlier (https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPEDUPR18_21061_submitted.pdf) gives a different viscosity correlation in its Table 1.
- [Petersen 1970] H. Petersen, "The properties of helium: Density, specific heats, viscosity, and thermal conductivity at pressures from 1 to 100 bar and from room temperature to about 1800 K", Risø Report 224, Danish Atomic Energy Commission, 1970. https://backend.orbit.dtu.dk/ws/files/52768509/ris_224.pdf (full text read)
- [Britsch 2019] K. Britsch, M. Anderson, "A Critical Review of Fluoride Salt Heat Transfer", Nuclear Technology 206(11) (2020) 1625-1641. https://www.osti.gov/servlets/purl/1579204
- [Sorbom 2015] B. N. Sorbom et al., Fusion Eng. Des. 100 (2015) 378-405. https://ar5iv.labs.arxiv.org/html/1409.3540
- [Kuang 2018] A. Q. Kuang et al., Fusion Eng. Des. 137 (2018) 221-242. https://arxiv.org/pdf/1809.10555
- [Colliva 2025] F. Colliva, "Balance of plant design and optimization for Tokamak fusion power plants: applications to ARC-like and EU-DEMO reactors", PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987 (PDF opened).
