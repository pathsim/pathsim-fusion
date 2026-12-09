# FC-11 Tritium extraction system

:::{admonition} Carried over from the literature notes
:class: note
This page has the candidate models and their sources, but not yet the Python
equivalents or the PathSim block listings. Values quoted here have not all been
re-checked against the source documents.
:::

## What it is

The tritium extraction system (TES) removes bred tritium from the breeder stream. It sits between the blanket outlet and the heat exchanger. Whatever it fails to remove drives permeation losses downstream [Humrickhouse 2015].

Tritium-laden breeder goes in. Cleaner breeder goes out to the heat exchanger, and a tritium gas stream goes to the inner fuel cycle. Performance is given by an efficiency, the fraction of inlet tritium removed [Humrickhouse 2015].

Three families exist. A permeator against vacuum (PAV) lets tritium cross a metal membrane into vacuum. A gas-liquid contactor (bubble or packed column) strips tritium into an inert gas. A liquid-vacuum contactor or vacuum sieve tray exposes the liquid, as film or droplets, directly to vacuum [Alberghi 2022; Diaz-Alvarez 2021].

## L1 candidates

### Candidate A - Permeator tube with two dimensionless numbers (PAV)

**Idea.** A tube bank is treated as plug flow with a radial series resistance: liquid boundary layer, solubility jump, membrane diffusion. Efficiency is then a closed-form function of two dimensionless numbers. Published for PbLi (Sieverts) and FLiBe (Henry), and extended to surface-limited membranes.

**State variables.** None for the steady efficiency map (algebraic). For dynamics, add one hold-up inventory with transit time L/v (own addition).

**Equations, Sieverts liquid (PbLi)** [Humrickhouse 2015, eqs. 8, 9, 16, 19, 20]:

```{math}
J = K_T C_B \frac{\zeta}{1 + \zeta}
```

```{math}
\zeta = \frac{2 \Phi_s}{K_T K_l \, d \ln(d_o / d)}
```

```{math}
\frac{\partial C_B(z)}{\partial z} = - \frac{4 K_T}{v d} \frac{\zeta}{1 + \zeta} C_B(z)
```

```{math}
\eta = 1 - \exp\left( - \frac{\tau \zeta}{1 + \zeta} \right)
```

```{math}
\tau = \frac{4 K_T L}{v d}
```

Mass-transfer coefficient from a Sherwood correlation [Humrickhouse 2015, eqs. 22, 25]:

```{math}
\mathrm{Sh} = \alpha \, \mathrm{Re}^{\beta} \, \mathrm{Sc}^{\gamma}
```

```{math}
K_T = \frac{\alpha D_l^{1-\gamma} v^{\beta} \rho^{\beta-\gamma}}{d^{1-\beta} \mu^{\beta-\gamma}}
```

**Equations, Henry liquid (FLiBe)** [Rader 2018, eqs. 12, 14, 15, 17-19], with W the Lambert function:

```{math}
\frac{\partial C_B(z)}{\partial z} = \frac{8 K_T \alpha}{v d} \left( 1 - \sqrt{\frac{C_B(z)}{\alpha} + 1} \right)
```

```{math}
\xi = \frac{\alpha}{C_0} = \frac{1}{C_0 K_h} \left( \frac{\Phi_s}{K_T \, d \ln(d_o / d)} \right)^2
```

```{math}
\beta = \sqrt{\frac{1}{\xi} + 1} + \ln\left( \sqrt{\frac{1}{\xi} + 1} - 1 \right)
```

```{math}
\eta = 1 - \xi \left\{ W\left[ \exp(\beta - \tau - 1) \right]^2 + 2 W\left[ \exp(\beta - \tau - 1) \right] \right\}
```

Limits: mass-transport limited (xi much larger than 1) and permeation limited (sqrt(xi) much less than 1, tau below 1/sqrt(xi)):

```{math}
\eta = 1 - \exp(-\tau)
```

```{math}
\eta = 1 - \left( 1 - \tau \sqrt{\xi} \right)^2
```

**Surface-limited extension** [Alberghi 2022, eqs. 32, 53, 66]. With permeation parameter W = K_r K_{s,s} t sqrt(p_l) / D and plane-wall zeta, the dimensionless local flux and the surface-limited efficiency are:

```{math}
J^* = \frac{\left( \sqrt{1 + 4 W (\zeta + 1)} - 1 \right)^2}{4 W (\zeta + 1)^2}
```

```{math}
\frac{dc^*_{l,b}}{dy^*} = - \tau \zeta J^*(y^*) \, c^*_{l,b}(y^*)
```

```{math}
\eta_\mathrm{SLR} = 1 - \frac{1}{\tau \zeta W(0) + 1}
```

W falls along the tube because it scales with local tritium pressure, so the outlet end can turn surface-limited [Alberghi 2022].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| alpha, beta, gamma | Sherwood coefficients | 0.023, 0.83, 1/3 (Linton-Sherwood); six sets differ by about a factor two in K_T | [Humrickhouse 2015, Tables I, IV] |
| Sc (PbLi, 470 C) | Schmidt number range | 40-150 | [Humrickhouse 2015, eq. 29] |
| m_dot | PbLi flow, ARIES-CS based DEMO-like case | 26000 kg/s | [Humrickhouse 2015, eq. 31] |
| Nb permeator | 730 C, ~6180 tubes x 5 m, v = 5 m/s | eta = 0.7, zeta = 124.1, volume 3.4 m3 | [Humrickhouse 2015, Table III] |
| RAFM permeator | 470 C, d = 1 cm, ~19400 tubes x 37.3 m, v = 1.77 m/s | eta = 0.7 (optimistic bound), zeta = 0.45, K_T about 0.46 mm/s, volume 69 m3 | [Humrickhouse 2015, Tables III, IV] |
| RAFM permeator, pessimistic PbLi data | same geometry | eta about 0.03 | [Humrickhouse 2015, Table IV] |
| FLiBe / nickel permeator | L = 50 m, d = 25.4 mm, wall 0.25 mm, v = 2.5 m/s, 973.15 K | eta = 0.415, K_T = 0.171 mm/s, Sh = 837, Sc = 595, xi = 174 | [Rader 2018, Tables I, III] |
| Regime bounds | pure diffusion-limited membrane needs W above about 4e2; surface-limited below about 4e-2 | - | [Alberghi 2022] |
| eta_TES (ARC L0) | efficiency used in fuel-cycle sensitivity study | 0.7 +/- 0.3 | [Meschini 2023, Table 5] |
| tau_TES (ARC L0) | residence time | 24 h (range 1-240 h) | [Meschini 2023, Table 4] |

**What it shows that a residence time cannot.** Efficiency responds to flow, temperature, tube size and membrane choice. It shows which resistance limits extraction, and therefore which design change helps. For FLiBe, efficiency depends on inlet concentration, so it changes during start-up and load following.

**Main limitation.** Isothermal, vacuum side at zero pressure, no trapping or hold-up in the membrane, fully developed turbulent correlations. PbLi solubility uncertainty alone moves efficiency between 3 % and 70 % [Humrickhouse 2015]. The Rader FLiBe solution was verified against a TRANSFORM numerical model within 5 %, not against experiment [Rader 2018].

### Candidate B - Gas-liquid contactor (bubble column, packed column)

**Idea.** Counter-current stripping gas takes up tritium across the liquid boundary layer. The published model is Malara's 1-D axial-dispersion pair of ODEs, recently re-implemented as a fuel-cycle block [Delaporte-Mathurin 2026].

**State variables.** Liquid tritium concentration c_T(z) and gas mole fraction y_T2(z); a few axial nodes are enough for a system model.

**Equations** [Delaporte-Mathurin 2026, eqs. 2-6, after Malara 1995]:

```{math}
\epsilon_l E_l \frac{d^2 c_T}{dz^2} + u_l \frac{dc_T}{dz} - J_T a = 0
```

```{math}
\frac{1}{RT} \left( - \epsilon_g E_g \frac{d^2 (P y_{T_2})}{dz^2} + \frac{d (u_g P y_{T_2})}{dz} \right) - \frac{1}{2} J_T a = 0
```

```{math}
J_T = h_l \left( c_T - K_s \left( P y_{T_2} \right)^{0.5} \right)
```

```{math}
a = \frac{6 \epsilon_g}{d_b}
```

**0-D reduction (my own construction).** With plug flow, negligible gas back-pressure and constant h_l a, the liquid equation integrates to a number-of-transfer-units form. It is the same expression as the liquid-limited contactor result of [Alberghi 2022, eq. 51]:

```{math}
\eta = 1 - \exp(-\mathrm{NTU})
```

```{math}
\mathrm{NTU} = \frac{h_l \, a \, H}{u_l} = \frac{H}{\mathrm{HTU}}
```

With a non-negligible gas back-pressure, Sieverts' law makes the equilibrium line curved, so the textbook linear HTU-NTU closed form does not apply and the two ODEs must be integrated.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| T, P_in | temperature, gas inlet pressure | 623 K, 0.5 MPa | [Delaporte-Mathurin 2026, Table 1] |
| H, D_col | column height, width | 3 m, 0.5 m | [Delaporte-Mathurin 2026, Table 1] |
| liquid, gas flow | PbLi and stripping gas | 560 kg/s, 0.19 mol/s | [Delaporte-Mathurin 2026, Table 1] |
| eta (model) | single 3 m column; peak value for 1 m to 5 m columns | about 10 %; 2.5 % to above 13 % | [Delaporte-Mathurin 2026] |
| eta (experiment) | packed columns | up to 30-31 % | [Diaz-Alvarez 2021, citing Alpy 2000 and Utili 2016] |
| eta (ITER TBM, foreseen) | gas-liquid contactor | about 44 % | [Diaz-Alvarez 2021, citing Ricapito 2015] |

**What it shows that a residence time cannot.** Efficiency against column height, diameter and gas rate, including the optimum diameter caused by axial dispersion. It also gives the tritium partial pressure in the strip gas, which sizes the downstream gas clean-up.

**Main limitation.** Hold-up, bubble size and h_l a come from correlations in Malara's paper. The authors of the re-implementation state they could not reproduce Malara's own results and that some correlations are missing from that paper [Delaporte-Mathurin 2026].

### Candidate C - Droplet or film against vacuum (vacuum sieve tray, liquid-vacuum contactor)

**Idea.** Droplets fall through vacuum and lose tritium by diffusion to their surface. A rigid-sphere diffusion solution gives efficiency from droplet size and fall time. For films, the liquid-vacuum contactor relations give efficiency from a contact parameter.

**State variables.** None (algebraic efficiency).

**Equations, droplets** [Diaz-Alvarez 2021, eqs. 2.3-2.4, after Crank]:

```{math}
\eta = 1 - \frac{6}{\pi^2} \sum_{n=1}^{\infty} \frac{1}{n^2} \exp\left( - \frac{4 D n^2 \pi^2 t}{d_d^2} \right)
```

```{math}
t_\mathrm{fall} = \frac{- v_n + \sqrt{v_n^2 + 2 g h_\mathrm{fall}}}{g}
```

**Equations, film against vacuum** [Alberghi 2022, eqs. 15, 18, 42, 51, 52], with tau = H K_t / (v r):

```{math}
C = \frac{K_t}{K_r} \frac{1}{K_{s,l} \sqrt{p_l}}
```

```{math}
J^* = \frac{\left( \sqrt{1 + 4/C} - 1 \right)^2}{4/C}
```

```{math}
\eta_\mathrm{LLR} = 1 - e^{-\tau}
```

```{math}
\eta_\mathrm{SLR} = 1 - \frac{1}{\tau / C(0) + 1}
```

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| d_d, v_n | droplet diameter, nozzle exit speed | 1.2 mm, 4 m/s | [Diaz-Alvarez 2021, Table 2.1] |
| D (D in PbLi, 400 C) | literature diffusivities | 1.23e-9 and 5.04e-9 m2/s | [Diaz-Alvarez 2021, Table 2.1, citing Reiter and Edao] |
| D_eff | enhanced value fitted to Kyoto droplet tests | 3.4e-7 m2/s | [Diaz-Alvarez 2021, Table 2.1, citing Okino 2013] |
| eta (0.5 m / 5 m fall) | with the three D values above | 6.5 / 15.6 %; 12.8 / 30.2 %; 78.0 / 99.9 % | [Diaz-Alvarez 2021, Table 2.1] |
| eta (measured) | 1.2 mm droplets, about 0.5 m fall | at most 1.2 % (from abstract) | [Diaz-Alvarez 2021] |
| eta (DEMO requirement) | minimum for the extraction system | 80 % (from abstract) | [Diaz-Alvarez 2021] |
| Regime bounds for C | liquid-limited below about 2e-3; surface-limited above about 4e1 | - | [Alberghi 2022] |

**What it shows that a residence time cannot.** The strong dependence on droplet size, fall height and the effective diffusivity. It exposes the two-orders-of-magnitude spread between optimistic and measured performance.

**Main limitation.** The rigid-sphere model assumes diffusion control. The KIT experiment suggests either a far lower mass transfer or a surface-limited process [Diaz-Alvarez 2021]. No surface recombination data for PbLi or FLiBe free surfaces were found.

**Recommendation.** Start with candidate A, because it is closed-form, covers both PbLi and FLiBe, and reuses the same flux law as the blanket wall (FC-10) and heat exchanger (FC-13).

## Unverified leads

- Ricapito et al., "Tritium processing for the European test blanket systems", Fusion Sci. Technol. 67, 543-546 (2015), doi 10.13182/FST14-T75: seen only in the Diaz-Alvarez reference list, as the source of the 44 % figure.
- A search snippet for a Fusion Science and Technology paper on a conceptual vacuum sieve tray design (https://www.ans.org/pubs/journals/fst/article-12442/) stated 45 % collection efficiency for a 1 m single-stage tray at 500 C. I did not open the page or confirm title and authors.
- Mertens 2016 and Okino 2016 (https://doi.org/10.1016/j.fusengdes.2015.10.004) probably contain a fuller VST model with oscillating-droplet mass transfer; neither was read.
- A packed-column HTU correlation fitted to PbLi data (for example in Alpy 2000 or the Melodie loop papers) was not found; the NTU form above is my own reduction.
- Hold-up, bubble-diameter and h_l a correlations of Malara 1995 were not seen; only their existence is confirmed by Delaporte-Mathurin 2026.

## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (read as preprint, https://www.osti.gov/servlets/purl/1236843)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (read at https://www.osti.gov/servlets/purl/1454407)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751
- [Malara 1995] C. Malara. Tritium extraction from Pb-17Li by bubble columns. Fusion Technology 28 (3P1), 693-699 (1995). https://doi.org/10.13182/FST95-A30485 (abstract only; equations taken from Delaporte-Mathurin 2026)
- [Diaz-Alvarez 2021] E. Diaz-Alvarez. Experimental study on deuterium extraction from liquid Pb-Li with the vacuum sieve tray technique for the European DEMO fusion reactor. Doctoral thesis, KIT (2021). https://publikationen.bibliothek.kit.edu/1000142627
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Okino 2012] F. Okino, K. Noborio, Y. Yamamoto, S. Konishi. Vacuum sieve tray for tritium extraction from liquid Pb-17Li. Fusion Engineering and Design 87, 1014-1018 (2012). https://doi.org/10.1016/j.fusengdes.2012.02.071 (abstract only)
- [Okino 2013] F. Okino, K. Noborio, R. Kasada, S. Konishi. Enhanced mass transfer of deuterium extracted from falling liquid Pb-17Li droplets. Fusion Science and Technology 64, 543-548 (2013). https://doi.org/10.13182/FST12-546 (record only; value as quoted in Diaz-Alvarez 2021)
- [Mertens 2016] M. Mertens, D. Demange, L. Frances. Model and simulation of a vacuum sieve tray for T extraction from liquid PbLi breeding blankets. Fusion Engineering and Design 112, 541-547 (2016). https://doi.org/10.1016/j.fusengdes.2016.05.038 (record only, not read)
- [Alpy 2000] N. Alpy, A. Terlain, V. Lorentz. Hydrogen extraction from Pb-17Li: results with a 800 mm high packed column. Fusion Engineering and Design 49-50, 775-780 (2000). https://doi.org/10.1016/S0920-3796(00)00461-0 (record only; value as quoted in Diaz-Alvarez 2021)
- [Utili 2016] M. Utili, A. Aiello, L. Laffi, A. Malavasi, I. Ricapito. Investigation on efficiency of gas liquid contactor used as tritium extraction unit for HCLL-TBM Pb-16Li loop. Fusion Engineering and Design 109-111, 1-6 (2016). https://doi.org/10.1016/j.fusengdes.2016.03.067 (record only; value as quoted in Diaz-Alvarez 2021)
- [Ricapito 2011] I. Ricapito, A. Ciampichetti, R. Lasser, Y. Poitevin, M. Utili. Tritium extraction from liquid Pb-16Li: a critical review of candidate technologies for ITER and DEMO applications. Fusion Science and Technology 60, 1159-1162 (2011). https://doi.org/10.13182/FST11-A12621 (record only)
- [Garcinuno 2017] B. Garcinuno, D. Rapisarda, I. Fernandez-Berceruelo, D. Jimenez-Rey, J. Sanz, C. Moreno, I. Palermo, A. Ibarra. Design and fabrication of a permeator against vacuum prototype for small scale testing at lead-lithium facility. Fusion Engineering and Design 124, 871-875 (2017). https://doi.org/10.1016/j.fusengdes.2017.02.060 (record only)
- [D'Auria 2017] V. D'Auria, S. Dulla, P. Ravetto, L. Savoldi, M. Utili, R. Zanino. Tritium extraction from lithium-lead in the EU DEMO blanket using permeator against vacuum. Fusion Science and Technology 71, 537-543 (2017). https://doi.org/10.1080/15361055.2017.1291252 (record only)
