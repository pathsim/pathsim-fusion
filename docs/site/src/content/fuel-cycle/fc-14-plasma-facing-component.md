---
id: FC-14
title: "Plasma facing components"
order: 140
status: notes
summary: "The first wall and divertor face the plasma. For the fuel cycle they are a sink and a leak."
receives: "The implantation flux of tritium ions from the plasma"
sends: "Most straight back to the plasma as recycled gas; the remainder held in the wall or permeating to the coolant after a delay"
---
## What it is

The first wall and divertor face the plasma. For the fuel cycle they are a sink and a leak. Tritium ions implant in the surface, some stays, and some reaches the coolant behind.

An implantation flux of tritium goes in. Most comes straight back to the plasma as recycled gas. The remainder is held in the wall, or permeates to the coolant after a delay [Franza 2013; Yang 2026].

Ions of keV energy stop about ten nanometres deep [FESTIM V&V]. From there tritium diffuses both ways. It recombines to gas at the plasma-side surface, or crosses the armour and structure to the coolant. Traps, including those made by neutron damage, hold tritium and slow the response [Meschini 2025]. Typical builds are tungsten armour on a steel or vanadium-alloy structure [Yang 2026; Franza 2013].

## L1 candidates

The L0 treatment gives each wall component a residence time (1000 s for first wall and divertor) and a fixed fraction of the plasma exhaust (1e-4) [Meschini 2023, Tables 4 and A.13].

### Candidate A - Delay plus first-order lag for the coolant-side flux (two-parameter residence time)

**Idea.** The coolant-side flux does not start at once. It stays at zero for a breakthrough delay, then rises exponentially to a steady value. Three numbers describe a component: steady flux, delay and time constant. They come from a detailed model or from candidate B.

**State variables.** Wall inventory I, and the lagged coolant-side flux J_back.

**Equations.** Fitted response to a step in plasma flux [Yang 2026, eq. 11]:

$$
J_{back} = \begin{cases} 0, & t \le \tau_0 \\ J_\infty \left( 1 - \exp\left( - \dfrac{t - \tau_0}{\tau_1} \right) \right), & t > \tau_0 \end{cases}
$$

::source[Yang 2026, eq. 11 (arXiv preprint)]{status=verified}

One-parameter form it replaces [Yang 2026, eq. 12]:

$$
J_{back} = J_\infty \left( 1 - \exp\left( - \frac{t}{\tau} \right) \right)
$$

::source[Yang 2026, eq. 12 (arXiv preprint)]{status=verified}

The paper gives the response curve only, not a modified inventory equation. An equivalent block form for arbitrary input (**my own construction**: a transport delay followed by a first-order lag, with u the normalised plasma flux):

$$
\tau_1 \frac{dJ_{back}}{dt} = J_\infty \, u(t - \tau_0) - J_{back}
$$

::source[own construction]{status=own}

$$
\frac{dI}{dt} = A \left( J_{in} - J_{rec} - J_{back} \right) - \lambda I
$$

::source[own construction]{status=own}

An order-of-magnitude link to physics: the downstream flux of a slab after a concentration step is a sum of decaying modes [Delaporte-Mathurin 2026, eq. 7, normalised here to its steady value]:

$$
\frac{\varphi(t)}{\varphi_\infty} = 1 + 2 \sum_{n=1}^{\infty} (-1)^n \exp\left( - \frac{\pi^2 D n^2 t}{L^2} \right)
$$

::source[Delaporte-Mathurin 2026, eq. 7 (arXiv preprint)]{status=verified}

Its slowest mode has time constant L^2 / (pi^2 D), which is a first estimate of tau_1 for a trap-free single layer (my reading of that equation).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| tau_FW, tau_div | L0 residence times, ARC | 1000 s | [Meschini 2023, Table 4] |
| f_p-FW, f_p-div | fraction of plasma exhaust sent to each wall component | 1e-4 | [Meschini 2023, Table A.13] |
| J_plasma | tritium flux range used to train the surrogate | 2e23-2e25 at/m2 (as printed) | [Yang 2026] |
| heat flux | range | 2e5-2e7 W/m2 | [Yang 2026] |
| T_coolant | range | 573-673 K | [Yang 2026] |
| armour / pipe thickness | tungsten; V44 pipe | 4-8 mm; 1-2 mm | [Yang 2026] |
| trap fraction in W; release energy | ranges | 5.0e-5 to 5.0e-4; 0.95-1.05 eV | [Yang 2026] |
| surrogate error | J_inf; tau_0; tau_1 (V44 pipe case) | 9.92 %; 23.90 %; 31.26 % RMSPE | [Yang 2026] |
| simulated window | length of each component run | 80000 s, averaged over a 1600 s pulse cycle | [Yang 2026] |

**What it shows that a residence time cannot.** No tritium leaves during the delay, so inventory first rises faster and then levels at a different value. The paper reports lower predicted wall inventories with the two-parameter form than with one parameter [Yang 2026]. Pulsed operation interacts with the delay.

**Main limitation.** The three numbers are fits to one operating point. They change with flux, temperature and trap filling, so they need a surrogate or candidate B to supply them. The published tau values for the three components are not printed in the paper.

### Candidate B - Steady implantation-driven permeation with regime check (Doyle and Brice)

**Idea.** In steady state the implanted flux splits between the two surfaces. A single transport parameter W tells whether each surface is limited by diffusion or by recombination. Each regime has a simple closed form for the permeating fraction.

**State variables.** None for the steady split (algebraic). Mobile inventory follows from the peak concentration.

**Equations.** Transport parameter and regime boundaries [Brice 1984, eqs. 20a and 21a, and section 4], with phi the penetrating flux, k_r1 the front recombination coefficient, R the implantation range and D_1 the front diffusivity:

$$
W = \frac{\left( \phi \, k_{r1} \right)^{1/2} R}{D_1}
$$

::source[Brice 1984, eqs. 20a and 21a]{status=verified}

$$
W > 1 : \ \mathrm{DD}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

$$
\gamma^2 \alpha < W < 1 : \ \mathrm{RD}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

$$
W < \gamma^2 \alpha : \ \mathrm{RR}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

Here alpha is the effective ratio of implant depth to wall thickness, and gamma the square root of the ratio of inner to outer surface recombination coefficients, (k_r1 / k_r2)^(1/2) without a thermal gradient [Brice 1984, eqs. 20c and 21b]. DD is diffusion-limited throughout. RD is recombination-limited at the front and diffusion-limited at the back. RR is recombination-limited at both surfaces [Dolan 1994]. The general form for release kinetics of order r is given in the abstract of [Doyle 1985].

Per-regime flux formulas were not found in [Brice 1984], which prints a general approximate solution for the permeating fraction (eqs. 22-23). The flux balance is [Brice 1984, eq. 8] in the site's symbols. The expressions after it are **my own construction** from the steady balance for a slab of thickness L with front and back recombination coefficients k_f, k_b:

$$
\phi = J_{rec} + J_{perm}
$$

::source[Brice 1984, eq. 8]{status=verified}

$$
J_{rec} = \frac{D \left( c_R - c_0 \right)}{R} = k_f c_0^2
$$

::source[own construction, built on Brice 1984 eqs. 6 and 13]{status=own}

$$
J_{perm} = \frac{D \left( c_R - c_L \right)}{L - R} = k_b c_L^2
$$

::source[own construction, built on Brice 1984 eqs. 6 and 13]{status=own}

$$
\mathrm{DD:} \quad J_{perm} \approx \phi \, \frac{R}{L}
$$

::source[own construction, built on Brice 1984 eqs. 19-21]{status=own}

$$
\mathrm{RD:} \quad J_{perm} \approx \frac{D}{L} \sqrt{\frac{\phi}{k_f}}
$$

::source[own construction, built on Brice 1984 eqs. 19-21]{status=own}

$$
\mathrm{RR:} \quad J_{perm} \approx \phi \, \frac{k_b}{k_f + k_b}
$$

::source[own construction, built on Brice 1984 eqs. 19-21]{status=own}

A published engineering form of the RD case, with a two-layer wall, coolant back-pressure and a barrier factor, is the FUS-TPC first-wall term [Franza 2013, eqs. 3.21-3.22]:

$$
\frac{\Delta x_{coat} + \Delta x_{FW}}{P_{eff}^{FW}} = \frac{\Delta x_{coat}}{P_{coat}} + \frac{\Delta x_{FW}}{P_{FW}}
$$

::source[Franza 2013, eq. 3.21]{status=verified}

$$
\Phi_{imp}^{FW} = \frac{1}{PRF_{CP}} \, \frac{P_{eff}^{FW}(T_{av}^{FW}) \, A_{perm}^{FW}}{\Delta x_{coat} + \Delta x_{FW}} \left( \sqrt{\frac{J_{imp}^{FW}}{2 \, \sigma k_1^{coat}(T_{av}^{FW})}} - \sqrt{p_{HT}^{c}} \right)
$$

::source[Franza 2013, eq. 3.22]{status=verified}

Recycled fraction and mobile inventory (**own construction**, linear profile in the DD and RD regimes):

$$
R_{cyc} = 1 - \frac{J_{perm}}{\phi}
$$

::source[own construction]{status=own}

$$
I_{mobile} \approx \tfrac{1}{2} \, c_R \, L \, A
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| R | implantation range, 3 keV deuterium in steel | 11 +/- 5.4 nm (SRIM, from the TMAP reports) | [FESTIM V&V] |
| phi | implanted flux in that validation case | 4.9e19 D m-2 s-1 | [FESTIM V&V] |
| gamma^2 alpha | RR boundary, order of magnitude quoted | about 1e-6 | [Dolan 1994] |
| W tungsten coating | first-wall coating assumed for DEMO HCPB | 2 mm | [Franza 2013] |
| FW permeation, bare steel | DEMO-95 studies quoted | about 18 g/d, uncertainty range 2-60 g/d | [Franza 2013] |
| FW permeation, 2 mm W | same source | below 0.1 g/d | [Franza 2013] |
| k_r | recombination coefficient | use measured values; order-of-magnitude accuracy is considered good | [Dolan 1994] |

**What it shows that a residence time cannot.** Whether permeation scales with flux (DD, RR) or with its square root (RD). How armour thickness, temperature and surface state move the wall between regimes. It gives the recycled fraction instead of assuming it.

**Main limitation.** Steady state, single effective material, no traps, no temperature gradient. Recombination coefficients are uncertain by orders of magnitude [Dolan 1994]. The regime formulas above are limits of Brice 1984, eqs. 19 to 21, and are not printed there.

### Candidate C - Mobile and trapped inventories (0-D trapping)

**Idea.** Split the wall inventory into mobile and trapped parts that exchange through trapping and detrapping rates. Trap density can grow with irradiation. This is a published extension of the residence-time model.

**State variables.** Mobile inventory I_m and trapped inventory I_t (one per trap type).

**Equations** [Meschini 2025, eqs. 4-7]:

$$
\frac{dI_{i,m}}{dt} = \sum_{j \ne i} f_{j \to i} \frac{I_{j,m}}{\tau_j} - \left( 1 + \epsilon_i \right) \frac{I_{i,m}}{\tau_i} - \lambda I_{i,m} + S_{i,m} - k I_{i,m} \left( n_{i,t} - \alpha I_{i,t} \right) + p I_{i,t}
$$

::source[Meschini 2025, eq. 4]{status=verified}

$$
\frac{dI_{i,t}}{dt} = S_{i,t} + k I_{i,m} \left( n_{i,t} - \alpha I_{i,t} \right) - p I_{i,t} - \lambda I_{i,t}
$$

::source[Meschini 2025, eq. 5]{status=verified}

$$
k = k_0 \exp\left( - \frac{E_k}{k_B T} \right)
$$

::source[Meschini 2025, eq. 6]{status=verified}

$$
p = p_0 \exp\left( - \frac{E_p}{k_B T} \right)
$$

::source[Meschini 2025, eq. 7]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| p_0 | detrapping attempt frequency | order 1e13 s-1 | [Meschini 2025] |
| E_p | detrapping energy of damage-induced traps | above 1-1.5 eV | [Meschini 2025] |
| effect | first-wall and vacuum-vessel inventory increase with trapping | factor 1e3-1e4 | [Meschini 2025] |
| trap fractions | W; V44; stainless steel (TMAP8 pilot-plant study) | 3.8e-7; 4.0e-2; 3.85e-5 | [Yang 2026] |

**What it shows that a residence time cannot.** Slow, temperature-dependent build-up of tritium that is not returned to the cycle, its saturation, and its release during bake-out. It links inventory to component lifetime and replacement.

**Main limitation.** The mobile inventory still leaves with a residence time, so the permeation path is not physical. Uniform traps and temperature across the component are assumed [Meschini 2025].

**Recommendation.** Start with candidate A fed by candidate B for the steady flux, because that needs only three numbers per component and gives the correct transient shape.

## Unverified leads

- The DD, RD and RR flux formulas above are my own derivation, not transcriptions: Brice 1984 gives the general solution (eqs. 22-23), and its inventory and recycle-time expressions were not extracted. Doyle 1985 (p. 30) prints the RD/RR boundary as alpha (1 + gamma^r) instead of the gamma^2 alpha of Brice 1984; its general transport parameter was read from the text layer only.
- Equation 7 of Delaporte-Mathurin 2026 is printed with prefactor c_0/L, without D. I used only its normalised time dependence.
- The Daynes time-lag L^2 / (6 D) as an estimate of the breakthrough delay tau_0: standard, but not confirmed against a source in this session.
- Arredondo 2021 gives tritium permeation flux densities and retained amounts for the WCLL and HCPB first wall of DEMO, computed with TESSIM-X; its numbers are not used on this page yet.
- Recycling coefficient values, and measured recombination coefficients for tungsten and steels (Anderl, Causey, Pick and Sonnenberg, Baskes): only named in Dolan 1994; no numbers were taken. One pre-exponential in that scanned report was unreadable.
- The surrogate-predicted tau_0 and tau_1 for the three ST-E1 components are shown only in figures of Yang 2026.
- Meschini 2025 eq. 12 (multi-trap form) was read only partly; the text extraction broke the summation layout.

## References

- [Yang 2026] L. Yang, P.-C.A. Simon, E. Yildirim, J. Trueba, M. Robinson, M. Shimada. Multiscale assessment of tritium behavior in preliminary fusion pilot plant design using surrogate models in TMAP8. arXiv:2604.19647 (2026). https://arxiv.org/abs/2604.19647 (full text read)
- [Meschini 2025] S. Meschini, R. Delaporte-Mathurin, G. Tynan, S. Ferry. Impact of trapping on tritium self-sufficiency and tritium inventories in fusion power plant fuel cycles. Nuclear Fusion 65, 036010 (2025). https://doi.org/10.1088/1741-4326/adacfa (full text read)
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Brice 1984] D.K. Brice, B.L. Doyle. Steady state hydrogen transport in solids exposed to fusion reactor plasmas. Journal of Nuclear Materials 120, 230-244 (1984). https://doi.org/10.1016/0022-3115(84)90061-8 (full text read)
- [Doyle 1984] B.L. Doyle, D.K. Brice. Steady state hydrogen transport in solids exposed to fusion reactor plasmas, part II: applications of theory. Journal of Nuclear Materials 123, 1523-1530 (1984). https://doi.org/10.1016/0022-3115(84)90295-2 (abstract at https://www.osti.gov/biblio/5530243)
- [Doyle 1982] B.L. Doyle. A simple theory for maximum H inventory and release: a new transport parameter. Journal of Nuclear Materials 111-112, 628-635 (1982). https://doi.org/10.1016/0022-3115(82)90277-X (record only)
- [Doyle 1985] B.L. Doyle, D.K. Brice. Steady state hydrogen transport in solids. Radiation Effects 89, 21-48 (1985). https://doi.org/10.1080/00337578508220694 (full text read)
- [Dolan 1994] T.J. Dolan, R.A. Anderl. Assessment of database for interaction of tritium with ITER plasma facing materials. EGG-FSP-11348, Idaho National Engineering Laboratory (1994). https://www.osti.gov/servlets/purl/10191406
- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751 (full text read)
- [FESTIM V&V report] FESTIM V&V report, "Plasma-driven permeation" validation case. https://festim-vv-report.readthedocs.io/en/latest/validation/plasma-driven-permeation/plasma-driven-permeation.html (page source read)
- [Arredondo 2021] R. Arredondo, K. Schmid, F. Subba, G. Spagnuolo. Preliminary estimates of tritium permeation and retention in the first wall of DEMO due to ion bombardment. Nuclear Materials and Energy 28, 101039 (2021). https://doi.org/10.1016/j.nme.2021.101039 (full text read)
