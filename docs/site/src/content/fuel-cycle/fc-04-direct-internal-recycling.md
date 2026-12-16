---
id: FC-4
title: "Direct internal recycling"
aka: "DIR"
order: 40
status: notes
caption: "Recovered fuel goes straight from the chamber pump back to fuelling."
summary: "Direct internal recycling is a short-cut in the fuel cycle. It pulls pure hydrogen isotopes out of the torus exhaust right at the pump and sends them back to fuelling."
receives: "Torus exhaust from the fusion chamber pump (FC-3)"
sends: "Pure hydrogen isotopes back to fuelling; a helium-enriched remainder to exhaust processing (FC-5)"
technologies:
  - key: A
    name: "Parametric splitter with pressure cut-off"
    anchor: model-a-parametric-splitter-with-pressure-cut-off-and-sieverts-hold-up
    how: "The foil pump passes a fixed share of each hydrogen isotope to fuelling and stops below a threshold pressure."
    reported: "A DIR ratio of 0.8 is the EU-DEMO design target; no fusion plant has operated a DIR loop."
    blocks: ["DirectRecyclingSplit"]
  - key: B
    name: "Flux-limited foil area"
    anchor: model-b-flux-limited-foil-area-model
    how: "The permeate is capped by the measured superpermeation flux density times the foil area."
    reported: "4 to 6.7 Pa m³ s⁻¹ m⁻² measured on Nb and V foils at KIT; a DIR fraction of 92 % measured continuously with a PdCu foil."
    blocks: ["MetalFoilPump"]
  - key: C
    name: "Surface-limited superpermeation"
    anchor: model-c-surface-limited-superpermeation-balance-own-construction
    how: "The foil absorbs atoms from the plasma and releases them by recombination on both faces; the ratio of the two rates sets the share that permeates."
    reported: "Compression by a factor of about 70 measured with a V foil at KIT; no measured recombination coefficients found."
    blocks: ["MetalFoilPump"]
---
## What it is

Direct internal recycling pulls pure hydrogen isotopes out of the torus exhaust at the pump and sends them straight back to fuelling. The tritium plant then only sees the remainder, so it can be smaller and hold less tritium [Day 2013; Day 2022].

Torus exhaust goes in: mostly unburnt D and T, with helium, seeding gases and impurities. A pure hydrogen-isotope stream (the permeate) goes to fuelling. A helium-enriched remainder (the retentate) goes on to exhaust processing [Schwenzer 2024]. The share recycled is the DIR ratio or DIR fraction [Day 2022].

The leading technology is the metal foil pump. A cold plasma makes atomic hydrogen in front of a thin niobium, vanadium or palladium-alloy foil. The atoms cross the foil and leave on the other side, even against a higher pressure; helium cannot pass. This is superpermeation [Peters 2017; Li 2024]. The alternative is a multi-stage cryopump with stage-wise regeneration [Day 2022].

## L1 model options

### Model A: Parametric splitter with pressure cut-off and Sieverts hold-up

The foil pump is a hold-up-free separator with a fixed recovery fraction for each hydrogen isotopologue. Below a threshold pressure the plasma source goes out and recovery drops to zero. This is how the KIT simulator models it [Schwenzer 2024, Sec. 5.2.3]. An inventory is added from gas volumes and hydrogen dissolved in the foil [Schwenzer 2022, Sec. II.B].

State variables: none in the simulator form. Optionally one inventory per species if the hold-up below is made dynamic.

Permeate flow of hydrogen species i, as described in words in [Schwenzer 2024, Sec. 5.2.3] (transcription):

$$
F_{i,\mathrm{perm}} = \begin{cases} \eta_i\; F_{i,\mathrm{in}} & p_{\mathrm{in}} \ge p_{\mathrm{low}} \\ 0 & p_{\mathrm{in}} < p_{\mathrm{low}} \end{cases}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.3]{status=own}

DIR ratio as defined in words in [Day 2013, Sec. 3] (the recycled percentage of the exhausted hydrogen) and [Day 2022, Sec. 3.1]. [Li 2024, Eq. 1] prints it as DIR_f = ṅ_permeate / (0.99 ṅ_feed), where 0.99 ṅ_feed is the hydrogen flow of its 1 % He feed; written here for a general exhaust and as a fraction:

$$
R_{\mathrm{DIR}} = \frac{F_{Q_2,\mathrm{recycled}}}{F_{Q_2,\mathrm{exhaust}}}
$$

::source[own construction, generalising Li 2024, eq. 1, as defined in words in Day 2013, Sec. 3]{status=own}

Dissolved tritium concentration in the foil, bounded by the downstream partial pressure because permeation is surface limited and the profile is flat [Schwenzer 2022, Sec. II.B]:

$$
c_T = K\; p_{T_2}^{\,0.5}
$$

::source[Schwenzer 2022, p. 667]{status=verified}

Dissolved foil inventory: foil volume times the mean of the two surface concentrations, the relation [Schwenzer 2022, p. 668] prints for a linear profile across a palladium membrane, here with the foil volume A_foil d_foil and multiplied by M_T for a mass. For the surface-limited foil pump the profile is flat, so both surface concentrations equal c_T:

$$
I_{\mathrm{foil}} = A_{\mathrm{foil}}\, d_{\mathrm{foil}} \left( c_{\mathrm{lum}} + c_{\mathrm{perm}} \right) 0.5\; M_T
$$

::source[Schwenzer 2022, p. 668]{status=verified}

Effective inner-loop processing time with DIR, from a tritium balance over DIR loop, fuel clean-up and isotope separation [Meschini 2023, Eq. 41]:

$$
\dot m_{\mathrm{tot}}\; t_{p,\mathrm{eff}} = \dot m_{\mathrm{DIR}}\,\tau_{\mathrm{DIR}} + \dot m_{fc}\,\tau_{fc} + \dot m_{\mathrm{ISS}}\,\tau_{\mathrm{ISS}}
$$

::source[Meschini 2023, eq. 41]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| η_i | recovery fraction, all Q2 species | 0.8 | [Schwenzer 2024, Table A.1] |
| R_DIR | target DIR ratio, EU-DEMO | 0.8, argued to be an optimum between inner and outer loop loads | [Day 2022, Sec. 3.1 and 4.15.1] |
| - | tritium inventory of a 2 GW DEMO-1 relative to ITER: no DIR / DIR ratio 1 / DIR ratio 1 with a tritium plant scaled down to the smaller flow | about 3.75 / 2 / close to 1 (about 40 % less inventory at a DIR ratio of 1) | [Day 2013, Sec. 3 and Fig. 4] |
| f_DIR | DIR fraction in ARC-class study | 0.3 baseline, range 0.1 to 0.9 | [Meschini 2023, Table 3] |
| p_low | lower operating pressure of the foil pump plasma source | about 1 Pa | [Schwenzer 2024, Sec. 3.1.4 and Table A.1] |
| p_low,DIRL | ring line pressure held by the dwell bypass | 100 Pa | [Schwenzer 2024, Table A.1] |
| streams | torus to separation / recycled / to exhaust processing, as % of torus tritium input | 99.4 / 79.5 / 19.9 % | [Schwenzer 2024, Table 3.5] |
| K_Nb, K_V | Sieverts constants for tritium at 1000 K | 19.39 and 13.78 mol m⁻³ Pa⁻⁰·⁵ | [Schwenzer 2022, Sec. II.B, citing Peters 2020] |
| p_T2,down | tritium partial pressure downstream | 53 Pa (downstream total 105 Pa) | [Schwenzer 2022, Sec. II.B] |
| foil, per pump | area and thickness | 2.83 m², 0.1 mm | [Schwenzer 2022, Sec. II.B] |
| pumps | number and size | 54 tubular pumps, 2 m long, 0.45 m diameter, in 9 casks | [Schwenzer 2022, Sec. II.B] |
| I_foil | dissolved tritium, all pumps | 4.6 g (V) or 6.4 g (Nb) | [Schwenzer 2022, Sec. II.B] |
| I_gas | gaseous tritium in all foil pumps, 3 Pa upstream, 500 K | 2.8 g | [Schwenzer 2022, Sec. II.B] |
| I_MFP, other estimate | 200 m² foil at 700 °C: dissolved / gas / total | about 10 g / 1.5 g / 11.5 g | [Haertl 2022, Sec. 3.2] |
| loop residence times | DIRL / INTL / OUTL | 0.25 h / 1.7 h / 38 h | [Day 2022, Table 13] |
| TBR benefit | required TBR at η_f f_b = 1 %: no DIR / 80 % DIR | 1.120 / 1.075 | [Abdou 2021, Sec. 4.2.3] |

What it shows that a residence time cannot: the split of the exhaust into a fast loop and a slow loop, the loss of DIR during dwell (all gas goes to the tritium plant path), and helium and protium enrichment in the retentate.

Main limitation: recovery is an input. The model cannot say how much foil area or plasma power 80 % needs, and it assumes equal recovery for all isotopologues.

#### The same relations in Python

```python title="Splitter, DIR ratio and foil hold-up as functions"
import numpy as np

M_T = 3.016e-3  # molar mass of tritium atoms [kg/mol]


def permeate_flow(f_in, eta, p_in, p_low):
    """Permeate flow of one hydrogen isotope, zero below the cut-off [mol/s]."""
    return eta * f_in if p_in >= p_low else 0.0


def dir_ratio(f_recycled, f_exhaust):
    """Share of the exhaust hydrogen sent straight back to fuelling [-]."""
    return f_recycled / f_exhaust


def foil_concentration(k_sieverts, p_t2):
    """Dissolved tritium, c_T = K sqrt(p_T2) [mol/m3]."""
    return k_sieverts * np.sqrt(p_t2)


def foil_inventory(c_lum, c_perm, area, thickness, molar_mass=M_T):
    """Tritium dissolved in the foil, mean of the surface concentrations [kg]."""
    return area * thickness * (c_lum + c_perm) * 0.5 * molar_mass


def effective_processing_time(m_total, flows, times):
    """t_p,eff from the loop flows and their processing times [s]."""
    return np.dot(flows, times) / m_total


# 54 pumps of 2.83 m2 and 0.1 mm, 53 Pa of T2 downstream, 1000 K
area, thickness = 54 * 2.83, 1e-4
for metal, k in (("V", 13.78), ("Nb", 19.39)):
    c_t = foil_concentration(k, p_t2=53.0)
    print(
        f"{metal}: {foil_inventory(c_t, c_t, area, thickness) * 1e3:.1f} g"
    )  # 4.6 g, 6.5 g
```

With the foil data of the table, the dissolved inventory of all 54 pumps comes out at 4.6 g for vanadium and 6.5 g for niobium; [Schwenzer 2022, Sec. II.B] gives 4.6 g and 6.4 g.

#### As a PathSim block

`DirectRecyclingSplit` is the cut-off splitter above, applied to H, D and T with the same share for each, and the retentate as the feed minus the permeate; helium and impurities all go to the retentate. It has no state, so it holds no tritium: the foil hold-up above is not in the block.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import DirectRecyclingSplit

# illustrative feed [mol/s of atoms] at 3 Pa upstream, above the 1 Pa cut-off
feed = {"n_H_in": 1e-3, "n_D_in": 0.1, "n_T_in": 0.1, "n_He_in": 5e-3, "n_Z_in": 1e-3}
split = DirectRecyclingSplit(efficiency=0.8, cutoff_pressure=1.0)
sources = {port: Constant(value) for port, value in feed.items()}
pressure = Constant(3.0)
scope = Scope(labels=["perm_T", "ret_T"])

sim = Simulation(
    blocks=[*sources.values(), pressure, split, scope],
    connections=[
        *[Connection(src, split[port]) for port, src in sources.items()],
        Connection(pressure, split["p_in"]),
        Connection(split["perm_T"], scope[0]),
        Connection(split["ret_T"], scope[1]),
    ],
    dt=0.1,
    log=False,
)
sim.run(1.0)

time, (perm_t, ret_t) = scope.read()
print(f"{perm_t[-1] / feed['n_T_in']:.2f}")  # 0.80
```

::block{name=DirectRecyclingSplit}

#### Built or operated

- No fusion device or tritium plant has run a DIR loop. Separating fuel at the torus pumps was not required in earlier fuel cycle architectures, and the EU-DEMO pre-concept design is where it is defined [Day 2022, Sec. 4.3.1].
- The foil pump itself has been run only in laboratory rigs, at KIT and at the Colorado School of Mines; see Models B and C.
- Superpermeable membranes have been driven by the plasma of fusion devices: TEXTOR, and a niobium membrane that pumped deuterium in the JFT-2M tokamak [Peters 2020, Sec. 2.2, citing Shmayda et al. 1989 and Nakamura et al. 2000]. These tests pumped hydrogen; they did not return it to fuelling.

#### Further reading

- [Coleman 2019]: EU-DEMO fuel cycle model with the foil pumps as a separation fraction $f_{DIR}$, and parameter explorations of the design space.
- [Hattab 2026]: dynamic inner fuel cycle model (MINERVA) with DIR and an exhaust bypass; shows protium build-up at high separation efficiency.
- [Gomez-Perez 2026]: control-oriented dynamic model of the DIR loop and gas distribution in EU-DEMO.
- [Abdou 2021]: required tritium breeding ratio with and without DIR.
- [Meschini 2023]: ARC- and STEP-class fuel cycle with a DIR fraction swept from 0.1 to 0.9.

### Model B: Flux-limited foil area model

The permeate flow is limited by the superpermeation flux density times the foil area. The flux density is set by the atomic hydrogen supply (plasma power), not by the pressure difference. The DIR fraction then follows from area, flux and exhaust flow. The flux numbers are published; the min-form closure is own construction.

State variables: none (algebraic), or the Model A hold-ups.

Permeate flow capped by foil capacity (own construction using published flux densities):

$$
F_{Q_2,\mathrm{perm}} = \min\!\left( \eta_{\max}\, F_{Q_2,\mathrm{in}},\;\; j_{\mathrm{SP}}\, A_{\mathrm{foil}}\, \phi_{\mathrm{cap}} \right)
$$

::source[own construction]{status=own}

DIR fraction as measured for a 1 % He in H2 feed, written here as a fraction where the paper multiplies by 100 % [Li 2024, Eq. 1]:

$$
\mathrm{DIR}_f = \frac{n_{\mathrm{permeate}}}{0.99\; n_{\mathrm{feed}}}
$$

::source[Li 2024, eq. 1]{status=verified}

Helium concentration (in %) leaving in the retentate for a 1 % He feed, with DIR_f as a fraction [Li 2024, Eq. 2]:

$$
C_{He} = \frac{100}{100 - 99\; \mathrm{DIR}_f}
$$

::source[Li 2024, eq. 2]{status=verified}

Semi-batch DIR fraction from integrated flows [Li 2024, Eq. 3]:

$$
\mathrm{DIR}_f = \frac{\int n_{\mathrm{permeate}}\, dt}{0.99 \int n_{\mathrm{feed}}\, dt}
$$

::source[Li 2024, eq. 3]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| j_SP, Nb | plasma-driven permeation flux, Nb foil, 15 to 60 Pa upstream | 4 to 6 Pa m³ s⁻¹ m⁻²; scales linearly with microwave power (1 to 3 kW, 0.3 m source) | [Haertl 2022, Sec. 3.2.1] |
| j_SP, measured | H2 / D2 flux; highest so far | 4.3 / 4.4 Pa m³ s⁻¹ m⁻²; 6.6 for H2 | [Day 2022, Sec. 4.3.2] |
| j_SP, Nb (HERMESplus) | highest repeatable flux, Nb foil at 2.8 kW, 25 Pa, 900 °C; linear in plasma power, higher at lower pressure, independent of foil temperature from 600 to 900 °C | 6.7 Pa m³ s⁻¹ m⁻² (about 5.5e-3 mol H m⁻² s⁻¹) | [Kathage 2023, abstract and Sec. 3.1] |
| j_SP, PdCu | PdCu foil at 75 °C, 10 Pa, RF plasma | about 5e-3 mol(H) m⁻² s⁻¹; about 4e-3 at DIR_f = 92 % | [Li 2024, Sec. 3] |
| flux decline | drop in flux as DIR fraction rises to about 90 % | about 13 % | [Li 2024, Sec. 4] |
| A_foil, PdCu | area for 100 Pa m³/s exhaust at about 90 % DIR | about 22 m² | [Li 2024, abstract and Sec. 4] |
| A_foil, EU-DEMO | total foil surface, 10 ports, 6 pumps each | about 200 m² | [Haertl 2022, Sec. 3.2.3 and 3.2.7] |
| φ_cap | capacity factor: continuous / semi-batch | 90 % / 50 % assumed | [Li 2024, Sec. 4] |
| η_max | continuous DIR fraction demonstrated / semi-batch | 92 % / above 99.8 % | [Li 2024, abstract] |
| optimum pressure | upstream pressure for maximum atomic flux (PdCu rig) | 10 Pa | [Li 2024, Sec. 3] |
| compression | measured compression ratio across the foil | 70 (2 Pa to 140 Pa); up to 100 | [Peters 2017; Day 2022] |
| compression, HERMESplus | from 20 Pa upstream at 700 °C: Nb with H2 / Nb with D2 and V with both gases | 650 Pa (ratio 32.5) / 1000 Pa, where the safety limit of the rig halted the still rising pressure | [Kathage 2023, Sec. 3.1] |
| downstream pressure | flux maintained while compressing to | above 1000 Pa | [Li 2024, Sec. 1] |
| isotope effect | H versus D flux, plasma driven | nominally identical; no isotope effect found on Nb or V | [Li 2024, Sec. 1; Day 2022; Kathage 2023, Sec. 3.1] |
| isotope effect, atomizer | H2 / D2 / T2 pumping speed of a Nb membrane fed by a hot-filament atomizer, roughly as the inverse square root of the mass | 2.5 / 1.8 / 1.5 l cm⁻² s⁻¹ | [Musyaev 2005, Sec. III] |
| He effect, Nb | flux attenuated as He fraction rises 0 to 30 % at 807 °C | "significantly" | [Li 2024, Sec. 1, citing earlier work] |
| Q_DIRL | pure Q2 separated at 80 % DIR, EU-DEMO | about 341 Pa m³/s | [Teichmann 2024, Sec. IV.C] |

Derived check (own arithmetic): 341 Pa m³/s over 200 m² is 1.7 Pa m³ s⁻¹ m⁻², about a third of the measured flux density, so the EU-DEMO layout carries area margin.

What it shows that a residence time cannot: DIR fraction as a design output of foil area and plasma power; saturation when exhaust flow rises; the weak isotope dependence; the trade between DIR fraction and helium content of the retentate.

Main limitation: laboratory fluxes on square-centimetre to small-tube samples, mostly with protium and deuterium. Magnetic field, helium ion effects and long-term surface stability are open [Day 2022; Li 2024; Peters 2017].

#### The same relations in Python

```python title="Capped permeate and the Li 2024 relations"
def permeate_capped(f_in, eta_max, j_sp, area, phi_cap):
    """Permeate flow, capped by what the foil can pass [Pa m3/s]."""
    return min(eta_max * f_in, j_sp * area * phi_cap)


def dir_fraction(n_permeate, n_feed):
    """DIR fraction for a 1 % He in H2 feed [-]."""
    return n_permeate / (0.99 * n_feed)


def helium_in_retentate(dir_f):
    """Helium concentration of the retentate for a 1 % He feed [%]."""
    return 100 / (100 - 99 * dir_f)


# EU-DEMO: 341 Pa m3/s at 80 % DIR, 200 m2 of foil at the measured 4.3 Pa m3/s/m2
feed = 341 / 0.8
recycled = permeate_capped(feed, eta_max=0.8, j_sp=4.3, area=200, phi_cap=0.9)
print(f"{recycled:.0f} Pa m3/s, {recycled / 200:.1f} Pa m3/s/m2")  # 341, 1.7

# 92 % DIR fraction on the PdCu foil
print(f"{helium_in_retentate(0.92):.1f} % He")  # 11.2 % He
```

At the EU-DEMO design point the cap does not bind: 200 m² at the measured flux could pass about twice the 341 Pa m³/s required. A DIR fraction of 92 % leaves a retentate with 11.2 % helium.

#### As a PathSim block

`MetalFoilPump` caps the hydrogen absorbed upstream at the absorbed flux density times the foil area, which is the min-form above with $\eta_{\max} = 1$ and $\phi_{\mathrm{cap}} = 1$, and counts the cap in molecules. What then leaves downstream is set by the surface model of Model C, so the block is described there.

#### Built or operated

- HERMES at KIT: a 100 µm vanadium foil at about 290 °C with an electron cyclotron resonance plasma compressed hydrogen from 2 Pa upstream over nine hours [Peters 2017, Sec. 3].
- HERMESplus at KIT: niobium foils up to 1000 °C, 10 to 90 Pa upstream and a 0.3 m microwave source of 1 to 3 kW; the flux rose linearly with plasma power and stayed between 4 and 6 Pa m³ s⁻¹ m⁻² from 15 to 60 Pa [Haertl 2022, Sec. 3.2.1].
- HERMESplus with Nb and V foils: highest repeatable flux 6.7 Pa m³ s⁻¹ m⁻² (about 5.5e-3 mol H m⁻² s⁻¹), on a Nb foil at 2.8 kW, 25 Pa and 900 °C; no proof of a difference between protium and deuterium; in-situ heating recovered the foils from impurity contamination; the plasma source also ignited in magnetic fields up to 250 mT [Kathage 2023, Sec. 3].
- Colorado School of Mines: a 25 µm PdCu foil at 75 °C with an RF plasma reached a DIR fraction of 92 % continuously and above 99.8 % in semi-batch mode, from a 1 % He in H2 feed [Li 2024].
- RFNC-VNIIEF, Sarov (Prometheus setup): a cylindrical niobium membrane (100 mm diameter, 180 mm high, 0.1 mm wall), fed with atoms from tantalum ribbons at up to 2300 K rather than a plasma, pumped protium, deuterium and tritium at about 2.5, 1.8 and 1.5 l cm⁻² s⁻¹. It also ran a closed tritium circuit and separated tritium from helium. This is the only foil pump test with tritium found [Musyaev 2005, Sec. II to IV].

#### Further reading

- [Kathage 2023]: parametric HERMESplus results on Nb and V (power, pressure, temperature, isotopes) and plasma operation in magnetic fields up to 250 mT.
- [Haertl 2022]: the EU-DEMO pumping concept with metal foil pumps in the lower ports, and its foil area and inventory.
- [Day 2022]: the EU-DEMO fuel cycle with DIR, including the measured flux densities and compression ratios.
- [Peters 2017]: first superpermeation and compression results in HERMES.
- [Musyaev 2005]: tritium superpermeation through niobium and the isotope dependence of the pumping rate.

### Model C: Surface-limited superpermeation balance (own construction)

For a physics-based flux, treat the foil as one well-mixed concentration node. Atomic hydrogen is absorbed from the plasma side; dissolved hydrogen leaves by recombination on both surfaces. The published descriptions give the ingredients: flux independent of diffusivity and thickness, near-uniform concentration across the foil, recombination on both sides with different rates [Li 2024, Sec. 1; Peters 2017, Sec. 2]. The dynamic balance is own construction in the standard recombination-limited form; its steady permeation fraction is printed in [Peters 2020, Sec. 4.1]. The underlying surface model is attributed in Li 2024 to Pick and Sonnenberg (1985) and Livshits et al. (1990), which were not checked for these equations.

State variable: mean dissolved concentration c in the foil (per isotope).

Foil balance with atomic absorption and two-sided recombination (own construction):

$$
d_{\mathrm{foil}}\; \frac{dc}{dt} = \xi\; \Gamma_H - 2 K_{r,u}\, c^2 - 2 K_{r,d}\, c^2 + 2 K_{d,d}\; p_{\mathrm{down}}
$$

::source[own construction]{status=own}

Steady-state fraction of absorbed atoms that permeates in the surface-limited limit, for negligible downstream re-absorption [Peters 2020, Eq. 4.20]:

$$
\chi = \frac{K_{r,d}}{K_{r,u} + K_{r,d}}
$$

::source[Peters 2020, eq. 4.20]{status=verified}

Arrhenius solubility used for the hold-up [Peters 2017, Eq. 2]:

$$
S = S_0\, \exp\!\left( \frac{-E_{\mathrm{sol}}}{k T} \right)
$$

::source[Peters 2017, eq. 2]{status=verified}

Arrhenius diffusivity, which must stay fast enough not to limit the flux [Peters 2017, Eq. 1]:

$$
D = D_0\, \exp\!\left( \frac{-E_D}{k T} \right)
$$

::source[Peters 2017, eq. 1]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| ξ Γ_H | absorbed atomic flux | fit to measured j_SP of Model B | [Haertl 2022; Li 2024] |
| K_r,u / K_r,d | upstream / downstream recombination coefficients | not found in the sources read; asymmetry is what gives compression | — |
| T_foil | operating temperature | Nb up to 1000 °C; V at 290 °C in HERMES; PdCu at 75 °C | [Haertl 2022; Peters 2017; Li 2024] |
| minimum T | lower temperature bound for V | above 200 °C to stay in the α phase and avoid hydrides | [Peters 2017, Sec. 2.2] |
| compression limit | theoretical maximum compression | up to 1e10 | [Peters 2017, Sec. 2.3] |

What it shows that a residence time cannot: foil inventory transients at start-up and dwell, isotope exchange inside the foil, and the downstream pressure at which back-flow sets in.

Main limitation: own construction with unsourced surface coefficients. It is a place-holder for a FESTIM-derived surrogate rather than a validated model.

#### The same relations in Python

```python title="Foil balance and Arrhenius relations as functions"
def foil_rate(c, absorbed, k_r_up, k_r_down, k_d_down, p_down, thickness):
    """dc/dt of the mean dissolved concentration [mol/m3/s]."""
    gain = absorbed + 2 * k_d_down * p_down
    loss = 2 * (k_r_up + k_r_down) * c**2
    return (gain - loss) / thickness


def permeation_fraction(k_r_up, k_r_down):
    """Share of the absorbed atoms that leave downstream, chi [-]."""
    return k_r_down / (k_r_up + k_r_down)


def arrhenius(prefactor, energy_ev, temperature):
    """S or D from its prefactor and activation energy (k in eV/K)."""
    return prefactor * np.exp(-energy_ev / (8.617e-5 * temperature))


# equal recombination on both faces: half the absorbed atoms permeate
print(f"{permeation_fraction(1.0, 1.0):.2f}")  # 0.50
```

With equal recombination on both faces, half the absorbed atoms permeate. A larger downstream coefficient raises the share, which is what lets the foil pump against a higher downstream pressure.

#### As a PathSim block

`MetalFoilPump` takes its surface model from [Peters 2020, Sec. 4.2] and differs from the balance above in its state. It holds no foil concentration; its states are the amounts of H, D and T in the downstream volume. The absorbed atoms leave downstream with the share $\chi = 1/(1 + \sigma_u \alpha_{m,u} / \sigma_d \alpha_{m,d})$, written with the products of surface factor and sticking coefficient in place of the recombination coefficients. Downstream gas is re-absorbed by the foil and pumped away at a set speed. The absorption is capped as in Model B and stops below the cut-off pressure.

Run with the case of [Peters 2020, Fig. 4.8] (equal surfaces, closed downstream volume), the downstream pressure settles at 6.3 Pa against 5 Pa upstream. That is the steady state of the block's own balance, $p_d = \chi j / ((1 - \chi)\, \mu\, \sigma_d \alpha_{m,d})$.

```python title="Run the block"
from pathsim_fusion import MetalFoilPump
from pathsim_fusion.constants import GAS_CONSTANT

# Peters 2020 Fig. 4.8: 1 m2 of foil at 700 C, sticking 2e-5 on both faces,
# 0.1 Pa m3/(m2 s) absorbed upstream, closed downstream volume of 1 m3
T = 973.15
mfp = MetalFoilPump(
    area=1.0,
    volume=1.0,
    temperature=T,
    molar_mass=2.016e-3,
    sticking_upstream=2e-5,
    sticking_downstream=2e-5,
    absorbed_flux=0.1 / (GAS_CONSTANT * T),
    pumping_speed=0.0,
    cutoff_pressure=1.0,
    initial_value=np.zeros(3),
)
feed = [1e-3, 2e-3, 3e-3, 4e-4, 5e-4, 5.0]  # H, D, T, He, Z [mol/s] and p_in [Pa]
sources = [Constant(value) for value in feed]
scope = Scope(labels=["p_d"])

sim = Simulation(
    blocks=[*sources, mfp, scope],
    connections=[
        *[Connection(src, mfp[i]) for i, src in enumerate(sources)],
        Connection(mfp["p_d"], scope[0]),
    ],
    dt=1.0,
    log=False,
)
sim.run(2000)

time, (p_d,) = scope.read()
print(f"{p_d[-1]:.1f} Pa")
```

::block{name=MetalFoilPump}

#### Built or operated

- The rigs of Model B are the tests of this model too. In HERMES, plasma-driven permeation through vanadium was surface limited, and the gas-driven permeation grew between runs as the oxide layer on the foil changed [Peters 2017, Sec. 3.4].
- Superpermeation has been shown with Pd, Fe, Mo, Ni, V, Nb and coated composite foils, driven by filaments, glow discharges, beams, RF, ECR and multicusp plasmas [Peters 2020, Sec. 2.2].
- No measured recombination coefficients for the two faces of a pump foil were found.

#### Further reading

- [Peters 2020]: KIT thesis on the hydrogen-selective vacuum pump: surface-limited permeation model (Ch. 4) and the HERMES and HERMESplus results.
- [Pick 1985]: model of atomic hydrogen-metal interaction with surface concentration and dissociation barrier, the basis of enhanced uptake from atomic hydrogen.
- [Brice 1984]: analytical regimes of steady hydrogen transport in a wall exposed to plasma, with recombination limits on both faces.
- [Li 2024]: PdCu foil results and a discussion of the surface conditions needed for superpermeation.

**Start with Model B**, because it keeps the simple splitter of Model A but makes the DIR fraction depend on foil area and measured flux density, which are the quantities the designers actually vary.

## Unverified leads

- [Peters 2020] is now held and was read for the hardware notes and the `MetalFoilPump` surface model. The Sieverts constants of Model A, which Schwenzer 2022 takes from it, have not yet been checked in it.
- S. Hanke et al., "Progress of the R&D programme to develop a metal foil pump for DEMO", Fusion Engineering and Design 161 (2020) 111890: seen as reference 40 of Schwenzer 2024; DOI not confirmed.
- M. A. Pick, K. Sonnenberg, J. Nucl. Mater. 131 (1985) 208-220, DOI 10.1016/0022-3115(85)90459-3, and A. I. Livshits, M. E. Notkin, A. A. Samartsev, J. Nucl. Mater. 170 (1990) 79-94, DOI 10.1016/0022-3115(90)90329-L: seen in the reference list of Li 2024; Pick 1985 is now held, Livshits 1990 is not. Recombination coefficients for Model C should come from these or from the Peters thesis.
- C. Li et al., "Low temperature hydrogen plasma permeation in palladium and its alloys for fuel recycling in fusion systems", J. Nucl. Mater. 582 (2023) 154484, DOI 10.1016/j.jnucmat.2023.154484: reference list only.
- The 2025 SSRN preprint on exhaust bypass and DIR (https://papers.ssrn.com/abstract=5398054) has since appeared as [Hattab 2026], which is held.
- Luo et al., "Assessment of Metal Foil Pump Configurations for EU-DEMO", Energies (2024): search hit only. (Kathage et al. 2023 is now cited as [Kathage 2023].)

## References

- [Day 2013] C. Day, T. Giegerich, "The Direct Internal Recycling concept to simplify the fuel cycle of a fusion power plant", Fusion Engineering and Design 88 (2013) 616-620. https://doi.org/10.1016/j.fusengdes.2013.05.026 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Peters 2017] B. J. Peters, C. Day, "Analysis of low pressure hydrogen separation from fusion exhaust gases by the means of superpermeability", Fusion Engineering and Design 124 (2017) 696-699. https://doi.org/10.1016/j.fusengdes.2017.05.124 (full text read, open copy at https://doi.org/10.5445/IR/1000071242)
- [Li 2024] C. Li, J. D. Way, T. F. Fuerst, C. A. Wolden, "Direct internal recycling fractions approaching unity", Fusion Engineering and Design 209 (2024) 114705. https://doi.org/10.1016/j.fusengdes.2024.114705 (full text read, open copy at https://www.osti.gov/pages/biblio/2496607)
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141 (2019) 79-90. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read; models the foil pumps as a separation fraction f_DIR)
- [Gomez-Perez 2026] C. A. Gomez-Perez, M. van Berkel, L. Ozkan, "Dynamic analysis and control design for the gas distribution and storage system of the tritium fuel cycle in EU-DEMO", arXiv:2607.10866 (2026). https://arxiv.org/abs/2607.10866 (preprint, full text read; a control-oriented dynamic model of the DIR loop)
- [Peters 2020] B. J. Peters, "Development of a Hydrogen-Selective Vacuum Pump on the Basis of Superpermeation", dissertation, Karlsruhe Institute of Technology (2020). https://doi.org/10.5445/IR/1000122305 (full text held; Sec. 2.2, Sec. 4.2 and Fig. 4.8 read)
- [Kathage 2023] Y. Kathage, A. Vazquez Cortes, S. Merli, C. Day, T. Giegerich, S. Hanke, J. Igitkhanov, A. Schulz, M. Walker, "Experimental Progress in the Development of a Metal Foil Pump for DEMO", Plasma 6 (2023) 714-734. https://doi.org/10.3390/plasma6040049 (full text read)
- [Musyaev 2005] R. K. Musyaev, B. S. Lebedev, S. K. Grishechkin, A. A. Yukhimchuk, A. A. Busnyuk, M. E. Notkin, A. A. Samartsev, A. I. Livshits, "Tritium Superpermeability: Experimental Investigation and Simulation of Tritium Recirculation in 'Prometheus' Setup", Fusion Science and Technology 48 (2005) 35-38. https://doi.org/10.13182/FST05-A874 (full text read)
- [Hattab 2026] F. Hattab, Y. Igitkhanov, V. Narcisi, A. Santucci, F. Giannetti, G. V. Centomani, P. A. Staniec, R. Kembleton, T. Giegerich, "Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling", Fusion Engineering and Design 225 (2026) 115668. https://doi.org/10.1016/j.fusengdes.2026.115668 (full text held; abstract read)
- [Pick 1985] M. A. Pick, K. Sonnenberg, "A model for atomic hydrogen-metal interactions: application to recycling, recombination and permeation", Journal of Nuclear Materials 131 (1985) 208-220. https://doi.org/10.1016/0022-3115(85)90459-3 (full text held; abstract read)
- [Brice 1984] D. K. Brice, B. L. Doyle, "Steady state hydrogen transport in solids exposed to fusion reactor plasmas. Part I: Theory", Journal of Nuclear Materials 120 (1984) 230-244. https://doi.org/10.1016/0022-3115(84)90061-8 (full text held; abstract read)
