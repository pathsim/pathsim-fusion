---
id: FC-10
title: "Breeding blanket"
order: 100
status: notes
caption: "Fusion neutrons react with lithium in the blanket to produce tritium."
summary: "The blanket surrounds the plasma and makes the plant's tritium. Fusion neutrons react with lithium in the breeder."
receives: "Fusion neutrons, which breed tritium in the lithium of the breeder"
sends: "Bred tritium in the breeder flow to the extraction system (FC-11); a small part through the walls to coolant or building"
technologies:
  - key: A
    name: "Well-mixed breeder with mass-transfer release"
    anchor: model-a-well-mixed-breeder-volume-with-mass-transfer-release-paths
    how: "One concentration for the breeder; each release path removes area times mass-transfer coefficient times concentration."
    reported: "TBR of 3.57e-4 measured in a 100 mL salt crucible under 14 MeV neutrons, below the simulated value."
    blocks: ["WellMixedBlanket"]
  - key: B
    name: "Well-mixed breeder with series-resistance wall flux"
    anchor: model-b-well-mixed-breeder-with-series-resistance-wall-flux-sieverts-or-henry
    how: "The wall loss crosses the liquid film, the solubility jump and the wall in series, for PbLi (Sieverts) or FLiBe (Henry)."
    reported: "No measurement on a blanket found; tritium permeability, diffusivity and solubility of FLiBe measured through a nickel membrane at 500 to 700 °C."
    blocks: ["WellMixedBlanket"]
---
## What it is

The blanket surrounds the plasma and makes the plant's tritium. Fusion neutrons react with lithium in the breeder. It also carries most of the fusion heat to the power cycle.

Neutrons go in. Bred tritium, dissolved in the breeder, comes out with the breeder flow towards the extraction system. A small part instead crosses structural walls into coolant or building. In an ARC-class plant the blanket is a tank of molten FLiBe outside the vacuum vessel [Meschini 2023].

Physically, tritium is born in the liquid, mixes, and is carried away by flow. At walls it crosses a liquid boundary layer, dissolves in the metal and diffuses through. PbLi follows Sieverts' law, FLiBe follows Henry's law [Rader 2018]. In FLiBe, tritium is born as TF, and the salt redox state sets the TF/T2 split; only T2 permeates metal [Forsberg 2017].

## L1 model options

The L0 model the models replace is the residence-time balance [Abdou 2021; Meschini 2023], with source `TBR x burn rate` (Meschini 2023, eq. 26 uses exactly this source for the lumped outer fuel cycle).

### Model A: Well-mixed breeder volume with mass-transfer release paths

**Idea.** One concentration for the whole breeder volume. Each release path (free surface to sweep gas, wall) removes tritium at a rate `area x mass-transfer coefficient x concentration`. This is the model used to interpret the BABY and Kumagai molten-salt irradiation experiments [Delaporte-Mathurin 2025; Kumagai 2018, eqs. 1, 2].

**State variable.** Breeder tritium concentration c_salt (or inventory I = V c_salt).

**Equations** [Delaporte-Mathurin 2025, eqs. 5-8]:

$$
V \frac{dc_\mathrm{salt}}{dt} = S - Q_\mathrm{wall} - Q_\mathrm{top}
$$

::source[Delaporte-Mathurin 2025, eq. 5 (arXiv preprint)]{status=verified}

$$
S = \mathrm{TBR} \cdot \Gamma_n
$$

::source[Delaporte-Mathurin 2025, eq. 6 (arXiv preprint)]{status=verified}

$$
Q_i = A_i k_i \left( c_\mathrm{salt} - c_\mathrm{external} \right) \approx A_i k_i c_\mathrm{salt}
$$

::source[Delaporte-Mathurin 2025, eqs. 7, 8 (arXiv preprint)]{status=verified}

The Sherwood number ties k to diffusivity and a length scale [Delaporte-Mathurin 2025, eq. 3]:

$$
\mathrm{Sh} = \frac{k}{D / L}
$$

::source[Delaporte-Mathurin 2025, eq. 3 (arXiv preprint)]{status=verified}

For a plant blanket a flow-through term must be added. The BABY paper has none; the balance with it is the stirred-tank balance of [Hattab 2026, eq. 23], written for the inventory V c: the bred tritium as a source, the inflow at c_in, the outflow at the tank concentration c, and the release paths and decay as sinks:

$$
V \frac{dc}{dt} = \mathrm{TBR}\,\dot N_\mathrm{burn} + \dot V \left( c_\mathrm{in} - c \right) - \sum_i A_i k_i c - \lambda V c
$$

::source[own construction, built on Hattab 2026, eq. 23]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N_burn | tritium burn rate, ARC-class, 525 MWth | 9.3e-7 kg/s | [Meschini 2023, Table 3] |
| TBR | tritium breeding ratio | required value below 1.2 if TBE is 0.5-1 % | [Meschini 2023] |
| tau_BZ | L0 breeding-zone residence time, for comparison | 1.25 h, back-fitted to a 3 g inventory | [Meschini 2023, Table 4, citing Ferrero 2022] |
| I_blanket | steady tritium inventory of the ARC blanket from a CFD and transport model; 76 % of it in the Inconel 718 vessel, 23.8 % in the FLiBe | 3.16 g | [Ferrero 2022, p. 627] |
| k_top | salt-to-sweep-gas mass-transfer coefficient, 190 g ClLiF salt in a small crucible, natural convection | 9.11e-7 m/s (fitted) | [Delaporte-Mathurin 2025] |
| k_wall | salt-to-wall coefficient, same experiment | 3.65e-8 m/s (fitted) | [Delaporte-Mathurin 2025] |
| k_top, k_wall | same quantities, 300 mL of FLiNaK at 773 K under AmBe neutrons, fitted with eq. 3 of the source | 4.9e-7 and 1.9e-8 m/s | [Kumagai 2018, p. 1271] |
| D (T in FLiBe) | liquid diffusivity, 550-700 °C | 9.3e-7 exp(-42 kJ/mol / RT) m2/s | [Calderoni 2008, eq. 6] |
| V, A_i, V_dot | breeder volume, path areas, volumetric flow | design inputs | - |

**What it shows that a residence time cannot.** tau is no longer an input. It becomes V / (V_dot + sum A_i k_i), so inventory responds to flow rate, tank size and temperature. The split between extraction and wall loss follows from areas and coefficients.

**Main limitation.** k lumps boundary layer, interface and wall into one number. The BABY/Kumagai values are for small natural-convection crucibles and will not transfer to a forced-flow tank. No solubility appears, so PbLi and FLiBe look identical.

#### The same relations in Python

```python title="Release paths of a well-mixed breeder as functions"
import numpy as np


def source(tbr, neutron_rate):
    """Tritium bred per second, S = TBR x neutron rate [T/s]."""
    return tbr * neutron_rate


def release(area, k, c_salt, c_external=0.0):
    """Release through one path, Q = A k (c_salt - c_external) [mol/s]."""
    return area * k * (c_salt - c_external)


def mass_transfer_coefficient(sherwood, diffusivity, length):
    """k from the Sherwood number, k = Sh D / L [m/s]."""
    return sherwood * diffusivity / length


def residence_time(volume, flow, areas, ks, decay=0.0):
    """Time constant of the own flow-through balance, V / (V_dot + sum A k + lambda V) [s]."""
    return volume / (flow + np.dot(areas, ks) + decay * volume)


# share of the release that goes through the wall, per m2 of interface
for case, k_top, k_wall in (("BABY", 9.11e-7, 3.65e-8), ("Kumagai", 4.9e-7, 1.9e-8)):
    print(
        f"{case}: {release(1, k_wall, 1) / (release(1, k_wall, 1) + release(1, k_top, 1)):.1%}"
    )  # 3.9 %, 3.7 %
```

Per square metre of interface, the wall takes 3.9 % of the release with the BABY fit and 3.7 % with the Kumagai values; the free surface takes the rest.

#### As a PathSim block

`WellMixedBlanket` carries this balance with one release path, the wall, plus the breeder outflow $\dot V c$ to extraction. Its state is the breeder concentration $c$; the bred and returned tritium arrive on its inflow port. With a very large wall permeability its wall flux becomes $k c$, the liquid-limited form of [Delaporte-Mathurin 2025, eqs. 7, 8]. The free surface to a sweep gas is not a path of the block. It is run under Model B.

#### Built or operated

- BABY, MIT: a 100 mL crucible of molten ClLiF salt irradiated by two 14 MeV D-T neutron generators. The measured TBR was 3.57e-4, below the OpenMC value; the authors attribute the gap to permeation through the container walls, and fitted $k_\mathrm{top}$ and $k_\mathrm{wall}$ from the release transients [Delaporte-Mathurin 2025].
- BABY 1L: ten times the salt volume and four irradiations; measured TBRs agree with OpenMC, and release is diffusion-limited in the salt between 630 and 750 °C [Delaporte-Mathurin 2025b].
- Kumagai et al.: 300 mL of molten FLiNaK at 773 K irradiated by an AmBe neutron source at OKTAVIAN. More than 96 % of the recovered tritium left through the free surface, more than 98 % of it as TF or T2O; the fitted coefficients are those of the table above [Kumagai 2018, pp. 1271-1272].
- LIBRA, planned: about 1000 kg (500 L) of FLiBe with D-T neutron generators, aiming to show a TBR of at least 1 [Delaporte-Mathurin 2025].

#### Further reading

- [Delaporte-Mathurin 2025b]: second BABY campaign, with a proton recoil telescope for the neutron rate and hydrogen added to the carrier gas.
- [Delaporte-Mathurin 2026]: the ARC residence-time fuel cycle in PathSim, which this model refines.
- [Forsberg 2017]: TF and T2 chemistry in FLiBe, which the single concentration of this model ignores.

### Model B: Well-mixed breeder with series-resistance wall flux (Sieverts or Henry)

**Idea.** Keep one breeder node, but compute the wall loss from a physical resistance chain: liquid boundary layer, solubility jump at the interface, diffusion through the wall. The chain has published closed forms for both PbLi (Sieverts) and FLiBe (Henry). The tank balance is the stirred-tank balance of [Hattab 2026, eq. 23]; each flux law is cited.

**State variable.** Bulk breeder concentration C_B.

**Balance**, [Hattab 2026, eq. 23] for the inventory V C_B, with the wall flux and decay as sinks:

$$
V \frac{dC_B}{dt} = \mathrm{TBR}\,\dot N_\mathrm{burn} + \dot V \left( C_\mathrm{in} - C_B \right) - A_w J_w(C_B) - \lambda V C_B
$$

::source[own construction, built on Hattab 2026, eq. 23]{status=own}

**Wall flux, Sieverts liquid (PbLi), tube geometry, downstream concentration near zero** [Humrickhouse 2015, eqs. 8-9]:

$$
J_w = K_T C_B \frac{\zeta}{1 + \zeta}
$$

::source[Humrickhouse 2015, eq. 8 (INL preprint)]{status=verified}

$$
\zeta = \frac{2 \Phi_s}{K_T K_l \, d \ln(d_o / d)}
$$

::source[Humrickhouse 2015, eq. 9 (INL preprint)]{status=verified}

Plane-wall form of the same number [Alberghi 2022, eq. 28]:

$$
\zeta = \frac{D}{K_t} \frac{K_{s,s}}{K_{s,l}} \frac{1}{t}
$$

::source[Alberghi 2022, eq. 28 (PoliTO postprint)]{status=verified}

**Wall flux, Henry liquid (FLiBe)** [Rader 2018, eqs. 8-11]:

$$
\frac{C_{w,l}}{K_h} = \left( \frac{C_{w,s}}{K_s} \right)^2
$$

::source[Rader 2018, eq. 8 (OSTI accepted manuscript)]{status=verified}

$$
J_w = K_T \left( C_B - C_{w,l} \right) = \frac{2 D_s K_s \sqrt{C_{w,l} / K_h}}{d \ln(d_o / d)}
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

**Mass-transfer coefficient** from a Sherwood correlation [Humrickhouse 2015, eqs. 22-24]:

$$
\mathrm{Sh} = \alpha_c \, \mathrm{Re}^{\beta} \, \mathrm{Sc}^{\gamma}
$$

::source[Humrickhouse 2015, eq. 22 (INL preprint)]{status=verified}

$$
\mathrm{Sh} = \frac{d K_T}{D_l}
$$

::source[Humrickhouse 2015, eq. 23 (INL preprint)]{status=verified}

$$
\mathrm{Sc} = \frac{\mu}{\rho D_l}
$$

::source[Humrickhouse 2015, eq. 24 (INL preprint)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| alpha_c, beta, gamma | Sherwood coefficients, turbulent tube flow | 0.023, 0.83, 1/3 (Linton-Sherwood, 2000 < Re < 70000); five other sets tabulated | [Humrickhouse 2015, Table I] |
| K_l (PbLi) | Sieverts constant, lower bound | 1.26e-3 exp(-1350/RT) mol m-3 Pa-0.5, 508-700 K | [Humrickhouse 2015, Table II]; it is [Reiter 1991, eq. 3], 2.32e-8 exp(-1350/RT) in atomic fraction per Pa^0.5, extrapolated to tritium from H and D, times the molar density of PbLi |
| K_l (PbLi) | Sieverts constant, upper bound | 5.86e-2 mol m-3 Pa-0.5, 573-723 K | [Humrickhouse 2015, Table II] |
| K_l (PbLi) | measured with deuterium in a VST rig | (8.5 +/- 1.9)e-3 mol D m-3 Pa-0.5 | [Diaz-Alvarez 2021, abstract; per-run values in Sec. 5.5, Table 5.7] |
| D_l (PbLi) | diffusivity, lower / upper bound | 2.62e-9 exp(-6630/RT) / 2.50e-7 exp(-27000/RT) m2/s | [Humrickhouse 2015, Table II] |
| rho, mu (PbLi) | density, viscosity | 10520(1 - 1.13e-4 T) kg/m3; 1.87e-4 exp(11640/RT) Pa s | [Humrickhouse 2015, Table II] |
| Phi_s (RAFM) | wall permeability | 8.72e-8 exp(-41800/RT) mol m-1 s-1 Pa-0.5 | [Humrickhouse 2015, eq. 28] |
| K_h (FLiBe) | Henry constant | 8.27e-9 exp(4.27e-3 T); units not printed in the table | [Rader 2018, Table II, attributed to Stempien thesis] |
| K_h (FLiBe) | Henry constant of H2, converted from Malinauskas and Richardson, assumed for T2 | 2.714e-8 exp(4.235e-3 T) mol m-3 Pa-1, T in °C | [Stempien 2016, eq. 13] |
| K_h (FLiBe) | solubility of T measured through nickel, 500-700 °C; used as the Henry constant by [Stempien 2016] and [Ferrero 2022] | 7.9e-2 exp(-35 kJ/mol / RT), units printed as mol m-3 Pa-1 | [Calderoni 2008, eq. 7] |
| K_h (FLiBe) | Calderoni value at the ARC operating temperature | 4.54e-4 mol m-3 Pa-1 | [Ferrero 2022, Table III] |
| D_l (FLiBe) | diffusivity | 9.3e-7 exp(-42 kJ/mol / RT) m2/s | [Calderoni 2008, eq. 6]; [Rader 2018, Table II] |
| rho, mu (FLiBe) | density, viscosity | 2415.6 - 0.49072 T kg/m3; 1.16e-4 exp(3755/T) Pa s | [Rader 2018, Table II] |
| K_s, D_s (nickel wall) | wall solubility, diffusivity | 953 exp(-10.7 kJ/mol / RT); 7.43e-7 exp(-44.1 kJ/mol / RT) m2/s | [Rader 2018, Table II] |

:::discrepancy[Published Henry constants of FLiBe differ by about three orders of magnitude]
At 700 °C the Calderoni correlation gives 1.0e-3 mol m-3 Pa-1, the Stempien fit for H2 5.2e-7. Calderoni prints the unit mol/(m3 Pa), but fits the measured flux with the square root of the T2 pressure [Calderoni 2008, eqs. 2, 7], so the printed unit and the flux law do not agree. A study with the Henry form of this model has to state which value it uses.
:::

**What it shows that a residence time cannot.** The model tells which resistance limits wall loss (zeta for PbLi, a concentration-dependent number for FLiBe). It reproduces the published observation that the PbLi solubility uncertainty changes the answer by more than an order of magnitude [Humrickhouse 2015]. For FLiBe the permeated fraction depends on concentration, so losses do not scale linearly with power. A residence time has no such behaviour.

**Main limitation.** A single well-mixed node ignores concentration gradients along the flow path and MHD velocity profiles in PbLi. Surface (recombination) limits are not included; [Alberghi 2022] shows they matter for oxidised or group-V walls. FLiBe redox chemistry (TF versus T2) is not modelled [Forsberg 2017]. Downstream concentration is assumed near zero.

#### The same relations in Python

```python title="Series-resistance wall flux as functions"
R = 8.314  # gas constant [J/mol/K]


def zeta_tube(permeability, k_t, k_l, d, d_o):
    """Wall-to-liquid resistance number of a tube, Sieverts liquid [-]."""
    return 2 * permeability / (k_t * k_l * d * np.log(d_o / d))


def flux_sieverts(c_b, k_t, zeta):
    """Wall flux into a sink at zero pressure, J = K_T C_B zeta / (1 + zeta) [mol/m2/s]."""
    return k_t * c_b * zeta / (1 + zeta)


def alpha_henry(k_h, d_s, k_s, k_t, d, d_o):
    """Concentration scale of the Henry wall flux [mol/m3]."""
    return (d_s * k_s / (k_t * d * np.log(d_o / d))) ** 2 / k_h


def flux_henry(c_b, k_t, alpha):
    """Wall flux for a Henry liquid, J = K_T (C_B - C_w,l) [mol/m2/s]."""
    c_wl = c_b + alpha * (2 - 2 * np.sqrt(c_b / alpha + 1))
    return k_t * (c_b - c_wl)


def k_from_sherwood(d, d_l, re, sc, a=0.023, b=0.83, g=1 / 3):
    """K_T from Sh = a Re^b Sc^g = d K_T / D_l [m/s]."""
    return a * re**b * sc**g * d_l / d


# PbLi in a RAFM tube at 743.15 K: 10 mm bore, 0.5 mm wall, K_T = 0.414 mm/s
T = 743.15
k_l = 1.26e-3 * np.exp(-1350 / (R * T))  # Sieverts constant, lower bound
phi_s = 8.72e-8 * np.exp(-41800 / (R * T))  # RAFM permeability
z = zeta_tube(phi_s, 0.414e-3, k_l, 0.010, 0.011)
print(f"zeta = {z:.3f}, wall share of the resistance {1 / (1 + z):.2f}")  # 0.503, 0.67
```

With the RAFM permeability and the lower PbLi solubility bound of the table, the tube of [Rader 2018, Table III] gives $\zeta = 0.503$, the value printed there. Two thirds of the resistance to wall loss is then in the wall.

#### As a PathSim block

`WellMixedBlanket` is this balance with $\dot V C_\mathrm{in}$ and the bred tritium summed on its inflow port. Its state is $C_B$. It uses the plane-wall form of the flux, $\zeta = P_m / (K_T K_l \delta)$, and $J = 2 K_T b c / (b + \sqrt{b^2 + 4 K_T^2 c})$ with $b = P_m / (\delta \sqrt{K_h})$ for a Henry liquid. These equal the tube forms above with $\delta = (d/2) \ln(d_o/d)$; for a Henry liquid the plane form is the algebraic rearrangement of $K_T (C_B - C_{w,l})$ with $\alpha = b^2 / (4 K_T^2)$. The wall is diffusion-limited and the coolant at zero partial pressure, as on this page.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import WellMixedBlanket

# 1 m3 of PbLi, 0.01 m3/s to extraction, 10 m2 of the tube wall above as a plane wall
delta = 0.010 / 2 * np.log(0.011 / 0.010)  # effective thickness of the tube wall [m]
blanket = WellMixedBlanket(
    volume=1.0,
    flow_rate=0.01,
    wall_area=10.0,
    wall_thickness=delta,
    mass_transfer_coefficient=0.414e-3,
    permeability=phi_s,
    solubility_law="sieverts",
    solubility=k_l,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
bred = Constant(1e-4)  # TBR x burn rate [mol/s], illustrative
scope = Scope(labels=["permeated"])
links = [Connection(bred, blanket), Connection(blanket["permeated"], scope[0])]

sim = Simulation([bred, blanket, scope], links, dt=1.0, log=False)
sim.run(1000)

time, (permeated,) = scope.read()
print(f"{permeated[-1] / 1e-4:.3f}")  # 0.122 of the bred tritium goes to the coolant
```

The steady share $A K_T \tfrac{\zeta}{1+\zeta} / (\dot V + A K_T \tfrac{\zeta}{1+\zeta}) = 0.122$ is reached within a few time constants of about 90 s.

::block{name=WellMixedBlanket}

#### Built or operated

- STAR facility, INL: tritium permeated through a 2 mm nickel membrane into a layer of molten FLiBe at 500 to 700 °C; permeability, diffusivity and solubility of tritium in FLiBe were derived [Calderoni 2008].
- The TRIDENT model of tritium transport in FLiBe matched the transient and steady results of static-salt diffusion tests in FLiBe and FLiNaK; no forced-convection loop data with tritium existed [Stempien 2016]. Its wall boundary is the one of this model: Henry's law in the salt, Sieverts' law in the metal, equal T2 pressure at the interface and equal fluxes on both sides of it [Stempien 2016, eqs. 27-30].
- PbLi: the Sieverts constant of deuterium was measured in a vacuum sieve tray rig at KIT [Diaz-Alvarez 2021].
- No blanket-scale measurement of wall loss was found.

#### Further reading

- [Stempien 2016]: TRIDENT, a FLiBe model with redox chemistry, mass transfer, wall diffusion and graphite uptake.
- [Urgorri 2017]: EcosimPro system model of the EU DCLL blanket for a pulsed DEMO; the mean permeation from PbLi to the helium coolant is 1.66 mg/h and the mean inventory of the whole system 417 mg, with an 80 % extraction efficiency assumed.
- [Forsberg 2017]: review of tritium control in salt-cooled reactors, with barrier and double-wall options.

## Unverified leads

- Abdou 2021 and Forsberg 2017 author lists are truncated to the eight names shown in the metadata record seen.
- Fuerst, Taylor, Humrickhouse, "Tritium Transport Phenomena in Molten-Salt Reactors", INL/EXT-21-63108 (2021), https://www.osti.gov/servlets/purl/1777267: the report exists and was downloaded, but its text layer is unreadable (font-encoded, checked again 2026-12-10), so no equations or numbers were taken from it. It likely contains a FLiBe-specific transport framework.
- TRIOMA (Ferrero and Meschini) and the EcosimPro tritium libraries of Candido/Utili: not located in this session.

## References

- [Abdou 2021] M. Abdou, M. Riva, A. Ying, C. Day, A. Loarte, L. Baylor, P. Humrickhouse, T. Fuerst, et al. Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency. Nuclear Fusion 61, 013001 (2021). https://doi.org/10.1088/1741-4326/abbf35
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Hattab 2026] F. Hattab, Y. Igitkhanov, V. Narcisi, A. Santucci, F. Giannetti, G.V. Centomani, P.A. Staniec, R. Kembleton, T. Giegerich. Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling. Fusion Engineering and Design 225, 115668 (2026). https://doi.org/10.1016/j.fusengdes.2026.115668 (eq. 23 read)
- [Delaporte-Mathurin 2025] R. Delaporte-Mathurin et al. Advancing tritium self-sufficiency in fusion power plants: insights from the BABY experiment. Nuclear Fusion 65, 026037 (2025). https://doi.org/10.1088/1741-4326/ada2ab (full text read as arXiv:2412.02721; equation numbers may differ from the journal version)
- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (full text read as preprint INL/CON-14-32207, https://www.osti.gov/servlets/purl/1236843; equation numbers may differ from the journal version)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (full text read as accepted manuscript, https://www.osti.gov/servlets/purl/1454407; equation numbers may differ from the journal version)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083 (full text read as postprint, https://iris.polito.it/handle/11583/2957914; equation numbers may differ from the journal version)
- [Urgorri 2017] F.R. Urgorri, C. Moreno, E. Carella, D. Rapisarda, I. Fernandez-Berceruelo, I. Palermo, A. Ibarra. Tritium transport modeling at system level for the EUROfusion dual coolant lithium-lead breeding blanket. Nuclear Fusion 57, 116045 (2017). https://doi.org/10.1088/1741-4326/aa7f9d
- [Forsberg 2017] C. Forsberg, S. Lam, D. Carpenter, D. Whyte, R. Scarlat, C. Contescu, L. Wei, J. Stempien, et al. Tritium control and capture in salt-cooled fission and fusion reactors: status, challenges, and path forward. Nuclear Technology 197, 119-139 (2017). https://doi.org/10.13182/NT16-101 (read at https://www.osti.gov/pages/servlets/purl/1394392)
- [Diaz-Alvarez 2021] E. Diaz-Alvarez. Experimental study on deuterium extraction from liquid Pb-Li with the vacuum sieve tray technique for the European DEMO fusion reactor. Doctoral thesis, KIT (2021). https://publikationen.bibliothek.kit.edu/1000142627
- [Ferrero 2022] G. Ferrero, S. Meschini, R. Testoni. A preliminary CFD and tritium transport analysis for ARC blanket. Fusion Science and Technology 78, 617-630 (2022). https://doi.org/10.1080/15361055.2022.2096365 (full text read)
- [Reiter 1991] F. Reiter. Solubility and diffusivity of hydrogen isotopes in liquid Pb-17Li. Fusion Engineering and Design 14, 207-211 (1991). https://doi.org/10.1016/0920-3796(91)90003-9 (full text read)
- [Calderoni 2008] P. Calderoni, P. Sharpe, M. Hara, Y. Oya. Measurement of tritium permeation in flibe (2LiF-BeF2). Fusion Engineering and Design 83, 1331-1334 (2008). https://doi.org/10.1016/j.fusengdes.2008.05.016 (full text read)
- [Kumagai 2018] K. Kumagai, T. Tanaka, J. Yagi, T. Watanabe, F. Sato, S. Tamaki, I. Murata, A. Sagara. Tritium release from molten salt FLiNaK under low flux neutron irradiation with an AmBe neutron source. Fusion Engineering and Design 136, 1269-1272 (2018). https://doi.org/10.1016/j.fusengdes.2018.04.115 (full text read; its coefficients are those the BABY paper quotes)
- [Delaporte-Mathurin 2025b] R. Delaporte-Mathurin, N. Goles, C. Dunn, E. Edwards, S. Ferry, R. MacDonald, E. Peterson, D. Pettinari, S. Segantin, W. Zhou, K.B. Woller. BABY 1L: first tritium breeding campaign results. arXiv:2509.26174 (2025). https://arxiv.org/abs/2509.26174 (abstract only)
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751 (abstract read)
- [Stempien 2016] J.D. Stempien, R.G. Ballinger, C.W. Forsberg. An integrated model of tritium transport and corrosion in Fluoride Salt-Cooled High-Temperature Reactors (FHRs), Part I: theory and benchmarking. Nuclear Engineering and Design 310, 258-272 (2016). https://doi.org/10.1016/j.nucengdes.2016.10.051 (full text read)
