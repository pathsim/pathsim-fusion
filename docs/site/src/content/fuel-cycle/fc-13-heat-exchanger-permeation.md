---
id: FC-13
title: "Heat exchanger permeation"
order: 130
status: notes
caption: "Tritium can pass through the tube walls into the secondary circuit."
summary: "The heat exchanger moves blanket heat to the power cycle. Its tubes are thin, hot and have a huge area."
receives: "Primary fluid carrying the tritium that extraction left behind (FC-11)"
sends: "Most of the tritium back to the blanket with the primary fluid; a small part through the tube walls to the secondary side"
technologies:
  - key: A
    name: "Gas primary side with regime switch and PRF"
    anchor: model-a-gas-primary-side-membrane-flux-with-regime-switch-and-prf
    how: "Tritium in the helium coolant permeates the steam generator wall, surface-limited or diffusion-limited, reduced by a barrier."
    reported: "Oxide layers cut permeation through steam-generator alloys by two to three orders of magnitude in laboratory tests."
    blocks: ["SteamGeneratorPermeation"]
  - key: B
    name: "Liquid primary side, series-resistance tube bank"
    anchor: model-b-liquid-primary-side-tube-bank-with-series-resistance-pbli-or-flibe
    how: "Tritium crosses the liquid film, the solubility jump and the tube wall; integrating along the tube gives the lost fraction."
    reported: "Up to 15 % of MSRE tritium calculated to reach the radiator cooling air; 8 to 12 % found there."
    blocks: ["PermeatorAgainstVacuum"]
  - key: C
    name: "Double-wall tube with swept gap"
    anchor: model-c-double-wall-tube-with-swept-annulus
    how: "Two walls in series with a swept gas gap that carries permeated tritium to detritiation."
    reported: "No measurement found; an ARC-class design study found very low extraction by the sweep but an effective barrier."
    blocks: ["DoubleWallPermeation"]
---
## What it is

The heat exchanger moves blanket heat to the power cycle. Its tubes are thin, hot and have a huge area. That makes them the main path for tritium into the secondary side [Rader 2018].

Primary fluid carrying leftover tritium goes in. Most tritium stays in the primary fluid and returns to the blanket. A small part permeates the tube walls into the secondary fluid or steam.

Tritium crosses a boundary layer in the primary fluid, dissolves in the tube metal, diffuses, and leaves the far surface. Any of these steps can limit the rate. Mitigation options are permeation barriers (oxide or tungsten layers) and double-wall tubes with a sweep gas or getter [Forsberg 2017]. For ARC, a double-walled exchanger with sweep gas is one assumed option [Meschini 2023].

## L1 model options

A heat exchanger is, for tritium, a permeator with a coolant instead of vacuum on the far side [Rader 2018]. The FC-11 relations therefore carry over.

### Model A: Gas primary side, membrane flux with regime switch and PRF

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

Here c* is the dimensionless downstream-face concentration. The regime number and the same relation come from [Ali-Khan 1978]: its eq. 9 defines $W' = 2\sigma k_r x_0 K_s \sqrt{p_1}/D$, which is the $W$ above with $K_r = 2\sigma k_r$ ($k_r$ there counts H$_2$ molecules released, $\sigma$ is the roughness), and its eq. 16, $W' u^2 = \sqrt{1 - u^2} - u$, gives the quartic when squared. Its Table 1 lists the scaled flux, 0.296 at $W' = 1$.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| W bounds | surface-limited below about 7e-2; diffusion-limited above about 4e2 | - | [Alberghi 2022] |
| PRF | permeation reduction factor, oxide layer on helium channels | 10 used; 1-100 in earlier assessments | [Franza 2013] |
| PRF (measured) | Incoloy 800 oxidised in steam for 150 days | 41 at 520 °C; 148 at 725 °C; 167 to about 500 at 660 °C | [Bell 1979, Table 2] |
| SG regime | assumed for oxidised steam-generator tubes | surface-limited | [Franza 2013, Table 4-3] |
| p_HT | allowed HT pressure in EU-DEMO helium coolant | 0.04 Pa | [Narcisi 2024] |
| tau_HX | L0 heat-exchanger residence time, ARC, for comparison | 1000 s | [Meschini 2023, Table 4] |

**What it shows that a residence time cannot.** Losses scale with p^0.5 or with p depending on regime. That decides whether adding H2 to the coolant or lowering the tritium level is effective. Franza notes that applying a PRF to a surface-limited model has no physical meaning; the model makes this explicit [Franza 2013].

**Main limitation.** One wall temperature for the whole exchanger, although permeability varies strongly along a real unit. [Franza 2013] takes oxidised steam-generator tubes as surface-limited, while [Bell 1979] reports that tritium permeation through oxide layers goes with the 0.5 power of pressure, not the first power (p. 4), so the regime of an oxidised wall is not settled.

#### The same relations in Python

```python title="Steam generator permeation and the regime number as functions"
import numpy as np


def flux_diffusion(permeability, area, thickness, p_ht, prf=1.0):
    """Diffusion-limited steam generator permeation [mol/s]."""
    return permeability * area / (prf * thickness) * np.sqrt(p_ht)


def flux_surface(k_r, k_s, area, p_ht, roughness=1.0):
    """Surface-limited steam generator permeation [mol/s]."""
    return roughness * k_r * k_s**2 * area / 2 * p_ht


def permeation_number(k_r, k_s, thickness, p, diffusivity):
    """W = K_r K_s t sqrt(p) / D [-]."""
    return k_r * k_s * thickness * np.sqrt(p) / diffusivity


def scaled_flux(w):
    """J* = W c*^2, with c* the positive root of W^2 c^4 + 2 W c^3 + 2 c^2 = 1."""
    roots = np.roots([w**2, 2 * w, 2, 0, -1])
    c = roots[(abs(roots.imag) < 1e-12) & (roots.real > 0)].real[0]
    return w * c**2


# J* against its two limits, W / 2 and 1
for w in (0.07, 1.0, 400.0):
    print(f"W = {w}: J* = {scaled_flux(w):.3f}")  # 0.033, 0.296, 0.950
```

At $W = 0.07$ the scaled flux is within 6 % of the surface limit $W/2$, and at $W = 400$ within 5 % of the diffusion limit 1. Between the two, at $W = 1$, it is 0.296.

#### As a PathSim block

`SteamGeneratorPermeation` has no state: it maps the coolant HT partial pressure to the permeation rate. It solves the quartic above for every pressure, so it moves smoothly between [Franza 2013, eqs. 3.23, 3.24] instead of switching regime. In the block $W = \mathrm{PRF}\, k_r K_S^2 \sqrt{p}\, \Delta x / P_m$, which is the $W$ above with $P_m = D K_S$; the PRF therefore acts on the diffusion branch only, and the roughness $\sigma$ is folded into $k_r$.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import SteamGeneratorPermeation

# illustrative wall with W = 1 at 0.04 Pa of HT
area, thickness, perm, k_s = 1000.0, 2e-3, 1e-11, 1e-2
k_r = perm / (k_s**2 * thickness * np.sqrt(0.04))  # sets W = 1
sg = SteamGeneratorPermeation(
    area=area,
    wall_thickness=thickness,
    permeability=perm,
    solubility=k_s,
    recombination_coefficient=k_r,
    permeation_reduction_factor=1.0,
)
p_ht = Constant(0.04)
scope = Scope(labels=["permeated"])

sim = Simulation(
    [p_ht, sg, scope], [Connection(p_ht, sg), Connection(sg, scope[0])], log=False
)
sim.run(2)

time, (permeated,) = scope.read()
print(
    f"{permeated[-1] / flux_diffusion(perm, area, thickness, 0.04):.3f}"
)  # 0.296, as J* at W = 1
```

::block{name=SteamGeneratorPermeation}

#### Built or operated

- Helium-cooled fission reactors have operated steam generators with a tritium-bearing primary. TPAC, a tritium code for very high temperature reactors with heat exchanger permeation as the main path, was checked against the Peach Bottom HTGR: its permeation model against rates measured on the steam-generator tubing at end of life (Sec. 5.2), and its primary-coolant tritium concentration against the 1974 measurements, which ranged from about 2e-6 to 3e-4 µCi/cm³; the computed values fall in the upper part of that range (Sec. 5.5) [Oh 2009].
- Oxide layers formed on steam-generator alloys reduced permeation by two to three orders of magnitude in laboratory tests; the authors caution that this may not hold in operating steam generators [Bell 1979, abstract and Table 2].
- No fusion steam generator has operated.

#### Further reading

- [Bell 1979]: measured tritium permeation through steam-generator alloys, bare and oxidised.
- [Oh 2009]: the TPAC tritium code for a helium-cooled reactor and its hydrogen plant, with purification and heat exchanger permeation.
- [Forsberg 2017]: why barrier performance in large systems falls short of laboratory values.

### Model B: Liquid primary side, tube bank with series resistance (PbLi or FLiBe)

**Idea.** Add the liquid boundary layer and the solubility jump to the wall. Integrating along the tube gives the fraction of incoming tritium lost to the secondary side, in closed form. Using the vacuum-permeator solutions for a heat exchanger is **own transfer**, valid while the secondary-side tritium pressure is negligible.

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

A barrier enters the diffusion-limited branch by replacing Phi_s with Phi_s / PRF. This is **own combination** of the PRF definition in [Franza 2013] with the zeta of [Humrickhouse 2015]; zeta then falls by the same factor.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| alpha_c, beta, gamma | Sherwood coefficients, turbulent tube flow | 0.023, 0.83, 1/3 (Linton-Sherwood); 0.0096, 0.913, 0.346 (Harriott-Hamilton, 430 < Sc < 100000) | [Humrickhouse 2015, Table I] |
| Phi_s (RAFM) | wall permeability | 8.72e-8 exp(-41800/RT) mol m-1 s-1 Pa-0.5 | [Humrickhouse 2015, eq. 28] |
| K_l, D_l (PbLi) | bounds, see FC-10 table | 1.26e-3 exp(-1350/RT) to 5.86e-2 mol m-3 Pa-0.5 | [Humrickhouse 2015, Table II] |
| FLiBe / nickel properties | K_h, D_l, K_s, D_s, rho, mu | see FC-10 table | [Rader 2018, Table II] |
| FLiBe tube example | d = 25.4 mm, wall 0.25 mm, v = 2.5 m/s, 973.15 K | Re = 20616, Sc = 595, Sh = 837, K_T = 0.171 mm/s, xi = 174 | [Rader 2018, Tables I and III] |
| PbLi tube example | d = 10 mm, wall 0.5 mm, v = 1.768 m/s, 743.15 K | Re = 1.385e5, Sc = 40.35, Sh = 1310, K_T = 0.414 mm/s, zeta = 0.503 | [Rader 2018, Tables I and III] |
| size reference | PWR steam generator: about 15000 tubes of 20.74 m | - | [Humrickhouse 2015, Table III] |
| W, zeta regime map | liquid-limited if zeta well above 1 and W above 1/zeta | - | [Alberghi 2022, Table 1] |

**What it shows that a residence time cannot.** The lost fraction depends on flow speed, tube size, temperature and wall material. For FLiBe the example gives xi = 174, so the salt boundary layer limits the loss and a barrier helps little until PRF is large. For PbLi the regime depends on which solubility data are right [Humrickhouse 2015]. The model also shows the trade stated by Humrickhouse: properties that make extraction easy make exchanger losses high.

**Main limitation.** Secondary-side back-pressure is zero. Isothermal tube. Tube-side turbulent correlations only, so shell-side or printed-circuit geometries need other correlations. Barrier performance in large systems is much poorer than laboratory values because of microcracks [Forsberg 2017].

#### The same relations in Python

```python title="Lost fraction of a liquid-side tube bank as functions"
def lost_fraction_sieverts(k_t, length, v, d, zeta):
    """f_perm = 1 - exp(-tau zeta / (1 + zeta)), tau = 4 K_T L / (v d)."""
    tau = 4 * k_t * length / (v * d)
    return 1 - np.exp(-tau * zeta / (1 + zeta))


def lost_fraction_henry(k_t, length, v, d, xi):
    """f_perm in the two limits of a Henry liquid."""
    tau = 4 * k_t * length / (v * d)
    if xi > 1:
        return 1 - np.exp(-tau)  # liquid limited, xi >> 1
    return 1 - (1 - tau * np.sqrt(xi)) ** 2  # wall limited, sqrt(xi) << 1


# one 20.74 m tube, with the Rader Table III conditions
print(f"FLiBe: {lost_fraction_henry(0.171e-3, 20.74, 2.5, 0.0254, 174):.3f}")  # 0.200
print(
    f"PbLi: {lost_fraction_sieverts(0.414e-3, 20.74, 1.768, 0.010, 0.503):.3f}"
)  # 0.478
```

For one 20.74 m tube, the length of the PWR steam generator tubes in the size reference, the conditions of [Rader 2018, Tables I and III] lose 20 % of the incoming tritium for FLiBe and 48 % for PbLi. This is own arithmetic with the tabulated values.

#### As a PathSim block

No FC-13 block covers this model. A single-wall tube bank into a sink at zero partial pressure is the `PermeatorAgainstVacuum` block of FC-11: the tubes are split into cells along their length, and its steady efficiency tends to $f_{perm}$. A barrier enters by dividing the wall permeability by the PRF, as above. The block is run on the FC-11 page; with the PbLi conditions above, 50 cells and a 20.74 m tube it gives 0.476 against the closed-form 0.478.

::block{name=PermeatorAgainstVacuum}

#### Built or operated

- MSRE, Oak Ridge (8 MW thermal, 1960s), with FLiBe-based salts in both loops [Forsberg 2017]. Calculations of its tritium distribution predicted up to 15 % in the radiator cooling air downstream of the coolant salt, more than 50 % in the fuel-pump off-gas and up to 40 % in the reactor cell. The measured split was 58 to 65 % through the fuel-salt off-gas, 0 to 13 % to the reactor cell, about 1.5 % through the coolant-salt off-gas and 8 to 12 % in the radiator cooling air, with 12 to 25 % unaccounted for (p. 4). This agreed reasonably with the calculation except for the much smaller amount in the reactor cell [Briggs 1970].
- STAR facility, INL: tritium permeation through a 2 mm nickel membrane into a layer of molten FLiBe, measured at 500 to 700 °C with an argon sweep above the salt; the steady flow gives the permeability and the transient the diffusivity of tritium in FLiBe [Calderoni 2008].
- No PbLi heat exchanger operated with tritium was found.

#### Further reading

- [Stempien 2016]: TRIDENT, a FLiBe tritium model with heat exchanger permeation, benchmarked on static-salt diffusion tests.
- [Briggs 1970]: the calculated and measured tritium distribution of the MSRE.
- [Calderoni 2008]: tritium transport properties of FLiBe measured at INL.
- [Urgorri 2017]: a system-level DCLL tritium model in which the PbLi-water exchanger is a straight tube with a steel wall (21.8 m², 31.7 m³), discretised along its axis; it finds negligible permeation in the exchanger because of the high PbLi mass flow rate.

### Model C: Double-wall tube with swept annulus

**Idea.** Two walls in series with a swept gap between them. The gap is a third well-mixed node whose tritium is carried to detritiation. No ready 0-D model was found; the gap is written as a stirred-tank node [Hattab 2026, eq. 23] fed and drained by the wall-flux relations above. The resulting balance is **own construction**.

**State variable.** Tritium partial pressure p_gap in the annulus (gas amount n_gap).

**Equations.** The gap balance is [Hattab 2026, eq. 23] for the gap inventory: the inner-wall flux J_1 from model B (back-pressure neglected) as the source, the outer wall in the diffusion-limited form of [Franza 2013, eq. 3.23] as a sink, and the sweep outflow at the tritium mole fraction p_gap / p_tot of an ideal gas [Lienhard 2024, eq. 11.15]. The outflow is taken equal to the sweep inflow, which holds while tritium is dilute in the sweep gas:

$$
\frac{dn_{gap}}{dt} = A_1 J_1(C_B) - \frac{P_2 A_2}{PRF_2 \, \Delta x_2} \sqrt{p_{gap}} - \dot n_{sweep} \, \frac{p_{gap}}{p_{tot}}
$$

::source[own construction, built on Hattab 2026 eq. 23, Franza 2013 eq. 3.23 and Lienhard 2024 eq. 11.15]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| sweep options | vacuum, solid getter, or flowing fluid in the gap | qualitative | [Forsberg 2017] |
| HX to detritiation path | present in the ARC fuel-cycle layout if the exchanger has active removal | qualitative | [Meschini 2023] |
| sweep gas and getter bed | helium in a closed loop through a getter bed | eta_TGB = 99 % assumed | [Zhang 2018, eq. 27] |

**What it shows that a residence time cannot.** The split of permeated tritium between recovered sweep stream and true loss, as a function of sweep rate.

A published model of the same gap, steady and one-dimensional along the tubes, is [Zhang 2018, eqs. 8-10]: the sweep-gas concentration changes along the annulus by the difference of the inner and outer wall fluxes, and a closed sweep loop returns the gas through a getter bed of efficiency $\eta_{TGB}$ (eq. 27).

**Main limitation.** No validation of a double-wall exchanger as a whole located; [Zhang 2018] benchmarked its heat transfer and mass transport sub-models separately against other experiments, the latter within 23 to 44 %. Extra wall adds a temperature drop that the tritium model does not see [Forsberg 2017].

#### The same relations in Python

```python title="Swept gap balance as functions"
def gap_rhs(into_gap, p_gap, perm_2, area_2, prf_2, dx_2, sweep, p_tot):
    """Gap balance: in through wall 1, out through wall 2 and the sweep [mol/s]."""
    outer = perm_2 * area_2 / (prf_2 * dx_2) * np.sqrt(p_gap)
    return into_gap - outer - sweep * p_gap / p_tot


def steady_gap_pressure(into_gap, perm_2, area_2, prf_2, dx_2, sweep, p_tot):
    """Root of the gap balance, a quadratic in sqrt(p) [Pa]."""
    a, b = perm_2 * area_2 / (prf_2 * dx_2), sweep / p_tot
    return ((np.sqrt(a**2 + 4 * b * into_gap) - a) / (2 * b)) ** 2


# illustrative: 1e-6 mol/s into the gap, 1000 m2 of 2 mm outer wall, 1 mol/s of sweep at 1 bar
p = steady_gap_pressure(1e-6, 1e-11, 1000.0, 1.0, 2e-3, 1.0, 1e5)
print(f"swept: {1.0 * p / 1e5 / 1e-6:.2f}")  # 0.23; the rest crosses the outer wall
```

With these illustrative values the sweep recovers 23 % of what enters the gap; the rest crosses the outer wall.

#### As a PathSim block

`DoubleWallPermeation` differs from the equation above in four ways. The liquid is split into cells along the tubes, as in `PermeatorAgainstVacuum`, instead of using the closed-form $J_1$. The inner flux includes the back-pressure of the gap. The outer wall uses the smooth surface-to-diffusion flux of `SteamGeneratorPermeation` rather than the diffusion-limited form. The gap holds T$_2$, so the atom fluxes enter its balance with a factor 1/2. Its states are the cell concentrations and the gap inventory.

```python title="Run the block"
from pathsim.solvers import ESDIRK43
from pathsim_fusion import DoubleWallPermeation

# 1000 PbLi tubes as in model B (zeta = 0.503) with a helium gap; gap and outer wall illustrative
d, d_o, k_t = 0.010, 0.011, 0.414e-3
dw = DoubleWallPermeation(
    length=20.74,
    inner_diameter=d,
    outer_diameter=d_o,
    velocity=1.768,
    n_tubes=1000,
    mass_transfer_coefficient=k_t,
    permeability=0.503 * k_t * 1e-3 * d * np.log(d_o / d) / 2,
    solubility_law="sieverts",
    solubility=1e-3,  # Sieverts constant of PbLi [mol/m3/Pa^0.5]
    gap_volume=0.5,
    gap_temperature=600.0,
    gap_pressure=1e5,
    sweep_flow=1.0,
    outer_wall_area=1000.0,
    outer_wall_thickness=2e-3,
    outer_wall_permeability=1e-11,
    outer_wall_solubility=1e-2,
    outer_wall_recombination_coefficient=1e-3,
    outer_permeation_reduction_factor=1.0,
    n_cells=20,
    initial_value=0.0,
)
inflow = Constant(1e-3)  # tritium carried in by the PbLi [mol/s]
scope = Scope(labels=["permeated", "loss"])
links = [
    Connection(inflow, dw),
    Connection(dw["permeated"], scope[0]),
    Connection(dw["loss"], scope[1]),
]

sim = Simulation([inflow, dw, scope], links, Solver=ESDIRK43, dt=1.0, log=False)
sim.run(600)

time, (swept, lost) = scope.read()
print(f"swept {swept[-1] / 1e-3:.3f}, lost {lost[-1] / 1e-3:.3f}")  # 0.233, 0.015
```

Of the 25 % that leaves the PbLi, the sweep carries 94 % and 6 % crosses the outer wall. All gap and outer wall values here are illustrative.

::block{name=DoubleWallPermeation}

#### Built or operated

- No hardware found. The ARC-class double-wall design with a flowing sweep gap is a model study: it found a very low tritium extraction efficiency, but the gap acted as a permeation barrier [Colliva 2024].

#### Further reading

- [Colliva 2024]: thermal-hydraulic and tritium transport design of a double-wall exchanger for an ARC-class FLiBe loop with a supercritical water cycle.
- [Zhang 2018]: coupled heat transfer and tritium mass transport model of a double-wall natural-draft exchanger for the AHTR, with a helium sweep in the annulus, comparing plain and fluted tubes.
- [Forsberg 2017]: sweep gas, getter and vacuum options for the gap.

**Recommendation.** Start with model B, because the reference plant has a liquid primary side and the closed forms for PbLi and FLiBe already exist and are numerically verified.

## Unverified leads

- [Stempien 2016], TRIDENT: now held. It treats permeation from the salt through the heat exchanger tubes; whether its Sherwood correlations and interface conditions match model B has not been checked.
- Fuerst, Taylor, Humrickhouse, INL/EXT-21-63108 (2021), https://www.osti.gov/servlets/purl/1777267: downloaded but unreadable text layer. Search results say it reports hydrogen and deuterium permeation through Hastelloy N.
- Causey, Karnesky, San Marchi, "Tritium barriers and tritium diffusion in fusion reactors", Comprehensive Nuclear Materials 4, 511-549 (2012): seen only in the Rader 2018 reference list. It is the usual source for barrier PRF values; none were taken from it.
- Measured PRF values for specific coatings (alumina, erbia, aluminide) were not checked in this session.
- A Sherwood correlation for shell-side or compact (printed-circuit) exchangers in molten salt was not searched.
- The Ohio State double-wall exchanger tritium code mentioned in Forsberg 2017 may be a ready model for model C. [Zhang 2018], from the group of X. Sun (now at Michigan), is a published double-wall model of this kind; whether it is the same code is not confirmed.

## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (full text read as preprint INL/CON-14-32207, https://www.osti.gov/servlets/purl/1236843; equation numbers may differ from the journal version)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (full text read as accepted manuscript, https://www.osti.gov/servlets/purl/1454407; equation numbers may differ from the journal version)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083 (full text read as postprint, https://iris.polito.it/handle/11583/2957914; equation numbers may differ from the journal version)
- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Forsberg 2017] C. Forsberg, S. Lam, D. Carpenter, D. Whyte, R. Scarlat, C. Contescu, L. Wei, J. Stempien, et al. Tritium control and capture in salt-cooled fission and fusion reactors: status, challenges, and path forward. Nuclear Technology 197, 119-139 (2017). https://doi.org/10.13182/NT16-101 (read at https://www.osti.gov/pages/servlets/purl/1394392)
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Hattab 2026] F. Hattab, Y. Igitkhanov, V. Narcisi, A. Santucci, F. Giannetti, G.V. Centomani, P.A. Staniec, R. Kembleton, T. Giegerich. Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling. Fusion Engineering and Design 225, 115668 (2026). https://doi.org/10.1016/j.fusengdes.2026.115668 (eq. 23 read)
- [Lienhard 2024] J.H. Lienhard IV, J.H. Lienhard V. A Heat Transfer Textbook, 6th ed., v6.00 (2024). https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf (open textbook; eq. 11.15 read)
- [Narcisi 2024] V. Narcisi, A. Santucci. Analysis of the integral zeolite molecular sieve process for helium CPS application. Fusion Engineering and Design 202, 114321 (2024). Read at https://iris.enea.it/bitstream/20.500.12079/82808/1/Analysis%20of%20the%20integral%20zeolite%20molecular%20sieve%20process%20for%20helium%20CPS%20application.pdf
- [Ali-Khan 1978] I. Ali-Khan, K.J. Dietz, F.G. Waelbroeck, P. Wienhold. The rate of hydrogen release out of clean metallic surfaces. Journal of Nuclear Materials 76-77, 337-343 (1978). https://doi.org/10.1016/0022-3115(78)90167-8
- [Urgorri 2017] F.R. Urgorri, C. Moreno, E. Carella, D. Rapisarda, I. Fernandez-Berceruelo, I. Palermo, A. Ibarra. Tritium transport modeling at system level for the EUROfusion dual coolant lithium-lead breeding blanket. Nuclear Fusion 57, 116045 (2017). https://doi.org/10.1088/1741-4326/aa7f9d
- [Oh 2009] C.H. Oh, E.S. Kim. Development and verification of tritium analyses code for a very high temperature reactor. Idaho National Laboratory, INL/EXT-09-16743 (2009). https://www.osti.gov/biblio/969495
- [Bell 1979] J.T. Bell, J.D. Redman. Tritium permeation through steam generator materials. 14th Intersociety Energy Conversion Engineering Conference, CONF-790803-38, Oak Ridge National Laboratory (1979). https://www.osti.gov/biblio/6131119
- [Briggs 1970] R.B. Briggs. Calculation of the tritium distribution in the MSRE. Oak Ridge National Laboratory, CF-70-7-13 (1970). https://doi.org/10.2172/1524611
- [Calderoni 2008] P. Calderoni, P. Sharpe, M. Hara, Y. Oya. Measurement of tritium permeation in flibe (2LiF-BeF2). Fusion Engineering and Design 83, 1331-1334 (2008). https://doi.org/10.1016/j.fusengdes.2008.05.016
- [Stempien 2016] J.D. Stempien, R.G. Ballinger, C.W. Forsberg. An integrated model of tritium transport and corrosion in Fluoride Salt-Cooled High-Temperature Reactors (FHRs), Part I: theory and benchmarking. Nuclear Engineering and Design 310, 258-272 (2016). https://doi.org/10.1016/j.nucengdes.2016.10.051 (abstract and introduction read)
- [Colliva 2024] F. Colliva, F. Hattab, S. Siriano, G. Ferrero, S. Meschini, R. Testoni, M. Zucchetti, A. Iaboni, G.V. Centomani, A. Trotta, C. Ciurluini. Conceptual design and supporting analysis of a double wall heat exchanger for an ARC-class fusion reactor primary cooling system. Fusion Engineering and Design 201, 114261 (2024). https://doi.org/10.1016/j.fusengdes.2024.114261 (abstract read)
- [Zhang 2018] S. Zhang, X. Wu, S. Shi, X. Sun, R. Christensen, G. Yoder. A coupled heat transfer and tritium mass transport model for a double-wall heat exchanger design for FHRs. Annals of Nuclear Energy 122 (2018). https://doi.org/10.1016/j.anucene.2018.08.039
