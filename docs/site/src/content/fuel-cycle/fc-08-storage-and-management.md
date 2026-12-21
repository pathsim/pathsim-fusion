---
id: FC-8
title: "Storage and management / storage and delivery system"
aka: "SDS"
order: 80
status: notes
cardTitle: "Storage and management"
caption: "The storage system holds fuel in reserve and supplies it on demand."
summary: "The storage and delivery system holds the plant's tritium and deuterium reserve and supplies gas to fuelling on demand. It holds the start-up inventory and the tritium later exported to new plants."
receives: "Hydrogen isotopes from isotope separation and exhaust processing (FC-6, FC-5)"
sends: "Gas of set composition and flow rate to fuelling (FC-2)"
technologies:
  - key: A
    name: "Lumped thermal hydride bed"
    anchor: model-a-lumped-thermal-hydride-bed-with-van-t-hoff-equilibrium
    how: "A getter metal holds the isotopes as a solid hydride; heating raises the equilibrium pressure and drives the gas out."
    reported: "A full-scale ITER ZrCo bed delivered 10 Pa m3/s on average and 30 Pa m3/s at peak, against a 200 Pa m3/s target (measurement)."
    blocks: ["HydrideBed"]
  - key: B
    name: "First-order delivery lag"
    anchor: model-b-first-order-delivery-lag-with-inventory-integrator
    how: "The delivered flow follows the demand with a time constant, and the inventory is the integral of what goes in and out."
    reported: "No measurement found; the time constant is not published."
    blocks: ["HydrideBedDeliveryLag"]
---
## What it is

The storage and delivery system holds the plant's tritium and deuterium reserve, including the start-up inventory and the tritium later exported to new plants, and supplies gas to fuelling on demand [Meschini 2023]. In ITER it receives product from isotope separation and exhaust processing and delivers set compositions and flow rates [ITER PDD 2001].

Gas goes in and comes out; in between, the isotopes sit as a solid metal hydride at very low pressure [Shugard 2010]. Helium-3 from decay builds up in the beds and must be removed periodically, and decay heat allows the stored tritium to be measured by in-bed calorimetry [ITER PDD 2001; Beloglazov 2008].

The getter absorbs hydrogen when cool and releases it when heated. Depleted uranium is the classic choice: below 0.1 Pa at room temperature, above 1 bar at 400-450 C [Shugard 2010]. ZrCo, non-nuclear and less pyrophoric, became the ITER reference [Nagasaki 1986, from abstract; ITER PDD 2001], but can disproportionate into ZrCo2 and ZrH2 at high temperature and hydrogen pressure [Konishi 1994, eq. 1]. EU-DEMO stores outer-loop product on uranium beds and keeps the inner loop in gas vessels [Schwenzer 2024].

## L1 model options

Published bed models are 3-D transient heat and mass transfer simulations [Kyoung 2015; Yun 2020, from abstract]. No published lumped bed model with a full parameter set was found. Model A assembles one from confirmed relations and is labelled where it is own construction. Model B is a published control-oriented simplification.

### Model A: Lumped thermal hydride bed with van 't Hoff equilibrium

Idea: one bed is a solid hold-up, a small gas hold-up and one temperature. The equilibrium pressure follows the van 't Hoff relation, and exchange between gas and solid is first-order in the pressure difference. Heating raises the equilibrium pressure and drives gas out.

State variables: hydrogen atoms in the solid n_s (per isotope if needed), gas pressure p in the bed free volume, bed temperature T, accumulated helium-3 n_He.

Plateau pressure of uranium hydride [Shugard 2010, quoting Mallet via Manchester's review]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4590}{T\,(\mathrm{K})} + 11.52
$$

::source[Shugard 2010, p. 8, in the text]{status=verified}

Least-squares fits to the literature data for uranium, absorption branch [Shugard 2010]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4701}{T\,(\mathrm{K})} + 11.81
$$

::source[Shugard 2010, p. 9]{status=verified}

Desorption branch [Shugard 2010]:

$$
\log_{10} P\,(\mathrm{Pa}) = -\frac{4216}{T\,(\mathrm{K})} + 11.08
$$

::source[Shugard 2010, p. 9]{status=verified}

Generic van 't Hoff form for other getters such as ZrCo [Schwenzer 2024, eq. 4.18], printed there with constants a and b and the pressure in Pa; [Kyoung 2015, eq. 17] writes the reference pressure explicitly (1 bar). For the reference pressure of the ZrCo data see the table:

$$
\ln\!\left(\frac{p^{*}}{p_{\mathrm{ref}}}\right) = -\frac{\Delta H}{R T} + \frac{\Delta S}{R}
$$

::source[Schwenzer 2024, eq. 4.18]{status=verified}

Exchange rate between gas and solid, the first-order law used for hydride columns in [Schwenzer 2024, eq. 4.22], applied here to the whole bed as a single volume element (V_bed in place of dV):

$$
\Phi = k\,V_{\mathrm{bed}}\left(p - p^{*}(T)\right)
$$

::source[Schwenzer 2024, eq. 4.22]{status=verified}

Solid hold-up of tritium, the storage balance of [Meschini 2023, eq. A.11] (inflows minus delivery minus decay) with the net uptake from the gas, two atoms per absorbed T2 molecule, in place of inflows minus delivery; absorption is positive:

$$
\frac{dn_{s,T}}{dt} = 2\,\Phi_{T_2} - \lambda\,n_{s,T}
$$

::source[own construction, built on Meschini 2023, eq. A.11]{status=own}

Gas hold-up in the bed free volume: the isothermal ideal-gas vessel balance of [Gómez-Pérez 2026, eq. 3], multiplied by V_g / (R T), with the uptake into the solid as one more outflow. Like the source it takes the temperature as constant over a time step; [Schwenzer 2024, section 4.3.7] uses the same ideal-gas volume model:

$$
\frac{V_g}{R T}\,\frac{dp}{dt} = F_{\mathrm{in}} - F_{\mathrm{out}} - \Phi
$$

::source[own construction, built on Gómez-Pérez 2026, eq. 3]{status=own}

Lumped energy balance (own construction; Delta H is the heat released per mole of gas absorbed). It is the 3-D bed energy equation of [Kyoung 2015, eqs. 7-8] integrated over the bed, with the sensible-heat correction of its source term dropped and the heater, heat loss and decay heat terms added, none of which that paper prints:

$$
C_{\mathrm{bed}}\,\frac{dT}{dt} = Q_{\mathrm{heater}} + \Delta H\,\Phi + q_{\mathrm{decay}}\,n_{T_2} - UA\left(T - T_{\mathrm{amb}}\right)
$$

::source[own construction]{status=own}

Helium-3 born in the bed and the part released to the gas phase (own construction). The release fraction is not a constant: uranium tritide first retains nearly all of its helium-3, and release later rises sharply toward the generation rate [Shugard 2010, Sec. IV.B and p. 1]. So f_rel depends on the age t_age of the tritide, close to 0 at first and close to 1 late; no published fit of f_rel(t_age) was found:

$$
\frac{dn_{He}}{dt} = \lambda\,n_{s,T}, \qquad \dot n_{He,\mathrm{gas}} = f_{\mathrm{rel}}(t_{\mathrm{age}})\,\lambda\,n_{s,T}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| p* (U, 300 K) | room-temperature plateau pressure | below 0.1 Pa | [Shugard 2010] |
| T_del (U) | delivery temperature | 400-450 C gives more than 1e5 Pa | [Shugard 2010] |
| - | U isotope effect | UD3 dissociation pressure about twice UH3 at 400 C; separation factor 1.3 | [Shugard 2010] |
| - | U stoichiometry and swelling | 2U + 3H2 -> 2UH3; about 75 % volume expansion; breaks into sub-micron powder | [Shugard 2010] |
| k_des (U) | decomposition rate constant | Arrhenius, E_a = 18.9 +/- 1.8 kcal/mol, pre-factor a = 1860 min^-1, in k = a ln(P0/P) exp(-E_a/RT) | [Shugard 2010] |
| Delta H, Delta S (ZrCo) | desorption enthalpy and entropy | 83.7 +/- 3.9 kJ/mol H2; 122 +/- 4 J/mol H2/K, from isotherms at 524-624 K | [Jat 2013] |
| p_ref (ZrCo) | reference pressure | 1 bar; not stated in the paper, but its plateau fit log10(P/Pa) = -4369.4/T + 11.39 (pressure in Pa, as printed) gives 122 J/mol/K only with a 1 bar reference (own check). The fit gives about 0.79 bar at 673 K and 7e-4 Pa at 300 K, in line with the about 1e-3 Pa at room temperature and 1e5 Pa near 673 K quoted in its introduction, and 5.8 kPa at 573 K against the 6 kPa plateau of the ITER bed at 300 C | own evaluation of [Jat 2013, eq. 1]; [Beloglazov 2008, Sec. II.A] |
| x_max, x_min (ZrCo) | usable loading range, atoms Q per ZrCo | loading limited to Q/ZrCo = 1.8 (thermodynamic maximum 2.8) so the bed stays below 100 kPa at 350-365 C; below x = 0.5 the gas is not available at reasonable rates. Isotherms below 400 C slope and show hysteresis | [Beloglazov 2008, Secs. II.A and III] |
| - | ZrCo against U | ZrCo plateau pressures one to two orders above uranium between 130 and 400 C, with strong hysteresis | [Nagasaki 1986, from abstract] |
| - | ZrCo disproportionation | 2 ZrCoH_x -> ZrH2 + ZrCo2 + (1 - x) H2, only above the equilibrium pressure; Avrami-Erofeev kinetics, extremely slow below 400 C, a problem above 450 C at high pressure. Reversed by vacuum at 500 C (12 h in the laboratory, about 10 h for a 2 kg bed). Advice: heat below 400 C and for as short a time as possible. The ITER bed is held to 350 C for this reason; ITER quotes reproportionation at 450 C | [Konishi 1994, eqs. 1-2, pp. 670-672]; [Beloglazov 2008, Sec. II.A]; [ITER PDD 2001] |
| m_bed | tritium per bed | 70 g T2 limit (ITER, 2008); at most 100 g in the 2001 design | [Beloglazov 2008]; [ITER PDD 2001] |
| F_del | design delivery rate per bed | 20 Pa m^3/s | [ITER PDD 2001] |
| - | ITER fuelling demand | 200 Pa m^3/s total in the analysed pulse cases | [ITER PDD 2001] |
| - | long-term storage capacity, ITER | 1000 g, about 200 mol at 90 % tritium | [ITER PDD 2001] |
| m_U | uranium for a 70 g bed | 1.86 kg depleted uranium in a copper-foam bed | [Yun 2020, from abstract] |
| lambda | tritium decay constant | half-life 12.3 years, so 3He/T grows by 1.55e-4 per day at full retention | [Shugard 2010, Sec. IV.A] |
| q_decay | tritium decay heat | 1.95 W per mol T2 (0.32 W/g and about 23 W for a 70 g bed, own arithmetic) | [Schwenzer 2024] citing [Pillinger 1961] |
| - | calorimetry accuracy | 3 % within a shift, 1 % over longer periods; requirement 1 g | [ITER PDD 2001]; [Beloglazov 2008] |
| - | isotopic drift during delivery | within about 2 % | [ITER PDD 2001] |
| f_rel (U) | helium-3 release fraction | below 2 % for the first 280 days, then rising toward the generation rate by about 1000 days (Malinowski and Coronado); in Bowman's samples little release until 700 days, with retained He/T levelling at 0.12 +/- 0.01 by 1200 days | [Shugard 2010, Sec. IV.B and Fig. 5] |
| k | bed-scale rate coefficient | not found; fit so that a heated full bed delivers the design rate | - |
| C_bed, UA | heat capacity and heat loss | not found; take from a bed design | - |

What it shows that a residence time cannot: delivery is limited by heating time and by the pressure the hydride can generate, not by a fixed time constant. The model gives the temperature needed for a demanded flow, the fall in delivery rate as the bed empties off the plateau, the standby pressure, and the heat a loaded bed must reject. It tracks helium-3 that will blanket the bed or pressurise a sealed one. Pump capacity and pre-heating conditions affect the real desorption rate [Kang 2015, Table I], and this model can represent both.

Main limitation: one temperature for the whole bed. Real beds are limited by internal heat conduction, which is why the published models are 3-D [Kyoung 2015; Yun 2020]. The plateau is taken as flat; ZrCo isotherms slope significantly, and below 400 C they show hysteresis [Beloglazov 2008, Sec. II.A]; [Kyoung 2015, eq. 17] fits the slope with a seventh-order polynomial in H/M. Hysteresis needs separate absorption and desorption constants. The rate coefficient has to be fitted.

#### The same relations in Python

```python title="Hydride bed relations as functions"
import numpy as np

R = 8.314  # [J/mol/K]
PA_M3 = 1 / (R * 273.15)  # 1 Pa m3/s at 273.15 K [mol/s]


def log10_plateau(T, A, B):
    """Shugard fits, log10(p / Pa) = B - A / T [-]."""
    return B - A / T


def vant_hoff_pressure(T, dH, dS, p_ref=1e5):
    """p*(T) from ln(p*/p_ref) = -dH/(R T) + dS/R [Pa]."""
    return p_ref * np.exp(-dH / (R * T) + dS / R)


def exchange_rate(k, v_bed, p, p_eq):
    """Phi = k V_bed (p - p*), absorption positive [mol/s]."""
    return k * v_bed * (p - p_eq)


def bed_temperature_rhs(T, q_heater, dH, phi, q_decay, n_t2, ua, t_amb, c_bed):
    """dT/dt of the lumped bed [K/s]."""
    return (q_heater + dH * phi + q_decay * n_t2 - ua * (T - t_amb)) / c_bed


print(f"U, desorption fit, 1 bar at {4216 / (11.08 - 5.0) - 273.15:.0f} C")
print(f"ZrCo at 673 K: {vant_hoff_pressure(673, 83.7e3, 122) / 1e5:.2f} bar")
print(f"decay heat of a 70 g bed: {70 / 6.032 * 1.95:.1f} W")
```

The uranium desorption fit reaches 1 bar at 420 C, inside the 400-450 C of [Shugard 2010]. ZrCo gives 0.75 bar at 673 K, and a full 70 g bed carries 22.6 W of decay heat.

#### As a PathSim block

`HydrideBed` keeps three states: tritium in the solid, bed temperature and helium-3. It differs from the page in four ways. There is no gas hold-up and no exchange rate $\Phi$: the gas is at the equilibrium pressure, and the bed delivers through an outlet conductance, $F_{\mathrm{out}} = d\,C\,\max(p^{*} - p_{\mathrm{down}}, 0)$, so $\Phi$ in the energy balance becomes $F_{\mathrm{in}} - F_{\mathrm{out}}$. Below `plateau_end` the pressure falls in proportion to the inventory (own construction). $\Delta H = A R \ln 10$ comes from the plateau fit. All helium-3 stays in the bed ($f_{\mathrm{rel}} = 0$), which holds for uranium tritide younger than about 280 days [Shugard 2010, Sec. IV.B], and loading is unconditional. The run heats a full 70 g ZrCo bed with 1.2 kW; conductance, heat capacity and heat loss are illustrative.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim.solvers import ESDIRK43

from pathsim_fusion import HydrideBed
from pathsim_fusion.constants import TRITIUM_DECAY_CONSTANT

bed = HydrideBed(
    plateau_intercept=11.39,
    plateau_slope=4369.4,  # ZrCo, Jat 2013
    conductance=1e-6,
    plateau_end=3.0,
    heat_capacity=5e3,
    heat_transfer_coefficient=4.0,
    ambient_temperature=300.0,
    decay_constant=TRITIUM_DECAY_CONSTANT,
    initial_value=70 / 6.032,
    initial_temperature=300.0,
)
sources = [
    Constant(0.0),
    Constant(1200.0),
    Constant(1e3),
    Constant(1.0),
]  # in, heater, p_down, open
scope = Scope(labels=["inventory", "outflow", "temperature"])
sim = Simulation(
    blocks=[*sources, bed, scope],
    connections=[Connection(src, bed[i]) for i, src in enumerate(sources)]
    + [
        Connection(bed[name], scope[i])
        for i, name in enumerate(["inventory", "outflow", "temperature"])
    ],
    Solver=ESDIRK43,
    dt=10,
    dt_max=60,
    log=False,
)
sim.run(7200)

time, (inventory, outflow, temperature) = scope.read()
print(
    f"{70 - inventory[-1] * 6.032:.0f} g out, peak {outflow.max() / PA_M3:.1f} Pa m3/s, {temperature.max():.0f} K at most"
)  # 63 g, 5.3 Pa m3/s, 567 K
```

In 2 h the bed delivers 63 g of its 70 g, at up to 5.3 Pa m³/s. Heat loss and the heat of desorption keep it at or below 567 K (294 C), so the rate is set by how hot the heater can make the bed, and the bed stays under the 350 C limit suggested for ZrCo [Beloglazov 2008].

::block{name=HydrideBed}

#### Built or operated

- A full-scale ITER prototype ZrCo bed was tested at the Tritium Laboratory Karlsruhe. Heated to 350 C, it supplied 10 Pa m³/s on average and 30 Pa m³/s at peak against a 200 Pa m³/s target. In-bed calorimetry reached 1.9 g at 15 NL/min of helium and 0.5 g at 35 NL/min, and limiting the loading to Q/ZrCo of 1.8 leaves 45 g of the 70 g T2 limit [Beloglazov 2008].
- A 312.5 g ZrCo bed (17.5 g tritium capacity) at NFRI delivered 90 % of the hydrogen loaded to ZrCoH1.8 in 50 min at 350 C, 1.45 Pa m³/s on average. Pre-heating to 1 bar before opening raised that rate by 15 % (43 min), and a smaller scroll pump with a ten times higher ultimate pressure lowered it by 12 % [Kang 2015, Table I].
- A 2 kg ZrCo bed lost about 30 % of its capacity over 5 years of tritium service at the JAERI Tritium Process Laboratory, through disproportionation; about 10 h of pumping at 500 C restored it fully [Konishi 1994, p. 670].
- Small ZrCo beds at KAERI dehydrided faster with more heating area per mass of powder and slower with taller packing; the H/D composition drifted during delivery [Shim 2008, abstract only].
- The Savannah River tritium facilities store tritium on LaNi4.25Al0.75 beds measured by in-bed calorimetry, and the reversible capacity falls as the alloy ages under tritium. Replacing these beds with palladium or depleted uranium would cut the process tritium need by over 1.5 kg; the same paper takes helium-3 as not significantly retained in depleted uranium [Klein 2015, abstract and Secs. 1-2].
- At JET the gas to be separated is held on uranium beds of the active gas handling system and fed from them to the cryodistillation system [Bainbridge 1999, Sec. 3.1].

#### Further reading

- [Shugard 2010]: uranium hydride properties, isotherms, kinetics and helium-3 release.
- [Kyoung 2015]: 3-D desorption simulations of uranium and ZrCo beds side by side.
- [Klein 2015]: palladium, uranium and La-Ni-Al storage compared by the tritium they tie up.
- [Jat 2013]: ZrCo isotherms and the enthalpy and entropy of desorption.
- [Beloglazov 2008]: test results of the full-scale ITER bed against its requirements.

### Model B: First-order delivery lag with inventory integrator

Idea: the bed answers a flow demand with a first-order lag, because chemisorption is taken to follow first-order kinetics [Gómez-Pérez 2026]. The inventory is the integral of what went in and out. This is the hydride-bed actuator model of a published control study.

State variables: delivered molar flow n_dot, bed inventory I.

Transfer function from demand U to delivered flow [Gómez-Pérez 2026, eqs. 14-15]:

$$
N(s) = \frac{\kappa}{\tau s + 1}\,U(s)
$$

::source[Gómez-Pérez 2026, eq. 15]{status=verified}

Inventory bookkeeping, the storage balance of [Meschini 2023, eq. A.11] with its inflows lumped into $\dot m_{\mathrm{in}}$ and the fuelling demand $\dot N_{T,\mathrm{burn}}/\mathrm{TBE}$ replaced by the delivered flow; there is no outflow time constant:

$$
\frac{dI}{dt} = \dot m_{\mathrm{in}} - \dot m_{\mathrm{del}} - \lambda I
$$

::source[own construction, built on Meschini 2023, eq. A.11]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| kappa | steady-state gain | 1 for a bed that meets its demand (own assumption) | - |
| tau | delivery time constant | not tabulated in the text read; identified from [Schwenzer 2024] according to the authors | [Gómez-Pérez 2026] |
| F_del,max | saturation of the delivered flow | 20 Pa m^3/s per bed | [ITER PDD 2001] |
| m_bed | capacity limit per bed | 70 g T2 | [Beloglazov 2008] |
| - | make-up flow in the EU-DEMO simulator | 0.05 mol/s, on-off between 0.7 bar and the upper threshold | [Schwenzer 2024, Table A.1] |

What it shows that a residence time cannot: delivery follows demand rather than inventory, with a finite response time and a rate limit. Number of beds on line and bed switching can be added as logic.

Main limitation: no thermodynamics. It cannot say whether a bed can reach the required pressure, and it has no temperature, no decay heat and no helium-3.

#### The same relations in Python

```python title="Delivery lag as functions"
def lag_step(t, u, kappa, tau):
    """Delivered flow after a demand step u, N(s) = kappa U(s) / (tau s + 1) [mol/s]."""
    return kappa * u * (1 - np.exp(-t / tau))


def inventory_rhs(inventory, m_in, m_del, lam):
    """dI/dt = m_in - m_del - lambda I [mol/s]."""
    return m_in - m_del - lam * inventory


# one 70 g bed at the ITER design rate of 20 Pa m3/s of T2
print(f"a full bed lasts {70 / 6.032 / (20 * PA_M3) / 60:.0f} min")
```

At the design rate of 20 Pa m³/s one 70 g bed empties in 22 min.

#### As a PathSim block

`HydrideBedDeliveryLag` is this lag and inventory, with two additions: the target flow is clipped to `max_flow`, and below `low_inventory` the delivery falls in proportion to the inventory, so the bed cannot go below empty (own construction). Neither $\kappa$ nor $\tau$ is published; the run takes $\kappa = 1$ and an illustrative $\tau$ of 300 s.

```python title="Run the block"
from pathsim_fusion import HydrideBedDeliveryLag

demand = 20 * PA_M3  # [mol/s]
lag = HydrideBedDeliveryLag(
    time_constant=300.0,
    gain=1.0,
    max_flow=demand,
    low_inventory=1.0,
    decay_constant=TRITIUM_DECAY_CONSTANT,
    initial_value=70 / 6.032,
)
sources = [Constant(0.0), Constant(demand)]  # inflow, demand
scope = Scope(labels=["inventory", "outflow"])
sim = Simulation(
    blocks=[*sources, lag, scope],
    connections=[Connection(src, lag[i]) for i, src in enumerate(sources)]
    + [Connection(lag["inventory"], scope[0]), Connection(lag["outflow"], scope[1])],
    dt=5,
    log=False,
)
sim.run(2400)

time, (inventory, outflow) = scope.read()
print(
    f"{np.interp(691, time, outflow) / demand:.2f} of demand at 691 s, {np.interp(1500, time, inventory) * 6.032:.0f} g left at 1500 s"
)  # 0.90, 6 g
```

The delivered flow reaches 90 % of the demand after $\tau \ln 10$ = 691 s. The bed then runs down, with 6 g left at 1500 s, and the flow tapers off once less than `low_inventory` (1 mol, 6 g) remains.

::block{name=HydrideBedDeliveryLag}

#### Built or operated

No hardware is specific to this model. The supply runs of the full-scale ITER bed, a sharp peak followed by a decline [Beloglazov 2008], are the kind of data $\kappa$ and $\tau$ would be fitted to.

#### Further reading

- [Gómez-Pérez 2026]: the lag as the bed actuator in a control design for EU-DEMO gas distribution.
- [Schwenzer 2024]: the EU-DEMO simulator from which the lag was identified, with its on-off make-up.
- [Kang 2015]: how pump capacity and pre-heating change the desorption rate of a ZrCo bed.

### Which to start with

Start with Model A, because the van 't Hoff relation and decay heat are the physics that make a getter bed differ from a tank, and the constants for uranium are published.

## Unverified leads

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
- [Konishi 1994] S. Konishi, T. Nagasaki, T. Hayashi, K. Okuno, "Improvements in ZrCo Based Tritium Storage Media", Fusion Technology 26(3), 668-672 (1994). https://doi.org/10.13182/FST94-A40234 (full text read)
- [Kyoung 2015] S. Kyoung, H. Yoo, H. Ju, "Numerical Comparison of Hydrogen Desorption Behaviors of Metal Hydride Beds Based on Uranium and on Zirconium-Cobalt", Fusion Science and Technology 67(2), 394-399 (2015). https://doi.org/10.13182/FST14-T37 (full text read)
- [Kang 2015] H. G. Kang, S. H. Yun, D. Chung, Y. H. Oh, M. H. Chang, S. Cho, H. Chung, K. M. Song, "Effect of delivery condition on desorption rate of ZrCo metal hydride bed for fusion fuel cycle", Fusion Science and Technology 67(2), 400-403 (2015). https://doi.org/10.13182/FST14-T38 (full text read)
- [Yun 2020] S. Yun, G. Gwak, M. Ghasemi, J. Choi, H. Ju, "Analyzing hydriding performance in full-scale depleted uranium beds", Energy 193 (2020). https://doi.org/10.1016/j.energy.2019.116742 (abstract only)
- [Pillinger 1961] W. L. Pillinger, J. J. Hentges, J. A. Blair, "Tritium Decay Energy", Physical Review 121, 232 (1961). https://doi.org/10.1103/PhysRev.121.232 (not opened; value as quoted in Schwenzer 2024)
- [Shim 2008] M. Shim, H. Chung, H. Yoshida, K. Kim, S. Cho, E. Lee, M. Chang, "Experimental study on the delivery rate and recovery rate of ZrCo hydride for ITER application", Fusion Science and Technology 54(1) (2008). https://www.osti.gov/biblio/22109328 (abstract only)
- [Klein 2015] J. E. Klein, J. Wilson, K. J. Heroux, A. S. Poore, D. W. Babineau, "Design Options to Minimize Tritium Inventories at Savannah River", Savannah River National Laboratory, SRNL-STI-2015-00059 (2015). https://sti.srs.gov/fulltext/SRNL-STI-2015-00059.pdf (full text read)
- [Bainbridge 1999] N. Bainbridge et al., "Operational Experience with the JET AGHS Cryodistillation System during and after DTE1", JET Joint Undertaking, JET-P(98)87 (1999), preprint submitted to Fusion Engineering and Design. https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP98087.pdf (full text read)
