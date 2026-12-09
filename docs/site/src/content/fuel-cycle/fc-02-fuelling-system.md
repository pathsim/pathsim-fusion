---
id: FC-2
title: "Fuelling system"
order: 20
status: notes
summary: "The fuelling system puts the right amount and mix of fuel into the vacuum vessel at the right time. It sets the plasma density, the D:T ratio and, through seeding gases, part of the radiation control."
receives: "Mixed D-T gas from storage and gas distribution (FC-8, FC-7)"
sends: "Frozen pellets and gas to the plasma (FC-1); rejected pellet mass back to the feed"
technologies:
  - key: A
    name: "Pellet line hold-up chain"
    anchor: candidate-a-hold-up-chain-of-the-pellet-line-schwenzer-pellet-system-model
    how: "Gas is liquefied, frozen and extruded into a rod that is cut into pellets; rejected pellets return to the inlet manifold."
    reported: "Continuous solid deuterium extrusion shown with a one-fifth ITER-scale extruder; no tritium pellet line operated."
    blocks: ["PelletInjectionLine"]
  - key: B
    name: "Efficiency flow split with freeze delay"
    anchor: candidate-b-efficiency-flow-split-with-freeze-delay-coleman-model
    how: "Pellets reach the plasma with a fuelling efficiency, and fuel-line pumps recover part of what is lost."
    reported: "Plasma fuelling efficiency measured on tokamaks: well below 50 % for deep DIII-D pellets without ELM mitigation, under 1 % for gas."
    blocks: ["PelletFuellingSplit"]
  - key: C
    name: "Discrete pellet train with penetration check"
    anchor: candidate-c-discrete-pellet-train-with-interface-efficiencies-and-penetration-check
    how: "Pellet size and repetition rate set the flux, and a database scaling tells how deep each pellet penetrates."
    reported: "Penetration scaling fitted to pellet ablation data from nine tokamaks; low-field-side launch only."
    blocks: []
---
## What it is

The fuelling system puts the right amount and mix of fuel into the vacuum vessel at the right time. It sets the plasma density, the D:T ratio and, through seeding gases, part of the radiation control. It holds one of the largest tritium inventories of the inner fuel cycle [Schwenzer 2022].

Mixed D-T gas comes in from gas distribution and storage. Frozen pellets and gas streams go out to the torus. Rejected pellets and pellet mass lost on the way are pumped off and returned to the feed [Schwenzer 2024].

Pellet injection liquefies the gas at about 14 to 20 K, freezes and extrudes it into a rod, and cuts pellets from it. A centrifuge or gas gun accelerates them through a guide tube, ideally from the magnetic high-field side [Schwenzer 2024; Ploeckl 2021]. Gas puffing simply meters gas through valves, but the gas ionises at the plasma edge and hardly fuels the core [Ploeckl 2021; Abdou 2021].

## L1 candidates

### Candidate A: Hold-up chain of the pellet line (Schwenzer pellet system model)

The pellet system is a short chain of hold-ups: a gas manifold, a well-mixed liquid volume, a plug-flow solid volume, and a splitter that returns rejected pellets and losses. The KIT EU-DEMO simulator models it this way [Schwenzer 2024, Sec. 5.2.2]. The thesis describes the model in words; the equations below are a transcription of it (own construction).

State variables: manifold gas content N_m,i (per species), liquefier content N_l,i, and the composition history of the extruder (a transport delay).

Inlet manifold gas balance, with the feed controlled to hold constant pressure (own rendering of [Schwenzer 2024, Sec. 5.2.2]):

$$
\frac{dN_{m,i}}{dt} = F_{\mathrm{feed}}\, z_{i,\mathrm{feed}} + F_{\mathrm{ret}}\, x_{i,\mathrm{ret}} - F_{\mathrm{liq}}\, \frac{N_{m,i}}{N_m}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Liquefier as an ideally mixed constant hold-up (own rendering):

$$
N_l\, \frac{dx_{l,i}}{dt} = F_{\mathrm{liq}} \left( \frac{N_{m,i}}{N_m} - x_{l,i} \right)
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Extruder as pure dead time set by the solid inventory and the extrusion rate (own rendering):

$$
x_{e,i}(t) = x_{l,i}\!\left(t - \tau_e\right)
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Extruder dead time (own rendering):

$$
\tau_e = \frac{N_e}{F_{\mathrm{liq}}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Selector, centrifuge and guide tube as one flow splitter driven by the torus demand, with the recoverable loss fraction returned to the manifold (own rendering):

$$
F_{\mathrm{torus}} = \left(1 - f_{\mathrm{loss}}\right) u(t)\, F_{\mathrm{liq}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Return flow of rejected pellets and recoverable losses (own rendering):

$$
F_{\mathrm{ret}} = F_{\mathrm{liq}} - F_{\mathrm{torus}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Gas puffing and gas injection are passed straight through from gas distribution with no hold-up in the simulator [Schwenzer 2024, Sec. 5.2.2]. For an inventory, the gas line can be given a reserve-time volume [Schwenzer 2022, Sec. II.A, stated in words there; the equation is own construction]:

$$
I_{\mathrm{puff}} = \dot m_{T,\mathrm{puff}}\; t_{\mathrm{reserve}}
$$

::source[own construction, built on Schwenzer 2022 section II.A]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V_m | inlet manifold gas volume | 0.1 m³ | [Schwenzer 2024, Table A.1] |
| p_m, T_m | manifold pressure and temperature | 600 mbar, 300 K | [Schwenzer 2024, Table A.1] |
| V_l | liquefier liquid volume | 2.0 litre | [Schwenzer 2024, Table A.1] |
| V_e | extruder solid volume | 2.0 litre | [Schwenzer 2024, Table A.1] |
| f_loss | recoverable pellet loss fraction | 20 % | [Schwenzer 2024, Table A.1] |
| T_liq | liquefier temperature | 14 to 20 K | [Schwenzer 2024, Sec. 3.1.3] |
| F_torus | pellet throughput to torus, flat-top | 380 Pa m³/s DT at 273.15 K (602 mol/h) | [Schwenzer 2022, Sec. II.A] |
| F_puff | gas puffing throughput | 50 Pa m³/s (80 mol/h) | [Schwenzer 2022, Sec. II.A] |
| t_reserve | gas puff reserve time | 5 min, giving 20 g tritium | [Schwenzer 2022, Sec. II.A] |
| I_pellet | pellet system tritium inventory, EU-DEMO | about 401 g, linear scale-up of the 50 g ITER extruder share at 75 mol/h; stated as very conservative | [Schwenzer 2022, Sec. II.A, citing Gouge 1992] |
| I_ITER | ITER pellet system inventory limit | 150 g, of which 100 g gas-gun propellant | [Schwenzer 2022, Sec. II.A, citing Gouge 1992] |
| share of torus input | pellets / gas puffing | 88.4 % / 11.6 % | [Schwenzer 2024, Table 3.5] |
| processing time | fuelling system time in older L0 models | 20 min (Day) and 30 min (Coleman) | [Abdou 2021, Table 2] |

Molar hold-ups N_l and N_e need the liquid and solid DT molar densities. They are not set here; Schwenzer 2022 takes hydrogen property data from Souers (1986).

Derived check (own arithmetic): pellets carry 0.884 × 0.57 g/s = 0.50 g/s of tritium, so 401 g corresponds to a mean residence time near 13 minutes.

What it shows that a residence time cannot: a composition step at the feed reaches the torus as a dead time followed by an exponential, exactly as in [Schwenzer 2024, Fig. 5.4]. The recycle of rejected pellets, the dwell behaviour (extruder keeps running, all pellets returned) and the split between gaseous, liquid and solid inventory are explicit.

Main limitation: the loss fraction and the hold-up volumes are estimates for a design that does not yet exist. There is no thermal model, so cool-down and extruder start-up are missing.

#### The same relations in Python

```python title="Pellet line hold-ups as functions"
import numpy as np


def manifold_rhs(n_m, f_feed, z_feed, f_ret, x_ret, f_liq):
    """dN_m,i/dt of the inlet manifold, per species [mol/s]."""
    return f_feed * z_feed + f_ret * x_ret - f_liq * n_m / np.sum(n_m)


def liquefier_rhs(x_l, n_l, x_m, f_liq):
    """dx_l,i/dt of the well-mixed liquefier [1/s]."""
    return f_liq * (x_m - x_l) / n_l


def extruder_dead_time(n_e, f_liq):
    """tau_e = N_e / F_liq [s]."""
    return n_e / f_liq


def torus_flow(f_liq, f_loss, demand):
    """Pellets to the torus; demand u(t) is 1 in burn, 0 in dwell [mol/s]."""
    return (1 - f_loss) * demand * f_liq


def return_flow(f_liq, f_torus):
    """Rejected pellets and recoverable losses back to the manifold [mol/s]."""
    return f_liq - f_torus


def puff_inventory(m_dot_puff, t_reserve):
    """Tritium held for the gas puff over its reserve time [g]."""
    return m_dot_puff * t_reserve


# EU-DEMO flat-top: 0.57 g/s tritium fuelled, 88.4 % as pellets, 11.6 % as gas
pellet_t, puff_t = 0.884 * 0.57, 0.116 * 0.57  # [g/s]
print(f"gas puff reserve, 5 min: {puff_inventory(puff_t, 300):.0f} g")
print(f"pellet line residence time at 401 g: {401 / pellet_t / 60:.0f} min")
print(f"returned in burn: {return_flow(1.0, torus_flow(1.0, 0.2, 1)):.1f} of F_liq")
```

The 5 min reserve holds 20 g of tritium, as [Schwenzer 2022, Sec. II.A] gives, and the 401 g pellet inventory is a mean residence time of 13 min.

#### As a PathSim block

`PelletInjectionLine` follows the same chain but tracks tritium, not mole fractions per species. Its states are the tritium in the manifold, the liquefier and $N$ extruder cells; each volume is a linear hold-up with a residence time, where the page holds the manifold at constant pressure and the liquefier at constant hold-up, and the cells approximate the dead time $\tau_e$. The split acts on the extruder output: the returned fraction is $r = 1 - (1 - f_{\mathrm{loss}})(1 - d)$, with the `dwell` input $d$ standing for $1 - u(t)$, and the return goes to the manifold as on the page. Residence times replace the volumes because the liquid and solid DT molar densities are not set. The gas puff passes straight through. The residence times below are illustrative.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import PelletInjectionLine

feed = pellet_t / 3.016  # tritium fed to the pellet line [mol/s]
line = PelletInjectionLine(
    manifold_residence_time=60,
    liquefier_residence_time=300,
    extruder_residence_time=600,
    n_cells=20,
    loss_fraction=0.2,
    decay_constant=0.0,
    initial_value=0.0,
)
sources = [Constant(feed), Constant(0.0), Constant(0.0)]  # inflow, puff_in, dwell
scope = Scope(labels=["pellets", "inventory"])

sim = Simulation(
    blocks=[*sources, line, scope],
    connections=[Connection(src, line[i]) for i, src in enumerate(sources)]
    + [Connection(line["outflow"], scope[0]), Connection(line["inventory"], scope[1])],
    dt=10,
    log=False,
)
sim.run(20000)

time, (pellets, inventory) = scope.read()
print(f"{pellets[-1] / feed:.3f}, {inventory[-1] * 3.016:.0f} g")  # 1.000, 605 g
```

In steady burn the pellets to the plasma equal the feed, and the 20 % recycle raises the inventory by $1 / (1 - f_{\mathrm{loss}})$ over the plain residence-time inventory.

::block{name=PelletInjectionLine}

#### Built or operated

- ORNL built a one-fifth ITER-scale twin-screw extruder for the ITER pellet injection system and produced a continuous solid deuterium extrusion [Meitner 2009].
- Centrifuge injectors fed by extruded ice run on ASDEX Upgrade, JET, Tore Supra and JT-60U, at about 1200 m/s with 1 % speed scatter and above 80 Hz [Ploeckl 2021, Table II]. None has been run with a steady-state capable pellet feed [Abdou 2021, p. 28].
- ASDEX Upgrade extruded and injected H/D mixture pellets into H-mode plasmas to mimic isotope control of a D-T mixture in the ice and in the plasma [Ploeckl 2021].
- No tritium-bearing pellet line of this kind has been operated; the hold-up volumes and loss fraction on this page are design estimates [Schwenzer 2024, Table A.1].

#### Further reading

- [Ploeckl 2021]: EU-DEMO matter injection pre-concept, with injector types, guide tube limits and the performance of present systems.
- [Abdou 2021]: pellet fuelling technology for a burning plasma, extruders, gas guns and centrifuges, and the fuelling efficiency data.
- [Meitner 2009]: the ITER twin-screw extruder prototype.
- [Day 2022]: the EU-DEMO tritium, matter injection and vacuum systems as one design.
- [Schwenzer 2022]: the pellet system inventory estimate and its scale-up from ITER.

### Candidate B: Efficiency flow-split with freeze delay (Coleman model)

Fuelling is a set of algebraic flow splits. Injection must exceed the burn rate by the burn fraction and the fuelling efficiency. Lost pellet mass is partly recovered by dedicated fuel-line pumps. One delay, the freeze time, represents pellet production. Equations are the flow definitions of [Coleman 2019, Table 1].

State variables: none beyond a transport delay t_freeze.

Flow leaving the pellet injector toward the plasma [Coleman 2019, Table 1]:

$$
\dot m_1 = \frac{\dot m_b}{f_b\, \eta_f}
$$

::source[Coleman 2019, Table 1]{status=verified}

Flow that actually fuels the core [Coleman 2019, Table 1]:

$$
\dot m_2 = \frac{\dot m_b}{f_b}
$$

::source[Coleman 2019, Table 1]{status=verified}

Lost pellet mass recovered by the fuel-line pumps and returned [Coleman 2019, Table 1]:

$$
\dot m_3 = \eta_{f,\mathrm{pump}} \left(1 - \eta_f\right) \dot m_1
$$

::source[Coleman 2019, Table 1]{status=verified}

Lost pellet mass that enters the vessel as gas and cannot fuse [Coleman 2019, Table 1]:

$$
\dot m_4 = \left(1 - \eta_{f,\mathrm{pump}}\right)\left(1 - \eta_f\right) \dot m_1
$$

::source[Coleman 2019, Table 1]{status=verified}

Unburnt fuel leaving the core [Coleman 2019, Table 1]:

$$
\dot m_6 = \dot m_b \left( \frac{1}{f_b} - 1 \right)
$$

::source[Coleman 2019, Table 1]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| η_f | fuelling efficiency | HFS pellets potentially 25 to 50 %; DEMO expected < 25 %, called highly uncertain | [Abdou 2021, Sec. 4.2.1 and abstract] |
| η_f, gas | gas fuelling efficiency | DIII-D: under 1 % of injected gas explains the density rise | [Abdou 2021, Sec. 7.2] |
| η_f, deep pellets | DIII-D pellets beyond the pedestal, no ELM mitigation | well below 50 % | [Abdou 2021, Sec. 7.2] |
| f_b η_f | product used for EU-DEMO | 0.006 | [Schwenzer 2022; Day 2022] |
| η_f,pump | recovery efficiency of fuel-line pumps | 0.6 default, range ± 0.3 | [Coleman 2019, Table 2] |
| t_freeze | pellet production delay | 0.5 h default, range ± 0.25; 30 min fuelling time per Abdou's table | [Coleman 2019, Table 2; Abdou 2021, Table 2] |
| η_f, Coleman | pellet fuelling efficiency, pellet line to plasma | 0.7 default, range ± 0.2 | [Coleman 2019, Table 2] |
| f_b, Coleman | burn-up fraction | 0.015 default, range ± 0.01 | [Coleman 2019, Table 2] |

What it shows that a residence time cannot: it separates the three fates of injected tritium (burnt, lost before the core, lost from the core) and shows how fuel-line recovery reduces torus pump load.

Main limitation: purely algebraic plus one delay. No inventory physics, and Abdou notes that cutting and firing losses are recirculated to the extruder and do not reduce the overall tritium fuelling efficiency [Abdou 2021, Sec. 7.3].

#### The same relations in Python

```python title="Coleman fuelling split as functions"
def coleman_flows(m_b, f_b, eta_f, eta_pump):
    """Flows 1 to 4 and 6 of the fuelling split, in the units of m_b."""
    m1 = m_b / (f_b * eta_f)  # leaves the pellet injector
    m2 = m_b / f_b  # fuels the core
    m3 = eta_pump * (1 - eta_f) * m1  # recovered by the fuel line pumps
    m4 = (1 - eta_pump) * (1 - eta_f) * m1  # enters the vessel as gas
    m6 = m_b * (1 / f_b - 1)  # unburnt fuel leaving the core
    return m1, m2, m3, m4, m6


# Coleman defaults: f_b = 0.015, eta_f = 0.7, eta_pump = 0.6; burn at 2 GW
m_b = 2e9 / (17.589e6 * 1.602176634e-19 * 6.02214076e23)  # [mol/s]
m1, m2, m3, m4, m6 = coleman_flows(m_b, 0.015, 0.7, 0.6)
print(f"m1 = {m1 * 3.016:.2f} g/s, m3 = {m3 / m1:.2f} m1, m4 = {m4 / m1:.2f} m1")
```

With Coleman's defaults, a 2 GW burn needs 0.34 g/s of tritium from the injector; 18 % of it is recovered by the fuel line pumps and 12 % enters the vessel as gas.

The $\eta_f$ of this model is the pellet-line efficiency, 0.7 by default in [Coleman 2019, Table 2], not the plasma fuelling efficiency of [Abdou 2021] in the table above. The same holds for $f_b$, 0.015 by default there. Do not combine Coleman's $\eta_f$ with a TBE from FC-1.

#### As a PathSim block

`PelletFuellingSplit` is driven by the tritium fed to the injectors, not by the burn rate, so it implements flows 1 to 4 and leaves flow 6 to the plasma (FC-1). The freezing delay is a chain of $N$ well-mixed tanks with the mean delay $t_{\mathrm{freeze}}$, whose states are the tritium in each tank; it tends to Coleman's pure delay as $N$ grows. The flow leaving the chain is $\dot m_1$, and the outputs are $\dot m_2 = \eta_f \dot m_1$ (`outflow`), $\dot m_3$ (`recovered`) and $\dot m_4$ (`vessel_gas`).

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import PelletFuellingSplit

split = PelletFuellingSplit(
    freeze_time=1800,  # 0.5 h
    n_tanks=10,
    fuelling_efficiency=0.7,
    pump_efficiency=0.6,
    decay_constant=0.0,
    initial_value=0.0,
)
feed = Constant(m1)  # [mol/s]
scope = Scope(labels=["to plasma", "inventory"])

sim = Simulation(
    blocks=[feed, split, scope],
    connections=[
        Connection(feed, split),
        Connection(split["outflow"], scope[0]),
        Connection(split["inventory"], scope[1]),
    ],
    dt=10,
    log=False,
)
sim.run(4 * 3600)

time, (to_plasma, inventory) = scope.read()
print(f"{to_plasma[-1] / m1:.2f}, {inventory[-1] * 3.016:.0f} g")  # 0.70, 609 g
```

After four freezing times the line passes 70 % of its feed to the plasma and holds $\dot m_1 t_{\mathrm{freeze}}$ of tritium.

::block{name=PelletFuellingSplit}

#### Built or operated

- Fuelling efficiency has been measured on tokamaks and stellarators as the rise in plasma electrons over the electrons injected, from density profiles before and after each pellet [Abdou 2021, Sec. 7.2].
- DIII-D: pellets from the high-field side deposited deeper than identical pellets from the outside midplane, at a quarter of the speed [Baylor 2000]. With gas fuelling, under 1 % of the injected gas explained the density rise [Abdou 2021, Sec. 7.2].
- Pellet survival in curved guide tubes was benchmarked against the JET high-frequency pellet injector and an ITER guide tube mockup [Ploeckl 2021].
- No measurement of fuel-line pump recovery $\eta_{f,\mathrm{pump}}$ was found; Coleman's 0.6 is an assumption [Coleman 2019, Table 2].

#### Further reading

- [Abdou 2021]: what fuelling efficiency means, the tokamak data and what it implies for DEMO.
- [Baylor 2000]: high-field-side pellet fuelling on DIII-D.
- [Baylor 2007]: pellet fuelling and control of burning plasmas in ITER.
- [Meschini 2023]: why TBE, not fuelling efficiency times burn fraction, is the quantity a fuel cycle model needs.
- [Ploeckl 2021]: guide tube survival limits and the speed classes of injectors.

### Candidate C: Discrete pellet train with interface efficiencies and penetration check

The pellet flow is pellet size times frequency. Delivery efficiency is the product of the efficiencies of all interfaces between storage and plasma [Ploeckl 2021, Sec. II.A]. A scaling law tells whether a pellet penetrates deep enough to fuel at all.

State variables: none required; optionally a pellet counter or phase for discrete events.

Particle flux from pellet content and repetition rate (definition, own construction):

$$
\Gamma_{\mathrm{pel}} = m_p\, f_p
$$

::source[own construction]{status=own}

Overall delivery efficiency as the product of interface efficiencies. [Ploeckl 2021, Sec. II.A] states this in words and prints no equation:

$$
\eta_{\mathrm{overall}} = \prod_k \eta_k
$$

::source[own construction, built on Ploeckl 2021 Sec. II.A]{status=own}

Penetration depth scaling from the international pellet ablation database, valid for low-field-side injection only [Baylor 1997, as reproduced in Ploeckl 2021, Sec. III.A]:

$$
\frac{\lambda}{a} = 0.079\; T_e[\mathrm{keV}]^{-0.51}\; n_e[10^{20}\,\mathrm{m^{-3}}]^{-0.03}\; m_p[10^{20}\,\mathrm{atoms}]^{0.12}\; v_p[\mathrm{m/s}]^{0.32}
$$

::source[Baylor 1997, scaling form on p. 449 with Table II, row "All databases"]{status=verified}

(The exponents, including the minus signs on temperature and density, were read in Table II of Baylor 1997; T_e and n_e are central values.)

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| m_p | pellet content, EU-DEMO design | 2e21 atoms (reduced from the ITER-like 6e21 for burn control) | [Ploeckl 2021, Sec. II.B] |
| m_p, ITER | ITER-size pellet | 6e21 D/T atoms, a 4.6 mm cube | [Ploeckl 2021, Sec. II] |
| f_p | repetition rate for the ITER-size pellet | 4 to 16 Hz depending on deposition profile | [Ploeckl 2021, Sec. II] |
| v_p | pellet speed classes | 300 m/s blower gun; 1200 m/s centrifuge or single-stage gas gun; 3000 m/s two-stage gas gun | [Ploeckl 2021, Sec. II.B] |
| λ/a window | useful penetration | 0.1 to 0.5; below 0.1 much of the pellet is rejected at the pedestal | [Ploeckl 2021, Sec. III.A] |
| ramp-up gas flow | gas injection before pellets take over | 5e21 to 7e21 /s (9.4 to 13.2 Pa m³/s) within 70 s | [Ploeckl 2021, Sec. III.A] |
| hand-over in ramp-down | gas takes over from pellets | at 1e21 atoms/s | [Ploeckl 2021, Sec. III.A] |
| ITER pellet | maximum size and mix | cylinders up to 5.3 mm, DT up to 90 % tritium | [Abdou 2021, Sec. 7.3] |
| guide tube limit | intact delivery through ITER-type curved tube | only below 300 m/s | [Abdou 2021, Sec. 7.3] |

What it shows that a residence time cannot: discretised fuelling (density perturbation per pellet), the link between injector technology (speed, size) and fuelling efficiency, and a criterion for when gas must replace pellets during ramps.

Main limitation: the scaling is for low-field-side launch and present-day plasmas; EU-DEMO uses high-field-side launch [Ploeckl 2021]. Individual interface efficiencies are not published as a table.

#### The same relations in Python

```python title="Pellet train as functions"
def pellet_flux(m_p, f_p):
    """Particle flux from pellet content and repetition rate [atoms/s]."""
    return m_p * f_p


def overall_efficiency(interface_efficiencies):
    """Product of the interface efficiencies from storage to plasma [-]."""
    return float(np.prod(interface_efficiencies))


def penetration(t_e, n_e, m_p, v_p):
    """lambda / a from the pellet ablation database scaling, LFS launch [-].

    t_e [keV], n_e [1e20 m-3], m_p [1e20 atoms], v_p [m/s], central values.
    """
    return 0.079 * t_e**-0.51 * n_e**-0.03 * m_p**0.12 * v_p**0.32


# EU-DEMO: 380 Pa m3/s of DT at 273.15 K in pellets of 2e21 atoms
atoms = 2 * 380 / (8.314462618 * 273.15) * 6.02214076e23  # [atoms/s]
print(f"{atoms / 2e21:.0f} pellets/s")
print(f"tenfold speed: lambda/a x {penetration(1, 1, 20, 3000) / penetration(1, 1, 20, 300):.1f}")
```

The flat-top pellet throughput needs about 100 pellets of 2e21 atoms per second (see "Unverified leads"). A tenfold increase in speed raises the penetration by only a factor of 2.1, whatever the plasma.

No block in the package yet.

#### Built or operated

- The pellet ablation database behind the scaling holds deuterium and hydrogen pellet data from JET, Tore Supra, DIII-D, FTU, TFTR, ASDEX Upgrade, JIPP T-IIU, RTP and T-10 [Baylor 1997].
- Injectors in operation span blower guns at 100 to 300 m/s (ASDEX Upgrade, JET, DIII-D, EAST, KSTAR, W7-X), single-stage gas guns at about 1000 m/s (DIII-D, FTU), two-stage gas guns above 3000 m/s (DIII-D, Tore Supra) and centrifuges at 1200 m/s [Ploeckl 2021, Table II].
- DIII-D: high-field-side pellets reached deeper than low-field-side pellets at a quarter of the speed, outside the range of the low-field-side scaling [Baylor 2000].

#### Further reading

- [Baylor 2000]: high-field-side pellet penetration and density peaking on DIII-D.
- [Baylor 2007]: pellet fuelling and ELM pacing requirements for ITER.
- [Abdou 2021]: pellet penetration against fuelling efficiency, from DIII-D data.
- [Ploeckl 2021]: penetration window and pellet size choice for EU-DEMO.

**Start with Candidate A**, because it is the only one with a complete published parameter set and it reproduces the dead-time-plus-lag response that a single residence time cannot.

## Unverified leads

- A search snippet attributed to Ploeckl/Lang says the overall technological efficiency from supply to plasma core "can be as low as about 0.1". The source could not be opened (P. T. Lang et al., "Considerations on the DEMO pellet fuelling system", Fusion Eng. Des. 96 (2015) 123; the MPG repository returned 403).
- Implied pellet rate: 380 Pa m³/s of DT is about 2e23 atoms/s, which with 2e21-atom pellets means about 100 pellets per second in total. This is own arithmetic (the Python of Candidate C) and sits well above the 4 to 16 Hz quoted for ITER-size pellets, so the published throughput and pellet parameters may refer to different scenarios or include losses. Not resolved.
- Liquid and solid D-T densities (needed for molar hold-ups) should come from P. C. Souers, "Hydrogen Properties for Fusion Energy", University of California Press, 1986, not consulted.
- ITER pellet injector throughput figures (for example 120 Pa m³/s for two injectors, quoted in Meschini 2023 from Combs et al., Fusion Eng. Des. 87 (2012) 634-640) were seen only second-hand.

## References

- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Ploeckl 2021] B. Ploeckl, P. T. Lang, A. Frattolillo, Y. Igitkhanov, B. Pégourié, E. Fable, C. Day, C. Gliss, "Matter Injection in EU-DEMO: The Preconceptual Design", Fusion Science and Technology 77 (2021) 266-278. https://doi.org/10.1080/15361055.2021.1903784 (full text read)
- [Coleman 2019] M. Coleman, Y. Hörstensmeyer, F. Cismondi, "DEMO tritium fuel cycle: performance, parameter explorations, and design space constraints", Fusion Engineering and Design 141 (2019) 79-90. https://doi.org/10.1016/j.fusengdes.2019.01.150 (full text read)
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Baylor 1997] L. R. Baylor et al., "An International Pellet Ablation Database", Nuclear Fusion 37 (1997) 445. https://doi.org/10.1088/0029-5515/37/4/I02 (full text read)
- [Gouge 1992] M. J. Gouge et al., "Pellet Fueling System for ITER", Fusion Engineering and Design 19 (1992) 53. https://doi.org/10.1016/0920-3796(92)90063-A (seen as reference 8 of Schwenzer 2022; not opened)
- [Baylor 2007] L. R. Baylor, P. B. Parks, T. C. Jernigan, J. B. Caughman, S. K. Combs, C. R. Foust, W. A. Houlberg et al., "Pellet fuelling and control of burning plasmas in ITER", Nuclear Fusion 47 (2007) 443-448. https://impact.ornl.gov/en/publications/pellet-fuelling-and-control-of-burning-plasmas-in-iter/ (record and abstract only)
- [Lang 2020] P. T. Lang et al., "Optimizing the EU-DEMO Pellet Fuelling Scheme", Fusion Engineering and Design 156 (2020) 111591 (seen as reference 10 of Ploeckl 2021; not opened)
- [Meitner 2009] S. J. Meitner, L. R. Baylor, J. J. Carbajo, S. K. Combs, D. T. Fehling, C. R. Foust, M. T. McFee, J. M. McGill, D. A. Rasmussen, R. G. Sitterson, D. O. Sparks, A. L. Qualls, "Development of a twin-screw D2 extruder for the ITER pellet injection system", 18th ANS Topical Meeting on the Technology of Fusion Energy, San Francisco (2008); OSTI 1018302 (2009). https://www.osti.gov/biblio/1018302 (abstract only)
- [Baylor 2000] L. R. Baylor, T. C. Jernigan, S. K. Combs, W. A. Houlberg, M. Murakami, P. Gohil, K. H. Burrell, C. M. Greenfield, R. J. Groebner, C.-L. Hsieh et al., "Improved core fueling with high field side pellet injection in the DIII-D tokamak", Physics of Plasmas 7 (2000). https://doi.org/10.1063/1.874011 (abstract only, https://www.osti.gov/biblio/20216056)
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read)
