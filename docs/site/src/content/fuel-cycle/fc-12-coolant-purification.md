---
id: FC-12
title: "Coolant purification system"
order: 120
status: notes
caption: "A side stream carries tritium out of the primary coolant loop."
summary: "The coolant purification system (CPS) keeps tritium in the primary coolant low. Tritium reaches the coolant by permeation from the blanket and plasma-facing walls."
receives: "A slip stream of primary coolant carrying permeated tritium"
sends: "Cleaned coolant back to the loop; the removed tritium to water detritiation (FC-15) or the inner fuel cycle"
technologies:
  - key: A
    name: "Bypass CPS of fixed efficiency"
    anchor: model-a-well-mixed-coolant-loop-with-a-bypass-cps-of-fixed-efficiency
    how: "A fraction of the coolant flow passes a purification unit that removes a fixed fraction of its tritium."
    reported: "96 % of the hydrogen removed from helium by CuO and zeolite beds in the HYDREX facility (measurement, protium)."
    blocks: ["BypassCoolantPurification"]
  - key: B
    name: "Sorption beds with batch regeneration"
    anchor: model-b-model-a-plus-a-lumped-sorption-bed-with-batch-regeneration
    how: "Sorption beds load up until breakthrough and are then regenerated, releasing their tritium in batches."
    reported: "74.4 % regeneration efficiency of a zeolite bed in a process model; 75 to 94 % measured in HYDREX, with early breakthrough and incomplete regeneration."
    blocks: ["RegenerativeSorptionBed"]
---
## What it is

The coolant purification system (CPS) keeps tritium in the primary coolant low. Tritium reaches the coolant by permeation from the blanket and plasma-facing walls. Left alone it builds up and permeates through the steam generator.

A small slip stream of coolant is taken from the main loop. It returns cleaned. The removed tritium leaves as tritiated water or hydrogen gas, sent to water detritiation or the inner fuel cycle [Narcisi 2024].

For helium, the reference process oxidises hydrogen isotopes on copper oxide beds. The water formed is then adsorbed on zeolite molecular sieve beds, regenerated in batches. An alternative sorbs hydrogen directly on non-evaporable getter beds [Schwenzer 2023]. An ARC-class plant has no separate coolant; there this block applies to a secondary loop or a double-wall sweep gas [Meschini 2023].

## L1 model options

### Model A: Well-mixed coolant loop with a bypass CPS of fixed efficiency

**Idea.** The coolant loop is one node with mass-averaged tritium concentration. A fraction alpha of the loop flow passes through a CPS that removes a fraction eta. This is the CPS model of the FUS-TPC code. A steady-state sizing rule of the same kind is used for the EU-DEMO helium CPS.

**State variable.** Coolant tritium concentration C^c (mol per kg coolant), per chemical form if needed.

**Equations.** Loop balance for the HT form [Franza 2013, eq. 3.1]:

$$
\frac{dC_{HT}^{c}}{dt} = \frac{\Phi_{perm}^{CP} + \Phi_{imp}^{FW} - \Phi_{perm}^{SG} - \dot\Delta_{HT}^{c} - \Phi_{leak,HT}^{c} - \Phi_{CPS}^{HT}}{m_{He}^{c}}
$$

::source[Franza 2013, eq. 3.1]{status=verified}

Mixing of treated and untreated flow, with the loop concentration taken as the mean of blanket inlet and outlet values [Franza 2013, eq. 3.5]:

$$
C_i^c = \frac{C_{inl,i}^c + C_{out,i}^c}{2}
$$

::source[Franza 2013, eq. 3.5]{status=verified}

$$
C_{inl,i}^c = \left( 1 - \alpha_{CPS} \right) C_{out,i}^c + \alpha_{CPS} \left( 1 - \eta_{CPS}^i \right) C_{out,i}^c
$$

::source[Franza 2013, eq. 3.5]{status=verified}

CPS removal rate [Franza 2013, eq. 3.6]:

$$
\Phi_{CPS}^i = W_{He}^c \, \frac{2 \alpha_{CPS} \eta_{CPS}^i}{2 - \alpha_{CPS} \eta_{CPS}^i} \, C_i^c
$$

::source[Franza 2013, eq. 3.6]{status=verified}

The same removal law is eq. 12 of the paper that introduced FUS-TPC, for an HCLL helium loop, written there with the volume flow $\dot Q_{He}$ and the total tritium concentration per unit volume; eq. 13 splits it between HT and HTO in proportion to their concentrations [Franza 2012].

Required CPS flow for a target coolant concentration c_0, given a permeation rate into the coolant F_T,p and total loop flow F_PHTS [Narcisi 2024, eq. 1]:

$$
F_{CPS} = \frac{F_{T,p}}{\eta_{CPS} \left( c_0 - \dfrac{F_{T,p}}{F_{PHTS}} \right)}
$$

::source[Narcisi 2024, eq. 1]{status=verified}

Steady coolant concentration when the CPS is the only sink (**own rearrangement** of the Franza balance, with Phi_in the total permeation into the coolant):

$$
C_{ss}^c = \frac{\Phi_{in}}{W_{He}^c} \, \frac{2 - \alpha_{CPS} \eta_{CPS}}{2 \alpha_{CPS} \eta_{CPS}}
$$

::source[own construction, built on Franza 2013 eq. 3.1 and eq. 3.6]{status=own}

For small alpha times eta this reduces to Phi_in / (alpha eta W), and the loop time constant is m_He / (alpha eta W). Both follow from the same balance.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| eta_CPS | CPS removal efficiency, HCPB study | 0.95 | [Franza 2013, Table 4-3] |
| alpha_CPS | fraction of coolant flow sent to CPS, HCPB study | 0.1 % | [Franza 2013, Table 4-3] |
| eta_CPS | conservative design value, EU-DEMO helium CPS | 0.90 (close to 1 expected) | [Narcisi 2024] |
| eta_CPS | requirement met by both process variants in simulation | 90 % (from abstract) | [Schwenzer 2023] |
| F_PHTS | total helium primary flow, EU-DEMO HCPB | 1777.76 kg/s | [Narcisi 2024] |
| F_CPS | helium flow routed to CPS | 1.297 kg/s, about 0.7 % of primary flow | [Narcisi 2024] |
| F_T,p | blanket tritium permeation into coolant | 0.36 g/d | [Narcisi 2024, Table 1] |
| p_HT target | HT partial pressure allowed in coolant | 0.04 Pa | [Narcisi 2024, Table 1; Schwenzer 2023] |
| H2 addition | protium added to coolant | 640 Pa [Narcisi 2024]; 80, 300 or 1000 Pa under study [Schwenzer 2023] | - |
| p_He | helium coolant pressure | 8 MPa | [Schwenzer 2023] |
| eta (experiment) | hydrogen removal by CuO plus zeolite beds, HYDREX facility | 96 % and 100 % (two tests each), above 95 % expected | [Narcisi 2025, eq. 1 and p. 5] |

**What it shows that a residence time cannot.** The coolant concentration becomes a predicted quantity. It scales as 1/(alpha eta), which is the trade between CPS size and steam-generator losses. The loop time constant follows from coolant mass and CPS flow. Franza's sensitivity study identified the recirculation fraction as an especially influential parameter [Franza 2013].

**Main limitation.** eta is a fixed number, independent of concentration, bed loading and chemical form. The mean-of-inlet-and-outlet closure is an approximation. Isotope exchange and co-permeation with added H2 are outside this model.

#### The same relations in Python

```python title="Bypass CPS balance as functions"
import numpy as np

M_HE, M_T = 4.0026e-3, 3.016e-3  # molar masses [kg/mol]


def inlet_concentration(c_out, alpha, eta):
    """Coolant concentration after mixing the treated bypass back in."""
    return (1 - alpha) * c_out + alpha * (1 - eta) * c_out


def cps_removal(w_he, alpha, eta, c):
    """Removal by the CPS, Phi = W 2 alpha eta / (2 - alpha eta) C [mol/s]."""
    return w_he * 2 * alpha * eta / (2 - alpha * eta) * c


def cps_flow(f_tp, eta, c_0, f_phts):
    """CPS flow needed for a target concentration c_0 (Narcisi 2024, eq. 1)."""
    return f_tp / (eta * (c_0 - f_tp / f_phts))


def steady_concentration(phi_in, w_he, alpha, eta):
    """Coolant concentration when the CPS is the only sink [mol/kg] (own rearrangement)."""
    return phi_in / w_he * (2 - alpha * eta) / (2 * alpha * eta)


# EU-DEMO HCPB: 0.36 g/d permeating, 1.297 of 1777.76 kg/s to a CPS of 90 %, 8 MPa
phi_in = 0.36e-3 / M_T / 86400  # [mol T/s]
c_ss = steady_concentration(phi_in, 1777.76, 1.297 / 1777.76, 0.90)
print(f"p_HT = {8e6 * c_ss * M_HE:.3f} Pa")  # 0.038 Pa, against the 0.04 Pa target
```

With the EU-DEMO HCPB numbers of the table, the steady coolant concentration corresponds to an HT partial pressure of 0.038 Pa, just under the 0.04 Pa target. This is own arithmetic, assuming all the permeated tritium is HT and the CPS is the only sink.

#### As a PathSim block

`BypassCoolantPurification` holds the coolant tritium inventory $I = m_c C$ as its state and removes it at the rate of [Franza 2013, eq. 3.6], with $C = I / m_c$ standing for the loop mean of eq. 3.5. Every source term is summed on its inflow port, so steam-generator permeation and isotope exchange are not inside the block; a coolant leak and decay are. It also outputs the HT partial pressure $p_c I M_c / m_c$, which drives the steam-generator block of FC-13.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import BypassCoolantPurification

cps = BypassCoolantPurification(
    coolant_mass=2000.0,  # illustrative helium inventory [kg]
    coolant_flow=1777.76,
    bypass_fraction=1.297 / 1777.76,
    efficiency=0.90,
    leak_rate=0.0,
    coolant_pressure=8e6,
    coolant_molar_mass=M_HE,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
permeation = Constant(phi_in)
scope = Scope(labels=["partial_pressure"])

links = [Connection(permeation, cps), Connection(cps["partial_pressure"], scope[0])]
sim = Simulation([permeation, cps, scope], links, dt=50.0, log=False)
sim.run(20000)

time, (p_ht,) = scope.read()
print(f"{p_ht[-1]:.3f} Pa")  # 0.038 Pa after about 12 time constants of 1700 s
```

::block{name=BypassCoolantPurification}

#### Built or operated

- HTTR (Japan) and HTR-10 (China), helium-cooled fission reactors: coolant purification removes hydrogen isotopes, tritium included, with copper oxide and zeolite molecular sieve beds, at about 99 % efficiency [Narcisi 2025, citing Sakaba et al. 2004 and Yao et al. 2002].
- HYDREX, ENEA Brasimone: the same process at 1.5 to 7 Nm³/h of helium at 0.8 MPa with 640 Pa of protium, CuO at 250 °C, 500 g of zeolite 3A at 20 °C (Table 3). Purification efficiency was 96 % in the two tests with residual water at the bed outlet before breakthrough and 100 % in the two without, and the copper oxide oxidised about 98.7 % of the hydrogen (Table 5) [Narcisi 2025].
- No CPS has yet operated on a fusion coolant loop carrying bred tritium.

#### Further reading

- [Narcisi 2025]: the HYDREX campaign, with breakthrough curves and a regeneration procedure.
- [Narcisi 2023]: CPS strategies for a water-cooled DEMO, with target activities and bypass flows.
- [Schwenzer 2023]: process simulations of the helium CPS with molecular sieves and getter beds.

### Model B: Model A plus a lumped sorption bed with batch regeneration

**Idea.** Replace the fixed efficiency by a bed whose loading grows until breakthrough, then is regenerated. The published process models use a linear-driving-force uptake law along a discretised bed. One or a few bed nodes give the L1 version; that reduction is **own construction**.

**State variables.** Coolant concentration, bed loading q (mol per kg sorbent), and a bed mode (adsorbing or regenerating).

**Equations.** Linear driving force uptake [Narcisi 2024, eq. 4]:

$$
\frac{\partial q}{\partial t} = k_{LDF} \left( q^* - q \right)
$$

::source[Narcisi 2024, eq. 4]{status=verified}

Here q* is the loading in equilibrium with the local gas composition. [Schwenzer 2023] describes the same first-order law in words, with a combined film and intraparticle (Glueckauf) coefficient, and uses Sieverts' law for the getter equilibrium.

Single-node bed efficiency (**own construction**: uptake rate divided by tritium feed rate, with m_bed the sorbent mass, F the molar feed and y_in the inlet mole fraction):

$$
\eta_{CPS}(t) = \frac{m_{bed} \, k_{LDF} \left( q^*(y_{in}) - q \right)}{F \, y_{in}}
$$

::source[own construction, built on Narcisi 2024 eq. 4]{status=own}

This ratio is not bounded by 1: a large $m_{bed} k_{LDF}$ or a small feed gives an efficiency above 1, an uptake larger than the tritium fed. A model that uses it needs a cap at 1. `RegenerativeSorptionBed` does not use it; its node balance keeps the outlet concentration non-negative, so it removes at most the tritium fed.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| k_LDF | linear-driving-force coefficient | computed from film and pore diffusion; no single value quoted | [Narcisi 2024; Schwenzer 2023] |
| bed void fraction | zeolite bed | 0.37 | [Narcisi 2024] |
| regeneration efficiency | zeolite bed, studied procedure | 74.4 % (from abstract) | [Narcisi 2024] |
| regeneration efficiency (experiment) | zeolite 3A bed, purge at 2 to 10 % of the maximum flow | 75 to 94 % | [Narcisi 2025, conclusions; Table 6 gives 75.6 to 93.4 %] |
| CuO bed temperature | oxidation step | 300 C | [Narcisi 2024] |
| bed discretisation used in the reference model | axial elements | 80 | [Schwenzer 2023] |

**What it shows that a residence time cannot.** Tritium held up in the beds, its batch release to the water detritiation system, and loss of efficiency near breakthrough. These set a periodic load on the inner fuel cycle.

**Main limitation.** A single node smears the breakthrough front, so timing of breakthrough is wrong unless several nodes are used. Isotherm data (q*) must be taken from the cited papers; they have not been extracted yet.

#### The same relations in Python

```python title="Linear driving force bed as functions"
def ldf_rate(q, q_eq, k_ldf):
    """Linear driving force uptake, dq/dt = k_LDF (q* - q) [mol/kg/s]."""
    return k_ldf * (q_eq - q)


def bed_efficiency(m_bed, k_ldf, q_eq, q, feed, y_in):
    """Single-node bed efficiency, uptake over feed (own construction) [-]."""
    return m_bed * k_ldf * (q_eq - q) / (feed * y_in)


# a clean bed at a fixed inlet: the efficiency halves after ln 2 / k_LDF
k_ldf, dt = 1e-3, 1.0  # illustrative coefficient [1/s]
q, t = 0.0, 0.0
eta_0 = bed_efficiency(1.0, k_ldf, 1.0, 0.0, 1.0, 1.0)
while bed_efficiency(1.0, k_ldf, 1.0, q, 1.0, 1.0) > eta_0 / 2:
    q += dt * ldf_rate(q, 1.0, k_ldf)
    t += dt
print(f"{t:.0f} s")  # 693 s
```

For a clean bed at a fixed inlet, the single-node efficiency decays as $e^{-k_{LDF} t}$ and halves after $\ln 2 / k_{LDF}$, 693 s for the illustrative coefficient. A real bed holds its efficiency until the front reaches the outlet, which is why one node is too crude.

#### As a PathSim block

`RegenerativeSorptionBed` does not use the single-node efficiency above. Each bed is a chain of well-mixed nodes with the LDF law of [Narcisi 2024, eq. 4] towards a linear isotherm $q^* = K c$, and the gas leaving each node follows from a node balance with no gas hold-up. Several beds are staggered: each adsorbs for a set time, then releases its loading with a time constant $\tau_{rel}$ to the outflow. The states are the coolant inventory and every node loading; the coolant balance is that of Model A with the bed uptake in place of the fixed efficiency. The chain of nodes and the release law are own construction.

```python title="Run the block"
from pathsim_fusion import RegenerativeSorptionBed

beds = RegenerativeSorptionBed(
    coolant_mass=2000.0,
    coolant_flow=1777.76,
    bypass_fraction=1.297 / 1777.76,
    bed_mass=100.0,  # illustrative sorbent mass per bed [kg]
    n_beds=2,
    n_nodes=10,
    ldf_coefficient=1e-3,  # illustrative
    isotherm_constant=100.0,  # illustrative [kg coolant/kg sorbent]
    adsorption_time=8 * 3600.0,
    regeneration_time=8 * 3600.0,
    release_time=3600.0,
    leak_rate=0.0,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
scope = Scope(labels=["outflow"])
links = [Connection(permeation, beds), Connection(beds["outflow"], scope[0])]
sim = Simulation([permeation, beds, scope], links, dt=60.0, log=False)
sim.run(10 * 16 * 3600.0)

time, (outflow,) = scope.read()
last = time > time[-1] - 16 * 3600.0  # last cycle
print(
    f"{np.mean(outflow[last]) / phi_in:.2f}, peak {np.max(outflow[last]) / phi_in:.1f}"
)
```

Over the last 16 h cycle the beds return the permeated tritium (ratio about 1), in batches that peak at 8 times the permeation rate. All bed values in this example are illustrative.

::block{name=RegenerativeSorptionBed}

#### Built or operated

- HYDREX, ENEA Brasimone: four adsorption and three regeneration runs on a zeolite bed fed by a CuO bed. Breakthrough began about eight hours earlier than the simulation of the same test predicted, because the flow was spread unevenly, though the time to full saturation matched. Regeneration recovered 75 to 94 % and was incomplete at the lowest purge flow, and almost all the hydrogen adsorbed was released in the first few minutes of regeneration [Narcisi 2025].
- The helium purification systems of HTTR and HTR-10 regenerate their beds in batches: oxygen through the CuO bed at 80 °C, helium through the zeolite bed at 280 °C [Narcisi 2025, citing Yao et al. 2002].

#### Further reading

- [Narcisi 2025]: measured breakthrough curves and regeneration efficiency of a zeolite bed.
- [Schwenzer 2023]: discretised bed models of molecular sieve and getter beds for the HCPB CPS.
- [Willms 2002]: comparison of three tritiated-water cleanup systems, one based on molecular sieve adsorbers and their regeneration.

**Recommendation.** Start with model A, because its two parameters (bypass fraction and efficiency) are exactly the ones design studies quote, and it already yields the coolant concentration that FC-13 needs.

## Unverified leads

- Water coolant CPS: the Energies 2023 paper above is the obvious source for the water-cooled case (target activity, bypass flow, distillation or electrolysis options). The paper is now held and covers these topics (target activities of 0.21 to 27 Ci/kg, a bypass of a fraction of the primary flow to the CPS, water distillation and combined electrolysis); no numbers from it are used on this page yet.
- Tosti et al. (reference 14 of Narcisi 2024) is cited there as the origin of the bed dimensioning procedure. It has not been identified or opened.
- Spagnuolo et al., "Integration ..." (https://pure.mpg.de/pubman/item/item_3326331_4/component/file_3326532/Spagnuolo_Integration.pdf) appeared in search as a DEMO integration paper touching the CPS. The server blocked the download; title, authors and journal are unconfirmed.
- Units in Narcisi 2024 eq. 1: the paper gives F_PHTS in kg/s and c_0 as an HT concentration; which concentration units make the expression consistent has not been checked.
- No published 0-D CPS model for a FLiBe or PbLi plant secondary loop was found.

## References

- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375 . A journal version of the same work, by F. Franza, L.V. Boccaccini, A. Ciampichetti, M. Zucchetti, is in Fusion Engineering and Design 88 (2013), https://doi.org/10.1016/j.fusengdes.2013.05.045
- [Franza 2012] F. Franza, A. Ciampichetti, I. Ricapito, M. Zucchetti. A model for tritium transport in fusion reactor components: the FUS-TPC code. Fusion Engineering and Design 87, 299-302 (2012). https://doi.org/10.1016/j.fusengdes.2012.01.002
- [Narcisi 2024] V. Narcisi, A. Santucci. Analysis of the integral zeolite molecular sieve process for helium CPS application. Fusion Engineering and Design 202, 114321 (2024). Read at https://iris.enea.it/bitstream/20.500.12079/82808/1/Analysis%20of%20the%20integral%20zeolite%20molecular%20sieve%20process%20for%20helium%20CPS%20application.pdf (full text read)
- [Schwenzer 2023] J.C. Schwenzer, A. Santucci, C. Day. Modeling of the HCPB helium coolant purification system for EU-DEMO: process simulations of molecular sieves and NEG sorbents. Fusion Science and Technology 79, 1208-1218 (2023). https://doi.org/10.1080/15361055.2023.2189550 (full text read, open copy at https://publikationen.bibliothek.kit.edu/1000158618)
- [Narcisi 2025] V. Narcisi, D. Diamanti, D. Martelli, A. Santucci. First experimental results of HYDREX operation in hydrogen removal from helium for fusion applications. Fusion Engineering and Design 215, 114936 (2025). https://doi.org/10.1016/j.fusengdes.2025.114936 (full text read, open copy at https://iris.enea.it/retrieve/d1f9327f-d1b1-4f29-9d9f-a0a807ff236f/First%20experimental%20results%20of%20HYDREX%20operation%20in%20hydrogen%20removal%20from%20%20helium%20for%20fusion%20applications.pdf)
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Narcisi 2023] V. Narcisi, A. Quartararo, I. Moscato, A. Santucci. Analysis of coolant purification strategies for tritium control in DEMO water primary coolant. Energies 16, 617 (2023). https://doi.org/10.3390/en16020617 (full text read)
- [Willms 2002] Willms R.S., Gentile C., Rule K., Than C., Williams P., "Mathematical Comparison of Three Tritium System Effluent HTO Cleanup Systems", Fusion Science and Technology 41(3P2), 974-980, 2002. https://doi.org/10.13182/FST02-A22730 ; preprint LA-UR-01-6198 https://www.osti.gov/servlets/purl/788940 (first pages of the preprint read)
