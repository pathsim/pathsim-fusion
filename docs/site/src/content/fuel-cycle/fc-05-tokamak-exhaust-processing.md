---
id: FC-5
title: "Tokamak exhaust processing"
aka: "TEP / fuel clean-up / EPS"
order: 50
status: notes
caption: "The system recovers hydrogen isotopes from the remaining exhaust gas."
summary: "The exhaust processing system receives the pumped torus exhaust that is not recycled directly. Its job is to recover every hydrogen isotope and release an almost tritium-free waste gas."
receives: "Pumped torus exhaust that is not recycled directly: D-T, helium, seeding gases, tritiated impurities"
sends: "Pure hydrogen isotopes to isotope separation or rebalancing (FC-6, FC-7); detritiated waste gas to gas detritiation (FC-16)"
technologies:
  - key: A
    name: "Lumped Pd-Ag permeator stage"
    anchor: model-a-lumped-pd-ag-permeator-stage-rate-based-0-d-or-few-node
    how: "Hydrogen isotopes cross a hot Pd-Ag membrane by Sieverts-law permeation into a pumped permeate; helium and impurities stay in the retentate."
    reported: "Above 95 % hydrogen removal per stage and 99.76 % for two stages in EU-DEMO models; front-end permeators run in tritium at CAPER since 2002."
    blocks: ["PalladiumSilverPermeator"]
  - key: B
    name: "Decontamination-factor chain"
    anchor: model-b-decontamination-factor-chain-with-first-order-stages-own-construction
    how: "Each process step holds tritium for a residence time and passes a share 1/DF on to the next step."
    reported: "An overall decontamination factor of 10^8 measured in the CAPER facility with more than 300 g of tritium."
    blocks: ["ExhaustDecontaminationChain"]
---
## What it is

The exhaust processing system receives the pumped torus exhaust that is not recycled directly. It recovers every hydrogen isotope and releases an almost tritium-free waste gas. ITER requires an overall detritiation factor of at least 10^8 [ITER PDD 2001], and tritium loss to the vent detritiation system must stay below about 10^-5 g/h [Bornschein 2005].

The feed is unburnt D-T with some protium, helium ash, plasma enhancement gases (Ar, Xe, Ne, N2) and tritiated impurities such as water and hydrocarbons [Schwenzer 2024; ITER PDD 2001]. A pure hydrogen-isotope stream (Q2) goes to isotope separation or rebalancing; a detritiated waste gas goes to exhaust detritiation [Day 2022].

All designs start with Pd-Ag permeators, hot membranes that only hydrogen can cross [ITER PDD 2001; Day 2022]. Catalytic reactors then crack water and hydrocarbons, and a second permeator recovers the freed hydrogen [ITER PDD 2001; Schwenzer 2024]. ITER adds a counter-current membrane reactor (PERMCAT) that swaps residual tritium for protium [ITER PDD 2001; Munakata 2005]. This three-step CAPER process was tested at Tritium Laboratory Karlsruhe with more than 300 g of tritium [Bornschein 2005]. EU-DEMO replaces the last step with getter beds and a third permeator, and returns the plasma enhancement gases for re-use [Schwenzer 2024; Day 2022].

## L1 model options

The literature does not offer a ready 0-D model of the whole TEP. Published models are 1-D: a finite-volume permeator model in Aspen Custom Modeler [Hörstensmeyer 2020; Schwenzer 2024] and a 1-D counter-current PERMCAT model [Munakata 2005]. Both models below are lumped reductions and are labelled where they are own construction.

### Model A: Lumped Pd-Ag permeator stage (rate-based, 0-D or few-node)

Idea: each permeator stage is one well-mixed retentate gas volume that loses hydrogen through the membrane by Sieverts-law permeation. This is the finite-volume permeator model of [Hörstensmeyer 2020, Sec. III], also used in [Schwenzer 2024, section 4.3.1], with a single node instead of 100. Use two or three nodes in series if the single node is too pessimistic.

State variables: retentate atomic hold-ups N_H, N_D, N_T and inert hold-up N_inert per stage (mol); optionally permeate-side hold-ups.

Permeation flux of atomic isotope i (i = H, D, T) [Schwenzer 2024, Eq. 4.20]:

$$
j_i = \frac{Pe_i}{s}\left( z_{i,\mathrm{ret}}\sqrt{p_{Q_2,\mathrm{ret}}} - z_{i,\mathrm{perm}}\sqrt{p_{Q_2,\mathrm{perm}}} \right)
$$

::source[Schwenzer 2024, eq. 4.20]{status=verified}

Permeability as the product of Sieverts constant and diffusivity, with Arrhenius temperature dependence [Schwenzer 2024, section 4.3.1 and Table B.9]:

$$
Pe_i = K_{s,i} D_i = a_i \exp\!\left(\frac{b_i}{R T}\right)
$$

::source[Schwenzer 2024, p. 55 and Table B.9]{status=verified}

Lumped retentate balance per isotope: the node balance of [Hörstensmeyer 2020, Eq. 1], dI(n,i)/dt = F(n−1,i) − J(n,i) − F(n,i), for one node. Its inflow F(0,i) is the feed (Eq. 4), its outflow carries the composition of the node (Eq. 3), so F(1,i) = F_bleed z_i,ret, and J = A j_i. The paper counts molecules; the balance is the same for atoms:

$$
\frac{dN_i}{dt} = F_{\mathrm{feed}}\, z_{i,\mathrm{feed}} - F_{\mathrm{bleed}}\, z_{i,\mathrm{ret}} - A\, j_i
$$

::source[Hörstensmeyer 2020, eq. 1 with one node, rearranged]{status=verified}

Retentate pressure from the hold-up by the ideal gas law, as in the gas-volume model of [Schwenzer 2024, section 4.3.7], which states the law in words. The ideal-gas mixture relation p = R T Σ c_i is [Lienhard 2024, Eq. 11.13]; here c_i = N / V_ret, with the atomic hydrogen hold-ups converted to moles of Q2 molecules (one half):

$$
p_{\mathrm{ret}} = \frac{\left(N_{\mathrm{inert}} + \tfrac{1}{2}\sum_i N_i\right) R T}{V_{\mathrm{ret}}}
$$

::source[Lienhard 2024, eq. 11.13]{status=verified}

Tritium dissolved in the foil, linear profile between the two surfaces [Schwenzer 2022]:

$$
N_{T,\mathrm{foil}} = \tfrac{1}{2}\, V_{\mathrm{foil}} \left( c_{\mathrm{lum}} + c_{\mathrm{perm}} \right), \qquad c = K_s \sqrt{p_{T_2}}
$$

::source[Schwenzer 2022, p. 668]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| a_H, b_H | Pd-Ag permeability of H | 5.58e-8 mol m^-1 s^-1 Pa^-0.5, -6304 J/mol | [Schwenzer 2024, Table B.9], data of [Serra 1998] |
| a_D, b_D | Pd-Ag permeability of D | 3.43e-8 mol m^-1 s^-1 Pa^-0.5, -6156 J/mol | [Schwenzer 2024, Table B.9], data of [Serra 1998] |
| Pe_T | Pd-Ag permeability of T | Pe_H / 2.1 (extrapolated from protium by the square root of the mass ratio) | [Schwenzer 2024, Table B.9] |
| K_s | Sieverts constant, D in Pd-25Ag at 450 C | 0.567 mol m^-3 Pa^-0.5 | [Schwenzer 2022] citing [Serra 1998] |
| s | foil thickness | 125 um | [Schwenzer 2022, Table II; Hörstensmeyer 2020, Table I] |
| l, d | tube length, inner diameter | 0.5 m, 10 mm | [Schwenzer 2022, Table II; Day 2022] |
| T | foil temperature | 723.15 K | [Schwenzer 2024, Table A.1] |
| p_ret, p_perm | feed and permeate pressure | 2e5 Pa, 1e3 Pa | [Schwenzer 2022, Table II; Day 2022] |
| n_tubes | tubes in stage 1, stage 2 | 31 and 4 (pre-concept design); 40 and 6 (simulator reference case); 40 and 8 (permeator model) | [Schwenzer 2022; Day 2022]; [Schwenzer 2024, Table A.1]; [Hörstensmeyer 2020, Table III] |
| F_feed | EU-DEMO feed | 89 Pa m^3/s test case; torus throughput 430 Pa m^3/s at 80 % direct recycling | [Schwenzer 2024, section 5.2.4]; [Schwenzer 2022] |
| - | hydrogen separation per stage, overall | > 95 % per stage; well above 99 % overall; 95.06 %, 95.18 % and 99.76 % for 0.048 mol/s of feed (20.5 % inert, 1 % H2, 41.2 % D2, 37.3 % T2) | [Schwenzer 2022]; [Day 2022]; [Hörstensmeyer 2020, Table III] |
| - | permeator tritium inventory | 0.146 g (both stages) | [Schwenzer 2022, Table II] |
| V | inlet manifold, converter, permeate volumes | 5 L, 10 L, 1 m^3 | [Schwenzer 2024, section 5.2.4] |

What it shows that a residence time cannot: recovery depends on feed pressure, inert content and membrane area. Reducing helium in the feed raises the permeated flow and the permeate pressure [Schwenzer 2024, section 5.2.4]. Overloading gives "break-through", where H, D and T separate between permeate and retentate [Schwenzer 2024, section 5.2.4]. The model also gives the foil and gas inventories separately.

Main limitation: a single mixed node under-predicts recovery compared with the plug-flow tube, so the node count needs a quick convergence check. Surface poisoning and coking are ignored; ITER reports CO poisoning as reversible [ITER PDD 2001]. Whether the Table B.9 permeability refers to moles of atoms or of molecules is not confirmed.

#### The same relations in Python

```python title="Permeator stage relations as functions"
import numpy as np

R = 8.314  # gas constant [J/mol/K]


def permeability(a, b, temperature):
    """Pe = a exp(b / RT) [mol/m/s/Pa^0.5]."""
    return a * np.exp(b / (R * temperature))


def flux(pe, thickness, z_ret, p_q2_ret, z_perm, p_q2_perm):
    """Sieverts-law flux of one isotope through the membrane [mol/m2/s]."""
    return pe / thickness * (z_ret * np.sqrt(p_q2_ret) - z_perm * np.sqrt(p_q2_perm))


def retentate_rate(f_feed, z_feed, f_bleed, z_ret, area, j):
    """dN_i/dt of the lumped retentate [mol/s]."""
    return f_feed * z_feed - f_bleed * z_ret - area * j


def retentate_pressure(n_inert, n_isotopes, volume, temperature):
    """Ideal-gas pressure, hydrogen counted as molecules [Pa]."""
    return (n_inert + 0.5 * np.sum(n_isotopes)) * R * temperature / volume


def foil_tritium(v_foil, k_s, p_t2_lumen, p_t2_perm):
    """Tritium dissolved in the foil, linear profile [mol]."""
    return 0.5 * v_foil * k_s * (np.sqrt(p_t2_lumen) + np.sqrt(p_t2_perm))


# Pd-Ag at 723.15 K, Schwenzer 2024 Table B.9
T = 723.15
pe_h = permeability(5.58e-8, -6304, T)
pe_d = permeability(3.43e-8, -6156, T)
print(f"{pe_h:.2e} {pe_d:.2e} {pe_h / 2.1:.2e}")  # H, D, T

# pure D2 at 2e5 Pa against 1e3 Pa through 125 um of foil
j_d = flux(pe_d, 125e-6, 1.0, 2e5, 1.0, 1e3)
print(f"{j_d:.3f} mol/m2/s")
```

At 723.15 K the Table B.9 data give permeabilities of 1.96e-8 (H), 1.23e-8 (D) and 9.3e-9 (T) mol m⁻¹ s⁻¹ Pa⁻⁰·⁵. Pure D2 at 2e5 Pa against 1e3 Pa then crosses 125 µm of foil at about 0.041 mol m⁻² s⁻¹.

#### As a PathSim block

`PalladiumSilverPermeator` follows the 1-D model of [Hörstensmeyer 2020] rather than the single node above. It splits the tubes into $N$ well-mixed nodes along their length; the states of each node are its overpressure above the feed pressure and the partial pressures of H, D, T and impurities, all over the feed pressure, and the He hold-up follows from the node pressure. It differs from the equations above in four ways:

- the flux of each isotope is its share of the hydrogen partial pressure times $\sqrt{p_{Q_2,\mathrm{ret}}} - \sqrt{p_{\mathrm{perm}}}$, as in [Hörstensmeyer 2020, Eqs. 7, 12 and 13], so the permeate side is treated as having the composition of the node, and there is no back-permeation;
- gas leaves each node through an outflow conductance in proportion to its overpressure above the feed pressure (own construction in the block), in place of the bleed flow $F_{\mathrm{bleed}}$; [Hörstensmeyer 2020, Eq. 2] instead holds each node at the feed pressure, so that the outflow is the inflow minus the permeation;
- the permeabilities are parameters per mole of molecules; the run below uses Table II of [Hörstensmeyer 2020], not Table B.9 of [Schwenzer 2024];
- the tritium dissolved in the foil is not modelled; the inventory output is the lumen gas only.

The run is the first stage of [Hörstensmeyer 2020]: 40 tubes and a feed of 0.048 mol/s. With Table II as printed the block removes 53 % of the hydrogen, where Table III of the paper gives 95.06 %. A plug-flow march of the same equations also gives about 53 %, so the gap comes from the parameters as printed, not from the node count.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim.solvers import ESDIRK43
from pathsim_fusion import PalladiumSilverPermeator

# first stage of Hoerstensmeyer 2020: 40 tubes, Table II permeabilities at 723.15 K
lumen_he = 2e5 * 40 * np.pi * 0.01**2 / 4 * 0.5 / (R * T)  # lumen full of He [mol]
psp = PalladiumSilverPermeator(
    length=0.5,
    diameter=0.01,
    thickness=125e-6,
    n_tubes=40,
    temperature=T,
    feed_pressure=2e5,
    permeate_pressure=1e3,
    permeability_h=7.73e-8 * np.exp(-6600 / (R * T)),
    permeability_d=3.37e-8 * np.exp(-3980 / (R * T)),
    permeability_t=6.6e-9,
    outflow_conductance=1e-2,
    n_cells=20,
    initial_value=[0.0, 0.0, 0.0, lumen_he, 0.0],
)
# 0.048 mol/s of molecules: 1 % H2, 41.2 % D2, 37.3 % T2, 20.5 % He
molecules = 0.048 * np.array([0.01, 0.412, 0.373, 0.205])
feed = [*(2 * molecules[:3]), molecules[3], 0.0]  # atoms of H, D, T; He; Z [mol/s]
sources = [Constant(value) for value in feed]
scope = Scope(labels=["efficiency"])

sim = Simulation(
    blocks=[*sources, psp, scope],
    connections=[
        *[Connection(src, psp[i]) for i, src in enumerate(sources)],
        Connection(psp["efficiency"], scope[0]),
    ],
    Solver=ESDIRK43,
    dt=0.01,
    log=False,
)
sim.run(10)

time, (efficiency,) = scope.read()
print(f"{efficiency[-1]:.3f}")
```

::block{name=PalladiumSilverPermeator}

#### Built or operated

- CAPRICE and CAPER at the Tritium Laboratory Karlsruhe: Pd/Ag front-end and impurity-loop permeators in tritium operation since 1995 (CAPRICE) and in integral operation since 2002 (CAPER), with a typical tritium inventory of about 3 g. The break-through behaviour of the front-end permeator was measured there [Bornschein 2005].
- Single Pd-Ag permeator: the model of [Hörstensmeyer 2020, Sec. IV] was compared with an experiment with a 113 µm membrane and a 3.52e-4 mol/s feed of helium and protium (15:1), over a range of temperatures and feed pressures, with good agreement.
- Pd-25Ag membranes: permeation, diffusion and solubility of H and D measured in the laboratory [Serra 1998].
- ITER: front-end permeators are the first step of the tokamak exhaust processing design [ITER PDD 2001]; not yet operated.

#### Further reading

- [Hörstensmeyer 2020]: the 1-D EU-DEMO permeator model, its experimental check and the two-stage layout.
- [Serra 1998]: Pd-25Ag permeation, diffusion, solubility and surface reaction data for H and D.
- [Bornschein 2005]: CAPER results, including the break-through of the front-end permeator.
- [Schwenzer 2022]: permeator tritium inventories in the EU-DEMO fuel cycle.
- [Day 2022]: the EU-DEMO exhaust processing layout and its permeator design.

### Model B: Decontamination-factor chain with first-order stages (own construction)

Idea: represent the three (ITER) or four (EU-DEMO) process steps as tanks in series. Each tank has a time constant and sends a fraction 1/DF of its tritium onward to the next step and the rest to the product line. It is the L0 model with physically anchored parameters and an explicit loss path. No paper writes TEP this way; the structure is own construction and the numbers are published.

State variables: tritium inventory I_k of each step k.

Stage balance: the residence-time balance of [Meschini 2023, Eq. A.1] for step k, with a single inflow from step k-1 and no non-radioactive loss (ε_k = 0):

$$
\frac{dI_k}{dt} = \dot m_{k-1\rightarrow k} - \frac{I_k}{\tau_k} - \lambda I_k
$$

::source[Meschini 2023, eq. A.1]{status=verified}

Split of the stage outflow between product and the next clean-up step: the two-way split that [Meschini 2023, Table A.12] prints for the TES outflow, fractions η and 1 - η of I/τ, here with η = 1/DF_k sent onward:

$$
\dot m_{k\rightarrow k+1} = \frac{1}{DF_k}\,\frac{I_k}{\tau_k}, \qquad \dot m_{k\rightarrow \mathrm{product}} = \left(1 - \frac{1}{DF_k}\right)\frac{I_k}{\tau_k}
$$

::source[Meschini 2023, Table A.12]{status=verified}

Overall decontamination factor of steps in series (definition, own statement):

$$
DF_{\mathrm{tot}} = \prod_k DF_k
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| DF_tot | overall detritiation factor, ITER | >= 1e8, demonstrated in CAPER | [ITER PDD 2001]; [Bornschein 2005] |
| - | concentration range covered | about 130 g/m^3 down to about 1e-4 g/m^3 | [Bornschein 2005] |
| DF_2 | impurity-processing step | designed for above 1000, which needs regular permeator regeneration because of coking; measured 7 with a coked permeator and 150 after regeneration, at 100 ml/min feed | [Bornschein 2007, Sec. 1 and 4] |
| DF_2, CAPER 2005 | methane decontamination factor of the impurity-processing step in continuous mode, strongly dependent on the feed flow (0 to 100 ml/min) | between about 30 and 700 (read from the figure) | [Bornschein 2005, Fig. 6] |
| tau_2 | impurity-processing time constant, from a single-exponential fit of the loop activity | 1.6 +/- 0.15 min after regeneration; 20 to 25 min with a coked permeator; about 7 min with a partly cold permeator | [Bornschein 2007, Sec. 4]; [Bornschein 2005, Sec. III.B] |
| tau_cracker | converter residence time assumed for EU-DEMO | 17.5 min, giving 6 g of tritium at 0.34 g/min | [Schwenzer 2022] |
| eta | getter and PEG-removal recovery efficiency, EU-DEMO | 90 % each (assumed) | [Schwenzer 2024, Table A.1] |
| - | waste-gas tritium, ITER | < 1 mCi/d | [ITER PDD 2001] |
| I_EPS | EU-DEMO exhaust processing inventory | 6.1 g | [Schwenzer 2022, Table VIII] |

What it shows that a residence time cannot: the tritium that leaves the inner loop toward detritiation, and how it responds if one step degrades. It also separates the fast permeator path from the slower impurity loop.

Main limitation: the DF values are fixed inputs. In reality they depend on flow, composition and membrane condition, and the PERMCAT factor depends on the protium swamping ratio. No closed-form relation for that dependence was found.

#### The same relations in Python

```python title="Decontamination chain as functions"
def chain_rates(inventories, inflow, taus, dfs, decay=0.0):
    """dI_k/dt of the steps in series [mol/s]."""
    inventories, taus, dfs = map(np.asarray, (inventories, taus, dfs))
    leaving = inventories / taus
    arriving = np.concatenate(([inflow], leaving[:-1] / dfs[:-1]))
    return arriving - leaving - decay * inventories


def split(inventory, tau, df):
    """Outflow of one step: (to the next step, to product) [mol/s]."""
    leaving = inventory / tau
    return leaving / df, (1 - 1 / df) * leaving


def overall_df(dfs):
    return np.prod(dfs)


# EU-DEMO converter: 17.5 min residence time at 0.34 g/min of tritium
inventory = 0.34 * 17.5  # steady state of one step without decay, I = m tau [g]
print(f"{inventory:.1f} g")  # 6.0 g
```

One step at steady state holds the inflow times its residence time: the EU-DEMO converter, at 0.34 g/min and 17.5 min, holds 6.0 g, as in [Schwenzer 2022].

#### As a PathSim block

`ExhaustDecontaminationChain` is the chain above: one inventory per step, the share $1/DF_k$ of each outflow passed on, the rest summed into the product, and the share leaving the last step reported as waste. The equations are the same. The run takes the impurity-processing step alone, with $\tau$ = 1.6 min and DF = 1000; at steady state the waste is the inflow divided by DF.

```python title="Run the block"
from pathsim_fusion import ExhaustDecontaminationChain

# impurity processing alone: tau = 1.6 min, DF = 1000
chain = ExhaustDecontaminationChain(
    residence_times=[96.0],
    decontamination_factors=[1000.0],
    decay_constant=0.0,
    initial_value=[0.0],
)
inflow = Constant(1e-3)  # tritium in the exhaust [mol/s]
scope = Scope(labels=["outflow", "waste"])

sim = Simulation(
    blocks=[inflow, chain, scope],
    connections=[
        Connection(inflow, chain),
        Connection(chain["outflow"], scope[0]),
        Connection(chain["waste"], scope[1]),
    ],
    dt=1.0,
    log=False,
)
sim.run(1500)

time, (outflow, waste) = scope.read()
print(f"{waste[-1] / 1e-3:.1e}")  # 1.0e-03, the inflow over DF
```

::block{name=ExhaustDecontaminationChain}

#### Built or operated

- CAPER at the Tritium Laboratory Karlsruhe ran the three-step ITER process with more than 300 g of tritium and showed decontamination factors beyond the design values for each step and the required 10^8 overall [Bornschein 2005].
- PERMCAT: laboratory-scale reactors reached decontamination factors up to 10^5 at 1 % tritium inlet; an experimental run was simulated with a 1-D counter-current PERMCAT model [Munakata 2005].
- Impurity processing in CAPER: detritiation factors above 1000, sustained only with repeated permeator regeneration; a performance-monitoring method was tested there [Bornschein 2007].
- JET Active Gas Handling System, during and after DTE1: batch impurity processing by catalytic oxidation and uranium beds, without permeators. Methane decontamination reached about 300, and iron beds gave less than 200 [Perevezentsev 1999].

#### Further reading

- [Bornschein 2007]: time constants and decontamination factors of the impurity-processing step, before and after regeneration.
- [Munakata 2005]: counter-current PERMCAT model with isotope exchange and permeation.
- [Perevezentsev 1999]: amounts and compositions of tritiated impurities processed at JET during and after DTE1.
- [ITER PDD 2001]: the ITER tritium plant design and the 10^8 requirement.

### Which to start with

Start with Model A for the front-end permeator, because it is the only step with a published rate law and parameter set, and wrap the downstream steps as Model B stages.

## Unverified leads

- B. Bornschein, M. Glugla, K. Günther, R. Lässer, T. L. Le, K. H. Simon, S. Welte, "Tritium tests with a technical PERMCAT for final clean-up of ITER exhaust gases", Fusion Engineering and Design (2003), pp. 51-56. An index record and search snippet state laboratory PERMCAT decontamination factors up to 10^5. The volume number and DOI are not confirmed, and the publisher page was not seen.
- A 2-D PERMCAT model with axial dispersion by Munakata and Demange was listed as a SOFT 2010 abstract (P3-157). Not opened; no journal version found.
- Papers by Demange, Glugla and Welte on PERMCAT parametric studies and on the swamping-ratio dependence of the decontamination factor are recalled but not confirmed, so no relation is given.
- Isotope effects in Pd-Ag permeation are often approximated by an inverse square-root mass scaling (recalled, not confirmed). The only confirmed statement here is the tritium factor in [Schwenzer 2024, Table B.9], attributed there to Fujita et al., J. Nucl. Sci. Technol. 17, 436 (1980), not opened.
- H. Yoshida et al., "ITER R&D: Auxiliary Systems", Fusion Engineering and Design 55, 313-323 (2001), is cited by [ITER PDD 2001] for the 10^8 factor. Not opened.
- Tritium decay constant lambda: no source opened for this page printed the half-life. Take it from `pathsim_fusion.constants.TRITIUM_DECAY_CONSTANT`.

## References

- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", 6th ed., v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675 (2022). https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179, 113139 (2022). https://doi.org/10.1016/j.fusengdes.2022.113139 (full text read)
- [Hörstensmeyer 2020] Y. N. Hörstensmeyer, S. Tosti, A. Santucci, G. Bruni, "Permeator Simulations for the EU-DEMO Fuel Cycle", Fusion Science and Technology 76(3), 232-237 (2020). https://doi.org/10.1080/15361055.2019.1705690 (full text read)
- [Serra 1998] E. Serra, M. Kemali, A. Perujo, D. K. Ross, "Hydrogen and deuterium in Pd-25 pct Ag alloy: permeation, diffusion, solubilization, and surface reaction", Metallurgical and Materials Transactions A 29, 1023 (1998). https://doi.org/10.1007/s11661-998-1011-3 (full text read)
- [Bornschein 2005] B. Bornschein et al., "Successful Experimental Verification of the Tokamak Exhaust Processing Concept of ITER with the CAPER Facility", Fusion Science and Technology 48(1), 11-16 (2005). https://doi.org/10.13182/FST05-A870 (full text read)
- [Munakata 2005] K. Munakata, B. Bornschein, D. Corneli, M. Glugla, "Numerical Simulation of Membrane Reactor for Detritiation of Plasma Exhaust Gas", Fusion Science and Technology 48(1), 17-22 (2005). https://doi.org/10.13182/FST05-A871 (full text read)
- [Bornschein 2007] B. Bornschein, D. Corneli, M. Glugla, K. Günther, T. L. Le, K. H. Simon, "Experimental validation of a method for performance monitoring of the impurity processing stage in the TEP system of ITER", Fusion Engineering and Design 82(15-24), 2133 (2007). https://doi.org/10.1016/j.fusengdes.2006.12.010 (full text read)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Glugla 2007] M. Glugla, A. Antipenkov, S. Beloglazov, C. Caldwell-Nichols et al., "The ITER tritium systems", Fusion Engineering and Design 82(5-14), 472-487 (2007). Record seen at https://scholarhub.vn/publication/The-ITER-tritium-systems/01c25ff9-c164-42d2-9834-ae165de63e6e (background only; no number taken from it; DOI not seen)
- [Perevezentsev 1999] A. Perevezentsev, A. Bell, J. L. Hemmerich, N. Bainbridge, D. Brennan, A. Grieveson, R. Lasser, J. Lupo, S. Knipe, R. Stagg, J. Yorkshades, "Operational Experience with the JET Impurity Processing System During and After DTE1", preprint JET-P(99)02, JET Joint Undertaking (1999). https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP99002.pdf (full text read)
