---
id: FC-6
title: "Isotope separation system"
aka: "ISS"
order: 60
status: notes
summary: "The isotope separation system splits a mixed hydrogen stream into fractions of different isotopic composition. It rejects protium with almost no tritium and delivers tritium-rich and deuterium-rich products for fuelling."
receives: "Hydrogen isotopes from exhaust processing, water detritiation and tritium extraction"
sends: "Tritium-rich and deuterium-rich products to storage (FC-8); stripped protium to water detritiation or the stack"
technologies:
  - key: A
    name: "Fenske-split column"
    anchor: model-a-fenske-split-column-with-physically-sized-hold-up-own-construction
    how: "Cryogenic distillation lumped into one hold-up whose top and bottom compositions are tied by the Fenske relation."
    reported: "JET columns gave protium above 99.9996 % and deuterium above 99.998 % purity in inactive tests (measurement); the shortcut itself is not compared with data."
    blocks: ["CryogenicDistillationShortcut"]
  - key: B
    name: "Equilibrium-stage column"
    anchor: model-b-equilibrium-stage-dynamic-column-few-node-if-stages-are-lumped
    how: "Cryogenic distillation resolved stage by stage, each stage a liquid hold-up in equilibrium with its vapour."
    reported: "JET sent 0.948 MPa m3 of hydrogen to the stack at well under 1 ppm tritium in 1997-98 (measurement); stage models give 592 g of tritium in the EU-DEMO ISS (model)."
    blocks: ["CryogenicDistillationColumn"]
  - key: C
    name: "Cyclic absorption separator (TCAP)"
    anchor: model-c-cyclic-absorption-separator-tcap-or-tsa-alternative
    how: "Palladium-packed columns are heated and cooled in cycles, and the isotopes separate chromatographically along the column."
    reported: "In production at Savannah River since 1994; replacing the cryogenic still cut tritium emission by an order of magnitude (measurement)."
    blocks: []
---
## What it is

The isotope separation system splits a mixed hydrogen stream by isotopic composition. It rejects protium with almost no tritium and delivers tritium-rich and deuterium-rich products for fuelling; in ITER it makes up to five products, including 50/50 and 10/90 D-T streams [ITER PDD 2001].

Feeds come from exhaust processing, water detritiation, neutral beams and tritium extraction [ITER PDD 2001; Schwenzer 2024]; in EU-DEMO they are mainly protium-rich streams carrying tritium as HT [Schwenzer 2024]. Products go to storage or gas distribution, and the stripped protium to water detritiation or the stack [Schwenzer 2024; Bartlit 1978].

The reference technology is cryogenic distillation near 20 K, which uses the vapour-pressure differences of the six isotopologues [Schwenzer 2024; Xiao 2022]. Distillation cannot split HT or DT, so room-temperature catalytic equilibrators between columns reshuffle the atoms [Bartlit 1978; ITER PDD 2001]. The liquid held in the columns makes the ISS a dominant tritium inventory [Schwenzer 2022; Bartlit 1978]. The main alternative is the thermal cycling absorption process (TCAP), a palladium-column process used at Savannah River since 1994 [Xiao 2022].

## L1 model options

Published column models are stage-by-stage codes: CRYDIS [Kinoshita 1984], a dynamic code using the Ballard-Brosilow integrator [Kinoshita 1986], FLOSHEET and its dynamic successor DYNSIM [Busigin 1988; Busigin 1995], and the Aspen Custom Modeler model of [Schwenzer 2024]. No published 0-D shortcut model for a hydrogen-isotope column was found. [Schwenzer 2024] notes that Fenske-Underwood and McCabe-Thiele apply to binary systems only. Model A is therefore own construction from standard relations.

### Model A: Fenske-split column with physically sized hold-up (own construction)

Idea: treat each column as one hold-up whose two product compositions are tied together by a fixed separation power alpha^N between a light and a heavy pseudo-component. Size the hold-up from packing data, so inventory follows from geometry and throughput.

State variables: per column, the hold-up-averaged light-key mole fraction x_bar (or equivalently the tritium inventory); hold-up N_hold is a sized constant.

Fenske relation between distillate and bottoms at total reflux, x being the mole fraction of the more volatile component [Fenske 1932, as printed in Halvorsen 2001, Eqs. 2.27-2.28]. Halvorsen writes the separation factor between top and bottom as S = (x_L/x_H)_T / (x_L/x_H)_B = alpha^N, with N_min = ln S / ln alpha; here S is written out for a binary mixture, x_H = 1 - x:

$$
N_{\min} = \frac{\ln\!\left[\left(\dfrac{x_D}{1-x_D}\right)\left(\dfrac{1-x_B}{x_B}\right)\right]}{\ln \alpha_{\mathrm{avg}}}
$$

::source[Halvorsen 2001, eqs. 2.27-2.28]{status=verified}

Relative volatility from pure-component vapour pressures, for an ideal mixture obeying Raoult's law [Halvorsen 2001, Eq. 2.8]; this is the ideal limit of the vapour-liquid model in [Schwenzer 2024, section 4.2.2]:

$$
\alpha_{ij} = \frac{p_i^{*}(T)}{p_j^{*}(T)}
$$

::source[Halvorsen 2001, eq. 2.8]{status=verified}

Vapour pressure correlation for all six isotopologues [Schwenzer 2024, Eq. 4.7, after Souers 1979], written here in logarithmic form:

$$
\ln\!\left(\frac{p_i^{*}}{\mathrm{Pa}}\right) = C_{1,i} - \frac{C_{2,i}}{T} + C_{3,i}\,\ln\!\left(\frac{T}{\mathrm{K}}\right)
$$

::source[Schwenzer 2024, eq. 4.7]{status=verified}

Column mass balance, as in [Schwenzer 2024, Eqs. 4.28-4.29] with distillate-to-feed ratio DTF:

$$
F_{\mathrm{feed}} = F_{\mathrm{top}} + F_{\mathrm{bot}}, \qquad DTF = \frac{F_{\mathrm{top}}}{F_{\mathrm{feed}}}
$$

::source[Schwenzer 2024, eqs. 4.28-4.29]{status=verified}

Lumped dynamic species balance (own construction; close it by taking x_bar as a weighted mean of x_D and x_B and solving the Fenske relation each step):

$$
N_{\mathrm{hold}}\,\frac{d\bar{x}}{dt} = F_{\mathrm{feed}}\,z_{\mathrm{feed}} - F_{\mathrm{top}}\,x_D - F_{\mathrm{bot}}\,x_B
$$

::source[own construction]{status=own}

Liquid hold-up per theoretical stage from packing data, the three in-text relations of [Schwenzer 2022] (I_liq = V_liq rho_liq,av, V_liq = V_n h_l, V_n = HETP A) combined:

$$
I_{\mathrm{liq}} = HETP \cdot A \cdot h_l \cdot \rho_{\mathrm{liq,av}}
$$

::source[Schwenzer 2022, p. 670]{status=verified}

Total tritium inventory of a column with n stages, reboiler and condenser [Schwenzer 2022, Eq. 1]:

$$
m_{T_2,\mathrm{tot}} = \left[\sum_{n}\left(I_{\mathrm{liq},n}\,x_{n,T_2} + I_{\mathrm{gas},n}\,y_{n,T_2}\right) + I_{\mathrm{liq,reb}}\,x_{\mathrm{bot},T_2} + I_{\mathrm{gas,cond}}\,y_{\mathrm{cond},T_2}\right] MW_{T_2}
$$

::source[Schwenzer 2022, eq. 1]{status=verified}

Equilibrator between columns, one relation per isotope pair plus atom balances [Schwenzer 2024, Eq. 4.9]:

$$
K_{QP} = \frac{[PQ]^2}{[PP]\,[QQ]} = A_{QP}\,\exp\!\left(-\frac{B_{QP}}{T}\right)
$$

::source[Schwenzer 2024, eq. 4.9]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| C1, C2 (K), C3 | vapour pressure constants | H2: 9.64596, 83.5177, 1.98042; HD: 11.5827, 109.419, 1.57756; HT: 12.7295, 123.995, 1.3444; D2: 12.6317, 130.249, 1.38962; DT: 14.2203, 147.349, 1.0495; T2: 15.8148, 164.486, 0.707997 | [Schwenzer 2024, Table B.2] after [Souers 1979] |
| T_b | normal boiling points | H2 20.4, HD 22.1, HT 23.6, D2 23.7, DT 24.3, T2 25.0 K | [Xiao 2022] |
| alpha | ideal relative volatility at 24 K | D2/DT 1.23, DT/T2 1.23, D2/T2 1.51, H2/HD 1.53, H2/HT 1.87, HT/D2 1.24 | own evaluation of the correlation above; not a published table |
| - | measured correction | D2/DT and D2/T2 volatilities about 5 % below the ideal ratio | [Bartlit 1978] citing [Sherman 1976] |
| - | non-ideality | ideal method over-predicts mixture vapour pressure by about 10 % at 20 K; full model within 5 % | [Schwenzer 2024, section 4.2.2] citing [Sherwood 1984] |
| HETP | height of a theoretical plate | 5 cm (TSTA 50 +/- 5 mm; ITER 5.5 cm; JET 6 cm) | [Bartlit 1978; Schwenzer 2022, Table VI] |
| h_l | liquid hold-up fraction of packing volume | 15 % (ITER 10 %, JET 14.5 %, TSTA 10-15 %) | [Schwenzer 2022, Table VI] |
| v_gas | superficial vapour velocity that sets the cross-section A | 0.1 m/s (TSTA design 89 mm/s) | [Schwenzer 2022, Table VI; Bartlit 1978] |
| - | reboiler liquid level | 10 cm (stable operation shown down to 7 cm) | [Schwenzer 2022] |
| n | equilibrium stages, columns 1-3, EU-DEMO | 42, 50, 35 | [Schwenzer 2024, Table A.1] |
| RR, DTF | reflux ratio; distillate-to-feed ratio | 4, 4, 10; 0.9895, 0.94, 0.92 | [Schwenzer 2024, Table A.1] |
| p | column pressure | 1.0e5, 0.95e5, 0.90e5 Pa (TSTA 101.35 kPa) | [Schwenzer 2024, Table A.1; Bartlit 1978] |
| N_stage, N_reb | stage and reboiler liquid hold-up, simulator case | 9.4, 2.7, 0.33 mol; 112, 32.6, 3.90 mol | [Schwenzer 2024, Table A.1] |
| N_stage, N_reb | same, inventory study (HCPB) | 22, 2.8, 2.4 mol; 294, 40.0, 33.2 mol | [Schwenzer 2022, Table VII] |
| A | column cross-sections (HCPB) | 0.082, 0.01, 0.0078 m^2 | [Schwenzer 2022, Table VII] |
| A_QP, B_QP | equilibrator constants | HD 4.075, 19.456 K; HT 4.207, 75.316 K; DT 4.518, 166.588 K; see caveat below | [Schwenzer 2024, Table B.3] |
| T_eq | equilibrator temperature | 300 K | [Schwenzer 2024, Table A.1] |
| q_decay | decay heat load on the column | 1.95 W per mol T2 | [Schwenzer 2024] citing [Pillinger 1961] |
| m_T | ISS tritium inventory | EU-DEMO 592 g (HCPB) or 613 g (WCLL); TSTA about 100 g of 170 g plant total | [Schwenzer 2022; Bartlit 1978] |
| F | feed scale | TSTA 360 mol/day; EU-DEMO 0.60 + 0.22 + 7.1e-4 mol/s | [Bartlit 1978; Schwenzer 2024, section 5.2.8] |
| - | time to steady state | product usable after about 20 h, full isotopologue steady state after more than 160 h; ITER cascade 1000 s or more | [Schwenzer 2024, section 5.2.8]; [ITER PDD 2001] |

Caveat on the equilibrator constants: the values are those printed in Table B.3 (re-read in the PDF). With them, K_DT(300 K) is 2.6 and K_HD(300 K) is 3.8. That ordering looks reversed against the mass-difference trend the thesis itself describes. Check the source of Table B.3 before use.

What it shows that a residence time cannot: product purity and tritium loss to the protium stream as functions of stage count, cut and feed composition. Inventory scales with throughput through the column cross-section and with stage count through column height. It also reproduces the observation that small composition-profile shifts change the inventory strongly [Schwenzer 2022].

Main limitation: Fenske holds at total reflux, so alpha^N is an upper bound on separation at finite reflux; use an effective stage number fitted to a stage model. Six species are squeezed into two pseudo-components, so the HT problem and the equilibrators are only approximated. The closure for x_bar is a modelling choice.

#### The same relations in Python

```python title="Fenske split and stage hold-up as functions"
import numpy as np

# Souers constants C1, C2 [K], C3 [Schwenzer 2024, Table B.2]
SOUERS = {
    "H2": (9.64596, 83.5177, 1.98042),
    "D2": (12.6317, 130.249, 1.38962),
    "T2": (15.8148, 164.486, 0.707997),
}


def vapour_pressure(species, T):
    """Pure-component vapour pressure p*(T) [Pa]."""
    c1, c2, c3 = SOUERS[species]
    return np.exp(c1 - c2 / T + c3 * np.log(T))


def relative_volatility(light, heavy, T):
    """Ideal relative volatility p*_light / p*_heavy [-]."""
    return vapour_pressure(light, T) / vapour_pressure(heavy, T)


def fenske_stages(x_d, x_b, alpha):
    """Minimum number of stages at total reflux [-]."""
    return np.log(x_d / (1 - x_d) * (1 - x_b) / x_b) / np.log(alpha)


def stage_holdup(hetp, area, h_l, rho_liq):
    """Liquid hold-up of one theoretical stage [mol]."""
    return hetp * area * h_l * rho_liq


alpha = relative_volatility("D2", "T2", 24.0)
print(f"alpha D2/T2 at 24 K: {alpha:.2f}")
print(
    f"N_min, 99 % D2 at the top, 1 % at the bottom: {fenske_stages(0.99, 0.01, alpha):.0f}"
)
```

A D2/T2 split to 99 % at both ends needs at least 22 stages at total reflux.

#### As a PathSim block

`CryogenicDistillationShortcut` follows this model on an atom basis: H, D and T, with the lightest `n_light` species as the light key. It differs from the page in two ways. Its states are the hold-ups $N_i$ of each species, which empty with a residence time, $dN_i/dt = u_i - N_i/\tau$, so the total hold-up is not fixed but settles at $F_{\mathrm{feed}}\,\tau$. The closure is fixed as $\bar{x} = w\,x_D + (1-w)\,x_B$ with $w$ the distillate fraction, which makes the split drop out of the balance. At steady state the products are the Fenske split of the feed. The run below uses the H2/D2 volatility for H against D and T, and illustrative flows.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import CryogenicDistillationShortcut


def run_column(column, feed, t_end, **options):
    """Constant feed into a column; tritium share at the top and inventory at the end."""
    sources = [Constant(f) for f in feed]
    scope = Scope(labels=["T top", "inventory"])
    sim = Simulation(
        blocks=[*sources, column, scope],
        connections=[Connection(src, column[i]) for i, src in enumerate(sources)]
        + [
            Connection(column["n_T_top"], scope[0]),
            Connection(column["inventory"], scope[1]),
        ],
        log=False,
        **options,
    )
    sim.run(t_end)
    _, (t_top, inventory) = scope.read()
    return t_top[-1] / feed[2], inventory[-1]


feed = [0.5, 0.05, 0.05]  # H, D, T atoms [mol/s], protium-rich
column = CryogenicDistillationShortcut(
    residence_time=600,
    distillate_fraction=0.8,
    relative_volatility=relative_volatility("H2", "D2", 24.0),
    n_stages=20,
    n_light=1,
    initial_value=[0.0, 0.0, 0.0],
)
t_top, inventory = run_column(column, feed, 6000, dt=10)
print(f"{t_top:.1e}, {inventory:.0f} mol")  # 1.2e-06, 30 mol
```

About one part in a million of the tritium fed leaves with the protium at the top. The column holds 30 mol of tritium, the tritium feed times the residence time.

::block{name=CryogenicDistillationShortcut}

#### Built or operated

- Savannah River ran a cryogenic still in two columns from 1967 to 2004, one a 20 ft column near liquid-hydrogen temperature at 900 torr. It stripped protium for the stack and split D-T into products, and needed operators around the clock [Xiao 2022].
- The JET active gas handling system has three columns of 80, 80 and 100 stages. In inactive tests it gave protium above 99.9996 % and deuterium above 99.998 % purity. From June 1997 to February 1998 it processed 1.364 MPa m³ of gas with no unscheduled stoppages and raised tritium to up to 35 % [Bainbridge 1999].
- The four-column system of the Tritium Systems Test Assembly at Los Alamos was designed for 360 mol/day [Bartlit 1978]. Its liquid hold-up, reboiler levels, pressure drop and product purity were measured with H/D mixtures [Sherman 1984, abstract only].

#### Further reading

- [Bainbridge 1999]: column data and operating experience of the JET system during and after DTE1.
- [Bartlit 1978]: TSTA column design, HETP and measured D-T relative volatilities.
- [Xiao 2022]: Savannah River experience with the cryogenic still, thermal diffusion and TCAP.
- [Schwenzer 2022]: ISS inventories for EU-DEMO and their sensitivity to the composition profile.

### Model B: Equilibrium-stage dynamic column (few-node if stages are lumped)

Idea: the standard literature model. Each theoretical stage has a constant liquid hold-up, negligible vapour hold-up, and vapour in equilibrium with the liquid [Schwenzer 2024, section 4.3.6]. Same structure as [Kinoshita 1986] and [Busigin 1995]. To keep it cheap, group stages into a few compartments (a suggestion, not from the literature).

State variables: liquid mole fractions x_{i,n} of six isotopologues on each stage or compartment n.

Stage species balance. [Schwenzer 2024] describes it in words only. This is [Kinoshita 1986, Eqs. 1-4] written out row by row for constant molal hold-up, with y = K x and no side streams:

$$
N_{l,n}\,\frac{dx_{i,n}}{dt} = L_{n-1}\,x_{i,n-1} - L_n\,x_{i,n} + V_{n+1}\,y_{i,n+1} - V_n\,y_{i,n} + F_n\,z_{i,n}
$$

::source[Kinoshita 1986, eqs. 1-4]{status=verified}

Vapour-liquid equilibrium with fugacity and activity coefficients [Schwenzer 2024, Eq. 4.11, after Sherwood 1984]; set both coefficients to one for the ideal version:

$$
\phi_i\, p\, y_i = \gamma_i\, x_i\, f_i^{0}
$$

::source[Schwenzer 2024, eq. 4.11]{status=verified}

Reflux ratio as defined in the simulator, liquid returned at the top over feed [Schwenzer 2024, Eq. 4.30]:

$$
RR = \frac{F_{l,0}}{F_{\mathrm{feed}}}
$$

::source[Schwenzer 2024, eq. 4.30]{status=verified}

Parameters: as in the Model A table; virial and interaction parameters for the non-ideal version are in [Schwenzer 2024, Tables B.5 and B.6].

What it shows that a residence time cannot: full isotopologue profiles, start-up transients, response to pulsed feeds, and the profile-dependent inventory of [Schwenzer 2022, Eq. 1].

Main limitation: 35 to 50 stages times six species per column gives a stiff system [Kinoshita 1986]. Equal-molal-overflow can be badly wrong for H-T systems: one study reports a reboiler load error above 250 % [Kinoshita 1982, from abstract]. Compartment lumping needs validation against the full stage model.

#### The same relations in Python

```python title="Equilibrium stage as functions"
def equilibrium_vapour(x, alpha):
    """Vapour fractions over the liquid x, ideal and constant volatilities [-]."""
    return alpha * x / np.sum(alpha * x)


def stage_rhs(
    x, x_above, y, y_below, holdup, l_in, l_out, v_in, v_out, feed=0.0, z=0.0
):
    """dx_i,n/dt of one stage with constant molal hold-up [1/s]."""
    return (l_in * x_above - l_out * x + v_in * y_below - v_out * y + feed * z) / holdup


def reflux_over_distillate(rr, dtf):
    """L/D from the simulator's RR = F_l,0 / F_feed and DTF = F_top / F_feed [-]."""
    return rr / dtf


x = np.array([0.5, 0.5])  # D2, T2
y = equilibrium_vapour(x, np.array([relative_volatility("D2", "T2", 24.0), 1.0]))
print(f"T2 in the vapour over 50/50 D2/T2 liquid: {y[1]:.3f}")
print(f"EU-DEMO column 3: L/D = {reflux_over_distillate(10, 0.92):.1f}")
```

With both coefficients set to one, the vapour over a 50/50 D2/T2 liquid holds 39.9 % T2. The reflux ratio of 10 of column 3 is an $L/D$ of 10.9.

#### As a PathSim block

`CryogenicDistillationColumn` integrates the stage balance above for a total condenser, `n_stages` trays and a reboiler, on an atom basis (H, D, T) rather than six isotopologues. The vapour follows constant relative volatilities, the ideal form of the equilibrium relation, so there are no fugacity or activity coefficients and no equilibrators. Its `reflux_ratio` is $L/D$, not the $RR = F_{l,0}/F_{\mathrm{feed}}$ of the page. The run below takes the stage count, cut, reflux and hold-ups of EU-DEMO column 1 with the H2, D2 and T2 vapour pressures as stand-in atom volatilities and an illustrative feed.

```python title="Run the block"
from pathsim.solvers import ESDIRK43

from pathsim_fusion import CryogenicDistillationColumn

feed = [0.594, 0.003, 0.003]  # H, D, T atoms [mol/s]
column = CryogenicDistillationColumn(
    n_stages=42,
    feed_stage=20,
    relative_volatility=[
        relative_volatility(s, "T2", 24.0) for s in ("H2", "D2", "T2")
    ],
    reflux_ratio=reflux_over_distillate(4, 0.9895),
    distillate_fraction=0.9895,
    stage_holdup=9.4,
    condenser_holdup=9.4,
    reboiler_holdup=112,
    initial_fractions=[0.99, 0.005, 0.005],
)
t_top, inventory = run_column(column, feed, 3e5, Solver=ESDIRK43, dt=100)
print(f"{t_top:.1e}, {inventory:.0f} mol")  # 2.4e-10, 61 mol
```

After 83 h the tritium leaving at the top is 2.4e-10 of the feed, and the column holds 61 mol of tritium, about 53 mol of it in the reboiler. Ideal volatilities on an atom basis overstate the separation, so these are not design figures.

::block{name=CryogenicDistillationColumn}

#### Built or operated

The hardware is that of Model A. Two results bear on the stage model.

- Regulatory material-balance controls were added to the four-column TSTA cascade, tuned one by one, and shown to work together [Scott 1995, abstract only].
- The JET columns were run far from their design feed, mainly deuterium instead of protium, and their operating parameters had to be reset for it [Bainbridge 1999].

#### Further reading

- [Kinoshita 1984]: the CRYDIS steady-state stage code for hydrogen isotope columns.
- [Kinoshita 1986]: the dynamic stage equations and a fast integration method.
- [Busigin 1995]: steady-state and dynamic simulation of the ITER ISS.
- [Cristescu 2007]: ITER fuel cycle inventories, with the ISS as a dynamic cascade of four columns.

### Model C: Cyclic absorption separator (TCAP or TSA alternative)

Idea: for thermal-cycling absorption, the inventory follows from a material balance over the cycle. The column holds many cycles' worth of feed because only a small fraction is exchanged per cycle [Schwenzer 2022].

State variable: column tritium inventory I.

Effective residence time from cycle time and exchanged fraction, as used in [Schwenzer 2022], which gives the numbers in the text but no equation:

$$
\tau = \frac{t_{\mathrm{cycle}}}{f_{\mathrm{exch}}}, \qquad I = F_{\mathrm{feed}}\, x_{T}\, \tau
$$

::source[own construction, built on Schwenzer 2022 p. 668]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| t_cycle | cycle time | 30-60 min for comparable systems; 2380 s assumed for EU-DEMO | [Schwenzer 2022] citing [Heung 2011] |
| f_exch | fraction of column inventory fed and extracted per cycle | 8 % | [Schwenzer 2022] |
| tau | resulting residence time | 29 750 s | [Schwenzer 2022] |
| - | inventory benefit claimed against cryogenic distillation | factor of about 90 | [Xiao 2022] |
| - | scale-up target | up to 100 standard litres per minute | [Xiao 2022] |

What it shows that a residence time cannot: it ties the residence time to cycle time and exchanged fraction, so heat-transfer improvements translate into inventory. Published 1-D column models exist [Ducret 2001; Zhou 2014] and a rate-based version is in [Schwenzer 2024, section 4.3.2].

Main limitation: product compositions are inputs, not results. Getting them needs the 1-D column model.

#### The same relations in Python

```python title="Cycle-averaged hold-up as functions"
def tcap_residence_time(t_cycle, f_exch):
    """tau = t_cycle / f_exch [s]."""
    return t_cycle / f_exch


def tcap_inventory(f_feed, x_t, tau):
    """I = F x_T tau, in the units of F times seconds."""
    return f_feed * x_t * tau


print(f"tau = {tcap_residence_time(2380, 0.08):.0f} s")
```

A 2380 s cycle that exchanges 8 % of the column gives the 29 750 s of [Schwenzer 2022].

No block in the package yet for the ISS. The same cycle-averaged hold-up is the `IsotopeRebalancingUnit` of FC-7.

#### Built or operated

- TCAP has been in round-the-clock production at Savannah River since 1994. Replacing the cryogenic still with the first-generation TCAP cut tritium emission by an order of magnitude, and the current design holds almost two orders of magnitude less tritium than the still [Xiao 2022].
- Palladium on kieselguhr was heat treated to fill the TCAP units of the Replacement Tritium Facility and Building 232-H, after particle breakdown restricted the flow in a laboratory unit [Mosley 1991, abstract only].
- No temperature or pressure swing absorption unit for an ISS was found in operation.

#### Further reading

- [Xiao 2022]: TCAP principle, its development at Savannah River and the inventory comparison with distillation.
- [Schwenzer 2022]: the cycle-time and exchanged-fraction estimate of TCAP inventory for EU-DEMO.
- [Schwenzer 2024]: a rate-based column model of thermal cycling absorption (section 4.3.2).
- [Mosley 1991]: the palladium on kieselguhr packing of the Savannah River units.

### Which to start with

Start with Model A, because it adds purity, cut and geometry-based inventory with a handful of algebraic relations, and Model B can later calibrate its effective stage number.

## Unverified leads

- ITER ISS tritium inventory and column data: [Schwenzer 2022] takes its ITER packing numbers from A. Busigin et al., "ITER hydrogen isotope separation system conceptual design description", Fusion Engineering and Design 13, 77 (1990), https://doi.org/10.1016/0920-3796(90)90035-5. I did not open it and give no ITER inventory figure.
- A JAEA report titled "Derivation of Basic Equations for Rigorous Dynamic Simulation of Cryogenic Distillation Column for Hydrogen Isotope Separation" (2023) appeared in a library search result. Title only; authors and report number not confirmed. It may contain the stage equations I transcribed for Model B.
- I recall Yamanishi and Kinoshita papers on column cascades and on HETP in JAERI columns, and Cristescu's TRENTA facility papers. None was confirmed in this session.
- I recall Underwood and Gilliland shortcut correlations that would turn the Fenske minimum stage number into a finite-reflux estimate. Not confirmed here, so not used.
- Pressure or temperature swing absorption as an ISS option is named in [Meschini 2023, Table 2] and ranked in [Day 2022]. I found no model or data for it.
- The Table B.3 equilibrator constants are as printed in the thesis but need checking against their source, as noted above.

## References

- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675 (2022). https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Bartlit 1978] J. R. Bartlit, W. H. Denton, R. H. Sherman, "Hydrogen isotope distillation for the Tritium Systems Test Assembly", Los Alamos Scientific Laboratory, LA-UR-78-1325, Third Topical Meeting on Technology of Controlled Nuclear Fusion (1978). https://www.osti.gov/servlets/purl/6715858 (scanned full text read; its Table III was not legible in my extraction, so only values stated in the running text are used)
- [Sherman 1976] R. H. Sherman, J. R. Bartlit, R. A. Briesmeister, "Relative volatilities for the isotopic system deuterium-deuterium tritide-tritium", Cryogenics 16(10), 611-613 (1976). https://doi.org/10.1016/0011-2275(76)90198-3 (record only; result taken as quoted in Bartlit 1978)
- [Souers 1979] P. C. Souers, "Cryogenic hydrogen data pertinent to magnetic fusion energy", Lawrence Livermore National Laboratory, UCRL-52628 (1979). https://doi.org/10.2172/6205719 (full text read: the three-constant form is its eq. 21 and the constants of its liquid-vapor table match Schwenzer 2024, Table B.2)
- [Sherwood 1984] A. E. Sherwood, P. C. Souers, "Thermodynamics of Liquid Hydrogen Solutions", Nuclear Technology - Fusion 5(3), 350 (1984). https://doi.org/10.13182/FST84-A23110 (full text read)
- [Fenske 1932] M. R. Fenske, "Fractionation of straight-run Pennsylvania gasoline", Industrial and Engineering Chemistry 24(5), 482 (1932). (not opened; the relation was read in Halvorsen 2001)
- [Kinoshita 1982] M. Kinoshita, Y. Naruse, "Separation Characteristics of Cryogenic Distillation Column with a Feedback Stream for Separation of Protium Tritium Systems and Tritium", Fusion Science and Technology 2(3), 410-425 (1982). https://doi.org/10.13182/FST82-A20773 (abstract only)
- [Kinoshita 1984] M. Kinoshita, "An Efficient Simulation Procedure Especially Developed for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 6(3), 574-583 (1984). https://doi.org/10.13182/FST84-A23139 (full text read)
- [Kinoshita 1986] M. Kinoshita, "Drastic Reduction of Computing Time in Dynamic Simulation for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 9(3), 492-498 (1986). https://doi.org/10.13182/FST86-A24736 (full text read)
- [Busigin 1988] A. Busigin, S. K. Sood, "FLOSHEET - A Computer Program for Simulating Hydrogen Isotope Separation Systems", Fusion Technology 14, 529 (1988). https://doi.org/10.13182/FST88-A25187 (full text read)
- [Busigin 1995] A. Busigin, S. K. Sood, "Steady State and Dynamic Simulation of the ITER Hydrogen Isotope Separation System", Fusion Technology 28(3P1), 544 (1995). https://doi.org/10.13182/FST95-A30459 (full text read)
- [Xiao 2022] X. Xiao, H. T. Sessions, R. Rabun, "Advanced Isotope Separation Technology for Fusion Fuel", Fusion Science and Technology 78(3) (2022). https://doi.org/10.1080/15361055.2021.1982331 ; accepted manuscript read at https://www.osti.gov/servlets/purl/1846758
- [Heung 2011] L. K. Heung, H. T. Sessions, X. Xiao, "TCAP Hydrogen Isotope Separation Using Palladium and Inverse Columns", Fusion Science and Technology 60(4), 1331 (2011). https://doi.org/10.13182/FST11-T39 (not opened; cited through Schwenzer 2022 and Xiao 2022)
- [Ducret 2001] D. Ducret, A. Ballanger, J. Steimetz, C. Laquerbe, O. Baudouin, P. Sere Peyrigain, "Hydrogen isotopes separation by thermal cycling absorption process", Fusion Engineering and Design 58-59, 417 (2001). https://doi.org/10.1016/S0920-3796(01)00475-6 (not opened; cited through Schwenzer 2024)
- [Zhou 2014] J. Zhou, X. Zhang, S. Hao, W. Huang, "Dynamic simulation of Thermal Cycling Absorption Process with twin columns for hydrogen isotopes separation", International Journal of Hydrogen Energy 39(25), 13873 (2014). https://doi.org/10.1016/j.ijhydene.2014.04.025 (not opened; cited through Schwenzer 2024)
- [Pillinger 1961] W. L. Pillinger, J. J. Hentges, J. A. Blair, "Tritium Decay Energy", Physical Review 121, 232 (1961). https://doi.org/10.1103/PhysRev.121.232 (not opened; value as quoted in Schwenzer 2024)
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read from https://iris.polito.it/handle/11583/2995586)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Bainbridge 1999] N. Bainbridge et al., "Operational Experience with the JET AGHS Cryodistillation System during and after DTE1", JET Joint Undertaking, JET-P(98)87 (1999), preprint submitted to Fusion Engineering and Design. https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP98087.pdf (full text read)
- [Sherman 1984] R. H. Sherman, J. R. Bartlit, D. K. Veirs, "Experimental results from hydrogen/deuterium distillations at the Tritium Systems Test Assembly", Fusion Technology 6(3) (1984). https://www.osti.gov/biblio/6485034 (abstract only)
- [Scott 1995] W. R. Scott, R. H. Sherman, S. P. Cole, J. B. Riggs, K. Okuno, "Demonstration of regulatory process controls on the TSTA cryogenic distillation system", Fusion Technology 28(3P1) (1995). https://www.osti.gov/biblio/196716 (abstract only)
- [Mosley 1991] W. C. Mosley, "Pd/k for RTF and 232-H TCAP units", Westinghouse Savannah River Company, WSRC-TR-90-554 (1991). https://www.osti.gov/biblio/10133984 (abstract only)
- [Halvorsen 2001] I. J. Halvorsen, "Minimum Energy Requirements in Complex Distillation Arrangements", Dr. ing. thesis 2001:43, Norwegian University of Science and Technology (2001). https://hdl.handle.net/11250/244482 (full text read from https://skoge.folk.ntnu.no/publications/thesis/2001_halvorsen/ThesisHalvorsen2001-www.pdf)
- [Cristescu 2007] I. R. Cristescu et al., "Tritium inventories and tritium safety design principles for the fuel cycle of ITER", Nuclear Fusion 47, S458 (2007). https://doi.org/10.1088/0029-5515/47/7/S08 (full text read)
