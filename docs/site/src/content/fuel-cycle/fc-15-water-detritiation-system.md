---
id: FC-15
title: "Water detritiation system"
aka: "WDS"
order: 150
status: notes
summary: "The WDS takes tritiated water from all over the plant and removes the tritium from it. Its job is to let the bulk hydrogen and oxygen leave the plant almost tritium-free."
receives: "Tritiated water from the detritiation dryers, coolers and drains of the plant"
sends: "Detritiated hydrogen and oxygen to the vents; a tritium-enriched hydrogen stream to isotope separation (FC-6)"
technologies:
  - key: A
    name: "Quasi-steady Kremser column plus electrolyser holdup"
    anchor: model-a-quasi-steady-kremser-column-plus-electrolyser-holdup-recommended
    how: "An electrolyser feeds hydrogen up an exchange column whose steady detritiation factor follows from its number of stages and G/L."
    reported: "DF above 50 000 measured on heavy water in the Chalk River pilot CECE facility; 5e7 measured in a 25 m heavy-water column."
    blocks: ["WaterDetritiationCECE"]
  - key: B
    name: "Few-node dynamic equilibrium-stage column"
    anchor: model-b-few-node-dynamic-equilibrium-stage-column
    how: "The same process with each column stage holding water, so the tritium profile builds up and recovers in time."
    reported: "A column profile destroyed by a trip took about 3 t of processed heavy water to re-establish (measurement)."
    blocks: ["WaterDetritiationStagedColumn"]
---
## What it is

The WDS takes tritiated water from all over the plant and removes the tritium from it. The bulk hydrogen and oxygen leave almost tritium-free, and the recovered tritium goes to the isotope separation system (ISS) instead of becoming waste.

In ITER the feed is condensate from the atmosphere detritiation dryers, HVAC coolers and maintenance drains, sorted into holding tanks by activity: about 20 kg/h of tritiated water plus about 20 kg/h of clean water. Out come detritiated hydrogen (vented with air dilution), oxygen (sent to vent detritiation) and a tritium-enriched hydrogen stream to the ISS [ITER PDD 2001, 3.1].

The reference technology is combined electrolysis and catalytic exchange (CECE). An electrolyser splits tritium-rich water into hydrogen, which rises through a liquid phase catalytic exchange (LPCE) column against falling clean water. HT passes its tritium to water vapour on a hydrophobic catalyst, and the vapour to the liquid on hydrophilic packing, so the tritium is washed back down to the electrolyser [ITER PDD 2001, 3.1]. CANDU plants feed cryogenic distillation with related front ends: vapour phase catalytic exchange at Darlington [Sood 1985, abstract] and LPCE at Wolsong [Ahn 2006]. Water distillation is the simpler, bulkier alternative [Busigin 2014].

## L1 model options

No ready-made 0-D dynamic WDS model was found in the literature opened in this session. The published models are steady-state column models (stage or mass-transfer based). Both models below are therefore own constructions, assembled from the standard counter-current stage relations and from published parameter values.

### Model A: Quasi-steady Kremser column plus electrolyser holdup (recommended)

Idea: the LPCE column is treated as a fixed number of theoretical stages in steady state, giving an algebraic detritiation factor. The only dynamic state is the tritium in the electrolyser water, which is the largest and slowest holdup at the highest concentration [Schwenzer 2022].

State variables: `x_el` tritium atom fraction in electrolyser water (or the inventory `I_el = M_el x_el`).

Number of theoretical stages from packed height, the definition used in [Perevezentsev 2009, Eq. 4]:

$$
N = \frac{H}{\mathrm{HETP}}
$$

::source[Perevezentsev 2009, eq. 4, rearranged]{status=verified}

Tritium fraction in the hydrogen leaving the electrolyser (own construction: the paper does not print this relation, but the ratio x_el / (alpha_el y_t) appears in the column height formula of [Shmayda 2019, Eq. 1]):

$$
y_b = \frac{x_{el}}{\alpha_{el}}
$$

::source[own construction, built on Shmayda 2019 eq. 1]{status=own}

Column detritiation factor for tritium-free water fed at the top (Kremser equation for a linear equilibrium, own construction; it is the closed form of the stage count relation in [Perevezentsev 2009, Eq. 2] and reproduces the "one decade per ln10/ln(alpha/lambda) stages" behaviour reported by [Shmayda 2019]):

$$
\mathrm{DF} = \frac{y_b}{y_t} = \frac{(\alpha_{col}/\lambda)^{N+1} - 1}{(\alpha_{col}/\lambda) - 1}, \qquad \lambda = \frac{G}{L}
$$

::source[own construction]{status=own}

Electrolyser tritium balance (own construction; column liquid returns everything that the gas does not carry out of the top):

$$
M_{el}\,\frac{dx_{el}}{dt} = F_f\,x_f - G\,y_t - G_{ISS}\,y_b - \lambda_d\,M_{el}\,x_{el}
$$

::source[own construction]{status=own}

Release to the stack as HT with the vented hydrogen (own construction):

$$
\dot{n}_{T,stack} = G\,\frac{x_{el}}{\alpha_{el}\,\mathrm{DF}}
$$

::source[own construction]{status=own}

Steady-state concentrate balance for a volume-reduction plant, as given in [Shmayda 2019, Eq. 2]:

$$
L_c = L_f\,\frac{x_f}{x_c}
$$

::source[Shmayda 2019, eq. 2 (OSTI accepted manuscript)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `F_f` | tritiated water feed | ~20 kg/h (ITER); 150 t/yr capacity | [ITER PDD 2001, 3.1]; [Iwai 2002] |
| `L` | clean water fed to column top | ~20 kg/h (ITER) | [ITER PDD 2001, 3.1] |
| `G_ISS` | hydrogen side stream to ISS | 280 mol/h (ITER) | [ITER PDD 2001, 3.1] |
| `x_f` | feed activity | < 10 Ci/kg to column; 100 to 500 Ci/kg direct to electrolyser | [ITER PDD 2001, 3.1] |
| `alpha_col` | H2/H2O tritium separation factor in column, light water | 4.9 at 60 C | [Shmayda 2019] |
| `alpha_el` | electrolyser separation factor, light water | 5 at 60 C | [Shmayda 2019] |
| `alpha_col`, `alpha_el` | same, heavy water (D/T) | 1.55 and 2 at 60 C | [Shmayda 2019] |
| `lambda` | gas to liquid molar ratio | 2 (worked example); 1.05 to 1.33 (heavy water runs) | [Shmayda 2019] |
| `HETP` | height of a theoretical plate | 0.30 m unit height (ITER design, from Fugen); 0.35 m (EU-DEMO model) | [Iwai 2002]; [Schwenzer 2022] |
| `N` | theoretical stages | 22 to 23 (EU-DEMO model) | [Schwenzer 2022] |
| `H` | column height | 8 m (TLK TRENTA); 3.9 m (Shmayda example); 17 to 25 m (heavy water) | [KIT TLK web page]; [Shmayda 2019] |
| `M_el` | electrolyser liquid holdup | 0.038 m3 per 30 Nm3/h module, i.e. 1.27e-4 m3 per Nm3/h | [Schwenzer 2022], quoting [Iwai 2002] |
| column liquid holdup | fraction of packed volume | 5 vol% | [Schwenzer 2022] |
| inventory check | WDS tritium inventory | 35 g (WCLL) or 31.5 g (HCPB) EU-DEMO upper bound; of which electrolyser 1.65 or 1.55 g; ITER EDA figure 15 g | [Schwenzer 2022]; [Petti 2001] |
| DF check | measured or design detritiation factor | 35 per pass, 97 % (Wolsong LPCE, 100 kg/h); up to 5e7 (25 m heavy-water CECE at G/L = 1) | [Ahn 2006]; [Shmayda 2019] |

Consistency check (own arithmetic): [Shmayda 2019] states that 0.7 m of extra column cuts the top activity tenfold at lambda = 2. With alpha_col = 4.9 this is ln(10)/ln(2.45) = 2.6 stages, so HETP is about 0.27 m, close to the 0.30 m ITER unit height.

What it shows that a residence time cannot: the stack release depends exponentially on column height and on G/L, so throughput and emissions trade off explicitly. The electrolyser concentration builds up over time and sets both the inventory and the emission, which a fixed tau cannot represent. Deuterium build-up lowering DF [Busigin 2014] could be added through alpha.

Main limitation: the column is assumed to be at steady state and at equilibrium-stage efficiency. Real columns need a long time to establish the profile, and a trip destroys it [Shmayda 2019]. A temperature correlation for alpha was not obtained in this session (see Unverified leads).

#### The same relations in Python

```python title="Kremser column and electrolyser balance as functions"
import numpy as np


def kremser_df(alpha_col, lam, n):
    """Column detritiation factor y_b / y_t for clean water at the top [-]."""
    a = alpha_col / lam
    return (a ** (n + 1) - 1) / (a - 1)


def electrolyser_rate(x_el, feed, gas, iss, alpha_el, df, m_el, lam_d=0.0):
    """dx_el/dt from the electrolyser balance, y_b = x_el / alpha_el [1/s]."""
    y_b = x_el / alpha_el
    return (feed - gas * y_b / df - iss * y_b - lam_d * m_el * x_el) / m_el


def stack_release(x_el, gas, alpha_el, df):
    """Tritium vented with the hydrogen at the column top [mol/s]."""
    return gas * x_el / (alpha_el * df)


# ITER 2001: 20 kg/h feed and 20 kg/h clean water, 280 mol/h of H2 to the ISS
h = 3600.0
liquid = 20e3 / 18.0 / h  # [mol/s]
iss = 280 / h
gas = 2 * liquid - iss  # all water electrolysed, less the ISS stream [mol/s]
m_el = 1.27e-4 * 49.8 * 1e6 / 18.0  # 1.27e-4 m3 per Nm3/h, 49.8 Nm3/h of H2 [mol]
df = kremser_df(4.9, gas / liquid, 22)
tau = m_el * 5.0 / (iss + gas / df)  # electrolyser time constant [s]
print(f"G/L = {gas / liquid:.2f}, DF = {df:.1e}, tau_el = {tau / h:.1f} h")
```

With the ITER flows, light-water separation factors at 60 C and 22 stages, G/L is 1.75 and the column DF is about 1e10, so almost all the tritium leaves to the ISS. The electrolyser time constant is about 6 h. This is own arithmetic; the electrolyser holdup is scaled from [Schwenzer 2022].

#### As a PathSim block

`WaterDetritiationCECE` implements these equations as they stand. Its state is the electrolyser inventory $I = M_{el} x_{el}$, the column is quasi-steady with the Kremser DF at $A = \alpha_{col} L / G = \alpha_{col} / \lambda$, and the inflow port carries the tritium feed $F_f x_f$ directly, since a port carries tritium only.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import WaterDetritiationCECE

CI_PER_MOL = 2.9e4  # specific activity of tritium [Ci/mol]
feed = Constant(10 * 20 / CI_PER_MOL / h)  # 10 Ci/kg at 20 kg/h [mol/s]
wds = WaterDetritiationCECE(
    n_stages=22,
    separation_factor=4.9,
    electrolysis_separation_factor=5.0,
    gas_flow=gas,
    liquid_flow=liquid,
    iss_flow=iss,
    electrolyser_holdup=m_el,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
scope = Scope(labels=["inventory", "outflow"])
links = [
    Connection(feed, wds),
    Connection(wds[0], scope[0]),
    Connection(wds[1], scope[1]),
]
sim = Simulation([feed, wds, scope], links, dt=60.0, log=False)
sim.run(48 * h)

time, (inventory, outflow) = scope.read()
print(
    f"{inventory[-1] * 3.016:.2f} g, ISS gets {outflow[-1] / feed.value:.3f} of the feed"
)
```

After 48 h the electrolyser holds 0.13 g of tritium and sends 0.999 of the feed to the ISS. In the EU-DEMO estimate the electrolyser holds 1.65 g of a WDS inventory of up to 35 g [Schwenzer 2022].

::block{name=WaterDetritiationCECE}

#### Built or operated

- Chalk River, Canada: a pilot CECE facility of 5 Mg/a for heavy water reached its design DF of 100 at 370 GBq/kg feed in a 2000 h run [Miller 2002, abstract only]. After changes to the feed point and oxygen recombination it removed over 99.998 % of the tritium (DF above 50 000), at 2.2 Mg/a against 5 Mg/a at a DF of 180 [Graham 2002, abstract only].
- Fugen advanced thermal reactor, Japan: a CECE plant on heavy water operated for over 14 years; the ITER design took its 0.3 m column unit height from it [Iwai 2002].
- Wolsong Tritium Removal Facility, Korea: LPCE front end designed for 100 kg/h of heavy water and at least 97 % tritium extraction per pass (DF 35), due for completion in June 2006 [Ahn 2006]. Operating data were not found.
- An industrial heavy-water CECE with a 25 m column reached a DF of 5e7 at G/L = 1 and 3e7 at G/L = 1.05; its alkaline electrolyser ran thousands of hours without KOH reaching the column [Shmayda 2019].
- TRENTA at TLK, Karlsruhe: a test facility representing the ITER WDS and the ISS protium column, built to give design data [Cristescu 2008, abstract only], with an 8 m exchange column [KIT TLK web page].

#### Further reading

- [Miller 2002]: design and a 2000 h run of the Chalk River pilot CECE plant.
- [Graham 2002]: how feed point and oxygen recombination raised the measured DF above 50 000.
- [Iwai 2002]: the ITER WDS design, with column and electrolyser sizing taken from Fugen.
- [Ovcharov 2017]: separation factors for water-hydrogen exchange as 2D fits in temperature and deuterium content, for CECE models.
- [Busigin 2014]: a mass-transfer model of an LPCE column, compared with water distillation.

### Model B: Few-node dynamic equilibrium-stage column

Idea: split the column into a handful of stages, each with a liquid holdup, so the concentration profile has its own dynamics. The electrolyser is the bottom node.

State variables: `x_n` liquid tritium fraction on stage n (n = 1..N), plus `x_el`.

Stage balance with gas in equilibrium with the stage liquid: the dynamic equilibrium-stage model of [Kinoshita 1986, Eqs. 1-4], there written in matrix form for a distillation column, here written out row by row for constant molal holdup and flows, no feed or side streams, and stages numbered upward. Radioactive decay, a further loss $-\lambda_d h_n x_n$, is not in that model and is negligible on column timescales; the block includes it:

$$
h_n\,\frac{dx_n}{dt} = L\,(x_{n+1} - x_n) + G\,(y_{n-1} - y_n)
$$

::source[Kinoshita 1986, eqs. 1-4]{status=verified}

Stage equilibrium at trace tritium: the gas in equilibrium with liquid of tritium fraction x has fraction x / alpha, the form in which the separation factor enters [Perevezentsev 2009, Eq. 2] (written there for water vapour over liquid water; here alpha_col is the overall factor between hydrogen gas and liquid water):

$$
y_n = \frac{x_n}{\alpha_{col}}
$$

::source[Perevezentsev 2009, eq. 2]{status=verified}

The Wolsong design model refines each section into a catalyst bed with an efficiency and a hydrophilic bed with its own number of stages, with separate gas/vapour and vapour/liquid separation factors [Ahn 2006]. The equations of that paper were not legible in the extracted text, so they are not reproduced here.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `h_n` | liquid holdup per stage | 5 vol% of stage volume | [Schwenzer 2022] |
| column cross section | EU-DEMO sizing | 10.9 m2 (WCLL), 10.75 m2 (HCPB) | [Schwenzer 2022] |
| catalyst rate constant | Wolsong design requirement | 2.0e-4 mol(D2)/s/g(pellet) | [Ahn 2006] |
| operating point | Wolsong recycle test | 60 C, 135 kPa(abs) | [Ahn 2006] |
| vapour/liquid alpha | HTO liquid over vapour | about 1.09 at 303 K (Van Hook fit) | [Matsumoto 2024] |

What it shows that a residence time cannot: start-up time of the profile, breakthrough at the top after a feed step, and recovery after a trip. [Shmayda 2019] reports the profile was re-established only after about 3 t of water was processed.

Main limitation: N extra states and stiffer dynamics. Stage efficiency, catalyst deactivation and axial mixing, which matter in practice, still need lumping into HETP.

A full two-film mass-transfer model with water-vapour back-mixing exists [Busigin 2014] but belongs to a level above L1.

#### The same relations in Python

```python title="Stage balances as a linear system"
def stage_matrix(n, liquid, gas, alpha_col, hold):
    """Stage balances with y = x / alpha, stages numbered upward [1/s].

    Returns A and b of h dx/dt = A x + b for the electrolyser gas at y_b = 1.
    """
    g = gas / alpha_col
    a = np.diag(np.full(n, -(liquid + g))) + np.diag(np.full(n - 1, liquid), 1)
    a += np.diag(np.full(n - 1, g), -1)
    b = np.zeros(n)
    b[0] = gas  # electrolyser gas enters stage 1
    return a / hold, b / hold


# five stages of 100 mol (illustrative): the steady profile gives the Kremser DF
a, b = stage_matrix(5, liquid, gas, 4.9, hold=100.0)
x = np.linalg.solve(a, -b)
slowest = 1 / np.min(np.abs(np.linalg.eigvals(a)))
print(
    f"DF = {4.9 / x[-1]:.0f} (Kremser {kremser_df(4.9, gas / liquid, 5):.0f}), "
    f"slowest time constant {slowest / 60:.0f} min"
)
```

At steady state five stages give a DF of 269, the same as the Kremser form of Model A. The slowest column time constant is 17 min for the illustrative holdup, short against the 6 h of the electrolyser.

#### As a PathSim block

`WaterDetritiationStagedColumn` holds the stage fractions and the electrolyser fraction as states. It uses the stage balance above with the stages numbered from the top instead of from the bottom, which is the same model. The electrolyser receives the feed and the column bottom water $L x_N$, and sends $(G + G_{ISS}) y_b$ out.

```python title="Run the block"
from pathsim_fusion import WaterDetritiationStagedColumn

staged = WaterDetritiationStagedColumn(
    n_stages=5,
    separation_factor=4.9,
    electrolysis_separation_factor=5.0,
    gas_flow=gas,
    liquid_flow=liquid,
    iss_flow=iss,
    stage_holdup=100.0,  # illustrative [mol]
    electrolyser_holdup=m_el,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
scope = Scope(labels=["release"])
links = [Connection(feed, staged), Connection(staged[3], scope[0])]
sim = Simulation([feed, staged, scope], links, dt=60.0, log=False)
sim.run(48 * h)

time, (release,) = scope.read()
print(
    f"stack gets {release[-1] / feed.value:.1e} of the feed"
)  # (G / DF) / (G / DF + G_ISS)
```

With only five stages the stack takes 2.5 % of the feed, as the steady relation predicts.

::block{name=WaterDetritiationStagedColumn}

#### Built or operated

- In the industrial heavy-water CECE, the column was first run in closed loop to set up its profile; after a failure at 16 t processed, the profile took the next 3 t to re-establish [Shmayda 2019].
- No measured start-up or breakthrough curve for a light-water CECE column was found.

#### Further reading

- [Shmayda 2019]: operating experience, including start-up and loss of the column profile.
- [Ahn 2006]: a design model of the Wolsong LPCE with separate catalyst and packing stages.
- [Busigin 2014]: a two-film mass-transfer column model, the step above this model.

Recommendation: start with Model A, because one state plus an algebraic DF already links column height, G/L and electrolyser holdup to the stack release.

## Unverified leads

- Temperature dependence of the H2/H2O tritium separation factor. Ovcharov A.V., "More Precise Values of Separation Factors in Water-Hydrogen Isotopic Exchange for Modeling of Combined Electrolysis and Catalytic Exchange Process", Fusion Science and Technology 71(3), 333-338, 2017, https://doi.org/10.1080/15361055.2016.1273693 is now held; its abstract confirms 2D polynomial fits in temperature and deuterium content. The coefficients have not been extracted yet. Only the single values at 60 C above are verified. A 1943 J. Chem. Phys. paper measuring HT + H2O = H2 + HTO from 289 to 576 K (DOI 10.1063/1.1723864 per a search summary) was not opened either.
- The column height formula of [Shmayda 2019, Eq. 1] (attributed there to Bruggeman et al., IAEA-SM-245/52, 1980) reads h = HETP ln[(x_el / (alpha_el y_t)) (alpha_col - lambda) / (alpha_col - 1)] / ln(alpha_col / lambda). The page uses the Kremser form instead.
- TRENTA and TLK column performance (HETP, mass transfer coefficients): Cristescu et al., Fusion Engineering and Design 69, 109-113, 2003 is listed in the KIT repository (https://publikationen.bibliothek.kit.edu/110051856) with a 2 m by 58 mm glass column in its abstract (search snippet). Full text and HETP numbers not seen.
- Darlington TRF capacity and detritiation factor: not found in any opened source. Only the process type is confirmed.
- Wolsong plant prediction paper: Song K.M. et al., Fusion Science and Technology 48, 290-293, 2005 appears only in another paper's reference list (search snippet).
- Andreev B.M. et al., Fusion Technology 28(3P1), 515, 1995 (https://doi.org/10.13182/FST95-A30454) is the packing-data source used by [Schwenzer 2022]. Seen only in that reference list.
- [Ahn 2006] reports that the calculated LPCE detritiation factor rises steeply with temperature. The stage equations behind this were illegible in extraction, so the mechanism is not reproduced here.
- It was not confirmed from an ITER source that the final ITER WDS design matches the 2001 values quoted above.

## References

- [Ahn 2006] Ahn D.-H., Paek S., Choi H.-J., Kim K.-R., Chung H., Yim S.P., Lee M.S., "Development of Water Detritiation Process Using the Hydrophobic Platinum Catalyst", WM'06 Conference, Tucson AZ, paper 6083, 2006. https://archivedproceedings.econference.io/wmsym/2006/pdfs/6083.pdf (full text read)
- [Busigin 2014] Busigin A., "Comparison of Water-Hydrogen Catalytic Exchange Processes Versus Water Distillation for Water Detritiation", Tritium Focus Group Meeting, Aiken SC, April 2014 (slides). https://www.energy.gov/sites/prod/files/2015/09/f26/13%20-%20Anthony%20Busigin%20-%20Mass%20Transfer%20Model%20Liquid%20Phase%20Catalytic%20Exchange%20Column%20Simulation.pdf (full text read)
- [Cristescu 2008] Cristescu I. et al., "Experiments on Water Detritiation and Cryogenic Distillation at TLK; Impact on ITER Fuel Cycle Subsystems Interfaces", Fusion Science and Technology 54(2), 440-445, 2008. https://doi.org/10.13182/FST08-A1849 (abstract only)
- [Graham 2002] Graham W.R.C., Miller J.M., Everatt A.E., Tremblay J.R.R., Spagnolo D.A., "Demonstration of Very High Detritiation Factors with a Pilot-Scale CECE Facility", Fusion Science and Technology 41(3), 1137-1141, 2002. https://doi.org/10.13182/FST02-A22761 (abstract only)
- [ITER PDD 2001, 3.1] ITER, "Plant Description Document, Chapter 3.1 Tritium Plant and Detritiation", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Iwai 2002] Iwai Y., Misaki Y., Hayashi T., Yamanishi T., Konishi S., Nishi M., Ninomiya R., Yanagimachi S., Senrui S., Yoshida H., "The Water Detritiation System of the ITER Tritium Plant", Fusion Science and Technology 41(3), 1126-1130, 2002. https://doi.org/10.13182/FST02-A22759 (full text read)
- [KIT TLK web page] KIT Tritium Laboratory Karlsruhe, "TRENTA (Water detritiation and cryogenic distillation)", web page. https://www.tlk.kit.edu/english/84.php
- [Matsumoto 2024] Matsumoto T., Sakuragawa C., Mu T., Tachibana K., Ishihara M., Tomita M., Sugimoto H., "Removal of tritiated water molecules by isotope exchange reaction between H2O vapor and tritium water", Heliyon 10(15), e33956, 2024. https://doi.org/10.1016/j.heliyon.2024.e33956 (full text read, open access; quotes the Van Hook 1968 fit as its eq. 2)
- [Miller 2002] Miller J.M., Graham W.R.C., Celovsky S.L., Tremblay J.R.R., Everatt A.E., "Design and Operational Experience with a Pilot-Scale CECE Detritiation Process", Fusion Science and Technology 41(3), 1077-1081, 2002. https://doi.org/10.13182/FST02-A22749 (abstract only)
- [Kinoshita 1986] M. Kinoshita, "Drastic Reduction of Computing Time in Dynamic Simulation for Hydrogen Isotope Distillation Columns", Fusion Science and Technology 9(3), 492-498 (1986). https://doi.org/10.13182/FST86-A24736 (full text read)
- [Ovcharov 2017] Ovcharov A.V., "More Precise Values of Separation Factors in Water-Hydrogen Isotopic Exchange for Modeling of Combined Electrolysis and Catalytic Exchange Process", Fusion Science and Technology 71(3), 333-338, 2017. https://doi.org/10.1080/15361055.2016.1273693 (abstract and introduction read)
- [Perevezentsev 2009] Perevezentsev A.N., Bell A.C., Andreev B.M., Rozenkevich M.B., Pak Yu.S., Ovcharov A.V., "Wet Scrubber Column for Air Detritiation", Fusion Science and Technology 56(4), 1455-1461, 2009. https://doi.org/10.13182/FST56-1455 ; open copy https://scientific-publications.ukaea.uk/wp-content/uploads/Published/FusionSTVOL56P1455.pdf (full text read)
- [Petti 2001] Petti D., "Tritium Safety Issues", Tritium Town Meeting, Livermore CA, 7 March 2001 (slides). https://aries.pppl.gov/LIB/MEETINGS/0103-ARIES-TTM/Petti.pdf (full text read)
- [Schwenzer 2022] Schwenzer J.C., Day C., Giegerich T., Santucci A., "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675, 2022. https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Shmayda 2019] Shmayda W.T., Shmayda C.R., Torres J., "Tritium Extraction from Water", Fusion Science and Technology, 2019 (volume and pages not seen). https://doi.org/10.1080/15361055.2019.1658482 ; accepted manuscript https://www.osti.gov/servlets/purl/1574950 (full text read as accepted manuscript; equation numbers may differ from the journal version)
- [Sood 1985] Sood S.K., Sissingh R.A.P., Kveton O.K., "Removal and Immobilization of Tritium from Ontario Hydro's Nuclear Generating Stations", Fusion Technology 8(2), 2478-2485, 1985. https://doi.org/10.13182/FST85-A24651 (abstract only)
