---
id: FC-16
title: "Gas detritiation system"
aka: "glovebox and process vent detritiation"
order: 160
status: notes
summary: "This system cleans tritium out of gas streams before they reach the stack. It serves glovebox atmospheres, process vents, purge gases and the oxygen from the water detritiation electrolysers."
receives: "Glovebox atmospheres, process vents and purge gases carrying HT, tritiated water vapour and hydrocarbons"
sends: "Cleaned gas to the stack (FC-18); tritiated water to water detritiation (FC-15)"
technologies:
  - key: A
    name: "Catalytic oxidiser plus molecular sieve dryer"
    anchor: model-a-catalytic-oxidiser-plus-molecular-sieve-dryer
    how: "A catalyst turns HT into water, and molecular sieve beds adsorb the water until they are swapped and regenerated."
    reported: "Detritiation factor of 1000 at about 500 m3/h in the JET Exhaust Detritiation System (operating plant)."
    blocks: ["GasDetritiationOxidiserDryer"]
  - key: B
    name: "Wet scrubber column"
    anchor: model-b-wet-scrubber-column-recommended
    how: "Tritiated vapour in the gas exchanges with clean water falling through a packed column, with no beds to regenerate."
    reported: "HETP of 0.045 to 0.116 m measured on copper alloy packing; high DF at G/L = 1 in a 2.88 m pilot column at 1/5 ITER scale."
    blocks: ["GasDetritiationWetScrubber"]
  - key: C
    name: "Bubbler or adsorber with collector tank"
    anchor: model-c-bubbler-or-adsorber-with-collector-tank-hto-only
    how: "Water vapour, and the HTO in it, is caught in a bubbler or adsorber and drained to a collector tank; HT passes."
    reported: "No measurement found."
    blocks: []
---
## What it is

This system cleans tritium out of gas streams before they reach the stack: glovebox atmospheres, process vents, purge gases and the oxygen from the water detritiation electrolysers. It is the last active barrier between the tritium plant and the environment in normal operation.

Gas enters carrying HT and DT, tritiated water vapour and some tritiated hydrocarbons. Cleaned gas leaves to the stack, and tritiated water leaves as condensate or scrubber water for the water detritiation system [ITER PDD 2001, 3.1].

The classic route is "oxidise then dry": a catalytic recombiner converts tritium to water, then molecular sieve beds adsorb the water. ITER's 2001 design uses a 150 C stage for elemental tritium and a 500 C stage for hydrocarbons [ITER PDD 2001, 3.1]. Dryer beds must be regenerated, which means cycling valves and heaters. The alternative is a wet scrubber column, where tritiated vapour exchanges with falling clean water and nothing is regenerated [Perevezentsev 2009]. The EU-DEMO inventory study assumes wet scrubbers [Schwenzer 2022].

## L1 model options

### Model A: Catalytic oxidiser plus molecular sieve dryer

Idea: an algebraic conversion factor for the catalyst and a decontamination factor for the dryer, with the dryer bed as the dynamic holdup of water and tritium between regenerations.

State variables: `W` water loading on the active bed, `I_bed` tritium on the bed.

Catalyst conversion factor (unoxidised tritium in over out) as a function of residence time and temperature, the functional form given in [Longhurst 1989, Eq. 1]:

$$
\mathrm{CF} = \exp\!\left[K_1\,\frac{V}{Q}\,\exp(K_2\,T)\right]
$$

::source[Longhurst 1989, eq. 1]{status=verified}

Stream composition after the two steps. HT leaving the catalyst follows from the definition of CF in [Longhurst 1989] (the ratio of the unoxidised tritium concentration entering the bed to that leaving it), rearranged:

$$
c_{HT,out} = \frac{c_{HT,in}}{\mathrm{CF}}
$$

::source[Longhurst 1989, definition of CF with eq. 1, rearranged]{status=verified}

HTO leaving the dryer (own construction from the definitions of CF and of the dryer decontamination factor):

$$
c_{HTO,out} = \frac{c_{HTO,in} + c_{HT,in}\,(1 - 1/\mathrm{CF})}{\mathrm{DF}_{dry}}
$$

::source[own construction]{status=own}

Bed tritium and water inventories between regenerations (own construction):

$$
\frac{dI_{bed}}{dt} = Q\,(c_{HTO,in} + c_{HT,in} - c_{HT,out} - c_{HTO,out}) - \lambda_d\,I_{bed}
$$

::source[own construction]{status=own}

$$
\frac{dW}{dt} = Q\,c_{H_2O,in}\,\left(1 - \frac{1}{\mathrm{DHF}}\right)
$$

::source[own construction]{status=own}

Regeneration is an event: when `W` reaches the bed capacity, `W` and `I_bed` are transferred to the water detritiation feed.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `CF` elemental | first-stage recombiner at 150 C | > 1e4 | [ITER PDD 2001, 3.1] |
| `CF` organics | second-stage recombiner at 500 C | > 1e3 | [ITER PDD 2001, 3.1] |
| `CF` test rig | Engelhard A-16825, 673 K, 10 s residence | > 99.5 % conversion | [Longhurst 1989] |
| `DF_dry` | molecular sieve dryer, design range before regeneration | 1e2 to 1e4 | [ITER PDD 2001, 3.1] |
| system DF | glovebox ADS; standby ADS; normal and standby vent DS | > 1e2; > 1e3; > 1e4 | [ITER PDD 2001, 3.1] |
| removal efficiency | operational atmosphere detritiation, effluent estimate | 99.9 % | [ITER PDD 2001, 5] |
| `Q` | throughput: glovebox DS; normal vent DS; standby vent DS; hot cell vent DS | 150; 500; 3000; 700 m3/h | [ITER PDD 2001, 3.1] |
| `Q` (JET) | Exhaust Detritiation System, 3 driers of about 400 kg sieve each | 500 m3/h | [Perevezentsev 2009] |
| single-pass DF range | reported for oxidation plus water collection | "less than 10 to more than 10^7" (exponent read as 7 in the scan) | [Longhurst 1989] |
| dry sieve outlet | water vapour pressure over sieve with < 2 wt% water | < 0.05 Pa | [Longhurst 1989] |
| HTO/H2O separation factor on 4A sieve | adsorbed over gas phase | 1.12 +/- 0.03 above 223 K | [Longhurst 1989], quoting Tanaka et al. 1985 |
| mechanism change | water loading of 4A zeolite | about 4.5 wt% | [Longhurst 1989] |
| glovebox setpoint | switch to dedicated clean-up | 1 mCi/m3 | [ITER PDD 2001, 3.1] |

What it shows that a residence time cannot: the strong temperature sensitivity of emissions, since conversion "sharply accelerates above 623 K" [Longhurst 1989]. It also shows the chemical form of what reaches the stack (HT slip versus HTO slip), the batch transfer of tritiated water to the WDS, and the sawtooth bed inventory.

Main limitation: DF of a dryer is not the same as its dehumidification factor. Residual tritium after incomplete regeneration and isotope exchange with bound hydrogen make DF drift above or below DHF [Perevezentsev 2009]. A constant DF hides this memory effect. The numerical fit constants K1, K2 are catalyst specific and were not recovered reliably (see Unverified leads).

#### The same relations in Python

```python title="Oxidiser and dryer as functions"
import numpy as np


def ht_out(ht_in, cf):
    """HT slipping past the catalyst [mol/s]."""
    return ht_in / cf


def hto_out(ht_in, hto_in, cf, df_dry):
    """HTO slipping past the dryer, including the HT the catalyst converted [mol/s]."""
    return (hto_in + ht_in * (1 - 1 / cf)) / df_dry


def bed_rate(ht_in, hto_in, cf, df_dry, i_bed, lam_d=0.0):
    """Tritium uptake of the active dryer bed, dI_bed/dt [mol/s]."""
    out = ht_out(ht_in, cf) + hto_out(ht_in, hto_in, cf, df_dry)
    return ht_in + hto_in - out - lam_d * i_bed


# ITER first stage CF 1e4 with a dryer DF of 1e3, all tritium entering as HT
ht_in = 1.0
slip = ht_out(ht_in, 1e4) + hto_out(ht_in, 0.0, 1e4, 1e3)
print(
    f"system DF = {ht_in / slip:.0f}, HT share of the slip {ht_out(ht_in, 1e4) / slip:.2f}"
)
```

With the ITER catalyst figure and a dryer DF of 1e3, the system DF is 909, set by the dryer; 9 % of what reaches the stack is HT.

#### As a PathSim block

`GasDetritiationOxidiserDryer` uses the two slip relations and the bed tritium balance above. It differs from the page in three ways. It has no water state `W` and no dehumidification factor: the beds swap on a fixed schedule every $W_{max} / \dot{n}_{H_2O}$ for a constant water inflow. Two beds are held, the active one and the regenerating one. The regenerating bed releases its tritium to the WDS with a time constant $\tau_r$ instead of in one instantaneous transfer.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import GasDetritiationOxidiserDryer

h = 3600.0
water = 0.005 * 500 / 0.0224 / h  # 500 m3/h at 0.5 vol% water (illustrative) [mol/s]
eds = GasDetritiationOxidiserDryer(
    conversion_factor=1e4,
    decontamination_factor=1e3,
    water_inflow=water,
    bed_capacity=0.1 * 400e3 / 18.0,  # 10 wt% on 400 kg of sieve (illustrative) [mol]
    regeneration_time=h,
    decay_constant=1.78e-9,
    initial_value=0.0,
)
ht, hto = Constant(1e-6), Constant(0.0)  # [mol/s]
scope = Scope(labels=["outflow"])
links = [
    Connection(ht, eds["inflow_ht"]),
    Connection(hto, eds["inflow_hto"]),
    Connection(eds["outflow"], scope[0]),
]
sim = Simulation([ht, hto, eds, scope], links, dt=60.0, log=False)
sim.run(3 * eds.bed_capacity / water)

time, (outflow,) = scope.read()
print(
    f"swap every {eds.bed_capacity / water / h:.0f} h, peak to WDS {outflow.max() / 1e-6:.0f} x feed"
)
```

The beds swap every 20 h, and each regeneration sends tritium to the WDS at up to 20 times the feed rate. The bed loading and water content are illustrative.

::block{name=GasDetritiationOxidiserDryer}

#### Built or operated

- JET Exhaust Detritiation System: catalytic recombiners and molecular sieve driers at about 500 m3/h with a detritiation factor of 1000 [Patel 1999]. Three driers of about 400 kg of sieve each, one adsorbing, one regenerating, one on standby; isolation valves needed regular replacement after several years [Perevezentsev 2009]. During a 1997 neutral beam injector repair it collected some 29 TBq [Patel 1999].
- TSTA Dedicated Cleanup System, Los Alamos: the catalyst at 673 K converted over 99.5 % of the T2 to HTO, and tests of ways to improve the 4A sieve beds were not very successful [Longhurst 1989].
- On the oxygen side of a CECE electrolyser, the catalyst, condenser and sieve drier needed monthly valve repairs and were replaced by a small scrubber column [Shmayda 2019].

#### Further reading

- [Patel 1999]: JET tritium operation, with EDS performance and stack discharges in DTE1.
- [Longhurst 1989]: catalyst temperature tests and dryer performance at TSTA, PPPL and INEL.
- [Perevezentsev 2009]: why dryer DF drifts from the dehumidification factor, and the case for scrubbers.

### Model B: Wet scrubber column (recommended)

Idea: a counter-current packed column where tritiated water vapour exchanges isotopically with liquid water. The decontamination factor follows from the number of theoretical plates and the vapour-to-liquid ratio. The liquid holdup is the tritium inventory. An upstream low-temperature oxidiser is treated as in Model A.

State variables: `x` mean tritium fraction of the column liquid holdup (one node), or a few stage values.

Exchange reaction and stage count, as given in [Perevezentsev 2009, Eq. 2]:

$$
N = \frac{\ln\left(\Delta Y_B / \Delta Y_T\right)}{\ln\left(\alpha/\lambda\right)}
$$

::source[Perevezentsev 2009, eq. 2]{status=verified}

Plate height, transfer unit height and volumetric mass transfer coefficient [Perevezentsev 2009, Eqs. 4 to 6]:

$$
\mathrm{HETP} = \frac{H}{N}
$$

::source[Perevezentsev 2009, eq. 4]{status=verified}

$$
\mathrm{HTU} = \mathrm{HETP}\,\frac{1 - \lambda/\alpha}{\ln(\alpha/\lambda)}
$$

::source[Perevezentsev 2009, eq. 5]{status=verified}

$$
K_G = \frac{G_V}{S\,\mathrm{HTU}}
$$

::source[Perevezentsev 2009, eq. 6]{status=verified}

Closed-form decontamination factor for tritium-free feedwater (Kremser equation, own construction, equivalent to Eq. 2 above):

$$
\mathrm{DF} = \frac{Y_B}{Y_T} = \frac{(\alpha/\lambda)^{N+1} - 1}{(\alpha/\lambda) - 1}, \qquad \lambda = \frac{G_V}{L}
$$

::source[own construction]{status=own}

Liquid/vapour equilibrium separation factor for HTO, the Van Hook fit as quoted in [Matsumoto 2024] (T in kelvin):

$$
\alpha = \exp\!\left(\frac{37813.2}{T^2} - \frac{136.751}{T} + 0.124096\right)
$$

::source[Matsumoto 2024, eq. 2, citing Van Hook 1968 (publisher full text from Europe PMC)]{status=verified}

One-node liquid inventory balance (own construction; tritium mass balance of [Perevezentsev 2009, Eq. 3] made transient):

$$
M_L\,\frac{dx}{dt} = G_V\,(Y_B - Y_T) - L\,x_{out} - \lambda_d\,M_L\,x
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `alpha` | HTO liquid/vapour separation factor | about 1.09 at 303 K | [Matsumoto 2024] |
| `lambda` | molar ratio of water vapour flow to liquid flow | recommended between 1 and alpha; tests 0.2 to 1.03 | [Perevezentsev 2009] |
| `HETP` | Sulzer CY copper alloy packing, 293 to 324 K | 0.045 to 0.116 m | [Perevezentsev 2009, Table II] |
| `HETP` | Sulzer CY stainless steel packing, 303 to 333 K | 0.32 to 1.33 m | [Perevezentsev 2009, Table I] |
| `HTU` | copper alloy packing | 0.041 to 0.110 m | [Perevezentsev 2009, Table II] |
| `K_G` normalised to 303 K | copper alloy; stainless steel | 22 to 32; 1.7 to 7.5 mol/m3/s | [Perevezentsev 2009, Tables III, IV] |
| gas velocity | superficial, upper end | about 2 m/s | [Perevezentsev 2009] |
| sizing example | 1000 m3/h, DF 1000 | 0.6 m inner diameter, about 5 m packing | [Perevezentsev 2009] |
| EU-DEMO EDS load | gas, humidity, tritium | 12 000 Nm3/h, 150 kg/h water, 1 g/h tritium | [Schwenzer 2022] |
| EU-DEMO column | cross section; HETP; stages; liquid holdup; temperature; liquid/vapour ratio | 8 m2; 0.4 m; 30; 30 vol%; 320 K; 1.2 mol/mol | [Schwenzer 2022, Table IV] |
| `M_L` | liquid in column (EU-DEMO) | up to 30 m3 | [Schwenzer 2022] |
| inventory check | EDS tritium inventory, upper bound | 11 g at bottom fraction x_HTO = 2.1e-6 | [Schwenzer 2022] |

What it shows that a residence time cannot: DF is tunable in operation through the feedwater flow [Perevezentsev 2009]. More water means lower emissions but more tritiated water for the WDS, so the block couples FC-16 to FC-15 through a real trade-off. The liquid inventory follows from holdup and concentration instead of an assumed tau.

Main limitation: only tritiated water vapour is removed. Any HT or tritiated hydrocarbon that slips the oxidiser passes straight through [Perevezentsev 2009]. Alpha is close to one, so DF is very sensitive to lambda and to HETP, which depends on packing wetting and temperature.

#### The same relations in Python

```python title="Wet scrubber relations as functions"
def alpha_hto(t):
    """HTO liquid/vapour separation factor, Van Hook fit [-]."""
    return np.exp(37813.2 / t**2 - 136.751 / t + 0.124096)


def scrubber_df(alpha, lam, n):
    """Kremser decontamination factor for tritium-free feedwater [-]."""
    a = alpha / lam
    return (a ** (n + 1) - 1) / (a - 1)


def htu(hetp, alpha, lam):
    """Height of a transfer unit from the plate height [m]."""
    return hetp * (1 - lam / alpha) / np.log(alpha / lam)


# EU-DEMO EDS column: 30 stages at 320 K, liquid to vapour 1.2 mol/mol, HETP 0.4 m
a320 = alpha_hto(320.0)
print(
    f"alpha = {a320:.3f}, DF = {scrubber_df(a320, 1 / 1.2, 30):.0f}, "
    f"HTU = {htu(0.4, a320, 1 / 1.2):.2f} m"
)
```

For the EU-DEMO column of [Schwenzer 2022, Table IV], alpha is 1.068 at 320 K and the 30 stages give a DF of about 7800 (own arithmetic).

#### As a PathSim block

`GasDetritiationWetScrubber` uses the Kremser DF above and the one-node liquid balance, with the outlet fraction equal to the mean fraction of the hold-up, so the water drains at the rate $L I / M_L$. HT passes straight to the stack.

```python title="Run the block"
from pathsim_fusion import GasDetritiationWetScrubber

vapour = 150e3 / 18.0 / h  # 150 kg/h of water in the gas [mol/s]
scrubber = GasDetritiationWetScrubber(
    n_stages=30,
    separation_factor=a320,
    vapour_flow=vapour,
    water_flow=1.2 * vapour,
    liquid_holdup=30 * 54924,  # 30 m3 of water [mol]
    decay_constant=1.78e-9,
    initial_value=0.0,
)
feed = Constant(1.0 / 3.016 / h)  # 1 g/h of tritium as HTO [mol/s]
scope = Scope(labels=["release_hto"])
links = [
    Connection(ht, scrubber["inflow_ht"]),
    Connection(feed, scrubber["inflow_hto"]),
    Connection(scrubber["release_hto"], scope[0]),
]
sim = Simulation([ht, feed, scrubber, scope], links, dt=600.0, log=False)
sim.run(h)

time, (release,) = scope.read()
print(
    f"stack gets {release[-1] / feed.value:.1e} of the HTO; hold-up drains in "
    f"{scrubber.liquid_holdup / scrubber.water_flow / 86400:.1f} d"
)
```

The stack receives 1.3e-4 of the HTO, and the 30 m3 hold-up turns over in about 7 days.

::block{name=GasDetritiationWetScrubber}

#### Built or operated

- A pilot scrubber column at 1/5 of ITER scale, 2.88 m high with ITER-type packing, reached a high DF at G/L = 1; DF rose with liquid flow [Edao 2019, abstract only].
- Laboratory columns with tritiated water: HETP of 0.045 to 0.116 m for Sulzer CY copper alloy packing and 0.32 to 1.33 m for stainless steel [Perevezentsev 2009].
- A small scrubber column with wet-proof catalyst cleans the oxygen stream of an industrial CECE electrolyser; its water feed is under 5 % of the hydrogen-side feed [Shmayda 2019].

#### Further reading

- [Perevezentsev 2009]: measured mass transfer on two packings and a sizing method.
- [Edao 2019]: qualification of the scrubber technology for the ITER detritiation system.
- [Schwenzer 2022]: EU-DEMO EDS column specification and its tritium inventory.
- [Matsumoto 2024]: HTO removal from air by vapour-liquid exchange, with the separation factor fit.

### Model C: Bubbler or adsorber with collector tank (HTO only)

Idea: for low-cost systems that do not oxidise HT, a lumped tank model of water and HTO build-up, as developed in [Willms 2002].

State variables: `m` moles of water in the bubbler or collector, and its HTO fraction.

Water accumulation and its solution [Willms 2002, Eqs. 3 to 5]:

$$
\frac{dm}{dt} = F_1\,x_{1,w} - F_3\,x_{3,w}
$$

::source[Willms 2002, eq. 3 (LANL preprint)]{status=verified}

$$
m(t) = A\,F_1\,t + m_0, \qquad A = \frac{x_{1,w} - x_{3,w}}{1 - x_{3,w}}
$$

::source[Willms 2002, eqs. 4, 5 (LANL preprint)]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `F_1`, `F_3` | molar gas flow in and out | case specific | [Willms 2002] |
| `x_{i,w}` | water mole fraction, partial pressure over total pressure | set by dew point | [Willms 2002, Eq. 1] |
| HTO versus HT hazard | motivation for not oxidising | HTO > 20 000 times HT | [Willms 2002] |

What it shows: exhaust HTO rises as the collector water becomes tritiated, which a constant-efficiency block misses. Main limitation: HT and tritiated methane pass through unchanged [Willms 2002]. The HTO equations of the paper were only partly legible, so only the water balance is reproduced.

```python title="Collector water balance"
def collector_water(f_1, x_1w, x_3w, t, m_0=0.0):
    """Water in the bubbler or collector, m = A F_1 t + m_0 [mol]."""
    a = (x_1w - x_3w) / (1 - x_3w)
    return a * f_1 * t + m_0


# 1 mol/s of gas saturated at 20 C (2.34 kPa) leaving at a 0 C dew point (0.61 kPa)
m_day = collector_water(1.0, 2.34 / 101.3, 0.61 / 101.3, 86400.0)
print(f"{m_day * 18e-3:.0f} kg of water a day")
```

For the illustrative flow the collector gains 27 kg of water a day, which is the waste volume this design trades against emissions. No block in the package yet.

#### Built or operated

No hardware found. [Willms 2002] compares the three designs by model only.

#### Further reading

- [Willms 2002]: the bubbler/dehumidifier, dehumidifier/collector and adsorber/collector compared; [Longhurst 1989] for bubblers as HTO traps.

Recommendation: start with Model B, because it has a published closed-form DF with measured packing data and is the technology assumed for EU-DEMO exhaust detritiation.

## Unverified leads

- The numerical catalyst fit in [Longhurst 1989, Eq. 2] reads in the scan (checked on an image crop) as CF = 37 exp[2.1e-8 exp(0.023 T)] for 1.4 s residence, 373 to 673 K. With that exponent CF barely changes with temperature, which contradicts the text. A prefactor of 2.1e-6 would match the text, but that is a guess. Check the journal version before using any coefficient.
- The same scan gives the molecular sieve HTO removal factor as "at least 1.2 x 10^7" (exponent read as 7 on an image crop), which the report itself calls probably optimistic.
- Rozenkevich, Pak, Perevezentsev, a 2016 follow-up on wet scrubber mass transfer in Fusion Science and Technology vol. 70 (ANS record a_38985). Seen only as a search summary. Authors, pages and DOI not confirmed.
- Allsop P.J. et al., "The Effects of Residual Tritium on Air-Detritiation Drier Performance", Fusion Technology 21, 599, 1992, and Sabatier F. et al., "Assessment of Performance of the JET Exhaust Detritiation System", Fusion Engineering and Design 54, 547, 2001. Both seen only in the reference list of [Perevezentsev 2009].
- Beloglazov S., Camp P., Hayashi T., Lepetit L., Perevezentsev A., Yamanishi T., Fusion Engineering and Design 85(7-9), 1670-1674, 2010, on the ITER Tokamak Complex detritiation system. Seen as a library catalogue record only; title wording and DOI not confirmed.
- It was not confirmed from an ITER source that the present ITER detritiation system uses scrubber columns. The 2001 design documents read here use recombiners and molecular sieve dryers only.
- No breakthrough-curve or isotherm model for the dryer bed was sourced. A model with a mass transfer zone would need one.

## References

- [Edao 2019] Edao Y., Kurata R., Iwai Y., Isobe K., Yamanishi T., Hayashi T., Willms S., "Qualification tests for detritiation to validate scrubber column technology for use at ITER DS with a pilot-scale scrubber column", 12th International Conference on Tritium Science and Technology (Tritium 2019), 2019. https://repo.qst.go.jp/records/78370 (abstract only)
- [ITER PDD 2001, 3.1] ITER, "Plant Description Document, Chapter 3.1 Tritium Plant and Detritiation", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [ITER PDD 2001, 5] ITER, "Plant Description Document, Chapter 5 Safety", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf (full text read)
- [Longhurst 1989] Longhurst G.R., Jalbert R.A., Rossmassler R.L., "Atmospheric Detritiation System Performance", report EGG-M-88268 (CONF-881031-74), 8th Topical Meeting on Technology of Fusion Energy, 1988; published in Fusion Technology 15(2P2B), 1989. https://doi.org/10.13182/FST89-A39873 ; report scan https://www.osti.gov/servlets/purl/5327095 (scanned report read)
- [Matsumoto 2024] Matsumoto T., Sakuragawa C., Mu T., Tachibana K., Ishihara M., Tomita M., Sugimoto H., "Removal of tritiated water molecules by isotope exchange reaction between H2O vapor and tritium water", Heliyon 10(15), e33956, 2024. https://doi.org/10.1016/j.heliyon.2024.e33956 (full text read, open access; the fit is eq. 2 there and returns 1.09 at 303 K)
- [Patel 1999] Patel B., Campling D.C., Macheta P., Sandland K., Schofield P.A., "Health Physics Aspects of Tritium Operation at JET", preprint JET-P(99)05, submitted to Fusion Engineering and Design, 1999. https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP99005.pdf (full text read as preprint)
- [Perevezentsev 2009] Perevezentsev A.N., Bell A.C., Andreev B.M., Rozenkevich M.B., Pak Yu.S., Ovcharov A.V., "Wet Scrubber Column for Air Detritiation", Fusion Science and Technology 56(4), 1455-1461, 2009. https://doi.org/10.13182/FST56-1455 ; open copy https://scientific-publications.ukaea.uk/wp-content/uploads/Published/FusionSTVOL56P1455.pdf (full text read)
- [Schwenzer 2022] Schwenzer J.C., Day C., Giegerich T., Santucci A., "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675, 2022. https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Shmayda 2019] Shmayda W.T., Shmayda C.R., Torres J., "Tritium Extraction from Water", Fusion Science and Technology, 2019 (volume and pages not seen). https://doi.org/10.1080/15361055.2019.1658482 ; accepted manuscript https://www.osti.gov/servlets/purl/1574950 (full text read as accepted manuscript)
- [Willms 2002] Willms R.S., Gentile C., Rule K., Than C., Williams P., "Mathematical Comparison of Three Tritium System Effluent HTO Cleanup Systems", Fusion Science and Technology 41(3P2), 974-980, 2002. https://doi.org/10.13182/FST02-A22730 ; preprint LA-UR-01-6198 https://www.osti.gov/servlets/purl/788940 (full text read as preprint; equation numbers may differ from the journal version)
