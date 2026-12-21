---
id: FC-9
title: "Secondary pump"
aka: "backing / roughing pumps"
order: 90
status: notes
caption: "The pump compresses exhaust gas to near atmospheric pressure for processing."
summary: "The secondary pumps take the gas delivered by the torus pumps at low pressure and compress it to roughly atmospheric pressure. Only then can the tritium plant process it."
receives: "Gas at a few hundred pascal from the fusion chamber pumps (FC-3)"
sends: "Gas slightly below ambient pressure to exhaust processing (FC-5), or to gas distribution for the recycled stream"
technologies:
  - key: A
    name: "Cascade of constant-speed stages"
    anchor: model-a-cascade-of-constant-speed-stages-with-interstage-volumes-schwenzer-vacuum-network
    how: "Mercury liquid ring pumps compress the gas in stages, each moving a fixed volume flow out of the line before it."
    reported: "About 68 g of tritium in the EU-DEMO booster and ring pumps (model); a mercury pump train ran for about 100 h at KIT without tritium."
    blocks: ["LiquidRingPumpCascade"]
---
## What it is

The secondary pumps take the gas delivered by the torus pumps at low pressure and compress it to roughly atmospheric pressure. Only then can the tritium plant process it. They also provide the fore-vacuum that the high-vacuum pumps need to work at all [Giegerich 2016].

Gas at a few hundred pascal goes in from the primary pumps or their ring lines. Gas slightly below ambient pressure goes out to exhaust processing, or to gas distribution for the directly recycled stream [Schwenzer 2024].

In the EU-DEMO KALPUREX process these are liquid ring pumps with mercury as the working fluid, preceded by mercury booster pumps. A rotating liquid ring traps and compresses the gas, and mercury is used because it is tritium compatible [Giegerich 2014; Schwenzer 2024]. ITER instead uses a cryogenic viscous compressor, which condenses the gas, followed by mechanical pumps [Giegerich 2016].

## L1 model options

No dedicated 0-D model of a tritium roughing pump was found in the literature opened. What exists is the constant-speed stage model inside the KIT fuel cycle simulator and an ideal-gas inventory estimate.

### Model A: Cascade of constant-speed stages with interstage volumes (Schwenzer vacuum network)

Each pump stage moves gas at a fixed volumetric speed taken at its inlet pressure. Stages are separated by gas volumes (ring line, transfer line) whose pressures are the states. Sequential ring pump stages that sit together are merged into one unit with the speed of the first stage [Schwenzer 2024, Sec. 5.2.3]. The thesis describes this in words; the balance below is the pumped-volume balance of [Teichmann 2024].

State variables: pressure (or species content) in each interstage volume; all volumes isothermal at 300 K.

Interstage volume balance: the balance of a pumped isothermal volume of [Teichmann 2024, eq. 8], written for one stage of speed S_k, with the gas load Q_k delivered by the stage upstream plus the molar bypass flow:

$$
V_k\, \frac{dp_k}{dt} = -S_k\, p_k + Q_k , \qquad Q_k = S_{k-1}\, p_{k-1} + R\, T\, F_{k,\mathrm{bypass}}
$$

::source[own construction, built on Teichmann 2024, eq. 8]{status=own}

Stage speed from the number of parallel pumps [Schwenzer 2024, Sec. 5.2.3]:

$$
S_{\mathrm{tot}} = n\, S
$$

::source[Schwenzer 2024, section 5.2.3]{status=verified}

Gaseous tritium hold-up of a stage at the mean of its inlet and outlet pressure. [Schwenzer 2022, Sec. II.B] states the assumptions in words; the formula is written out here:

$$
m_T = n\; \frac{V_{\mathrm{pump}}\; \tfrac{1}{2}\left(p_{\mathrm{in}} + p_{\mathrm{out}}\right)}{R\, T}\; x_{T_2}\; M_{T_2}
$$

::source[own construction, built on Schwenzer 2022 section II.B]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| S, LRP 1-3, DIRL | effective speed of merged ring pump stages 1 to 3, recycle loop | 1.197 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 4-6, DIRL | stages 4 to 6, recycle loop | 0.532 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 1-3, INTL | stages 1 to 3, tritium plant loop | 0.532 m³/s | [Schwenzer 2024, Table A.1] |
| S, LRP 4-6, INTL | stages 4 to 6, tritium plant loop | 0.266 m³/s | [Schwenzer 2024, Table A.1] |
| V_ring | ring line volume, DIRL / INTL | 52.5 m³ / 21.4 m³ | [Schwenzer 2024, Table A.1] |
| V_transfer | transfer line volume, DIRL / INTL | 5.4 m³ / 2.3 m³ | [Schwenzer 2024, Table A.1] |
| p_low,DIRL | ring line pressure held by the dwell bypass | 100 Pa | [Schwenzer 2024, Table A.1] |
| T | gas temperature | 300 K | [Schwenzer 2024, Sec. 5.2.3; Schwenzer 2022] |
| x_T2 | tritium molar fraction in pumped gas | 0.49 | [Schwenzer 2022, Sec. II.B] |
| booster pumps | 54 pumps, 0.1 m³ each, 105 Pa to 280 Pa | 1.2 g tritium | [Schwenzer 2022, Table I] |
| LRP stage 1 | 13 pumps, 0.1 m³, 280 to 1 000 Pa | 1.0 g | [Schwenzer 2022, Table I] |
| LRP stage 2 | 9 pumps, 0.1 m³, 1 000 to 2 700 Pa | 2.0 g | [Schwenzer 2022, Table I] |
| LRP stage 3 | 9 pumps, 0.1 m³, 2 700 to 8 000 Pa | 5.7 g | [Schwenzer 2022, Table I] |
| LRP stage 4 | 6 pumps, 0.1 m³, 8 000 to 22 000 Pa | 10.7 g | [Schwenzer 2022, Table I] |
| LRP stage 5 | 3 pumps, 0.1 m³, 22 000 to 75 000 Pa | 17.2 g | [Schwenzer 2022, Table I] |
| LRP stage 6 | 3 pumps, 0.1 m³, 75 000 to 95 000 Pa | 30.2 g | [Schwenzer 2022, Table I] |
| tritium in mercury | concentration found in mercury used 25 years in Sprengel pumps; judged negligible | 8.5 µCi/kg; under 1 µg T2 per ton of mercury | [Giegerich 2016, Sec. 4.5] |
| τ_vp | single vacuum pump residence time in L0 models (primary and secondary together) | 600 s | [Meschini 2023, Table 4] |

Derived checks (own arithmetic): the six ring pump stages sum to 66.8 g and the booster adds 1.2 g, so the secondary pumps hold about 68 g of the 76 to 78 g quoted for all torus vacuum pumps. At 0.57 g/s tritium throughput this is a residence time near two minutes. The last two stages hold 70 % of it, because hold-up scales with pressure. The stage 6 entry reproduces from the hold-up formula: 3 × 0.1 m³ × 85 000 Pa at 300 K is 10.2 mol of gas, 49 % T2, 30.2 g.

What it shows that a residence time cannot: inventory set by pressure level and pump volume rather than by flow, the pressure staircase through the train, the response of the ring lines during dwell (including the bypass that keeps the pumps loaded), and the pulsed load passed on to exhaust processing.

Main limitation: constant speed and unlimited compression per unit. Ultimate pressure, speed roll-off and mercury vapour are ignored; tritium dissolved in mercury is negligible [Giegerich 2016, Sec. 4.5]. Pump numbers and volumes are preliminary [Schwenzer 2022].

#### The same relations in Python

```python title="Interstage balance and stage hold-up as functions"
import numpy as np

R = 8.314  # gas constant [J/mol/K]
M_T2 = 6.032e-3  # molar mass of T2 [kg/mol]


def volume_rate(p_up, s_up, p_k, s_k, volume, temperature, bypass=0.0):
    """dp_k/dt of the volume between two stages [Pa/s]."""
    flow = (s_up * p_up - s_k * p_k) / (R * temperature) + bypass  # [mol/s]
    return flow * R * temperature / volume


def stage_speed(n, speed):
    """Speed of n pumps in parallel [m3/s]."""
    return n * speed


def stage_holdup(n, v_pump, p_in, p_out, temperature, x_t2, molar_mass=M_T2):
    """Gaseous T2 in a stage at the mean of inlet and outlet pressure [kg]."""
    moles = n * v_pump * 0.5 * (p_in + p_out) / (R * temperature)
    return moles * x_t2 * molar_mass


# EU-DEMO stages (pumps, inlet and outlet pressure [Pa]), 0.1 m3 each, 300 K, 49 % T2
stages = {
    "booster": (54, 105, 280),
    "LRP 1": (13, 280, 1_000),
    "LRP 2": (9, 1_000, 2_700),
    "LRP 3": (9, 2_700, 8_000),
    "LRP 4": (6, 8_000, 22_000),
    "LRP 5": (3, 22_000, 75_000),
    "LRP 6": (3, 75_000, 95_000),
}
holdups = {
    k: stage_holdup(n, 0.1, pi, po, 300, 0.49) * 1e3
    for k, (n, pi, po) in stages.items()
}
print({k: round(v, 1) for k, v in holdups.items()})
print(f"{sum(holdups.values()):.0f} g")
```

The hold-up formula reproduces every row of [Schwenzer 2022, Table I], from 1.2 g in the booster pumps to 30.2 g in stage 6, and 68 g in all.

#### As a PathSim block

`LiquidRingPumpCascade` keeps two of the interstage volumes, the ring line and the transfer line. Its states are the amounts of H, D, T, He and impurities in each. Stages 1 to 3 pump the ring line into the transfer line and stages 4 to 6 pump the transfer line out, each at a constant speed and in proportion to the concentration of each species. It differs from the equations above in three ways:

- the pumps hold no gas, so the stage hold-up above (the 68 g) is not in the block; its inventory is the tritium in the two lines;
- the dwell bypass is a throttle $(1 - p_{\min}/p_r)^+$ on the flow of the first stages, so the ring pressure relaxes towards $p_{\min}$ (own construction in the block), in place of a bypass flow $F_{k,\mathrm{bypass}}$;
- the intermediate stage volumes are not resolved.

With the recycle-loop data of [Schwenzer 2024, Table A.1] and an illustrative feed of 0.57 g/s of tritium with as much deuterium, the ring line settles at 494 Pa and the two lines hold 37 g of tritium.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import LiquidRingPumpCascade

# direct recycling loop of Schwenzer 2024 Table A.1
cascade = LiquidRingPumpCascade(
    ring_volume=52.5,
    transfer_volume=5.4,
    ring_pumping_speed=1.197,
    transfer_pumping_speed=0.532,
    temperature=300.0,
    minimum_ring_pressure=100.0,
    initial_value=[0.0] * 10,
)
# 0.57 g/s of tritium with as much deuterium, as atoms [mol/s]; no He or impurities
n_t = 0.57e-3 / 3.016e-3
feed = [0.0, n_t, n_t, 0.0, 0.0]
sources = [Constant(value) for value in feed]
scope = Scope(labels=["p_ring", "inventory"])

sim = Simulation(
    blocks=[*sources, cascade, scope],
    connections=[
        *[Connection(src, cascade[i]) for i, src in enumerate(sources)],
        Connection(cascade["p_ring"], scope[0]),
        Connection(cascade["inventory"], scope[1]),
    ],
    dt=1.0,
    log=False,
)
sim.run(600)

time, (p_ring, inventory) = scope.read()
print(f"{p_ring[-1]:.0f} Pa, {inventory[-1] * 3.016:.0f} g")
```

::block{name=LiquidRingPumpCascade}

#### Built or operated

- A mercury liquid ring pump had never been built before the EU-DEMO programme; the THESEUS facility at KIT was built to test mercury pumps, with a dedicated mercury laboratory next to it [Day 2022, Sec. 4.4.2].
- The first mercury ring pump in THESEUS, compressing nitrogen against atmosphere in 2013, reached an ultimate pressure of 6 hPa at an average speed of 98.8 m³/h, and 0.65 hPa with its outlet held near 15 hPa. A 2015 campaign gave inlet pressures about ten times higher and speeds 3 to 10 times lower. The liquid-nitrogen mercury trap downstream worked only up to 7.2 m³/h (stp) [Giegerich 2017, Secs. 3.4 and 4.2].
- KIT built a tritium-compatible mechanical pump train (MTPS) of a mercury booster pump and two mercury liquid ring pumps in series, designed with Hermetic Pumpen. It ran for about 100 h in THESEUS up to June 2021; a test in the 2021 JET D-T campaign was planned but did not happen [Day 2022, Sec. 4.4.2].
- No tritium operation of a mercury ring pump train was found.

#### Further reading

- [Giegerich 2014]: the KALPUREX process, which places the liquid ring pumps in the torus pumping train.
- [Giegerich 2016]: KIT thesis on continuous pumping for fusion, with the pump selection and the ring pump tests.
- [Day 2022]: the EU-DEMO vacuum and fuel cycle design and the MTPS results.
- [Teichmann 2024]: performance of the inner-loop high-vacuum pumping that the ring pumps back.
- [Schwenzer 2022]: the stage-by-stage tritium inventory of the EU-DEMO pump train.

## Unverified leads

- T. Giegerich, C. Day, "Conceptuation of a continuously working vacuum pump train for fusion power plants", Fusion Engineering and Design 88 (2013) 2206-2209: seen as reference 55 of Meschini 2023; not opened.
- T. Giegerich et al., "Advanced design of the Mechanical Tritium Pumping System for JET DTE2", Fusion Engineering and Design 109-111 (2016) 359, DOI 10.1016/j.fusengdes.2016.02.098: reference list only; a source for all-metal mechanical pump data.
- Mercury vapour carry-over and its effect on downstream systems were not quantified in the sources read. The mercury solubility figures in Giegerich 2016 (8.5 µCi/kg, 8.8e-11 mass%, under 1 µg per ton) are consistent with each other.
- The interstage pressures in Schwenzer 2022 Table I come from a preliminary configuration attributed there to a KALPUREX test stand; the cited source (reference 11 of that paper) appears mismatched in the reference list, so the origin of the per-pump speeds is unclear.

## References

- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Giegerich 2016] T. Giegerich, "Novel vacuum pumping concepts for fusion power plants", dissertation, Karlsruhe Institute of Technology, 2016. https://doi.org/10.5445/IR/1000056126
- [Giegerich 2014] T. Giegerich, C. Day, "The KALPUREX-process - A new vacuum pumping process for exhaust gases in fusion power plants", Fusion Engineering and Design 89 (2014) 1476. https://doi.org/10.1016/j.fusengdes.2014.03.082 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679 (context for the backing-pump interface; eq. 8 read)
- [Giegerich 2017] T. Giegerich, C. Day, M. Jäger, "Mercury ring pump proof-of-principle testing in the THESEUS facility", Fusion Engineering and Design 124 (2017) 809-813. https://doi.org/10.1016/j.fusengdes.2017.03.119 (full text read)
