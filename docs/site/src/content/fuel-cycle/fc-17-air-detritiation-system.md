---
id: FC-17
title: "Air detritiation system"
aka: "room and building atmosphere"
order: 170
status: notes
summary: "This system cleans the air of a room or building after tritium has leaked into it. The room is the last confinement barrier, so its atmosphere must be recoverable."
receives: "Contaminated air of a room or building after a release"
sends: "Cleaned air back to the room or to the stack (FC-18); collected tritiated water to water detritiation (FC-15)"
technologies:
  - key: A
    name: "Well-mixed room with recirculating clean-up"
    anchor: model-a-well-mixed-room-with-recirculating-clean-up
    how: "One mixed air volume is drawn through a detritiation unit of fixed single-pass efficiency."
    reported: "Over 99.9 % single-pass collection by the TSTA room air clean-up system, in tests without tritium (measurement)."
    blocks: []
  - key: B
    name: "Room with HT to HTO conversion and wall soaking"
    anchor: model-b-room-with-ht-to-hto-conversion-and-wall-soaking-recommended
    how: "HT in the air converts to HTO, and both soak into the wall paint and come back out, which gives the clean-up a long tail."
    reported: "Residual wall contamination in a 12 m3 caisson depended on initial humidity and was removed quickly by adding water vapour (measurement)."
    blocks: ["AirDetritiationRoom"]
---
## What it is

This system cleans the air of a room or building after tritium has leaked into it. The room is the last confinement barrier, so its atmosphere must be recoverable [Kobayashi 2002]. The aim is to bring the air back below the occupancy limit and to limit what reaches the stack.

Room air is drawn through blowers, catalytic recombiners and molecular sieve dryers, the same hardware as for vent detritiation, and returned to the room or sent to the stack; tritiated water goes to water detritiation [ITER PDD 2001, 3.1]. In ITER's 2001 design a standby system of 4500 m3/h serves the tokamak and tritium buildings [ITER PDD 2001, 3.1]. At TSTA an emergency clean-up system served a 3000 m3 test cell [Carlson 1985, abstract; Carlson 1997, abstract].

What differs is the physics of the room. Released HT slowly converts to HTO, and HTO soaks into paint, concrete and other surfaces and outgasses for days, so the air concentration has a long tail [Holland 1986, via TMAP8 val-2c; Kobayashi 2002].

## L1 model options

### Model A: Well-mixed room with recirculating clean-up

Idea: one perfectly mixed volume, a source term, and a detritiation unit that returns air cleaned by a fixed single-pass efficiency. This is own construction from a standard mixed-volume balance; no source gave it in this exact form.

State variables: `C` airborne tritium concentration (optionally one each for HT and HTO).

Room balance (own construction):

$$
V\,\frac{dC}{dt} = S(t) - \eta\,Q\,C - Q_{leak}\,C - \lambda_d\,V\,C
$$

::source[own construction]{status=own}

Single-pass efficiency from the unit's detritiation factor (definition):

$$
\eta = 1 - \frac{1}{\mathrm{DF}}
$$

::source[own construction]{status=own}

Clean-up time constant and decay after a puff release (solution of the balance with S = 0 and negligible leak and decay; for eta = 1 it is the integral of the ideal ventilation law of [Kobayashi 2002, Eq. 1]):

$$
C(t) = C_0\,\exp\!\left(-\frac{t}{\tau_c}\right), \qquad \tau_c = \frac{V}{\eta\,Q}
$$

::source[own construction, built on Kobayashi 2002 eq. 1]{status=own}

Tritium discharged to the stack through the unit (own construction):

$$
\dot{m}_{stack} = (1 - \eta)\,Q\,C
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `V` | room volume | 30 m3 glovebox; 12 m3 CATS caisson; 3000 m3 TSTA cell; 51 000 m3 ITER containment volume | [ITER PDD 2001, 3.1]; [Hayashi 2002, abstract]; [Carlson 1997, abstract]; [ITER PDD 2001, 3.1] |
| `Q` | clean-up flow | 150 m3/h glovebox ADS; 4500 m3/h standby ADS; 4500 m3/h hot cell ADS; 3000 m3/h standby vent DS | [ITER PDD 2001, 3.1] |
| `Q` (CATS) | ventilation in the confinement test | 50 m3/h | [Hayashi 2002, abstract] |
| `eta` | single-pass tritium collection | > 99.9 % (TSTA ETC, tests without tritium) | [Carlson 1985, abstract] |
| `DF` | standby atmosphere detritiation system, design | > 1e3 | [ITER PDD 2001, 3.1] |
| `Q_leak` | containment air leakage | 10 vol%/day at 2 bar(abs) | [ITER PDD 2001, 3.1] |
| `C_0` | release size examples | 1 Ci into 3000 m3 (TSTA); about 3 GBq into 12 m3 (CATS); 100 g in a 30 m3 glovebox (ITER design case) | [Carlson 1997, abstract]; [Hayashi 2002, abstract]; [ITER PDD 2001, 3.1] |
| occupancy limit | 1 DAC of HTO, 10 microSv/h unprotected | 3.1e5 Bq/m3 | [ITER PDD 2001, 5] |

Check against a design statement (own arithmetic): for the ITER glovebox, tau_c = 30/150 = 0.2 h, so 99.9 % removal takes 6.9 tau_c = 1.4 h. The design document says 99.9 % recovery "in a few hours" [ITER PDD 2001, 3.1].

What it shows that a residence time cannot: the clean-up time is set by V/Q and the unit efficiency, so room size and system capacity become design inputs. It also separates what is captured from what goes up the stack.

Main limitation: pure exponential decay. Real rooms show a slow tail from surfaces, and large rooms are not well mixed; CATS and TSTA results were compared with 3-D flow codes [Hayashi 2002, abstract; Carlson 1997, abstract].

#### The same relations in Python

```python title="Well-mixed room as functions"
import numpy as np


def room_rate(c, source, eta, q, q_leak, vol, lam_d=0.0):
    """Well-mixed room balance, dC/dt [mol/m3/s]."""
    return (source - eta * q * c - q_leak * c - lam_d * vol * c) / vol


def cleanup_time(vol, eta, q):
    """Clean-up time constant tau_c = V / (eta Q) [s]."""
    return vol / (eta * q)


def stack_rate(c, eta, q):
    """Tritium sent to the stack through the unit, (1 - eta) Q C [mol/s]."""
    return (1 - eta) * q * c


# ITER glovebox: 30 m3 cleaned at 150 m3/h by a unit of DF 1e3
tau_c = cleanup_time(30.0, 1 - 1e-3, 150.0 / 3600)
print(
    f"tau_c = {tau_c / 3600:.2f} h, 99.9 % removed after {np.log(1e3) * tau_c / 3600:.1f} h"
)
```

#### As a PathSim block

No block implements Model A on its own. `AirDetritiationRoom` (Model B) with no walls and no conversion comes close, with one difference: its clean-up unit draws $Q C$ out of the room, recovers $\eta Q C$ and exhausts the rest, so its time constant is $V / Q$ rather than $V / (\eta Q)$. For $\eta$ near one the two agree.

#### Built or operated

- TSTA, Los Alamos: the room air tritium removal system for the 3000 m3 test cell collected over 99.9 % in a single pass in tests without tritium [Carlson 1985, abstract only]. A later study followed a 1 Ci release into the cell [Carlson 1997, abstract only].
- JET torus hall: ventilation at one air change per day held tritium from permeation at about 0.3 MBq/m3, close to 80 % HTO, with routine stack discharges of 10 GBq/day [Patel 1999]. For a 1997 neutral beam injector repair the exhaust detritiation system ventilated the work enclosure, with suited entries at up to 100 DAC [Patel 1999].

#### Further reading

- [Carlson 1985]: operation of the TSTA room air clean-up system.
- [Patel 1999]: room and enclosure tritium levels, ventilation and detritiation during JET tritium operation.
- [Edao 2019]: a scrubber column for the ITER room atmosphere detritiation system, tested at 1/5 scale.

### Model B: Room with HT to HTO conversion and wall soaking (recommended)

Idea: the Holland and Jalbert test-cell model, as documented in the TMAP8 validation case val-2c. The air is well mixed, T2 and HT convert to HTO, and both elemental and oxide forms dissolve into the wall paint and come back out. For L1 the paint diffusion is lumped into one wall node per species.

State variables: air concentrations of T2, HT, HTO (and H2O); wall concentrations of the same species.

Gas-phase conversion rates [Simon 2025, eqs. 69, 70; also TMAP8 val-2c, after Holland 1986]:

$$
K_1 = 2\,K^0\,c_{T_2}\,\left(2\,c_{T_2} + c_{HT} + c_{HTO}\right)
$$

::source[Simon 2025, eq. 69]{status=verified}

$$
K_2 = K^0\,c_{HT}\,\left(2\,c_{T_2} + c_{HT} + c_{HTO}\right)
$$

::source[Simon 2025, eq. 70]{status=verified}

Air balances with purge or clean-up flow f [Simon 2025, eqs. 71-73; also TMAP8 val-2c]:

$$
\frac{dc_{T_2}}{dt} = -K_1 - \frac{f}{V}\,c_{T_2}
$$

::source[Simon 2025, eq. 71]{status=verified}

$$
\frac{dc_{HT}}{dt} = K_1 - K_2 - \frac{f}{V}\,c_{HT}
$$

::source[Simon 2025, eq. 72]{status=verified}

$$
\frac{dc_{HTO}}{dt} = K_1 + K_2 - \frac{f}{V}\,c_{HTO}
$$

::source[Simon 2025, eq. 73]{status=verified}

Diffusion in the paint layer, shown for HTO [Simon 2025, eq. 77; also TMAP8 val-2c]:

$$
\frac{\partial c_{HTO}}{\partial t} = \nabla\cdot\left(D^{w}\,\nabla c_{HTO}\right)
$$

::source[Simon 2025, eq. 77]{status=verified}

Sorption equilibrium at the air/paint interface: Henry's law, with the paint concentration equal to the solubility K_S times the partial pressure of the species in the air, $p_i = c_{i,enclosure} R T$ for an ideal gas. [Simon 2025, Eq. 10] prints Henry's law this way round (P = C/S, rearranged here). The val-2c section of the same paper [Simon 2025, Eq. 79] and the [TMAP8 val-2c] page print $c_{i,enclosure} = K_S c_{i,paint} R T$, with the two concentrations swapped. The val-2c input file and the InterfaceSorption kernel it calls impose $c_{i,paint} = K_S (c_{i,enclosure} R T)$, which is also what the solubility units (1/m3/Pa) imply, so Eq. 79 is read as a typesetting slip:

$$
c_{i,paint} = K_S\,p_i
$$

::source[Simon 2025, eq. 10, rearranged]{status=verified}

Lumped wall node replacing the diffusion equation (own construction; linear driving force with the slab estimate k = 3D/l^2; `c_i^{eq}` is the paint concentration in equilibrium with the air from the sorption law above; this term is also added, with opposite sign and scaled by A l / V, to the air balance):

$$
\frac{d\bar{c}_{i,paint}}{dt} = \frac{3\,D_i}{l^2}\,\left(c_{i}^{eq} - \bar{c}_{i,paint}\right)
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `V` | enclosure volume | 0.96 m3 | [TMAP8 val-2c, from Holland 1986] |
| `f` | purge flow | 0.54 m3/h | [TMAP8 val-2c, from Holland 1986] |
| `l` | paint thickness | 0.16 mm (0.1 to 0.2) | [TMAP8 val-2c, from Holland 1986] |
| initial T2 | released inventory per volume | 10 Ci/m3 | [TMAP8 val-2c, from Holland 1986] |
| `T` | temperature | 303 K | [TMAP8 val-2c, from Holland 1986] |
| purge humidity | ambient air, 20 % relative humidity | 714 Pa water | [TMAP8 val-2c] |
| `K^0` | conversion rate constant | 2.0e-10 m3/Ci/s (TMAP4 value); 2.8e-11 after calibration | [TMAP8 val-2c] |
| `D^e` | diffusivity of T2, HT in paint | 4.0e-12 m2/s | [TMAP8 val-2c, from Holland 1986] |
| `D^w` | diffusivity of HTO, H2O in paint | 1.0e-14 m2/s (1.7e-14 calibrated) | [TMAP8 val-2c] |
| `K_S^e` | solubility of elemental species in paint | 4.0e19 1/m3/Pa (TMAP4 value); 2.5e16 calibrated | [TMAP8 val-2c] |
| `K_S^w` | solubility of water species in paint | 6.0e24 1/m3/Pa (TMAP4 value); 9.9e20 calibrated | [TMAP8 val-2c] |
| tail check | hot cell from 500 DAC to 1 DAC at full ADS capacity | about 5 days, limited by wall decontamination | [ITER PDD 2001, 3.1] |
| source check | divertor cassette outgassing in hot cell | about 18 Ci/h, giving 500 DAC = 1.6e8 Bq/m3 | [ITER PDD 2001, 3.1] |

Timescales (own arithmetic from the table): l^2/D is about 1.8 h for elemental tritium and about 30 days for HTO. The air exchange time V/f in the experiment is 1.8 h. So HTO soaking, not ventilation, controls the tail.

What it shows that a residence time cannot: the two-slope clean-up curve, the rise and fall of HTO from an HT release, and re-contamination of the air after the system is switched off. It also gives the chemical form sent to the detritiation unit and the residual wall inventory. Humidity matters: CATS tests found the residual wall contamination depended on initial humidity, and that adding water vapour stripped it quickly [Kobayashi 2002].

Main limitation: the solubilities and K^0 had to be recalibrated by orders of magnitude to fit one small experiment, and the fit error is still tens of percent [TMAP8 val-2c]. Surface parameters are material specific; one study ranked residual contamination as linoleum, epoxy, acrylic, butyl rubber, then stainless steel (search snippet, source not identified). The one-node wall cannot resolve the early fast uptake.

#### The same relations in Python

```python title="Room conversion and wall node as functions"
def conversion_rates(c_t2, c_ht, c_hto, k0):
    """T2 and HT conversion rates K1, K2 [Ci/m3/s for K0 in m3/Ci/s]."""
    total = 2 * c_t2 + c_ht + c_hto
    return 2 * k0 * c_t2 * total, k0 * c_ht * total


def air_rates(c_t2, c_ht, c_hto, k0, f, vol):
    """Air balances of T2, HT and HTO with purge flow f [Ci/m3/s]."""
    k1, k2 = conversion_rates(c_t2, c_ht, c_hto, k0)
    out = f / vol
    return -k1 - out * c_t2, k1 - k2 - out * c_ht, k1 + k2 - out * c_hto


def wall_rate(c_wall, c_eq, d, thickness):
    """Lumped paint node, linear driving force with k = 3 D / l^2 (own construction)."""
    return 3 * d / thickness**2 * (c_eq - c_wall)


# Holland test cell: 10 Ci/m3 of T2, calibrated K0 = 2.8e-11 m3/Ci/s, l = 0.16 mm
_, _, hto_rate = air_rates(10.0, 0.0, 0.0, 2.8e-11, 0.0, 0.96)
l = 0.16e-3
print(
    f"HTO formed {hto_rate * 3600 / 10:.0e} of the T2 per hour; "
    f"l^2/D = {l**2 / 4e-12 / 3600:.1f} h (HT), {l**2 / 1e-14 / 86400:.0f} d (HTO)"
)
```

With the calibrated rate constant only 4e-6 of the T2 converts to HTO per hour at the start, slow against the 1.8 h air exchange time of the cell (own arithmetic).

#### As a PathSim block

`AirDetritiationRoom` holds HT and HTO in the air and in one lumped paint node each, and differs from the equations above in four ways. T2 is folded into HT, so there is no T2 or H2O species and the conversion is $K_2$ with $c_{T_2} = 0$. The paint node uses the linear driving force above, with the paint concentration in equilibrium taken as $K_i c_i$ and $K_i = S R T$, as in the sorption law above and in the TMAP8 val-2c input file. The clean-up flow is an input, drawn out of the room as in Model A's block note. Leak and decay are losses.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import AirDetritiationRoom

CI_PER_MOL, RT = 2.9e4, 8.314 * 303.0
room = AirDetritiationRoom(
    volume=0.96,
    leak_rate=0.0,
    cleanup_efficiency=1.0,
    conversion_rate_constant=2.833e-11 * CI_PER_MOL,  # [m3/mol/s]
    wall_area=5.8,  # illustrative, inside of a 0.96 m3 cube [m2]
    wall_thickness=l,
    diffusivity_ht=4.0e-12,
    diffusivity_hto=1.7e-14,
    partition_ht=2.5e16 / 6.022e23 * RT,  # calibrated solubilities times RT [-]
    partition_hto=9.9e20 / 6.022e23 * RT,
    decay_constant=1.78e-9,
    initial_ht=0.0,
    initial_hto=10.0 * 0.96 / CI_PER_MOL,  # a puff of 10 Ci/m3 as HTO [mol]
)
zero, purge = Constant(0.0), Constant(0.54 / 3600)  # purge flow [m3/s]
scope = Scope(labels=["inventory"])
links = [
    Connection(zero, room["source_ht"]),
    Connection(zero, room["source_hto"]),
    Connection(purge, room["cleanup_flow"]),
    Connection(room["inventory"], scope[0]),
]
sim = Simulation([zero, purge, room, scope], links, dt=60.0, log=False)
sim.run(3 * 86400.0)

time, (inventory,) = scope.read()
print(
    f"left after 3 days: {inventory[-1] / inventory[0]:.1e}, purge alone {np.exp(-72 / 1.78):.0e}"
)
```

Three days after an HTO puff, 3e-5 of it is still in the cell, held in the paint; the purge alone would leave 3e-18. The wall area is illustrative.

::block{name=AirDetritiationRoom}

#### Built or operated

- CATS caisson, Tritium Process Laboratory, JAERI: a 12 m3 gas-tight box with releases of about 3 GBq at 50 m3/h ventilation [Hayashi 2002, abstract only]. Residual wall contamination depended on the initial humidity and was removed quickly by adding water vapour [Kobayashi 2002].
- The Holland and Jalbert test cell, 0.96 m3 with painted walls and a 0.54 m3/h purge, is the data set this model was fitted to [TMAP8 val-2c].
- ITER design: a hot cell needs about 5 days to go from 500 DAC to 1 DAC at full system capacity, limited by wall decontamination [ITER PDD 2001, 3.1]. This is a design estimate, not a measurement.

#### Further reading

- [Kobayashi 2002]: CATS experiments and an analytical room model with HTO adsorption on walls.
- [Hayashi 2002]: confinement demonstration with the CATS caisson.
- [Simon 2025]: the TMAP8 test cell case with recalibrated parameters.
- [Carlson 1997]: a tritium release into the TSTA experimental area compared with flow calculations.

Recommendation: start with Model B in its lumped form, because the surface tail is the feature that decides re-entry time and Model A is recovered by setting the wall terms to zero.

## Unverified leads

- [Kobayashi 2002] has an analytical room model with HTO adsorption and desorption on the wall that "agreed well" with CATS data. Its Eq. 2 adds a Freundlich adsorption term (exponent 0.53) and a desorption term for water vapour on the stainless steel wall to the ventilation law. The full text is now read, but that equation and its rate constants are not reproduced on this page yet. It is probably the best single-node surface model to adopt in place of the linear driving force term used here.
- TSTA clean-up performance: a search summary said the test cell air was brought below one DAC in about 260 min. The number could not be tied to a specific paper.
- The TMAP8 page cites "Simon 2025" for the updated and calibrated case and TMAP4/TMAP7 verification reports (EGG-FSP-10347, 1992; INEEL/EXT-04-01657, 2008). [Simon 2025] is now read and prints the equations above in its section 4.3. Both reports were opened: their val-2c sections print only the two reaction formulae and no rate equations. The parameter values in the table were not rechecked against [Simon 2025].
- Paint sorption data: Ono, Tanaka, Yamawaki, "Sorption and desorption of tritiated water on paints" (OSTI record 5129933), and an HTO diffusivity in epoxy paint of 1.0e-16 m2/s quoted in a 2013 Fusion Science and Technology conference paper. Both seen as search summaries only.
- Munakata et al. 2010 (CATS release of about 17 GBq with an object in the vessel) and Haange et al., Fusion Technology 1995, on ITER atmosphere detritiation design. Seen as search summaries only.
- [Simon 2025, eq. 79] and the TMAP8 val-2c page print the sorption law with paint and enclosure concentrations swapped; the input file (test/tests/val-2c/val-2c_base.i, InterfaceSorption with the paint concentration as variable and the enclosure concentration as neighbour) puts the solubility on the gas side, as the page now does.
- HT oxidation in room air is often described as slow and partly radiolytic. No rate other than the K^0 above was verified.

## References

- [Carlson 1985] Carlson R.V., Damiano F.A., Binning K.E., "Operation of the Room Air Tritium Removal System at the Tritium Systems Test Assembly", Fusion Technology 8(2), 2190-2195, 1985. https://doi.org/10.13182/FST85-A24607 (abstract only)
- [Carlson 1997] Carlson R., Willms S., Hayashi T., O'hira S., Okuno K., "Study of Tritium Released into the Tritium System Test Assembly Experimental Area", abstract, 17th IEEE/NPSS Symposium on Fusion Engineering (SOFE), 1997. https://aries.pppl.gov/LIB/MEETINGS/9710-SOFE97/ABS/carlson.html (abstract only; conference name inferred from the URL)
- [Edao 2019] Edao Y., Kurata R., Iwai Y., Isobe K., Yamanishi T., Hayashi T., Willms S., "Qualification tests for detritiation to validate scrubber column technology for use at ITER DS with a pilot-scale scrubber column", 12th International Conference on Tritium Science and Technology (Tritium 2019), 2019. https://repo.qst.go.jp/records/78370 (abstract only)
- [Hayashi 2002] Hayashi T., Kobayashi K., Iwai Y., Asanuma N., O'hira S., Nishi M.F., "Tritium Confinement Demonstration Using Caisson Assembly for Tritium Safety Study at TPL/JAERI", Fusion Science and Technology 41(3), 647-651, 2002. https://doi.org/10.13182/FST02-A22667 (abstract only)
- [Holland 1986] Holland D.F., Jalbert R.A., "A model for tritium concentration following tritium release into a test cell and subsequent operation of an atmospheric cleanup system", Proc. 11th Symposium on Fusion Engineering, Austin TX, IEEE Cat. No. CH2251-7, Vol. 1, 638-643, 1986. Not opened; bibliographic data from the TMAP8 bibliography file, https://github.com/idaholab/TMAP8/blob/main/doc/content/bib/tmap8.bib
- [ITER PDD 2001, 3.1] ITER, "Plant Description Document, Chapter 3.1 Tritium Plant and Detritiation", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [ITER PDD 2001, 5] ITER, "Plant Description Document, Chapter 5 Safety", ITER G A0 FDR 1 01-07-13 R1.0, 2001. https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_5_Safety.pdf (full text read)
- [Kobayashi 2002] Kobayashi K., Hayashi T., Iwai Y., Asanuma N., Nishi M., "Tritium Behavior Study for Detritiation of Atmosphere in a Room", Fusion Science and Technology 41(3), 673-677, 2002. https://doi.org/10.13182/FST02-A22672 (full text read)
- [Patel 1999] Patel B., Campling D.C., Macheta P., Sandland K., Schofield P.A., "Health Physics Aspects of Tritium Operation at JET", preprint JET-P(99)05, submitted to Fusion Engineering and Design, 1999. https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP99005.pdf (full text read as preprint)
- [Simon 2025] Simon P.-C.A., Icenhour C.T., Singh G., Lindsay A.D., Bhave C.V., Yang L., Riet A.A., Che Y., Humrickhouse P., Shimada M., Calderoni P., "MOOSE-based Tritium Migration Analysis Program, Version 8 (TMAP8) for advanced open-source tritium transport and fuel cycle modeling", Fusion Engineering and Design 214, 114874, 2025. https://doi.org/10.1016/j.fusengdes.2025.114874 ; open copy https://www.osti.gov/servlets/purl/2567520 (full text read)
- [TMAP8 val-2c] TMAP8 documentation, "val-2c: Test Cell Release Experiment", Idaho National Laboratory. https://mooseframework.inl.gov/TMAP8/verification_and_validation/val-2c.html ; source read at https://github.com/idaholab/TMAP8/blob/main/doc/content/verification_and_validation/val-2c.md (full page source read); input file https://github.com/idaholab/TMAP8/blob/main/test/tests/val-2c/val-2c_base.i and kernel https://github.com/idaholab/TMAP8/blob/main/src/interfacekernels/InterfaceSorption.C read
