---
id: FC-3
title: "Fusion chamber pump"
aka: "torus vacuum pumping"
order: 30
status: notes
summary: "The torus pump removes the exhaust gas from the divertor region. It holds the neutral pressure during the burn so that helium ash is flushed out."
receives: "Neutral exhaust gas from the divertor at about 1 to 10 Pa (FC-1)"
sends: "Compressed gas to the secondary pumps (FC-9); with direct internal recycling, pure hydrogen isotopes to FC-4"
technologies:
  - key: A
    name: "Continuous pumping train (KALPUREX type)"
    anchor: model-a-gas-volume-network-with-effective-pumping-speed-continuous-pump-kalpurex-type
    how: "Metal foil pumps, mercury diffusion pumps and mercury liquid ring pumps run continuously, so the torus sees a constant effective speed."
    reported: "25 to 28 m³/s per port computed against 6.3 m³/s required (model); a mercury liquid ring pump measured 98.8 m³/h in proof-of-principle tests."
    blocks: ["ChamberPumpingVolume"]
  - key: B
    name: "Batch cryopumps with staggered regeneration (ITER type)"
    anchor: model-b-batch-cryopump-with-staggered-regeneration-iter-type
    how: "Charcoal panels at 4.5 K hold the gas until a warm-up releases it, and several pumps take turns."
    reported: "77 m³/s per ITER torus pump for hydrogen (Monte Carlo design value); an ITER-size panel pumped tritium at JET at about 6.5 m³/s."
    blocks: ["BatchCryopump"]
---
## What it is

The torus pump removes the exhaust gas from the divertor region. It holds the neutral pressure during the burn so that helium ash is flushed out. Between pulses it pumps the vessel down to a clean base pressure [Day 2022].

Neutral gas at about 1 to 10 Pa goes in: unburnt D and T, helium, seeding gases and impurities [Haertl 2022]. Compressed gas at a higher pressure goes out to the roughing pumps. With direct internal recycling, a second outlet carries pure hydrogen isotopes (see FC-4).

Two technology families exist. ITER uses cryosorption pumps that freeze gas onto charcoal-coated 4.5 K panels and must be warmed up to release it, so several pumps take turns [Giegerich 2016]. EU-DEMO plans the continuous KALPUREX train: metal foil pumps, then mercury vapour diffusion pumps, then mercury liquid ring pumps [Giegerich 2014; Day 2022].

## L1 model options

### Model A: Gas-volume network with effective pumping speed (continuous pump, KALPUREX type)

The pump is a throughput device with a constant effective pumping speed at its inlet, connected to gas volumes whose pressure follows from the ideal gas law. The KIT simulator models the whole vacuum system this way [Schwenzer 2024, Sec. 5.2.3]. The effective speed comes from capture coefficients and duct transmission probabilities [Teichmann 2024].

State variables: gas content (or pressure) per species in the torus volume and in each ring line or transfer line volume.

Pressure balance of the pumped isothermal torus volume during the dwell pump-down, with S_eff the effective speed per port and Q_dwell the gas load [Teichmann 2024, Eq. 8]:

$$
V\, \frac{dp}{dt} = -N_{\mathrm{ports}}\; S_{\mathrm{eff}}\; p + Q_{\mathrm{dwell}}
$$

::source[Teichmann 2024, eq. 8]{status=verified}

Stage speed from parallel pumps [Schwenzer 2024, Sec. 5.2.3]:

$$
S_{\mathrm{tot}} = n\, S
$$

::source[Schwenzer 2024, section 5.2.3]{status=verified}

Required effective speed per port during burn; it gives 6.3 m³/s from 188 Pa m³/s, 10 ports and 3 Pa [Teichmann 2024, Eq. 7]:

$$
S_{\mathrm{eff,port}} = \frac{Q_{\mathrm{INTL}}}{N_{\mathrm{ports}}\; p_{\mathrm{burn}}}
$$

::source[Teichmann 2024, eq. 7]{status=verified}

Capture coefficient: pumped particle flow over the kinetic wall flux onto the inlet area. This is the second equality of [Teichmann 2024, Eq. 1], with the factor 4 moved into the denominator:

$$
\varsigma = \frac{\dot N}{A_{\mathrm{in}}\; \dfrac{p_{\mathrm{in}}}{k_B T}\; \dfrac{v_{\mathrm{th}}}{4}}
$$

::source[Teichmann 2024, eq. 1]{status=verified}

Thermal velocity, from the symbol list of Eq. 1 [Teichmann 2024, Sec. II.A]:

$$
v_{\mathrm{th}} = \sqrt{\frac{8\, k_B\, T}{\pi\, m}}
$$

::source[Teichmann 2024, p. 400]{status=verified}

Pumping speed from capture coefficient, the first equality of [Teichmann 2024, Eq. 1] solved for S:

$$
S = \varsigma\; A_{\mathrm{in}}\; \frac{v_{\mathrm{th}}}{4}
$$

::source[Teichmann 2024, eq. 1]{status=verified}

Dwell pump-down time from the start pressure p_0 to the terminal pressure p_1, by integrating the pressure balance with constant gas load [Teichmann 2024, Eq. 9]:

$$
\Delta t = -\frac{V}{N_{\mathrm{ports}}\, S_{\mathrm{eff}}}\, \ln\!\left( \frac{p_1\, N_{\mathrm{ports}}\, S_{\mathrm{eff}} - Q_{\mathrm{dwell}}}{p_0\, N_{\mathrm{ports}}\, S_{\mathrm{eff}} - Q_{\mathrm{dwell}}} \right)
$$

::source[Teichmann 2024, eq. 9]{status=verified}

Largest gas load at which the terminal pressure can still be reached, from the steady state of the pressure balance [Teichmann 2024, Sec. IV.D]. Teichmann prints the same steady balance for the burn phase as the required speed S_eff,req = Q_INTL / (N_ports p_burn) [Teichmann 2024, Eq. 7]; here it is solved for the gas load, with the terminal pressure p_1 in place of p_burn:

$$
Q_{\mathrm{crit}} = N_{\mathrm{ports}}\; S_{\mathrm{eff}}\; p_1
$$

::source[Teichmann 2024, eq. 7]{status=verified}

Gaseous tritium hold-up of a pump stage, ideal gas at the mean of inlet and outlet pressure. [Schwenzer 2022, Sec. II.B] states the assumptions in words; the formula is written out here:

$$
m_T = n\; \frac{V_{\mathrm{pump}}\; \tfrac{1}{2}\left(p_{\mathrm{in}} + p_{\mathrm{out}}\right)}{R\, T}\; x_{T_2}\; M_{T_2}
$$

::source[own construction, built on Schwenzer 2022 section II.B]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| Q | torus throughput during burn | 430 Pa m³/s at 273.15 K (envelope 265 to 430; up to 450 in Haertl) | [Day 2022; Schwenzer 2022; Haertl 2022] |
| Q_INTL | flow left after 80 % direct recycling | 90 Pa m³/s at 273.15 K; 188 Pa m³/s at 570 K | [Teichmann 2024, Sec. IV.C] |
| p_burn | sub-divertor pressure during burn | 3 Pa assumed; 1 to 10 Pa indicative range | [Teichmann 2024; Haertl 2022] |
| p_1 | terminal dwell pressure | 2e-3 Pa | [Teichmann 2024, Sec. IV.D] |
| Δt target | dwell pump-down time | under 600 s | [Teichmann 2024; Day 2022] |
| V | torus volume | about 6400 m³ (6000 m³ in the simulator) | [Teichmann 2024; Schwenzer 2024, Table A.1] |
| N_ports | pumping ports | 10 of 16 lower ports (±2) | [Schwenzer 2024, Sec. 3.1.4; Haertl 2022] |
| S_eff,port required | required effective speed per port, INTL train | 6.3 m³/s | [Teichmann 2024, Sec. IV.C] |
| S_eff,port achieved | hybrid-model result at 570 K, large-tube configurations B and D | about 28 and 25 m³/s | [Teichmann 2024, Sec. IV.C] |
| ς_eff | effective system capture coefficient for DT | 0.003 to 0.013 depending on configuration | [Teichmann 2024, Table IV] |
| ς_LDP | linear diffusion pump capture coefficient | 0.20 to 0.22 in burn (0.5 Pa inlet); 0.24 to 0.26 in dwell | [Teichmann 2024, Table III] |
| κ_LDP | diffusion pump compression ratio | about 17 in burn; about 4400 to 4800 in dwell | [Teichmann 2024, Table III] |
| S_LDP,stage | diffusion pump stage effective speed used in the simulator | 31.14 m³/s | [Schwenzer 2024, Table A.1] |
| V_ring | ring line volumes, DIRL / INTL | 52.5 m³ / 21.4 m³ | [Schwenzer 2024, Table A.1] |
| Q_outgas | first-wall protium outgassing, lower limit | 0.15 Pa m³/s at 573.15 K | [Day 2022; Teichmann 2024] |
| Q_crit | critical dwell gas load, configurations B and D | about 0.58 and 0.51 Pa m³/s | [Teichmann 2024, Sec. IV.D] |
| n, V_pump, LDP | diffusion pumps: number, volume, pressures | 18 pumps, 0.86 m³ each, 3 Pa to 105 Pa, 1.0 g tritium | [Schwenzer 2022, Table I] |
| T | gas temperature in mercury pumps | 300 K | [Schwenzer 2022, Sec. II.B] |
| x_T2 | tritium molar fraction in pumped gas | 0.49 | [Schwenzer 2022, Sec. II.B] |
| I_total | all torus vacuum pumps including foil pumps and ring pumps | 76 to 78 g tritium | [Schwenzer 2022, Sec. II.B] |
| τ_vp | residence time used by L0 models | 600 s | [Meschini 2023, Table 4] |

Pumping speed scales with the inverse square root of molecular mass, which makes the speed species dependent [Teichmann 2024, Sec. IV.C]. In the integrated train this is damped: the T2 to D2 difference in effective capture coefficient is at most 2.5 % [Teichmann 2024, Sec. IV.A].

What it shows that a residence time cannot: divertor pressure as a function of throughput, the 600 s pump-down and whether it is reached, the limit set by outgassing, species-dependent pumping (which feeds the TBE closure of FC-1), and an inventory that scales with pressure rather than with flow.

Main limitation: constant speed assumes free molecular flow; during burn the flow is transitional to viscous, so real speeds are likely higher [Teichmann 2024]. Capture coefficients come from Monte Carlo runs for one geometry.

#### The same relations in Python

```python title="Torus pumping relations as functions"
import numpy as np

R_GAS, K_B = 8.314462618, 1.380649e-23  # [J/mol/K], [J/K]


def required_port_speed(q_intl, n_ports, p_burn):
    """Effective speed per port needed during burn [m3/s]."""
    return q_intl / (n_ports * p_burn)


def thermal_velocity(t, m):
    """Mean thermal velocity of a molecule of mass m [m/s]."""
    return np.sqrt(8 * K_B * t / (np.pi * m))


def speed_from_capture(capture, area_in, t, m):
    """Pumping speed from a capture coefficient [m3/s]."""
    return capture * area_in * thermal_velocity(t, m) / 4


def pump_down_time(volume, n_ports, s_eff, p0, p1, q_dwell):
    """Dwell pump-down time from p0 to p1 at constant gas load [s]."""
    s = n_ports * s_eff
    return -volume / s * np.log((p1 * s - q_dwell) / (p0 * s - q_dwell))


def critical_gas_load(n_ports, s_eff, p1):
    """Largest gas load at which p1 can still be reached [Pa m3/s]."""
    return n_ports * s_eff * p1


def stage_tritium(n, v_pump, p_in, p_out, t, x_t2, m_t2=6.032e-3):
    """Gaseous tritium held in a pump stage [kg]."""
    return n * v_pump * 0.5 * (p_in + p_out) / (R_GAS * t) * x_t2 * m_t2


print(f"S_eff,port required: {required_port_speed(188, 10, 3):.1f} m3/s")
# configuration B: 28 m3/s per port, 6400 m3, 3 Pa to 2e-3 Pa against 0.15 Pa m3/s
print(f"pump-down: {pump_down_time(6400, 10, 28, 3, 2e-3, 0.15):.0f} s")
print(f"Q_crit: {critical_gas_load(10, 28, 2e-3):.2f} Pa m3/s")
print(f"diffusion pumps: {stage_tritium(18, 0.86, 3, 105, 300, 0.49) * 1e3:.1f} g T")
```

The required speed is 6.3 m³/s per port. With the 28 m³/s of configuration B the dwell pump-down takes 174 s, well inside the 600 s target, and the critical gas load is 0.56 Pa m³/s (about 0.58 in [Teichmann 2024, Sec. IV.D], from the unrounded speed). The 18 diffusion pumps hold 1.0 g of tritium, the value of [Schwenzer 2022, Table I].

#### As a PathSim block

`ChamberPumpingVolume` is the pumped volume of the pressure balance. Its states are the contents of H, D, T, He and impurities, counted as atoms; all are pumped at the same total speed $N_{\mathrm{ports}} S_{\mathrm{eff}}$, and the pressure counts the hydrogen isotopes as diatomic molecules. Summed over species, its balance is the pressure balance above, with the outgassing $Q_{\mathrm{dwell}}$ entering as protium in Pa m³/s. It has one volume, not the network of ring lines and transfer lines, and no species-dependent speed.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import ChamberPumpingVolume

d2_t2 = (
    3 * 6400 / (R_GAS * 570)
)  # molecules at 3 Pa, so this many D atoms and T atoms [mol]
torus = ChamberPumpingVolume(
    volume=6400,
    temperature=570,
    n_ports=10,
    pumping_speed=28,
    initial_value=[0, d2_t2, d2_t2, 0, 0],
)
sources = [Constant(0.0) for _ in range(5)] + [
    Constant(0.15)
]  # species, then outgassing
scope = Scope(labels=["pressure"])

sim = Simulation(
    blocks=[*sources, torus, scope],
    connections=[Connection(src, torus[i]) for i, src in enumerate(sources)]
    + [Connection(torus["pressure"], scope[0])],
    dt=0.5,
    log=False,
)
sim.run(400)

time, (pressure,) = scope.read()
print(f"{time[np.argmax(pressure < 2e-3)]:.0f} s")  # 174 s, as the closed form
```

::block{name=ChamberPumpingVolume}

#### Built or operated

- KIT built the THESEUS facility to test DEMO-relevant primary and roughing pumps, with hydrogen and mercury operation [Giegerich 2016, Sec. 5.3.3].
- A mercury-adapted commercial liquid ring pump ran for more than 60 h in two campaigns (2013 and 2015) in THESEUS. In the first pump-down with nitrogen it reached 6 hPa within some ten seconds at an average speed of 98.8 m³/h, and 0.65 hPa with a backing pump at about 15 hPa on its outlet [Giegerich 2017, Sec. 3]. Below a pressure difference of 250 hPa across the pump, the mercury flow through the heat exchanger stops and the pump overheats, so the second stage of a two-stage train needs a cooling jacket [Giegerich 2017, Sec. 4].
- Superpermeation, the principle of the metal foil pump, was shown with several foil materials in the HERMES and HERMESplus experiments at KIT [Peters 2020].
- Mercury was the first working fluid of diffusion pumps [Giegerich 2017, Sec. 1]. No integrated KALPUREX train has been operated, and the linear diffusion pump values on this page come from Monte Carlo models [Teichmann 2024].

#### Further reading

- [Giegerich 2014]: the KALPUREX process, a continuous pumping train with mercury pumps and metal foil pumps.
- [Giegerich 2016]: the pump technology choices for DEMO, with the test facilities HERMES and THESEUS.
- [Giegerich 2017] T. Giegerich, C. Day, M. Jäger, "Mercury ring pump proof-of-principle testing in the THESEUS facility", Fusion Engineering and Design 124 (2017) 809-813. https://doi.org/10.1016/j.fusengdes.2017.03.119 (full text read; presented at SOFT 2016)
- [Peters 2020]: the metal foil pump and its superpermeation experiments.
- [Haertl 2022]: the pumping concept with direct internal recycling and the comparison with cryopumps.

### Model B: Batch cryopump with staggered regeneration (ITER type)

Each cryopump accumulates everything it pumps and releases it in a short regeneration. Several pumps are phased so that the torus sees near-constant speed. The CFTSIM-ITER fuel cycle code models the pumps this way: the inflow is divided uniformly among the pumps that are pumping, and the pump count and pumping time follow from the regeneration time [Busigin 1998, Sec. 3.4]. The pump count and the peak inventory below are published; the rate equations are own construction from the published cycle descriptions.

State variables: accumulated inventory I_k per pump (per species), and a mode per pump from a schedule (pumping, warm-up and release, cool-down).

Accumulation while pump k is pumping (own construction; pumped flow shared among the open pumps in proportion to their speeds). For equal speeds it is the uniform split of [Busigin 1998, Sec. 3.4], stated there in words, and the per-pump rate (0.1606 g/s)/4 that [Wykes 2005, p. 40] uses for four open ITER pumps:

$$
\frac{dI_{k,i}}{dt} = \frac{S_k}{\sum_{j \in \mathrm{open}} S_j}\; F_{i,\mathrm{exhaust}}
$$

::source[own construction]{status=own}

Release to the foreline during regeneration, here as a first-order desorption over the warm-up time (own construction). [Busigin 1998, Sec. 3.4] describes the pump-out in words as set by the pump volume and a constant backing pump speed, which would give this form with τ_rel = V_pump / S_back:

$$
\frac{dI_{k,i}}{dt} = -\frac{I_{k,i}}{\tau_{\mathrm{rel}}}
$$

::source[own construction, built on Busigin 1998 section 3.4]{status=own}

Speed seen by the torus (own construction):

$$
S_{\mathrm{torus}}(t) = \sum_{k \in \mathrm{open}(t)} S_{\mathrm{eff},k}
$$

::source[own construction]{status=own}

Peak tritium inventory of one pump for constant flow. [Wykes 2005, p. 40] bounds it for ITER as {0.1606/4} · (4 Δt) ≤ 38.3 g: the tritium flow of 0.1606 g/s shared by four open pumps, times a pumping phase of four staggering intervals Δt. The general form below, with symbols in place of the ITER numbers, is our generalisation of that bound:

$$
I_{k,\max} = \frac{\dot m_T}{N_{\mathrm{open}}}\; t_{\mathrm{pump}}
$$

::source[own construction, built on Wykes 2005, p. 40]{status=own}

Number of installed pumps from the pumping-to-regeneration time ratio. [Busigin 1998, Sec. 3.4] prints n_o = n_p − n_r pumps online and a pumping time t_o = t_r n_o / n_r per pump, with n_r pumps regenerating for t_r; eliminating n_r gives the total n_p. [Haertl 2022, Sec. 3.3.2] makes the same argument in words:

$$
N_{\mathrm{installed}} = N_{\mathrm{open}} \left( 1 + \frac{t_{\mathrm{regen}}}{t_{\mathrm{pump}}} \right)
$$

::source[Busigin 1998, p. 911, rearranged]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| N | ITER torus cryopumps | 6, on six direct pumping ports (reduced from 8) | [Giegerich 2016, Sec. 2.3.3, citing Pearce 2012; Day 2013, p. 618] |
| S_k | effective speed of one ITER torus pump with its duct bellows, Monte Carlo: H2 / D2 / T2 / He | 77 / 55 / 45 / 51 m³/s; at least 50 m³/s (D2) required | [Hauer 2007, Table 1 and Sec. 2.1] |
| t_pump, t_regen | ITER prototype pump: pumping time limited by the hydrogen and tritium inventory limits; total regeneration time with four pumping and four regenerating | 600 s; 600 s | [Hauer 2007, Sec. 5; Kalinine 2004, p. 185] |
| earlier ITER pattern | 8 pumps, 4 pumping and 4 regenerating, four regeneration stages of 150 s (cold helium recovery, warm-up, gas release, cool-down), one pump taken off-line every 150 s | as stated | [Kalinine 2004, p. 184; Wykes 2005, Table I] |
| T_panel, T_regen | sorption panel and partial regeneration temperature | 4.5 K; 80 to 100 K (at least 90 K in the prototype) | [Kalinine 2004, p. 185; Hauer 2007, Sec. 5] |
| I_limit | tritium administrative limit, all ITER torus cryopumps open to the vessel | 120 g | [Wykes 2005, Sec. I.B; Hauer 2007, Sec. 2.3] |
| deflagration limit | hydrogen per pump must stay below the amount giving 0.2 MPa on ignition: 3 g/m³ protium, 4.5 g/m³ tritium for 50:50 DT, in 8.5 m³ of free pump volume | 38.3 g tritium per pump | [Wykes 2005, Sec. I.B] |
| Δt | ITER staggering interval; largest value allowed by the 120 g limit / by the deflagration limit | 150 s; 298 s / 238 s | [Wykes 2005, Sec. I.B] |
| ITER pump panels | charcoal-coated 4.5 K panels per torus pump, both sides counted | 28 panels, 11.2 m² | [Hauer 2007, Sec. 3.3; Day 2005, Sec. II] |
| DEMO-1 primary cryopumps | residence time and tritium inventory extrapolated from ITER | 600 s, 280 g | [Day 2013, Table 1] |
| ITER throughput | average / peak | 200 / 400 Pa m³/s | [Haertl 2022, Sec. 3.3.4] |
| DEMO cryopump inventory | steady-state cryopump inventory for a 3 GW machine | order of 700 g | [Abdou 2021, Sec. 9.1] |
| DEMO cycle | pumping and regeneration times | 20 to 30 min each | [Abdou 2021, Sec. 9.1] |
| S, multi-stage DEMO cryopump | DSMC result, pressure dependent | 33 m³/s at 0.1 Pa up to 110 m³/s at 10 Pa | [Haertl 2022, Sec. 3.3.2] |
| t_pump : t_regen | DEMO multi-stage cryopump | 1/1 up to 1/3 | [Haertl 2022, Sec. 3.3.2] |
| N_open, DEMO | cryopumps pumping simultaneously | at least 8 | [Haertl 2022, Sec. 3.3.2] |
| cryoplant | ITER cryopumps: cooling at 4.5 K / electrical power | under 15 kW / up to 5 MW | [Haertl 2022, Sec. 3.3.4] |

What it shows that a residence time cannot: the sawtooth inventory, the pulsed gas load on the roughing pumps and tritium plant, the inventory limit as a constraint on the pumping time, and the count of installed pumps.

Main limitation: the accumulation and release equations are own construction. Speed loss with loading and temperature-staged release (which separates helium from hydrogen) are not included. Cycle times must be supplied.

#### The same relations in Python

```python title="Batch cryopump relations as functions"
def accumulation(f_exhaust, s_k, s_open):
    """dI_k/dt while pump k pumps: its share of the exhaust flow."""
    return s_k / sum(s_open) * f_exhaust


def release(i_k, tau_rel):
    """dI_k/dt during regeneration, first-order release."""
    return -i_k / tau_rel


def torus_speed(s_open):
    """Speed seen by the torus: sum over the open pumps [m3/s]."""
    return sum(s_open)


def peak_inventory(m_dot_t, n_open, t_pump):
    """Tritium held by one pump at the end of its pumping phase."""
    return m_dot_t / n_open * t_pump


def installed_pumps(n_open, t_regen, t_pump):
    """Pumps needed so that n_open are always pumping [-]."""
    return n_open * (1 + t_regen / t_pump)


# ITER pattern: 4 of 8 pumps open, 600 s pumping; 200 Pa m3/s taken as 50:50 DT
m_dot_t = 200 / (R_GAS * 273.15) * 3.016  # tritium [g/s]
print(f"peak per pump: {peak_inventory(m_dot_t, 4, 600):.0f} g")
print(
    f"DEMO, 8 open: {installed_pumps(8, 600, 600):.0f} to {installed_pumps(8, 1800, 600):.0f} pumps"
)
# Wykes 2005: 0.1606 g/s, 4 open pumps, 38.3 g per pump; pumping phase 4 dt
print(f"largest dt: {38.3 / (0.1606 / 4) / 4:.0f} s")
```

If the whole ITER average throughput were 50:50 DT, each pump would end its 600 s pumping phase holding 40 g of tritium. For EU-DEMO, eight open pumps with pumping-to-regeneration ratios of 1/1 to 1/3 need 16 to 32 installed pumps. The deflagration limit of 38.3 g per pump at the ITER fuelling rate allows a staggering interval of up to 238 s, the value of [Wykes 2005, p. 40].

#### As a PathSim block

`BatchCryopump` holds the tritium of each pump as its state. The pumps run the same cycle shifted by $1/n$ of the period, and scheduled events switch each pump between pumping and regenerating, so the solver steps onto every switch. Open pumps share the inflow equally, which is the accumulation above for equal speeds, and a regenerating pump releases with the time constant $\tau_{\mathrm{rel}}$, as above. The block tracks tritium only, not the speed seen by the torus, and splits the released tritium into a directly recycled part and an exhaust part, which the page does not.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import BatchCryopump

pumps = BatchCryopump(
    n_pumps=8,
    pumping_time=600,
    regeneration_time=600,
    release_time=60,
    dir_fraction=0.0,
    decay_constant=0.0,
    initial_value=0.0,
)
exhaust_t = Constant(m_dot_t / 3.016)  # [mol/s]
scope = Scope(labels=["max pump inventory"])

sim = Simulation(
    blocks=[exhaust_t, pumps, scope],
    connections=[
        Connection(exhaust_t, pumps),
        Connection(pumps["max_pump_inventory"], scope[0]),
    ],
    dt=5,
    log=False,
)
sim.run(3600)

time, (max_inventory,) = scope.read()
print(f"{max_inventory.max() * 3.016:.0f} g")  # 40 g, the peak above
```

::block{name=BatchCryopump}

#### Built or operated

- A model of the ITER torus cryopump was tested in the TIMO facility at FZK (now KIT); Monte Carlo speeds compared well with the speeds measured there in molecular flow [Hauer 2007, Sec. 4].
- A prototype cryosorption pump with one ITER-size panel (0.4 m² of charcoal coating, one of the 28 in an ITER torus pump) ran in the Active Gas Handling System at JET, first as a regular pump in the Trace Tritium Experiment and then in a dedicated campaign with tritium from a uranium bed. It pumped 4.8 g of T2 and 1.3 g of DT at about 6.5 m³/s for D2, T2 and DT, with a sticking coefficient for tritium close to one, and found no show-stoppers [Day 2005, Sec. IV.B and V].
- The ITER prototype torus cryopump was designed from these tests: eight pumps, four pumping and four regenerating, 600 s pumping and 600 s regeneration [Hauer 2007, Sec. 5].
- TIMO-2 at KIT measured pumping speeds on activated carbon at 6 K to 22 K for the three-stage DEMO cryopump, as a function of panel temperature, throughput and gas temperature. The speeds of D2, H2 and Ne fall quickly from 7 K to 12 K and slowly up to 22 K, so a hydrogen stage at about 20 K could be the better compromise, and hydrogen speed drops exponentially with the helium fraction of the gas [Scannapiego 2017, Sec. 3 and 4].

#### Further reading

- [Hauer 2007]: design of the ITER torus prototype cryopump and how its parameters follow from the system specification.
- [Giegerich 2016]: ITER cryopumps, their inventory and why DEMO moves to continuous pumps.
- [Haertl 2022]: the multi-stage DEMO cryopump option, its speeds and cycle times.
- [Scannapiego 2017]: charcoal adsorption measurements for cryopump design.
- [Kalinine 2004]: the cryogenic system behind fast regeneration of the ITER cryopumps.
- [Wykes 2005]: the inventory limits that bound the pumping time, and the staggered regeneration pattern of the eight ITER pumps.
- [Day 2005] C. Day, D. Brennan, P. Camp, H. S. Jensen, G. Jones, A. Mack, A. Miller, "Performance of ITER-relevant cryopump panels for tritiated gases", Fusion Science and Technology 48 (2005) 29-34. (full text read; DOI not shown on the copy held)
- [Busigin 1998]: the CFTSIM-ITER fuel cycle code and its cryopump model.

## Unverified leads

- Teichmann 2024 Eq. 1, 3, 7, 8 and 9 have been read in the paper. Eq. 4 (hybrid model) is not reproduced.
- The reduction of the ITER torus cryopumps from 8 to 6 is stated in Giegerich 2016 (citing R. J. H. Pearce et al., "Gas species, their evolution and segregation through the ITER vacuum systems", Vacuum 86 (2012) 1725-1730) and in Day 2013, p. 618; Pearce 2012 was not opened, and the pumping speed and cycle times of the 6-pump layout were not found in the sources read.
- C. Day et al., "R&D and design for the cryogenic and mechanical vacuum pumping systems of ITER", Vacuum 81 (2007) 738-747, is listed in Meschini 2023 as the cryopump reference; not opened.
- A 2016 SOFT abstract describes a dynamic model of the ITER torus subsystem with 6 cold valve boxes and staggered 100 K regeneration (https://indico.ipp.cas.cz/event/4/contributions/1243); seen only as a search hit.
- The multi-stage DEMO cryopump is described in C. Day and M. Scannapiego, "A multi-stage cryopump for fuel separation in the ..." (reference 34 of Day 2022, title truncated in the extracted text); not opened.
- A physical regeneration trigger would need the speed loss with loading. Day 2005 (Sec. IV.B) loaded one panel to 1500 Pa m³/m² per ITER cycle and to 2500 Pa m³/m² of tritium without a loss of tritium speed, and Day 2013 (p. 618) and Wykes 2005 state that the pump inventory is limited by safety rather than by sorbent capacity, so the schedule is the binding constraint.
- T. Giegerich et al., "Preliminary configuration of the torus vacuum pumping system installed in the DEMO lower port", Fusion Eng. Des. 146 (2019) 2180, DOI 10.1016/j.fusengdes.2019.03.147, seen in a reference list only.

## References

- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Giegerich 2016] T. Giegerich, "Novel vacuum pumping concepts for fusion power plants", dissertation, Karlsruhe Institute of Technology, 2016. https://doi.org/10.5445/IR/1000056126
- [Giegerich 2014] T. Giegerich, C. Day, "The KALPUREX-process - A new vacuum pumping process for exhaust gases in fusion power plants", Fusion Engineering and Design 89 (2014) 1476. https://doi.org/10.1016/j.fusengdes.2014.03.082 (full text read)
- [Kalinine 2004] V. Kalinine, R. Haange, N. Shatil, F. Millet, L. Guillemet, M. Wykes, C. Day, A. Mack, "Cryogenic Subsystem to Provide for Nominal Operation and Fast Regeneration of the ITER Primary Cryo-sorption Vacuum Pumps", AIP Conference Proceedings 710 (2004) 184-191. https://doi.org/10.1063/1.1774681 (pp. 184-185 read; the rest of the scanned copy, on the cryogenic loops and the Vincenta analysis, was not needed)
- [Wykes 2005] M. Wykes, "Minimisation of the Hydrogenic Inventory of the ITER Neutral Beamline and Torus Cryo-Sorption Pumps", Fusion Science and Technology 48(1) (2005) 39-42. https://doi.org/10.13182/FST05-A875 (full text read)
- [Hauer 2007] V. Hauer et al., "Design of the ITER torus prototype cryopump", Fusion Engineering and Design 82 (2007) 2113-2119. https://doi.org/10.1016/j.fusengdes.2007.07.039 (full text read)
- [Abdou 2021] M. Abdou et al., "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc
- [Giegerich 2017] T. Giegerich, C. Day, M. Jäger, "Mercury ring pump proof-of-principle testing in the THESEUS facility", 29th Symposium on Fusion Technology (SOFT 2016), EUROfusion preprint WPTFV-CP(16) 15425. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPTFVCP16_15425_submitted.pdf (full text of the preprint read)
- [Peters 2020] B. J. Peters, "Development of a Hydrogen-Selective Vacuum Pump on the Basis of Superpermeation", dissertation, Karlsruhe Institute of Technology, 2020. https://doi.org/10.5445/IR/1000122305 (abstract and contents read)
- [Scannapiego 2017] M. Scannapiego, C. Day, "Experimental investigation on charcoal adsorption for cryogenic pump application", IOP Conference Series: Materials Science and Engineering 278 (2017) 012160. https://doi.org/10.1088/1757-899X/278/1/012160 (abstract only)
- [Day 2005] C. Day, D. Brennan, P. Camp, H. S. Jensen, G. Jones, A. Mack, A. Miller, "Performance of ITER-relevant cryopump panels for tritiated gases", Fusion Science and Technology 48 (2005) 29-34 (seen as reference 7 of Hauer 2007; not opened)
- [Busigin 1998] A. Busigin, P. Gierszewski, "CFTSIM-ITER dynamic fuel cycle model", Fusion Engineering and Design 39-40 (1998) 909-914. https://doi.org/10.1016/S0920-3796(98)00222-1 (full text read)
- [Day 2013] C. Day, T. Giegerich, "The Direct Internal Recycling concept to simplify the fuel cycle of a fusion power plant", Fusion Engineering and Design 88 (2013) 616-620. https://doi.org/10.1016/j.fusengdes.2013.05.026 (full text read)
