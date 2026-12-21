---
id: FC-1
title: "Plasma"
aka: "as seen by the fuel cycle"
order: 10
status: notes
caption: "Only a small fraction of the injected tritium burns in the plasma."
summary: "The plasma is the only consumer of fuel in the plant. For the fuel cycle it is a converter that burns a small part of the injected tritium."
receives: "Deuterium and tritium as pellets and gas, with small amounts of seeding gases"
sends: "Unburnt fuel, helium ash, seeding gases and impurities to the fusion chamber pump (FC-3)"
technologies:
  - key: A
    name: "Algebraic TBE exhaust map"
    anchor: model-a-algebraic-tbe-exhaust-map-with-divertor-closure
    how: "Steady balances link injection, burn and exhaust, and TBE follows from the helium enrichment and the pumping-speed ratio."
    reported: "Helium enrichment of 0.1 to 1.1 measured with injected helium on DIII-D, JET and JT-60U, which implies a TBE of 1 % to 11 % at equal pumping speeds and 5.5 % core helium; TBE inferred, not measured directly."
    blocks: ["PlasmaBurnRelations"]
  - key: B
    name: "Single-volume torus gas balance"
    anchor: model-b-single-volume-torus-with-species-balances-schwenzer-torus-model
    how: "The vessel is one well-mixed gas volume with fuelling and outgassing as sources and burn, implantation and pumping as sinks."
    reported: "No measurement found; the EU-DEMO design point (3 Pa at 430 Pa m³/s) is a model value."
    blocks: ["ChamberPumpingVolume"]
  - key: C
    name: "Core particle balance with confinement times"
    anchor: model-c-two-reservoir-core-plus-divertor-particle-balance-own-construction
    how: "Core reservoirs of D, T and helium with particle confinement times feed the gas volume, and the burn follows from the reactivity."
    reported: "Helium ash confinement of about 3 to 10 energy confinement times measured on JT-60U."
    blocks: ["CoreParticleBalance"]
---
## What it is

The plasma is the only consumer of fuel in the plant. For the fuel cycle it is a converter that burns a small part of the injected tritium. Everything else comes back out as exhaust gas and must be pumped and reprocessed.

Deuterium and tritium go in as pellets and gas, plus small amounts of seeding gases such as argon and xenon. Out come unburnt D and T, helium ash, the seeding gases, protium from the walls and trace impurities [Day 2022]. Neutrons and heat leave to the blanket and are not part of this block.

Injected fuel is ionised, confined for a while and lost to the divertor, where it is neutralised and pumped or returned to the plasma. Each reaction makes one helium atom, which must also be pumped. The fraction of injected tritium that burns is the tritium burn efficiency (TBE), also written as fuelling efficiency times burn fraction [Meschini 2023; Abdou 2021].

## L1 model options

### Model A: Algebraic TBE exhaust map with divertor closure

The plasma has no inventory. Injection, burn and exhaust are linked by steady-state balances, and TBE is not a free number but follows from helium enrichment, the pumping-speed ratio and the allowed ash fraction. This is the Whyte/Meschini formulation.

State variables: none (algebraic block). Inputs: fusion power or tritium burn rate, and the divertor parameters below.

Definition of TBE [Meschini 2023, Eq. 4]:

$$
\mathrm{TBE} \equiv \frac{\dot N_{T,\mathrm{burn}}}{\dot N_{T,\mathrm{in}}}
$$

::source[Meschini 2023, eq. 4]{status=verified}

Vessel tritium balance at constant vessel inventory [Meschini 2023, Eq. 5]:

$$
\dot N_{T,\mathrm{in}} = \dot N_{T,\mathrm{burn}} + \dot N_{T,\mathrm{div}}
$$

::source[Meschini 2023, eq. 5]{status=verified}

Helium exhaust equals burn rate at steady state [Meschini 2023, Eq. 11]:

$$
\dot N_{T,\mathrm{burn}} = \dot N_{\alpha} = \dot N_{He,\mathrm{div}}
$$

::source[Meschini 2023, eq. 11]{status=verified}

Pumped flow of species x from neutral density and effective pumping speed [Meschini 2023, Eq. 14]:

$$
\dot N_{x,\mathrm{div}} = n_{x,\mathrm{div}}\, S_x
$$

::source[Meschini 2023, eq. 14]{status=verified}

TBE from the divertor helium-to-fuel fraction and the pumping-speed ratio, for 50/50 DT [Meschini 2023, Eq. 16]:

$$
\mathrm{TBE} = \left( \frac{1}{2 f_{He,\mathrm{div}}\,\Sigma} + 1 \right)^{-1}
$$

::source[Meschini 2023, eq. 16]{status=verified}

Same, written with the core helium-to-fuel fraction and the helium enrichment [Meschini 2023, Eq. 19]:

$$
\mathrm{TBE} = \left( \frac{1}{2\,\eta_{He}\, f_{\alpha,\mathrm{core}}\,\Sigma} + 1 \right)^{-1}
$$

::source[Meschini 2023, eq. 19]{status=verified}

Ash dilution fraction from the core helium-to-fuel fraction [Meschini 2023, Eq. 9]:

$$
f_{\mathrm{dil}} = \frac{n_\alpha}{n_e} = \frac{f_{\alpha,\mathrm{core}}}{1 + 2 f_{\alpha,\mathrm{core}}}
$$

::source[Meschini 2023, eq. 9]{status=verified}

Fusion power penalty of ash dilution [Meschini 2023, Eq. 10]:

$$
\frac{P_f}{P_{f,\max}} = \left(1 - 2 f_{\mathrm{dil}}\right)^2
$$

::source[Meschini 2023, eq. 10]{status=verified}

Relation to the older Abdou notation [Meschini 2023, Sec. 1.1]:

$$
\mathrm{TBE} = \eta_f\, f_b
$$

::source[Meschini 2023, section 1.1, p. 3]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| TBE | tritium burn efficiency | 0.02 baseline, range 0.005 to 0.1 (ARC-class) | [Meschini 2023, Table 3] |
| f_b η_f | burn-up fraction times fuelling efficiency | 0.006 (EU-DEMO design point, 0.6 mol% He in exhaust) | [Schwenzer 2022, Sec. III.A; Day 2022, Sec. 4.15.1] |
| f_b | burn fraction, ITER at full pellet capacity, 50/50 DT | 0.36 % | [Abdou 2021, abstract; Meschini 2023, Sec. 1] |
| η_f | fuelling efficiency, HFS pellets | 25 % reference; "potentially 25 to 50 %" | [Abdou 2021, Table 1 and Sec. 4.2.1] |
| Σ = S_He / S_Q | He-to-fuel effective pumping speed ratio | 1 (reference); 3 to 5 judged a "modest increase" | [Meschini 2023, Sec. 1.1; Whyte 2023, p. 9] |
| η_He | helium enrichment, divertor over core | 0.5 to 1 measured (JET, C-Mod, JT-60U); 0.1 gives TBE = 1 % | [Meschini 2023, Sec. 1.1] |
| f_α,core | core helium-to-fuel fraction | 5.5 % (f_dil = 5 %) | [Meschini 2023, Sec. 1.1] |
| core He limit | helium ash concentration limit | "of the order of 7 %" | [Day 2022, Sec. 2.2] |
| Ṅ_T,burn | tritium burn rate at 525 MW fusion | 9.3e-7 kg/s | [Meschini 2023, Table 3] |
| He production at 2 GW | helium exhaust flow | 7.2e20 /s, equal to 2.6 Pa m³/s | [Day 2022, Sec. 2.2] |
| total exhaust, EU-DEMO | gas to be pumped during flat-top | envelope 265 to 430 Pa m³/s | [Day 2022, Sec. 2.2] |

What it shows that a residence time cannot: TBE becomes an output of divertor and pump properties (FC-3 supplies S_He and S_Q). It exposes the trade between TBE and fusion power through ash dilution.

Main limitation: steady state only. No pulse, no dwell pump-down, no composition lag, and η_He and Σ are still inputs that hide all edge physics.

#### The same relations in Python

```python title="TBE exhaust map as functions"
def tbe_divertor(f_he_div, sigma):
    """TBE from the divertor helium-to-fuel fraction, 50/50 DT [-]."""
    return 1 / (1 / (2 * f_he_div * sigma) + 1)


def tbe_core(eta_he, f_alpha_core, sigma):
    """TBE from the core helium-to-fuel fraction and the enrichment [-]."""
    return tbe_divertor(eta_he * f_alpha_core, sigma)


def dilution(f_alpha_core):
    """Ash dilution n_alpha / n_e [-]."""
    return f_alpha_core / (1 + 2 * f_alpha_core)


def power_penalty(f_dil):
    """Fusion power over its undiluted maximum [-]."""
    return (1 - 2 * f_dil) ** 2


# f_alpha,core = 5.5 %, Sigma = 1; enrichment 0.1, then the measured 0.5 and 1
for eta_he in (0.1, 0.5, 1.0):
    print(f"eta_He = {eta_he}: TBE = {tbe_core(eta_he, 0.055, 1.0):.3f}")
f_dil = dilution(0.055)
print(f"f_dil = {f_dil:.3f}, P_f / P_f,max = {power_penalty(f_dil):.2f}")
```

The enrichment of 0.1 gives TBE = 0.011, the "familiar" 1 %. The measured range of 0.5 to 1 gives 0.052 to 0.099, as [Meschini 2023, Sec. 1.1] states. By the power penalty above, the 5 % dilution costs 19 % of the fusion power.

#### As a PathSim block

`PlasmaBurnRelations` is algebraic and has no state. It takes TBE as a parameter, so it implements the definition and the vessel balance above, not the closure that computes TBE from $f_{He,\mathrm{div}}$ and $\Sigma$: compute TBE with the functions above and pass it in. It also takes two fractions of the injected tritium that implant in the first wall and the divertor, from the full balance of [Meschini 2023, Eq. A.8], which this page does not show; set them to zero to recover the balance above. Each burned T atom leaves as one He atom on `exhaust_he`.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import PlasmaBurnRelations

# ARC-class burn rate: 9.3e-7 kg/s of tritium at 525 MW, TBE = 0.02
burn_target = 9.3e-7 / 3.016e-3  # [mol/s]
plasma = PlasmaBurnRelations(
    burn_efficiency=0.02, first_wall_fraction=0.0, divertor_fraction=0.0
)
injected = Constant(burn_target / 0.02)  # tritium injected [mol/s]
scope = Scope(labels=["burn", "exhaust"])

sim = Simulation(
    blocks=[injected, plasma, scope],
    connections=[
        Connection(injected, plasma),
        Connection(plasma["burn_rate"], scope[0]),
        Connection(plasma["exhaust_t"], scope[1]),
    ],
    dt=0.1,
    log=False,
)
sim.run(1)

time, (burn, exhaust) = scope.read()
print(f"{exhaust[-1] / burn[-1]:.0f}")  # 49 tritium atoms exhausted per atom burned
```

::block{name=PlasmaBurnRelations}

#### Built or operated

- DIII-D, with a helium puff and the outer strike point near the pump plenum entrance: exhaust helium enrichment of 1.1 with fuelling at the top and 0.9 with fuelling in the divertor, at an exhaust helium fraction of 6.1 % and 4.8 % [Wade 1998, Table II, p. 1848]. With $f_{He,\mathrm{div}} \approx 0.05$, Eq. 16 above gives a TBE of about 0.09 at $\Sigma = 1$ (own arithmetic; [Whyte 2023, p. 6] discusses the same data). The cryopump did not pump helium [Wade 1998, Sec. 2.1, p. 1842].
- JT-60U, W-shaped divertor: enrichment of about 1 [Whyte 2023, p. 6].
- JET, Mark IIAP and Mark IIGB divertors, with helium puffed in: helium enrichment of about 1 in low-density L mode, falling as the core density rises; about 0.4 to 0.5 in ELMy H mode, and of order 0.2 (twice the 0.1 that ITER requires) at high density with active helium pumping, which lowered it by a factor 2 to 3. The divertor geometry made no difference [Groth 2002, Sec. 3, Fig. 3, 4 and 9]. Earlier JET measurements gave 0.1 to 1 [Groth 2002, p. 592]; [Whyte 2023, p. 6] quotes 0.3 to 1.0.
- Alcator C-Mod is listed with JET and JT-60U for a measured enrichment of 0.5 to 1 [Meschini 2023, Sec. 1.1].

#### Further reading

- [Whyte 2023]: derives TBE from divertor enrichment and the pumping-speed ratio, and gives the fusion power penalty for $\Sigma$ = 1 to 10.
- [Abdou 2021]: review of burn fraction and fuelling efficiency and how they set the start-up inventory and the required breeding ratio.
- [Reiter 1990]: burn condition as a function of helium particle confinement and exhaust efficiency.
- [Wade 1998]: DIII-D helium and impurity enrichment with induced scrape-off layer flow.
- [Groth 2002]: helium and neon enrichment measured in two JET divertor geometries.

### Model B: Single-volume torus with species balances (Schwenzer torus model)

The torus is one well-mixed gas balance volume. Fuelling and outgassing are sources; burn, wall implantation and pumping are sinks. The outlet neutral pressure follows from the particle content and the divertor gas temperature. This is the torus model of the KIT EU-DEMO fuel cycle simulator, which the thesis describes in words [Schwenzer 2024, Sec. 5.2.2]. The equations below transcribe that description with the ideal gas law (own construction); the thesis does not print them.

State variables: molar content N_i of each species i in the vessel (T2, DT, D2, H-bearing species, He, Ar, Xe).

Species balance (own rendering of [Schwenzer 2024, Sec. 5.2.2]):

$$
\frac{dN_i}{dt} = F_{i,\mathrm{pellet}} + F_{i,\mathrm{puff}} + F_{i,\mathrm{inj}} + F_{i,\mathrm{outgas}} - F_{i,\mathrm{implant}} + \nu_i\, R_{\mathrm{fus}}(t) - F_{i,\mathrm{pump}}
$$

::source[own construction, built on Schwenzer 2024 section 5.2.2]{status=own}

Fusion source/sink term set by the imposed fusion power profile, with ν = -1 for D and T atoms and +1 for He (stoichiometry of the D-T reaction). The rate follows from the core fusion power density of [Whyte 2023, Eq. 20], P_f = (n_Q²/4) R_DT k_B E_DT, which with n_Q = 2n_D = 2n_T is the reaction rate density times E_DT; here it is inverted and integrated over the plasma, as a molar rate:

$$
R_{\mathrm{fus}}(t) = \frac{P_{\mathrm{fus}}(t)}{E_{DT}\, N_A}
$$

::source[Whyte 2023, eq. 20, rearranged]{status=verified}

Outlet neutral pressure from average particle density and divertor gas temperature (ideal gas, as stated in [Schwenzer 2024, Sec. 5.2.2]); this is the ideal-gas mixture relation p = R T Σ c_i of [Lienhard 2024, Eq. 11.13] with the molar concentrations c_i = N_i / V_torus:

$$
p_{\mathrm{div}} = \frac{R\, T_{\mathrm{div}}}{V_{\mathrm{torus}}} \sum_i N_i
$$

::source[Lienhard 2024, eq. 11.13, rearranged]{status=verified}

Pumped flow, coupling to FC-3: neutral density times effective pumping speed, the form of [Meschini 2023, Eq. 14], with the molar density of species i taken as N_i / V_torus (by the ideal gas law above this equals x_i S_eff p_div / (R T_div)):

$$
F_{i,\mathrm{pump}} = \frac{N_i}{V_{\mathrm{torus}}}\; S_{\mathrm{eff}}
$$

::source[Meschini 2023, eq. 14]{status=verified}

The thesis also re-equilibrates the hydrogen isotopologues leaving the volume at the divertor temperature, so the exhaust is a near-statistical T2/DT/D2 mixture [Schwenzer 2024, Sec. 5.2.2].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V_torus | torus total volume | 6000 m³ (6400 m³ in Teichmann) | [Schwenzer 2024, Table A.1; Teichmann 2024] |
| T_div | gas temperature in divertor | 573 K | [Schwenzer 2024, Table A.1] |
| p_div | sub-divertor pressure during burn | 3 Pa (indicative range 1 to 10 Pa) | [Schwenzer 2024, Sec. 5.2.2; Haertl 2022] |
| p_1 | terminal dwell pressure | 2e-3 Pa (≤ 1.5e-3 Pa in Haertl) | [Teichmann 2024; Haertl 2022] |
| F_pellet | flat-top pellet fuelling, Q2 | 380 Pa m³/s at 273.15 K, with 0.045 mol% Xe | [Schwenzer 2024, Table 3.1] |
| F_puff | flat-top gas puffing, Q2 | 50 Pa m³/s, with 0.9 mol% Ar | [Schwenzer 2024, Table 3.1] |
| D/T, H | fuelling isotope ratio; protium limit | 1.0; 1 mol% | [Schwenzer 2024, Table 3.1] |
| tritium / deuterium fuelled | mass flow at flat-top | 0.57 g/s T and 0.38 g/s D | [Schwenzer 2024, Sec. 3.2] |
| P_fus | flat-top fusion power | 2 GW | [Schwenzer 2024, Sec. 3.1.1] |
| pulse | flat-top / dwell / ramps | 7200 s / 600 s / 100 s each (8000 s reference pulse) | [Schwenzer 2024, Sec. 3.1.1] |
| pellet dead time | delay of pellets in ramp-up; pellets off in ramp-down | 50 s; off after 50 s | [Schwenzer 2024, Sec. 3.1.1] |
| F_implant | fuel implantation rate during burn | 1e-4 mol/s | [Schwenzer 2024, Table A.1] |
| F_outgas | total outgassing rate, 1 % H2 and 99 % DT | 1e-4 mol/s | [Schwenzer 2024, Table A.1] |
| protium outgassing, tungsten wall | lower-limit estimate | 0.15 Pa m³/s at 573.15 K | [Day 2022, Sec. 4.15.1; Teichmann 2024] |
| exhaust composition | He / Q2 / Xe / Ar in exhaust | 2.68 / 427.3 (of which 4.30 protium) / 0.17 / 0.45 Pa m³/s | [Schwenzer 2024, Sec. 3.1.1] |

Derived check (own arithmetic, not from a paper): gas content p V = 3 Pa × 6000 m³ = 1.8e4 Pa m³; throughput 430 Pa m³/s referred to 573 K is about 900 Pa m³/s; neutral-gas residence time is therefore about 20 s. The 1000 s that L0 models assign to in-vessel components is a wall time, not a gas time.

What it shows that a residence time cannot: pulse and dwell transients, pump-down, the helium fraction in the exhaust, D:T drift after a composition step in the feed, protium build-up, and a neutral pressure that feeds the pump and DIR models.

Main limitation: no distinction between confined plasma and neutral gas. Burn is imposed from the power profile, so TBE is still an input (take it from Model A).

#### The same relations in Python

```python title="Torus gas balance as functions"
import numpy as np

R_GAS, N_A = 8.314462618, 6.02214076e23  # [J/mol/K], [1/mol]
E_DT = 17.589e6 * 1.602176634e-19  # energy per D-T reaction [J]


def fusion_rate(p_fus):
    """R_fus, reactions per second as a molar rate [mol/s]."""
    return p_fus / (E_DT * N_A)


def divertor_pressure(contents, t_div, volume):
    """Neutral pressure from the molar contents, ideal gas [Pa]."""
    return R_GAS * t_div / volume * np.sum(contents)


def pumped_flows(contents, s_eff, t_div, volume):
    """Pumped molar flow of each species [mol/s]."""
    return contents / volume * s_eff


def torus_rhs(contents, sources, nu, r_fus, s_eff, t_div, volume):
    """dN_i/dt: sources, burn and pumping [mol/s]."""
    return sources + nu * r_fus - pumped_flows(contents, s_eff, t_div, volume)


# EU-DEMO flat-top: 2 GW; 6000 m3 at 573 K held at 3 Pa by 430 Pa m3/s (at 273.15 K)
print(f"R_fus = {fusion_rate(2e9) * N_A:.2e} reactions/s")
throughput = 430 / (R_GAS * 273.15)  # [mol/s]
s_eff = throughput * R_GAS * 573 / 3.0  # speed that holds 3 Pa [m3/s]
steady = np.array([throughput * 6000 / s_eff])  # one lumped species [mol]
print(f"S_eff = {s_eff:.0f} m3/s, p = {divertor_pressure(steady, 573, 6000):.1f} Pa")
print(f"gas residence time = {6000 / s_eff:.0f} s")
```

At 2 GW the burn is 7.1e20 reactions per second. Holding 3 Pa against the flat-top throughput needs an effective speed of about 300 m³/s, and the gas then stays about 20 s in the vessel, as in the derived check above.

#### As a PathSim block

`ChamberPumpingVolume` (filed under FC-3) is this gas volume. Its states are the contents of H, D, T, He and impurities, counted as atoms, and each is pumped at $S N_i / V$, which is the pumped flow above. Three differences from the page: the pressure counts the hydrogen isotopes as diatomic molecules, where the page sums molecular species directly; the burn is not inside the block but enters through the species inputs ($-R_{\mathrm{fus}}$ on D and T, $+R_{\mathrm{fus}}$ on He, or the exhaust of `CoreParticleBalance`); and outgassing enters as protium in Pa m³/s, with no implantation sink and no isotopologue re-equilibration.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import ChamberPumpingVolume

q2 = 430 / (
    R_GAS * 273.15
)  # Q2 molecules at flat-top [mol/s], so q2 atoms each of D and T
he = 2.68 / (R_GAS * 273.15)  # helium [mol/s]

torus = ChamberPumpingVolume(
    volume=6000,
    temperature=573,
    n_ports=10,
    pumping_speed=30.1,  # per port, 301 m3/s in total
    initial_value=[0, 0, 0, 0, 0],
)
sources = [
    Constant(v) for v in (0.0, q2, q2, he, 0.0, 0.0)
]  # H, D, T, He, Z, outgassing
scope = Scope(labels=["pressure"])

sim = Simulation(
    blocks=[*sources, torus, scope],
    connections=[Connection(src, torus[i]) for i, src in enumerate(sources)]
    + [Connection(torus["pressure"], scope[0])],
    dt=0.5,
    log=False,
)
sim.run(200)

time, (pressure,) = scope.read()
print(f"{pressure[-1]:.2f} Pa")  # 3.02 Pa after ten residence times
```

::block{name=ChamberPumpingVolume}

#### Built or operated

- No measured torus gas balance of a burning plasma was found. JET ran closed-vessel gas balances, counting the gas injected against the exhaust collected on the divertor cryopanels and measured by pressure, volume and temperature, in L-mode RF-heated plasmas without neutral beams [Widdowson 2024, Sec. 2.2.1]. With deuterium in the ITER-like wall they gave a global retention of about 2 % of the injected fuel. In DTE3 (2023) the D-T gas balance could not be completed (helium background, gas collection not finished); the in-vessel part showed qualitatively no significant isotope effect on global retention [Widdowson 2024, Sec. 4.1 and 4.2].
- The EU-DEMO values on this page (3 Pa, 430 Pa m³/s, 6000 m³) are design values [Day 2022; Schwenzer 2024].

#### Further reading

- [Schwenzer 2022]: operational tritium inventory of each EU-DEMO inner fuel cycle system, including the torus and its pumps.
- [Day 2022]: pre-concept design of the EU-DEMO tritium, matter injection and vacuum systems, with the gas load envelope.
- [Teichmann 2024]: effective pumping speed of the torus exhaust train and the dwell pump-down.
- [Haertl 2022]: direct internal recycling pumping concept, with divertor pressures and port counts.
- [Widdowson 2024]: fuel retention and recovery in JET D-T operation, from gas balance and post-mortem analysis.

### Model C: Two-reservoir core plus divertor particle balance (own construction)

The simplest physically based core model is a reservoir with particle confinement times feeding the Model B gas volume. The core balances below are the plasma species balance of [Morandi 2026, Eq. 2d], a 0-D model coupled to a fuel cycle code; the coupling to the Model B gas volume is own construction. The helium confinement-time ratio is an established burn-condition parameter [Reiter 1990; Whyte 2023].

State variables: core contents N_D, N_T, N_He; divertor/vessel gas contents as in Model B.

Core fuel balance for tritium, the fuel ion balance of [Jackson 2013, Eq. 1] for j = T, Ṅ_T = η_eff Γ_in - N_T / τ_p + R N_T / τ_p - Γ_α, with the two loss terms combined into the effective confinement time τ_p,T = τ_p / (1 - R) (τ*_p of [Jackson 2013, Eq. 2]; also [Abdou 2021, Eq. 3.7]). The injected rate that reaches the core is Ṅ_inj,T = η_f F_T,in with the fuelling efficiency η_f [Meschini 2023, Eq. 2]. Jackson writes the balance at steady state (Ṅ_T = 0); the same balance without the closures is [Morandi 2026, Eq. 2d] for X = T multiplied by the plasma volume (N = n V_p, R_fus = V_p R_DT):

$$
\frac{dN_{T,c}}{dt} = \dot N_{\mathrm{inj},T} - R_{\mathrm{fus}} - \frac{N_{T,c}}{\tau_{p,T}}
$$

::source[Jackson 2013, eq. 1, rearranged]{status=verified}

Core helium balance, [Morandi 2026, Eq. 2d] for X = He with no injection, multiplied by V_p; the confinement time is the global (recycling-inclusive) helium confinement time τ*_He, defined as n_α / ṅ_α with the core helium density in [Whyte 2023, Eq. 29] and as the alpha content over the net outward alpha flux in [Reiter 1990, Eq. 1.2]. At steady state the balance is the alpha particle balance of [Reiter 1990, Eq. 2.6]. Reiter derives τ*_α = τ_α1 + τ_α2 R_eff / (1 - R_eff) from an internal and a recycled alpha population [Reiter 1990, Eq. 5.6], which reduces to τ_α / (1 - R_eff) for equal times; a single reservoir with τ*_He matches its steady state, while its decay after shutdown has two time constants [Reiter 1990, Eq. 5.4]:

$$
\frac{dN_{He,c}}{dt} = R_{\mathrm{fus}} - \frac{N_{He,c}}{\tau^{*}_{He}}
$$

::source[Morandi 2026, eq. 2d for X = He, rearranged]{status=verified}

Volumetric DT burn rate for equal temperatures, the alpha-particle source term of the particle balance in [Reiter 1990, Eq. 5.1a], N_D N_T ⟨σv⟩ / V, written with densities n = N / V_p:

$$
R_{\mathrm{fus}} = n_D\, n_T\, \langle \sigma v \rangle\, V_p
$$

::source[Reiter 1990, eq. 5.1a, rearranged]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| τ*_He / τ_E | global He confinement over energy confinement | projected ≤ 10; JT-60U raised from about 3 to about 10 | [Whyte 2023, p. 9] |
| τ*_He / τ_E | burn-condition bound | ρ = τ*_α / τ_E must stay well below a critical value of 7 to 15 for D-T burning | [Reiter 1990, p. 2154] |
| R | edge recycling coefficient | 0.95 assumed in older studies; recent work argues recycled neutrals fuel poorly (R ~ 0) | [Abdou 2021, Sec. 3.4] |
| η_f | fuelling efficiency | see FC-2 | [Abdou 2021] |
| n τ_E multiplier | extra confinement needed to raise TBE from 0.2 to 0.3 | about a factor 2 | [Whyte 2023, p. 8] |

What it shows that a residence time cannot: TBE and ash fraction become outputs of confinement and pumping; power responds to D:T ratio and dilution; unequal D and T transport or pumping can be explored [Parisi 2024].

Main limitation: τ_p, τ*_He, R and η_f are poorly known and strongly coupled to edge physics. It is easy to build and hard to validate.

#### The same relations in Python

```python title="Core particle balance as functions"
def reactivity_dt(t_kev):
    """D-T <sigma v> from the Bosch-Hale fit, 0.2 to 100 keV [m3/s]."""
    b_g, mrc2 = 34.3827, 1124656.0
    c1, c2, c3, c4, c5, c6, c7 = (
        1.17302e-9,
        1.51361e-2,
        7.51886e-2,
        4.60643e-3,
        1.35000e-2,
        -1.06750e-4,
        1.36600e-5,
    )
    t = t_kev
    theta = t / (1 - t * (c2 + t * (c4 + t * c6)) / (1 + t * (c3 + t * (c5 + t * c7))))
    xi = (b_g**2 / (4 * theta)) ** (1 / 3)
    return c1 * theta * np.sqrt(xi / (mrc2 * t**3)) * np.exp(-3 * xi) * 1e-6


def burn_rate(n_d, n_t, sigma_v, v_p):
    """R_fus = n_D n_T <sigma v> V_p [reactions/s]."""
    return n_d * n_t * sigma_v * v_p


def core_tritium_rhs(n_tc, n_inj, tau_pt, r_fus):
    """dN_T,c/dt, with n_inj = eta_f F_T,in and tau_pt = tau_p / (1 - R) [atoms/s]."""
    return n_inj - r_fus - n_tc / tau_pt


def core_helium_rhs(n_he_c, r_fus, tau_he):
    """dN_He,c/dt with the global helium confinement time [atoms/s]."""
    return r_fus - n_he_c / tau_he


print(f"<sigma v>(10 keV) = {reactivity_dt(10.0):.3e} m3/s")
# with R = 0.95 the fuel balance is that of an effective time tau_p / (1 - R) = 20 tau_p
print(f"{core_tritium_rhs(1.0, 0.0, 1.0 / (1 - 0.95), 0.0):.2f}")
```

The reactivity at 10 keV is 1.136e-22 m³/s, the 1.136e-16 cm³/s of [Bosch 1992, Table VIII]; the fit is [Bosch 1992, Eq. 12 to 14] with the T(d,n)⁴He coefficients of its Table VII. With a recycling coefficient of 0.95, the content decays at 0.05 per confinement time, the effective time $\tau_p / (1 - R)$ of [Abdou 2021, Eq. 3.7].

#### As a PathSim block

`CoreParticleBalance` holds the core content of H, D, T, He and impurities [mol] and solves $dN_i/dt = u_i + \nu_i R_{\mathrm{fus}} - N_i / \tau_i$. The input $u_i$ is the fuel that reaches the core and $\tau_i$ is an effective time with recycling included, so the page's tritium balance is recovered with $u_T = \eta_f F_{T,\mathrm{in}}$ and $\tau_T = \tau_p / (1 - R)$. The burn is $n_D n_T \langle \sigma v \rangle V_p$ with the Bosch-Hale reactivity at a fixed ion temperature, as above, and the helium balance is the page's. The block adds the fusion power and the dilution $n_{He}/n_e$, with impurities counted in $n_e$. The values below are illustrative, not a design point.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

from pathsim_fusion import CoreParticleBalance

core = CoreParticleBalance(
    plasma_volume=140.0,
    ion_temperature=10.0,
    particle_confinement_time=3.0,
    helium_confinement_time=6.0,
    impurity_confinement_time=15.0,
    impurity_charge=10,
    initial_value=[0.0, 0.03, 0.03, 0.0, 0.0],
)
fuel = [
    Constant(v) for v in (0.0, 0.01, 0.01, 0.0, 0.0)
]  # H, D, T, He, Z reaching the core [mol/s]
scope = Scope(labels=["p_fus", "f_dil"])

sim = Simulation(
    blocks=[*fuel, core, scope],
    connections=[Connection(f, core[i]) for i, f in enumerate(fuel)]
    + [Connection(core["p_fus"], scope[0]), Connection(core["f_dil"], scope[1])],
    dt=0.1,
    log=False,
)
sim.run(150)

time, (p_fus, f_dil) = scope.read()
print(f"{p_fus[-1] / 1e6:.0f} MW, f_dil = {f_dil[-1]:.3f}")  # 687 MW, f_dil = 0.039
```

::block{name=CoreParticleBalance}

#### Built or operated

- JT-60U: the ratio of global helium confinement time to energy confinement time was changed from about 3 to about 10 by moving the separatrix [Whyte 2023, p. 9].
- TFTR: helium transport measured in supershot and L-mode plasmas; particle diffusivities were one to two orders of magnitude above neoclassical values except near the magnetic axis, and core convection in supershots raised the on-axis helium concentration [Synakowski 1993].
- DIII-D: helium enrichment measured with the strike point near the pump plenum entrance, and found the same within the uncertainties with fuelling at the top or in the divertor [Wade 1998, Table II, p. 1848; Whyte 2023, p. 6].

#### Further reading

- [Reiter 1990]: burn condition as a bound on the ratio of helium confinement to energy confinement.
- [Whyte 2023]: links τ*_He, enrichment and pumping to TBE and dilution.
- [Synakowski 1993]: TFTR particle and energy transport and what it implies for helium ash.
- [Jackson 2013]: analytic burn-up fraction for burning-plasma devices.
- [Parisi 2024]: unequal D and T transport and pumping as a route to lower tritium inventory.
- [Bosch 1992]: the D-T reactivity fit used by the block and the Python above.

**Start with Model B**, because it conserves every species through pulse and dwell, gives the neutral pressure that FC-3 and FC-4 need, and has published parameters; use Model A to set its burn fraction.

## Unverified leads

- Abdou 2021 Eq. 3.6 and 3.7 give the burn fraction as a function of density, reactivity and an effective confinement time τ* built from τ and the recycling coefficient R. The printed forms, read in the paper, are f_b = ⟨σv⟩ n τ* / (2 + ⟨σv⟩ n τ*) and τ* ≅ τ / (1 - R). Jackson 2013 Eq. 2 and 8 give the same structure, with τ*_p = τ_p / (1 - R) and the fuelling efficiency as a prefactor of the burn-up fraction (read in the paper).
- The printed forms of Whyte 2023 Eq. 21 to 28 (gain condition) were not read. Eq. 20, Eq. 29 and the numbers quoted from Whyte were checked in the paper.
- Schwenzer 2024 states that 2.68 Pa m³/s of helium corresponds to 3.55e20 fusion reactions per second at 2 GW, while Day 2022 gives 7.2e20 /s for 2.6 Pa m³/s. At 17.589 MeV per reaction, 2 GW is 7.1e20 reactions per second (the Python of Model B), which agrees with Day 2022; the thesis figure is half of that. Not resolved.
- The EU-DEMO plasma scenario paper cited by the thesis (Siccinio et al., Fusion Eng. Des. 176 (2022) 113047, DOI 10.1016/j.fusengdes.2022.113047) was seen only in a reference list.

## References

- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63 (2023) 126005. https://doi.org/10.1088/1741-4326/acf3fc (full text read from https://iris.polito.it/handle/11583/2995586)
- [Whyte 2023] D. G. Whyte, R. Delaporte-Mathurin, S. E. Ferry, S. Meschini, "Tritium burn efficiency in deuterium-tritium magnetic fusion", Nuclear Fusion 63 (2023) 126019; corrigendum Nucl. Fusion 64 (2024) 099501. https://doi.org/10.1088/1741-4326/acf3fb (full text read)
- [Abdou 2021] M. Abdou, M. Riva, A. Ying, C. Day, A. Loarte, L. R. Baylor, P. Humrickhouse, T. F. Fuerst, S. Cho, "Physics and technology considerations for the deuterium-tritium fuel cycle and conditions for tritium fuel self sufficiency", Nuclear Fusion 61 (2021) 013001. https://doi.org/10.1088/1741-4326/abbf35
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", dissertation, Karlsruhe Institute of Technology, 2024. https://doi.org/10.5445/IR/1000175224
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78 (2022) 664-675. https://doi.org/10.1080/15361055.2022.2101834
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179 (2022) 113139. https://doi.org/10.1016/j.fusengdes.2022.113139
- [Teichmann 2024] T. Teichmann, X. Luo, T. Giegerich, C. Day, "Study of the Effective Torus Exhaust High Vacuum Pumping System Performance in the Inner Tritium Plant Loop of EU-DEMO", Fusion Science and Technology 80 (2024) 399-410. https://doi.org/10.1080/15361055.2023.2229679
- [Haertl 2022] T. Haertl, C. Day, T. Giegerich, S. Hanke, V. Hauer, Y. Kathage, J. Lilburne, W. Morris, S. Tosti, "Design and feasibility of a pumping concept based on tritium direct recycling", Fusion Engineering and Design 174 (2022) 112969. https://doi.org/10.1016/j.fusengdes.2021.112969
- [Reiter 1990] D. Reiter, G. H. Wolf, H. Kever, "Burn condition, helium particle confinement and exhaust efficiency", Nuclear Fusion 30 (1990) 2141-2155. https://doi.org/10.1088/0029-5515/30/10/012 (full text read)
- [Jackson 2013] G. L. Jackson, V. S. Chan, R. D. Stambaugh, "An Analytic Expression for the Tritium Burnup Fraction in Burning-Plasma Devices", Fusion Science and Technology 64 (2013) 8-12. https://doi.org/10.13182/FST13-A17042
- [Parisi 2024] J. F. Parisi, S. Meschini, A. Rutkowski, A. Diallo, "Tritium-Lean Fusion Power Plants with Asymmetric Deuterium-Tritium Transport and Pumping", arXiv:2410.05238 (2024). https://arxiv.org/abs/2410.05238 (abstract only)
- [Wade 1998] M. R. Wade et al., "Impurity enrichment studies with induced scrape-off layer flow on DIII-D", Nuclear Fusion 38 (1998) 1839-1859. https://doi.org/10.1088/0029-5515/38/12/309
- [Groth 2002] M. Groth, P. Andrew, W. Fundamenski, H. Y. Guo, D. L. Hillis, J. T. Hogan, L. D. Horton, G. F. Matthews, A. G. Meigs, P. D. Morgan, M. F. Stamp, D. Stork, M. von Hellermann, "Helium and neon enrichment studies in the JET mark IIAP and mark IIGB divertors", Nuclear Fusion 42 (2002) 591-600. https://www.differ.nl/bibcite/reference/6222
- [Widdowson 2024] A. Widdowson et al., "Overview of fuel retention and recovery in JET DT operation", 26th International Conference on Plasma Surface Interactions in Controlled Fusion Devices, Marseille (2024), UKAEA-CCFE-CP(25)21. https://scientific-publications.ukaea.uk/papers/overview-of-fuel-retention-and-recovery-in-jet-dt-operation/ (accepted manuscript read; section numbers are those of the manuscript)
- [Synakowski 1993] E. J. Synakowski et al., "Particle and energy transport studies on TFTR and implications for helium ash in future fusion devices", 14th IAEA Conference on Plasma Physics and Controlled Nuclear Fusion Research, Würzburg (1992), report PPPL-2887 (1993). https://www.osti.gov/biblio/6583541
- [Bosch 1992] H.-S. Bosch, G. M. Hale, "Improved formulas for fusion cross-sections and thermal reactivities", Nuclear Fusion 32 (1992) 611-631. https://doi.org/10.1088/0029-5515/32/4/I07
- [Morandi 2026] A. Morandi, R. Testoni, M. Zucchetti, S. Meschini, "Modeling fuel cycle dynamics beyond 50:50 deuterium-tritium operation", Fusion Engineering and Design 231 (2026) 115982. https://doi.org/10.1016/j.fusengdes.2026.115982 (full text read)
- [Lienhard 2024] J. H. Lienhard IV, J. H. Lienhard V, "A Heat Transfer Textbook", 6th ed., v6.00, 2024. https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
