---
id: FC-14
title: "Plasma facing components"
order: 140
status: notes
cardTitle: "Plasma-facing components"
caption: "The first wall and divertor retain some tritium and release some into the coolant."
summary: "The first wall and divertor face the plasma. For the fuel cycle they are a sink and a leak."
receives: "The implantation flux of tritium ions from the plasma"
sends: "Most straight back to the plasma as recycled gas; the remainder held in the wall or permeating to the coolant after a delay"
technologies:
  - key: A
    name: "Delay plus first-order lag"
    anchor: model-a-delay-plus-first-order-lag-for-the-coolant-side-flux-two-parameter-residence-time
    how: "The coolant-side flux stays at zero for a breakthrough delay, then rises to its steady value with one time constant."
    reported: "Surrogate errors of 9.9 %, 23.9 % and 31.3 % for steady flux, delay and time constant against TMAP8 (model)."
    blocks: ["PlasmaFacingDelayLag"]
  - key: B
    name: "Steady implantation-driven permeation"
    anchor: model-b-steady-implantation-driven-permeation-with-regime-check-doyle-and-brice
    how: "Implanted tritium splits between recombination at the plasma side and permeation to the coolant, set by the transport parameter W."
    reported: "About 18 g/d through a bare steel DEMO first wall and below 0.1 g/d with 2 mm of tungsten (model)."
    blocks: ["PlasmaFacingImplantation"]
  - key: C
    name: "Mobile and trapped inventories"
    anchor: model-c-mobile-and-trapped-inventories-0-d-trapping
    how: "The wall inventory is split into mobile tritium, which leaves after a residence time, and tritium held in traps."
    reported: "16 % of the injected tritium retained long term in TFTR and 12 % in JET, both with carbon walls (measurement)."
    blocks: ["PlasmaFacingTrapping"]
---
## What it is

The first wall and divertor face the plasma. For the fuel cycle they are a sink and a leak. An implantation flux of tritium goes in. Most comes straight back to the plasma as recycled gas. The remainder is held in the wall, or permeates to the coolant after a delay [Franza 2013; Yang 2026].

Ions of keV energy stop about ten nanometres deep [FESTIM V&V]. From there tritium diffuses both ways. It recombines to gas at the plasma-side surface, or crosses the armour and structure to the coolant. Traps, including those made by neutron damage, hold tritium and slow the response [Meschini 2025]. Typical builds are tungsten armour on a steel or vanadium-alloy structure [Yang 2026; Franza 2013].

## L1 model options

The L0 treatment gives each wall component a residence time (1000 s for first wall and divertor) and a fixed fraction of the plasma exhaust (1e-4) [Meschini 2023, Tables 4 and A.13].

### Model A: Delay plus first-order lag for the coolant-side flux (two-parameter residence time)

**Idea.** The coolant-side flux does not start at once. It stays at zero for a breakthrough delay, then rises exponentially to a steady value. Three numbers describe a component: steady flux, delay and time constant. They come from a detailed model or from model B.

**State variables.** Wall inventory I, and the lagged coolant-side flux J_back.

**Equations.** Fitted response to a step in plasma flux [Yang 2026, eq. 11]:

$$
J_{back} = \begin{cases} 0, & t \le \tau_0 \\ J_\infty \left( 1 - \exp\left( - \dfrac{t - \tau_0}{\tau_1} \right) \right), & t > \tau_0 \end{cases}
$$

::source[Yang 2026, eq. 11 (arXiv preprint)]{status=verified}

One-parameter form it replaces [Yang 2026, eq. 12]:

$$
J_{back} = J_\infty \left( 1 - \exp\left( - \frac{t}{\tau} \right) \right)
$$

::source[Yang 2026, eq. 12 (arXiv preprint)]{status=verified}

The paper gives the response curve only, not a modified inventory equation. An equivalent block form for arbitrary input (**own construction**: a transport delay followed by a first-order lag, with u the normalised plasma flux):

$$
\tau_1 \frac{dJ_{back}}{dt} = J_\infty \, u(t - \tau_0) - J_{back}
$$

::source[own construction]{status=own}

$$
\frac{dI}{dt} = A \left( J_{in} - J_{rec} - J_{back} \right) - \lambda I
$$

::source[own construction]{status=own}

An order-of-magnitude link to physics: the downstream flux of a slab after a concentration step is a sum of decaying modes [Delaporte-Mathurin 2026, eq. 7, normalised here to its steady value]:

$$
\frac{\varphi(t)}{\varphi_\infty} = 1 + 2 \sum_{n=1}^{\infty} (-1)^n \exp\left( - \frac{\pi^2 D n^2 t}{L^2} \right)
$$

::source[Delaporte-Mathurin 2026, eq. 7 (arXiv preprint)]{status=verified}

Its slowest mode has time constant L^2 / (pi^2 D), which is a first estimate of tau_1 for a trap-free single layer (own reading of that equation).

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| tau_FW, tau_div | L0 residence times, ARC | 1000 s | [Meschini 2023, Table 4] |
| f_p-FW, f_p-div | fraction of plasma exhaust sent to each wall component | 1e-4 | [Meschini 2023, Table A.13] |
| J_plasma | tritium flux range used to train the surrogate | 2e23-2e25 at/m2 (as printed) | [Yang 2026] |
| heat flux | range | 2e5-2e7 W/m2 | [Yang 2026] |
| T_coolant | range | 573-673 K | [Yang 2026] |
| armour / pipe thickness | tungsten; V44 pipe | 4-8 mm; 1-2 mm | [Yang 2026] |
| trap fraction in W; release energy | ranges | 5.0e-5 to 5.0e-4; 0.95-1.05 eV | [Yang 2026] |
| surrogate error | J_inf; tau_0; tau_1 (V44 pipe case) | 9.92 %; 23.90 %; 31.26 % RMSPE | [Yang 2026] |
| simulated window | length of each component run | 80000 s, averaged over a 1600 s pulse cycle | [Yang 2026] |

**What it shows that a residence time cannot.** No tritium leaves during the delay, so inventory first rises faster and then levels at a different value. The paper reports lower predicted wall inventories with the two-parameter form than with one parameter [Yang 2026]. Pulsed operation interacts with the delay.

**Main limitation.** The three numbers are fits to one operating point. They change with flux, temperature and trap filling, so they need a surrogate or model B to supply them. The published tau values for the three components are not printed in the paper.

#### The same relations in Python

```python title="Delay plus lag as functions"
import numpy as np


def flux_two_parameter(t, j_inf, tau_0, tau_1):
    """Coolant-side flux after a step, zero until tau_0, then a lag (Yang 2026, eq. 11)."""
    return np.where(t > tau_0, j_inf * (1 - np.exp(-(t - tau_0) / tau_1)), 0.0)


def flux_one_parameter(t, j_inf, tau):
    """One-parameter form it replaces (Yang 2026, eq. 12)."""
    return j_inf * (1 - np.exp(-t / tau))


def slab_flux(t, diffusivity, length, n_modes=200):
    """Normalised downstream flux of a slab after a step (Delaporte-Mathurin 2026, eq. 7)."""
    n = np.arange(1, n_modes + 1)[:, None]
    modes = (-1.0) ** n * np.exp(-(np.pi**2) * diffusivity * n**2 * t / length**2)
    return 1 + 2 * np.sum(modes, axis=0)


# illustrative trap-free layer: 6 mm, D = 1e-10 m2/s
length, diffusivity = 6e-3, 1e-10
tau_1 = length**2 / (np.pi**2 * diffusivity)  # slowest mode [s]
t = np.linspace(0.01, 4, 4000) * tau_1
tau_0 = t[np.argmax(slab_flux(t, diffusivity, length) > 0.01)]  # 1 % breakthrough
print(f"tau_1 = {tau_1 / 3600:.1f} h, tau_0 = {tau_0 / 3600:.1f} h")
```

For an illustrative trap-free layer of 6 mm with D = 1e-10 m²/s, the slowest mode gives tau_1 = 10.1 h, and the slab flux reaches 1 % of its steady value after 3.9 h, a first estimate of tau_0. Traps lengthen both.

#### As a PathSim block

`PlasmaFacingDelayLag` is not a pure transport delay. The delay is a chain of `n_stages` tanks (an Erlang delay, own construction), which smooths the onset: some flux leaves before tau_0, and the chain tends to a pure delay as the number of tanks grows. A share f of the delayed flow enters the lag tank and leaves as $J = m_J / \tau_1$; the rest stays in a retained pool that is never released. The inflow is the tritium that enters the wall, so the recycled flux and the area of the inventory equation are outside the block. The states are the chain tanks, the lag tank and the retained pool.

```python title="Run the block"
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope
from pathsim_fusion import PlasmaFacingDelayLag

wall = PlasmaFacingDelayLag(
    dead_time=tau_0,
    lag_time=tau_1,
    n_stages=20,
    steady_fraction=1.0,
    decay_constant=0.0,
    initial_value=0.0,
)
step = Constant(1e-6)  # implanted tritium [mol/s]
scope = Scope(labels=["outflow"])
links = [Connection(step, wall), Connection(wall["outflow"], scope[0])]
Simulation([step, wall, scope], links, dt=60.0, log=False).run(tau_0 + tau_1)

time, (outflow,) = scope.read()
print(f"{outflow[-1] / 1e-6:.3f} against {1 - np.exp(-1):.3f} from eq. 11")
```

At t = tau_0 + tau_1 the block with 20 tanks gives 0.631 of the steady flux, against 0.632 from [Yang 2026, eq. 11].

::block{name=PlasmaFacingDelayLag}

#### Built or operated

- INEL, 1985: an ion beam implanted deuterium into a 0.5 mm disc of PCA steel. The permeation flux behind it peaked within the first few hundred seconds and then fell, over a run of about 20 000 s in which the beam was interrupted twice; TMAP7 reproduces the curve except at the very start [Ambrosek 2008, Val-2a, Fig. 27].
- IPP Garching: low-energy plasma-driven deuterium permeation through tungsten was measured at 300 K and 450 K, with an incident deuteron flux density of 6.0e19 D m-2 s-1 [Kapser 2018, sec. 2]. No measured coolant-side tritium flux from a tokamak wall was found.

#### Further reading

- [Schmid 2025]: a residence time model of the whole fuel cycle fed with time-dependent wall losses from diffusion-trapping calculations.
- [Arredondo 2021]: permeation flux densities and retained amounts for the WCLL and HCPB first walls of DEMO, computed with TESSIM-X.
- [Simon 2025]: TMAP8, the code behind the surrogate of [Yang 2026], with its verification and validation cases.

### Model B: Steady implantation-driven permeation with regime check (Doyle and Brice)

**Idea.** In steady state the implanted flux splits between the two surfaces. A single transport parameter W tells whether each surface is limited by diffusion or by recombination. Each regime has a simple closed form for the permeating fraction.

**State variables.** None for the steady split (algebraic). Mobile inventory follows from the peak concentration.

**Equations.** Transport parameter and regime boundaries [Brice 1984, eqs. 20a and 21a, and section 4], with phi the penetrating flux, k_r1 the front recombination coefficient, R the implantation range and D_1 the front diffusivity:

$$
W = \frac{\left( \phi \, k_{r1} \right)^{1/2} R}{D_1}
$$

::source[Brice 1984, eqs. 20a and 21a]{status=verified}

$$
W > 1 : \ \mathrm{DD}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

$$
\gamma^2 \alpha < W < 1 : \ \mathrm{RD}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

$$
W < \gamma^2 \alpha : \ \mathrm{RR}
$$

::source[Brice 1984, section 4, p. 240]{status=verified}

Here alpha is the effective ratio of implant depth to wall thickness, and gamma the square root of the ratio of inner to outer surface recombination coefficients, (k_r1 / k_r2)^(1/2) without a thermal gradient [Brice 1984, eqs. 20c and 21b]. DD is diffusion-limited throughout. RD is recombination-limited at the front and diffusion-limited at the back. RR is recombination-limited at both surfaces [Dolan 1994]. The general form for release kinetics of order r is given in [Doyle 1985].

Per-regime flux formulas were not found in [Brice 1984], which prints a general approximate solution for the permeating fraction (eqs. 22-23). The flux balance is [Brice 1984, eq. 8] in the site's symbols. The front surface flux after it is the profile of [Doyle 1985, eq. 13], $C(x) = C_1 + k_1 C_1^r x / D_1$ for x < R, taken at x = R with r = 2 and the release law $J_1 = k_1 C_1^r$ of its eq. 5a, rearranged (c_0 = C_1, k_f = k_1). The back surface flux is **own construction** for a slab of thickness L with back recombination coefficient k_b: [Doyle 1985, eqs. 5b and 27] give the same balance for an isothermal wall, but with x_0 (here L) in place of L − R, since that paper takes exp(R/delta) = 1:

$$
\phi = J_{rec} + J_{perm}
$$

::source[Brice 1984, eq. 8]{status=verified}

$$
J_{rec} = \frac{D \left( c_R - c_0 \right)}{R} = k_f c_0^2
$$

::source[Doyle 1985, eq. 13 at x = R, r = 2, rearranged]{status=verified}

$$
J_{perm} = \frac{D \left( c_R - c_L \right)}{L - R} = k_b c_L^2
$$

::source[own construction, built on Doyle 1985 eqs. 5b and 27]{status=own}

The permeated flux in all three regimes is given by the approximate solution of [Doyle 1985, eqs. 31 and 35], written here for quadratic release (r = 2); it is valid for 0.1 < gamma^2 < 1/alpha:

$$
J_{perm} = \phi \, v^2 = \phi \, \alpha \, \frac{1 + W}{W + \alpha \left( \gamma^2 + 1 \right)}
$$

::source[Doyle 1985, eq. 35]{status=verified}

Its limits (own reading of that equation, isothermal wall so that alpha = R/L): phi R/L in DD (W >> 1), phi alpha / W = (D/L) (phi/k_f)^(1/2) in RD, and phi / (1 + gamma^2) = phi k_b / (k_f + k_b) in RR.

A published engineering form of the RD case, with a two-layer wall, coolant back-pressure and a barrier factor, is the FUS-TPC first-wall term [Franza 2013, eqs. 3.21-3.22]:

$$
\frac{\Delta x_{coat} + \Delta x_{FW}}{P_{eff}^{FW}} = \frac{\Delta x_{coat}}{P_{coat}} + \frac{\Delta x_{FW}}{P_{FW}}
$$

::source[Franza 2013, eq. 3.21]{status=verified}

$$
\Phi_{imp}^{FW} = \frac{1}{PRF_{CP}} \, \frac{P_{eff}^{FW}(T_{av}^{FW}) \, A_{perm}^{FW}}{\Delta x_{coat} + \Delta x_{FW}} \left( \sqrt{\frac{J_{imp}^{FW}}{2 \, \sigma k_1^{coat}(T_{av}^{FW})}} - \sqrt{p_{HT}^{c}} \right)
$$

::source[Franza 2013, eq. 3.22]{status=verified}

Recycled fraction: the recycled and permeated fractions, u^2 = J_rec / phi and v^2 = J_perm / phi, sum to one [Brice 1984, eqs. 18 and 19a], here rearranged:

$$
R_{cyc} = u^2 = 1 - \frac{J_{perm}}{\phi}
$$

::source[Brice 1984, eq. 19a, rearranged]{status=verified}

Mobile inventory: without a temperature gradient the profile drops linearly from c_R to nearly zero and the average mobile concentration of [Doyle 1985, Eq. 34] reduces to half the peak (stated in the text below that equation). The mobile inventory is this average times the wall volume, I_mobile = c_bar L A:

$$
\bar{c} = \tfrac{1}{2} \, c_R
$$

::source[Doyle 1985, eq. 34, isothermal limit]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| R | implantation range, 3 keV deuterium in steel | 11 +/- 5.4 nm (SRIM, from the TMAP reports) | [FESTIM V&V] |
| phi | implanted flux in that validation case | 4.9e19 D m-2 s-1 | [FESTIM V&V] |
| gamma^2 alpha | RR boundary in the Brice and Doyle classification curve for SS 304 in INTOR | about 1e-6 | [Dolan 1994, Fig. 1.1] |
| W tungsten coating | first-wall coating assumed for DEMO HCPB | 2 mm | [Franza 2013] |
| FW permeation, bare steel | DEMO-95 studies quoted | about 18 g/d, uncertainty range 2-60 g/d | [Franza 2013] |
| FW permeation, 2 mm W | same source | below 0.1 g/d | [Franza 2013] |
| k_r | recombination coefficient | use measured values; otherwise the Pick and Sonnenberg model is recommended over Baskes; order-of-magnitude accuracy is considered good | [Dolan 1994, p. 2] |

**What it shows that a residence time cannot.** Whether permeation scales with flux (DD, RR) or with its square root (RD). How armour thickness, temperature and surface state move the wall between regimes. It gives the recycled fraction instead of assuming it.

**Main limitation.** Steady state, single effective material, no traps, no temperature gradient. Recombination coefficients vary so much with surface condition that an order-of-magnitude accuracy is considered good [Dolan 1994, p. 2]. The per-regime limits quoted above are read from [Doyle 1985, Eq. 35] and are not printed as such.

#### The same relations in Python

```python title="Regime check and permeated flux as functions"
def transport_parameter(phi, k_r1, depth, d_1):
    """W = (phi k_r1)^(1/2) R / D_1 (Brice 1984, eqs. 20a and 21a)."""
    return np.sqrt(phi * k_r1) * depth / d_1


def regime(w, alpha, gamma):
    """DD, RD or RR from W and the boundaries of Brice 1984, section 4."""
    return "DD" if w > 1 else ("RD" if w > gamma**2 * alpha else "RR")


def permeated_flux(phi, w, alpha, gamma):
    """J_perm = phi alpha (1 + W) / (W + alpha (gamma^2 + 1)) (Doyle 1985, eq. 35, r = 2)."""
    return phi * alpha * (1 + w) / (w + alpha * (gamma**2 + 1))


# 3 keV D in steel: R = 11 nm, phi = 4.9e19 /m2/s; illustrative D, k_r and L
phi, depth, d, k_r, wall = 4.9e19, 11e-9, 1e-10, 1e-27, 0.5e-3
w = transport_parameter(phi, k_r, depth, d)
j_perm = permeated_flux(phi, w, depth / wall, 1.0)  # alpha = R / L
print(f"W = {w:.3f}, {regime(w, depth / wall, 1.0)}, J_perm/phi = {j_perm / phi:.2e}")
```

With the implantation of the validation case, an illustrative D = 1e-10 m²/s, k_r = 1e-27 m⁴/s and a 0.5 mm wall with equal surfaces, W = 0.024 and the wall is in the RD regime. It passes 9.2e-4 of the implanted flux to the back (the RD limit alone gives 9.0e-4), so the recycled fraction is 0.999.

#### As a PathSim block

`PlasmaFacingImplantation` has no states: it is algebraic, so recycling, permeation and inventory follow the inflow at once. Like the page, it does not switch between regime limits. It evaluates [Doyle 1985, eq. 31], $v^2 = \alpha (1 + W) / (W + \alpha (\gamma^2 + 1))$, the permeated fraction of Eq. 35 above. It adds a temperature drop across the wall, which changes $\alpha$ and $\gamma$, and Baskes recombination coefficients $k(T)$. Its mobile inventory is the mean of the Doyle and Brice concentration profile, which equals $\tfrac{1}{2} c_R L A$ only without a temperature gradient. The inflow is tritium; the hydrogen flux is that divided by the tritium fraction and the area.

```python title="Run the block"
from pathsim_fusion import PlasmaFacingImplantation

N_A = 6.022e23  # [1/mol]
pfc = PlasmaFacingImplantation(
    area=1.0,
    thickness=wall,
    implantation_depth=depth,
    tritium_fraction=0.5,
    plasma_side_temperature=500.0,
    coolant_side_temperature=500.0,  # no gradient
    diffusivity_prefactor=d,
    diffusion_energy=0.0,
    heat_of_transport=0.0,
    recombination_prefactor=k_r * N_A,
    recombination_energy=0.0,  # [m4/mol/s]
)
print(f"{pfc.permeated_fraction(0.5 * phi / N_A):.2e}")  # same phi as above
```

With the same parameters the block passes 9.2e-4 of the implanted tritium to the coolant, as Eq. 35 does.

::block{name=PlasmaFacingImplantation}

#### Built or operated

- INEL, 1985: the plasma-driven permeation experiment above, on PCA steel. TRIM gave an implantation depth of 11 ± 5.4 nm, and 25 % of the incident ions were re-emitted at once [Ambrosek 2008, Val-2a].
- IPP Garching: the permeation flux through tungsten was the same at 300 K and 450 K within the uncertainty, although sub-surface damage formed only at 300 K; diffusion-trapping simulations put this down to the damage lying close to the implantation surface [Kapser 2018, abstract].

#### Further reading

- [Doyle 1982]: introduces the transport parameter W = R (phi K_r)^(1/2) / D, with simple expressions for recycle time, maximum inventory and permeation.
- [Doyle 1985]: the full steady theory, with the transport parameter, temperature gradients and data for many wall materials.
- [Pick 1985]: a model of atomic hydrogen at metal surfaces and a theoretical recombination rate constant.
- [Dolan 1994]: the database of tritium transport properties for ITER plasma-facing materials.

### Model C: Mobile and trapped inventories (0-D trapping)

**Idea.** Split the wall inventory into mobile and trapped parts that exchange through trapping and detrapping rates. Trap density can grow with irradiation. This is a published extension of the residence-time model.

**State variables.** Mobile inventory I_m and trapped inventory I_t (one per trap type).

**Equations** [Meschini 2025, eqs. 4-7]:

$$
\frac{dI_{i,m}}{dt} = \sum_{j \ne i} f_{j \to i} \frac{I_{j,m}}{\tau_j} - \left( 1 + \epsilon_i \right) \frac{I_{i,m}}{\tau_i} - \lambda I_{i,m} + S_{i,m} - k I_{i,m} \left( n_{i,t} - \alpha I_{i,t} \right) + p I_{i,t}
$$

::source[Meschini 2025, eq. 4]{status=verified}

$$
\frac{dI_{i,t}}{dt} = S_{i,t} + k I_{i,m} \left( n_{i,t} - \alpha I_{i,t} \right) - p I_{i,t} - \lambda I_{i,t}
$$

::source[Meschini 2025, eq. 5]{status=verified}

$$
k = k_0 \exp\left( - \frac{E_k}{k_B T} \right)
$$

::source[Meschini 2025, eq. 6]{status=verified}

$$
p = p_0 \exp\left( - \frac{E_p}{k_B T} \right)
$$

::source[Meschini 2025, eq. 7]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| p_0 | detrapping attempt frequency | order 1e13 s-1 | [Meschini 2025] |
| E_p | detrapping energy of damage-induced traps | above 1-1.5 eV | [Meschini 2025] |
| effect | first-wall and vacuum-vessel inventory increase with trapping | factor 1e3-1e4 | [Meschini 2025] |
| trap fractions | W; V44; stainless steel (TMAP8 pilot-plant study) | 3.8e-7; 4.0e-2; 3.85e-5 | [Yang 2026] |

**What it shows that a residence time cannot.** Slow, temperature-dependent build-up of tritium that is not returned to the cycle, its saturation, and its release during bake-out. It links inventory to component lifetime and replacement.

**Main limitation.** The mobile inventory still leaves with a residence time, so the permeation path is not physical. Uniform traps and temperature across the component are assumed [Meschini 2025].

#### The same relations in Python

```python title="Mobile and trapped balances as functions"
K_B = 8.617e-5  # Boltzmann constant [eV/K]


def arrhenius(prefactor, energy, temperature):
    """Trapping rate k or detrapping rate p (Meschini 2025, eqs. 6 and 7)."""
    return prefactor * np.exp(-energy / (K_B * temperature))


def wall_rhs(i_m, i_t, s_m, tau, k, p, n_t, alpha=1.0, eps=0.0, lam=1.78e-9):
    """Mobile and trapped balances of one component (Meschini 2025, eqs. 4, 5)."""
    trapping = k * i_m * (n_t - alpha * i_t) - p * i_t
    d_mobile = s_m - (1 + eps) * i_m / tau - lam * i_m - trapping
    return d_mobile, trapping - lam * i_t


# illustrative: 1e-6 mol/s in, tau = 1000 s, one trap of 1 mol, 1.5 eV, 500 K
k, p = arrhenius(1e-2, 0.0, 500.0), arrhenius(1e13, 1.5, 500.0)
i_m, i_t, dt = 0.0, 0.0, 10.0
for _ in range(20_000):  # 2.3 days
    d_m, d_t = wall_rhs(i_m, i_t, 1e-6, 1000.0, k, p, 1.0)
    i_m, i_t = i_m + dt * d_m, i_t + dt * d_t
print(f"mobile {i_m:.1e} mol, trapped {i_t:.1e} mol, p = {p:.1e} 1/s")
```

With these illustrative values the mobile inventory settles at the L0 value u tau = 1.0e-3 mol and the trap holds a further 1.3e-3 mol, $n k I_m / (k I_m + p)$ with p = 7.6e-3 1/s. A deeper trap or a colder wall raises the trapped share.

#### As a PathSim block

`PlasmaFacingTrapping` implements [Meschini 2025, eqs. 4-7] for one component, with one state for the mobile inventory and one per trap type. The inflows take the place of the transfers from other components and the source $S_{i,m}$; there is no direct source into the traps ($S_{i,t} = 0$), and $\alpha = 1$ with the trap capacity given in mol.

```python title="Run the block"
from pathsim_fusion import PlasmaFacingTrapping

traps = PlasmaFacingTrapping(
    tau=1000.0,
    loss_fraction=0.0,
    decay_constant=1.78e-9,
    temperature=500.0,
    trap_capacity=[1.0],
    trapping_prefactor=[1e-2],
    trapping_energy=[0.0],
    detrapping_prefactor=[1e13],
    detrapping_energy=[1.5],
    initial_value=0.0,
)
step = Constant(1e-6)
scope = Scope(labels=["mobile", "trapped"])
links = [
    Connection(step, traps),
    Connection(traps["mobile_inventory"], scope[0]),
    Connection(traps["trapped_inventory"], scope[1]),
]
Simulation([step, traps, scope], links, dt=10.0, log=False).run(2e5)

time, (mobile, trapped) = scope.read()
print(f"mobile {mobile[-1]:.1e} mol, trapped {trapped[-1]:.1e} mol")
```

The block reaches the same 1.0e-3 mol mobile and 1.3e-3 mol trapped.

::block{name=PlasmaFacingTrapping}

#### Built or operated

- TFTR and JET (DTE1), carbon walls: 51 % and 17 % of the injected tritium were retained over the campaigns including deuterium fuelling, and 16 % and 12 % remained long term. Most of it was co-deposited with carbon; in JET more than 95 % sat in loose flakes and dust, more on the inner divertor wall than the outer [Skinner 2001, Table 1 and p. 1622].
- JET with the ITER-like wall (beryllium main chamber, tungsten divertor): the long-term retention rate fell by more than a factor of ten (10 to 20) from the carbon wall, in global gas balance, to an upper limit of 1.5e20 D/s. Co-deposition with beryllium is the likely main mechanism; implantation dominates in tungsten but is negligible beside it [Brezinsek 2013, abstract and sec. 4.1].
- Co-deposition in growing layers is not a fixed trap population, so the measured tokamak retention is not the process this model describes; it tests the inventory scale only.

#### Further reading

- [Schmid 2025]: shows that wall retention matters for self-sufficiency only when the breeding ratio is marginal.
- [Skinner 2001]: tritium retention budgets of TFTR and JET and where the tritium was found.
- [Brezinsek 2013]: retention with the beryllium and tungsten wall of JET.

**Recommendation.** Start with model A fed by model B for the steady flux, because that needs only three numbers per component and gives the correct transient shape.

## Unverified leads

- The DD, RD and RR flux limits above are read from [Doyle 1985, Eq. 35], not transcriptions: Brice 1984 gives the general solution (eqs. 22-23), and its inventory and recycle-time expressions were not extracted. Doyle 1985 (p. 30) prints the RD/RR boundary as alpha (1 + gamma^r) instead of the gamma^2 alpha of Brice 1984; its general transport parameter is W = (phi R / D_1)(k_1/phi)^(1/r) (eq. 29a), which is the Brice 1984 form for r = 2. Dolan 1994 (p. 2) describes the DD profile as nearly linear, RD as nearly uniform and RR as peaked near R, which is the reverse of Doyle 1985 (p. 30: DD peaked at R, RR uniform); the page follows Doyle 1985.
- Equation 7 of Delaporte-Mathurin 2026 is printed with prefactor c_0/L, without D. Only its normalised time dependence is used on this page.
- The Daynes time-lag L^2 / (6 D) as an estimate of the breakthrough delay tau_0: standard, but not confirmed against a source in this session.
- Arredondo 2021 gives tritium permeation flux densities and retained amounts for the WCLL and HCPB first wall of DEMO, computed with TESSIM-X; its numbers are not used on this page yet.
- Recycling coefficient values, and measured recombination coefficients for tungsten and steels (Anderl, Causey, Pick and Sonnenberg, Baskes): only named in Dolan 1994; no numbers were taken. Its summary (p. 2) says most data fit a pre-exponential printed as ~10^18 cm4/s (the sign of the exponent looks doubtful) with activation energy 2E_S − 2E_C, 0.03 < E_C < 0.57 eV, from a private communication.
- The surrogate-predicted tau_0 and tau_1 for the three ST-E1 components are shown only in figures of Yang 2026.
- Meschini 2025 eq. 12 (multi-trap form) was read only partly; the text extraction broke the summation layout.

## References

- [Yang 2026] L. Yang, P.-C.A. Simon, E. Yildirim, J. Trueba, M. Robinson, M. Shimada. Multiscale assessment of tritium behavior in preliminary fusion pilot plant design using surrogate models in TMAP8. arXiv:2604.19647 (2026). https://arxiv.org/abs/2604.19647 (full text read)
- [Meschini 2025] S. Meschini, R. Delaporte-Mathurin, G. Tynan, S. Ferry. Impact of trapping on tritium self-sufficiency and tritium inventories in fusion power plant fuel cycles. Nuclear Fusion 65, 036010 (2025). https://doi.org/10.1088/1741-4326/adacfa (full text read)
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Brice 1984] D.K. Brice, B.L. Doyle. Steady state hydrogen transport in solids exposed to fusion reactor plasmas. Journal of Nuclear Materials 120, 230-244 (1984). https://doi.org/10.1016/0022-3115(84)90061-8 (full text read)
- [Doyle 1984] B.L. Doyle, D.K. Brice. Steady state hydrogen transport in solids exposed to fusion reactor plasmas, part II: applications of theory. Journal of Nuclear Materials 123, 1523-1530 (1984). https://doi.org/10.1016/0022-3115(84)90295-2 (abstract at https://www.osti.gov/biblio/5530243)
- [Doyle 1982] B.L. Doyle. A simple theory for maximum H inventory and release: a new transport parameter. Journal of Nuclear Materials 111-112, 628-635 (1982). https://doi.org/10.1016/0022-3115(82)90277-X (full text read)
- [Doyle 1985] B.L. Doyle, D.K. Brice. Steady state hydrogen transport in solids. Radiation Effects 89, 21-48 (1985). https://doi.org/10.1080/00337578508220694 (full text read)
- [Dolan 1994] T.J. Dolan, R.A. Anderl. Assessment of database for interaction of tritium with ITER plasma facing materials. EGG-FSP-11348, Idaho National Engineering Laboratory (1994). https://www.osti.gov/servlets/purl/10191406 (scanned report read)
- [Franza 2013] F. Franza. Tritium transport analysis in HCPB DEMO blanket with the FUS-TPC code. KIT Scientific Reports 7642 (2013). https://publikationen.bibliothek.kit.edu/1000034375
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751 (full text read)
- [FESTIM V&V] FESTIM V&V report, "Plasma-driven permeation" validation case. https://festim-vv-report.readthedocs.io/en/latest/validation/plasma-driven-permeation/plasma-driven-permeation.html (page source read)
- [Arredondo 2021] R. Arredondo, K. Schmid, F. Subba, G. Spagnuolo. Preliminary estimates of tritium permeation and retention in the first wall of DEMO due to ion bombardment. Nuclear Materials and Energy 28, 101039 (2021). https://doi.org/10.1016/j.nme.2021.101039 (full text read)
- [Ambrosek 2008] J. Ambrosek, G.R. Longhurst. Verification and validation of TMAP7. INEEL/EXT-04-01657 Rev. 2, Idaho National Engineering and Environmental Laboratory (2008). (full text read; problem Val-2a)
- [Kapser 2018] S. Kapser, M. Balden, T. Fiorini da Silva, S. Elgeti, A. Manhard, K. Schmid, T. Schwarz-Selinger, U. von Toussaint. Influence of sub-surface damage evolution on low-energy-plasma-driven deuterium permeation through tungsten. Nuclear Fusion 58, 056027 (2018). https://doi.org/10.1088/1741-4326/aab571 (full text read)
- [Skinner 2001] C.H. Skinner, C.A. Gentile, K.M. Young, J.P. Coad, J.T. Hogan, R.-D. Penzhorn, N. Bekris. Long term tritium trapping in TFTR and JET. 28th EPS Conference on Controlled Fusion and Plasma Physics, ECA 25A, 1621-1624 (2001). https://www.ipfn.tecnico.ulisboa.pt/cfn/EPS2001/fin/pdf/P4.080.pdf (full text read)
- [Brezinsek 2013] S. Brezinsek, T. Loarer, V. Phillips, H.G. Esser, S. Grünhagen, R. Smith et al. Fuel retention studies with the ITER-Like Wall in JET. Nuclear Fusion 53, 083023 (2013). https://doi.org/10.1088/0029-5515/53/8/083023 (full text read, journal version; preprint EFDA-JET-PR(12)26, https://scipub.euro-fusion.org/wp-content/uploads/2014/11/EFDP12026.pdf)
- [Schmid 2025] K. Schmid. Re-evaluation of the impact of wall retention on tritium self-sufficiency in fusion reactors. Nuclear Fusion 65, 026039 (2025). https://doi.org/10.1088/1741-4326/ada458 (abstract read; full text held)
- [Simon 2025] P.-C.A. Simon, C.T. Icenhour, G. Singh, A.D. Lindsay, C.V. Bhave, L. Yang, A.A. Riet, Y. Che, P. Humrickhouse, M. Shimada, P. Calderoni. MOOSE-based Tritium Migration Analysis Program, Version 8 (TMAP8) for advanced open-source tritium transport and fuel cycle modeling. Fusion Engineering and Design 214, 114874 (2025). https://doi.org/10.1016/j.fusengdes.2025.114874 (open copy https://www.osti.gov/servlets/purl/2567520, introduction read)
- [Pick 1985] M.A. Pick, K. Sonnenberg. A model for atomic hydrogen-metal interactions: application to recycling, recombination and permeation. Journal of Nuclear Materials 131, 208-220 (1985). https://doi.org/10.1016/0022-3115(85)90459-3 (abstract read; full text held)
