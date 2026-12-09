# FC-11 Tritium extraction system

## What it is

The tritium extraction system (TES) removes bred tritium from the breeder stream. It sits between the blanket outlet and the heat exchanger. Whatever it fails to remove drives permeation losses downstream [Humrickhouse 2015].

Tritium-laden breeder goes in. Cleaner breeder goes out to the heat exchanger, and a tritium gas stream goes to the inner fuel cycle. Performance is given by an efficiency, the fraction of inlet tritium removed [Humrickhouse 2015].

Three families exist. A permeator against vacuum (PAV) lets tritium cross a metal membrane into vacuum. A gas-liquid contactor (bubble or packed column) strips tritium into an inert gas. A liquid-vacuum contactor or vacuum sieve tray exposes the liquid, as film or droplets, directly to vacuum [Alberghi 2022; Diaz-Alvarez 2021].

## L0 block

At L0 the extraction system is a residence time with an efficiency. The
inventory $I$ leaves at the rate $I / \tau$, and the efficiency $\eta$ splits
that outflow into extracted tritium and the residual that stays in the breeder
[Meschini 2023]:

```{math}
\frac{dI}{dt} = \sum_i u_i - \frac{I}{\tau}
```

```{math}
y_\mathrm{extracted} = \eta \frac{I}{\tau} \; , \quad y_\mathrm{residual} = (1 - \eta) \frac{I}{\tau}
```

```python
from pathsim_fusion import TritiumExtractionSystem

# ARC sensitivity study: 24 h residence time, efficiency 0.7
tes = TritiumExtractionSystem(tau=24 * 3600, efficiency=0.7)
```

Every L1 block below has the same ports (`inventory`, `extracted`, `residual`,
`loss`), so it replaces the L0 block in a fuel cycle without rewiring.

## L1 candidates

### Candidate A - Permeator tube with two dimensionless numbers (PAV)

**Idea.** A tube bank is treated as plug flow with a radial series resistance: liquid boundary layer, solubility jump, membrane diffusion. Efficiency is then a closed-form function of two dimensionless numbers. Published for PbLi (Sieverts) and FLiBe (Henry), and extended to surface-limited membranes.

**State variables.** None for the steady efficiency map (algebraic). For dynamics, add one hold-up inventory with transit time L/v (own addition).

**Equations, Sieverts liquid (PbLi)** [Humrickhouse 2015, eqs. 8, 9, 16, 19, 20]:

```{math}
J = K_T C_B \frac{\zeta}{1 + \zeta}
```

```{math}
\zeta = \frac{2 \Phi_s}{K_T K_l \, d \ln(d_o / d)}
```

```{math}
\frac{\partial C_B(z)}{\partial z} = - \frac{4 K_T}{v d} \frac{\zeta}{1 + \zeta} C_B(z)
```

```{math}
\eta = 1 - \exp\left( - \frac{\tau \zeta}{1 + \zeta} \right)
```

```{math}
\tau = \frac{4 K_T L}{v d}
```

Mass-transfer coefficient from a Sherwood correlation [Humrickhouse 2015, eqs. 22, 25]:

```{math}
\mathrm{Sh} = \alpha \, \mathrm{Re}^{\beta} \, \mathrm{Sc}^{\gamma}
```

```{math}
K_T = \frac{\alpha D_l^{1-\gamma} v^{\beta} \rho^{\beta-\gamma}}{d^{1-\beta} \mu^{\beta-\gamma}}
```

**Equations, Henry liquid (FLiBe)** [Rader 2018, eqs. 12, 14, 15, 17-19], with W the Lambert function:

```{math}
\frac{\partial C_B(z)}{\partial z} = \frac{8 K_T \alpha}{v d} \left( 1 - \sqrt{\frac{C_B(z)}{\alpha} + 1} \right)
```

```{math}
\xi = \frac{\alpha}{C_0} = \frac{1}{C_0 K_h} \left( \frac{\Phi_s}{K_T \, d \ln(d_o / d)} \right)^2
```

```{math}
\beta = \sqrt{\frac{1}{\xi} + 1} + \ln\left( \sqrt{\frac{1}{\xi} + 1} - 1 \right)
```

```{math}
\eta = 1 - \xi \left\{ W\left[ \exp(\beta - \tau - 1) \right]^2 + 2 W\left[ \exp(\beta - \tau - 1) \right] \right\}
```

Limits: mass-transport limited (xi much larger than 1) and permeation limited (sqrt(xi) much less than 1, tau below 1/sqrt(xi)):

```{math}
\eta = 1 - \exp(-\tau)
```

```{math}
\eta = 1 - \left( 1 - \tau \sqrt{\xi} \right)^2
```

**Surface-limited extension** [Alberghi 2022, eqs. 32, 53, 66]. With permeation parameter W = K_r K_{s,s} t sqrt(p_l) / D and plane-wall zeta, the dimensionless local flux and the surface-limited efficiency are:

```{math}
J^* = \frac{\left( \sqrt{1 + 4 W (\zeta + 1)} - 1 \right)^2}{4 W (\zeta + 1)^2}
```

```{math}
\frac{dc^*_{l,b}}{dy^*} = - \tau \zeta J^*(y^*) \, c^*_{l,b}(y^*)
```

```{math}
\eta_\mathrm{SLR} = 1 - \frac{1}{\tau \zeta W(0) + 1}
```

W falls along the tube because it scales with local tritium pressure, so the outlet end can turn surface-limited [Alberghi 2022].

**In Python.** The same relations as functions. `k_t` is the liquid mass-transfer coefficient $K_T$, `permeability` the wall permeability $\Phi_s$, `solubility` the Sieverts or Henry constant of the liquid, `d` and `d_o` the inner and outer tube diameters.

```python
import numpy as np
from scipy.special import lambertw


def mass_transfer_coefficient(
    diffusivity, v, d, density, viscosity, alpha=0.023, beta=0.83, gamma=1 / 3
):
    """K_T from Sh = alpha Re^beta Sc^gamma [m/s]."""
    reynolds = density * v * d / viscosity
    schmidt = viscosity / (density * diffusivity)
    return alpha * reynolds**beta * schmidt**gamma * diffusivity / d


def transfer_units(k_t, length, v, d):
    """tau = 4 K_T L / (v d) [-]."""
    return 4 * k_t * length / (v * d)


# Sieverts liquid (PbLi)
def zeta(permeability, k_t, solubility, d, d_o):
    """Wall permeation over liquid mass transport [-]."""
    return 2 * permeability / (k_t * solubility * d * np.log(d_o / d))


def flux_sieverts(c, k_t, zeta):
    """Flux through the wall at the bulk concentration c [mol/m2/s]."""
    return k_t * c * zeta / (1 + zeta)


def efficiency_sieverts(tau, zeta):
    return 1 - np.exp(-tau * zeta / (1 + zeta))


# Henry liquid (FLiBe)
def alpha_henry(permeability, k_t, solubility, d, d_o):
    """Concentration scale alpha = xi C_0 [mol/m3]."""
    return (permeability / (k_t * d * np.log(d_o / d))) ** 2 / solubility


def flux_henry(c, k_t, alpha):
    return 2 * k_t * alpha * (np.sqrt(1 + c / alpha) - 1)


def efficiency_henry(tau, xi):
    beta = np.sqrt(1 / xi + 1) + np.log(np.sqrt(1 / xi + 1) - 1)
    w = lambertw(np.exp(beta - tau - 1)).real
    return 1 - xi * (w**2 + 2 * w)


# Surface-limited wall
def flux_surface_limited(w, zeta):
    """Dimensionless local flux J* for the permeation parameter W."""
    return (np.sqrt(1 + 4 * w * (zeta + 1)) - 1) ** 2 / (4 * w * (zeta + 1) ** 2)


def efficiency_surface_limited(tau, zeta, w_inlet):
    return 1 - 1 / (tau * zeta * w_inlet + 1)
```

The two published cases of the table below come back:

```python
# RAFM permeator for PbLi: K_T = 0.46 mm/s, 37.3 m tubes of 1 cm, 1.77 m/s, zeta = 0.45
tau = transfer_units(k_t=0.46e-3, length=37.3, v=1.77, d=0.01)
print(f"{efficiency_sieverts(tau, zeta=0.45):.2f}")  # 0.70

# nickel permeator for FLiBe: K_T = 0.171 mm/s, 50 m tubes of 25.4 mm, 2.5 m/s, xi = 174
tau = transfer_units(k_t=0.171e-3, length=50, v=2.5, d=25.4e-3)
print(f"{efficiency_henry(tau, xi=174):.3f}")  # 0.416, the paper gives 0.415
```

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| alpha, beta, gamma | Sherwood coefficients | 0.023, 0.83, 1/3 (Linton-Sherwood); six sets differ by about a factor two in K_T | [Humrickhouse 2015, Tables I, IV] |
| Sc (PbLi, 470 C) | Schmidt number range | 40-150 | [Humrickhouse 2015, eq. 29] |
| m_dot | PbLi flow, ARIES-CS based DEMO-like case | 26000 kg/s | [Humrickhouse 2015, eq. 31] |
| Nb permeator | 730 C, ~6180 tubes x 5 m, v = 5 m/s | eta = 0.7, zeta = 124.1, volume 3.4 m3 | [Humrickhouse 2015, Table III] |
| RAFM permeator | 470 C, d = 1 cm, ~19400 tubes x 37.3 m, v = 1.77 m/s | eta = 0.7 (optimistic bound), zeta = 0.45, K_T about 0.46 mm/s, volume 69 m3 | [Humrickhouse 2015, Tables III, IV] |
| RAFM permeator, pessimistic PbLi data | same geometry | eta about 0.03 | [Humrickhouse 2015, Table IV] |
| FLiBe / nickel permeator | L = 50 m, d = 25.4 mm, wall 0.25 mm, v = 2.5 m/s, 973.15 K | eta = 0.415, K_T = 0.171 mm/s, Sh = 837, Sc = 595, xi = 174 | [Rader 2018, Tables I, III] |
| Regime bounds | pure diffusion-limited membrane needs W above about 4e2; surface-limited below about 4e-2 | - | [Alberghi 2022] |
| eta_TES (ARC L0) | efficiency used in fuel-cycle sensitivity study | 0.7 +/- 0.3 | [Meschini 2023, Table 5] |
| tau_TES (ARC L0) | residence time | 24 h (range 1-240 h) | [Meschini 2023, Table 4] |

**What it shows that a residence time cannot.** Efficiency responds to flow, temperature, tube size and membrane choice. It shows which resistance limits extraction, and therefore which design change helps. For FLiBe, efficiency depends on inlet concentration, so it changes during start-up and load following.

**Main limitation.** Isothermal, vacuum side at zero pressure, no trapping or hold-up in the membrane, fully developed turbulent correlations. PbLi solubility uncertainty alone moves efficiency between 3 % and 70 % [Humrickhouse 2015]. The Rader FLiBe solution was verified against a TRANSFORM numerical model within 5 %, not against experiment [Rader 2018].

**As a PathSim block.** The closed forms above are steady. The block keeps the hold-up of the liquid: the tubes are split along their length into `n_cells` well-mixed cells, each losing tritium through the wall at the local flux. The state is the concentration $c_k$ of each cell, with $\tau_r = L / v$ and the inlet concentration $c_0 = \sum_i u_i / Q$:

```{math}
\frac{dc_k}{dt} = \frac{N}{\tau_r} (c_{k-1} - c_k) - \frac{4}{d} J(c_k)
```

As `n_cells` grows the steady efficiency tends to the closed form. A simplified listing of `PermeatorAgainstVacuum`, built on the flux functions above (the block in the package adds the Jacobian):

```python
from pathsim.blocks import DynamicalSystem


class PermeatorAgainstVacuum(DynamicalSystem):
    """Breeder flowing through tubes that tritium permeates into vacuum."""

    input_port_labels = None  # any number of inflows, summed [mol/s]
    output_port_labels = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

    def __init__(
        self,
        length,
        inner_diameter,
        outer_diameter,
        velocity,
        n_tubes,
        mass_transfer_coefficient,
        permeability,
        solubility_law,
        solubility,
        n_cells,
        initial_value=0.0,
    ):
        d, d_o, k_t = inner_diameter, outer_diameter, mass_transfer_coefficient
        flow_area = n_tubes * np.pi * d**2 / 4
        flow_rate = velocity * flow_area  # [m3/s]
        volume = length * flow_area  # [m3]
        cell_volume = volume / n_cells
        specific_area = 4 / d  # wall area per liquid volume [1/m]

        if solubility_law == "sieverts":
            z = zeta(permeability, k_t, solubility, d, d_o)
            flux = lambda c: flux_sieverts(c, k_t, z)
        else:
            a = alpha_henry(permeability, k_t, solubility, d, d_o)
            flux = lambda c: flux_henry(np.maximum(c, 0.0), k_t, a)

        # cell balances: carried in from upstream, lost through the wall
        def rhs(c, u, t):
            c_upstream = np.concatenate(([np.sum(u) / flow_rate], c[:-1]))
            return flow_rate / cell_volume * (c_upstream - c) - specific_area * flux(c)

        # outputs: inventory, extracted, residual, loss
        def outputs(c, u, t):
            extracted = cell_volume * specific_area * np.sum(flux(c))
            return np.array(
                [cell_volume * np.sum(c), extracted, flow_rate * c[-1], 0.0]
            )

        super().__init__(
            func_dyn=rhs,
            func_alg=outputs,
            initial_value=np.full(n_cells, initial_value / volume),
        )
```

Run on its own with a constant inflow, the RAFM permeator settles close to the closed-form 0.70. The wall data are set so that $\zeta = 0.45$; for a Sieverts liquid the efficiency depends on the wall only through $\zeta$.

```python
from pathsim import Connection, Simulation
from pathsim.blocks import Constant, Scope

d, d_o, k_t, solubility = 0.01, 0.012, 0.46e-3, 1.0
pav = PermeatorAgainstVacuum(
    length=37.3,
    inner_diameter=d,
    outer_diameter=d_o,
    velocity=1.77,
    n_tubes=19400,
    mass_transfer_coefficient=k_t,
    permeability=0.45 * k_t * solubility * d * np.log(d_o / d) / 2,  # zeta = 0.45
    solubility_law="sieverts",
    solubility=solubility,
    n_cells=50,
)
inflow = Constant(1e-3)  # tritium carried in by the breeder [mol/s]
scope = Scope(labels=["extracted", "residual"])

sim = Simulation(
    blocks=[inflow, pav, scope],
    connections=[
        Connection(inflow, pav),
        Connection(pav["extracted"], scope[0]),
        Connection(pav["residual"], scope[1]),
    ],
    dt=0.05,
    log=False,
)
sim.run(300)

time, (extracted, residual) = scope.read()
print(f"{extracted[-1] / 1e-3:.3f}")  # 0.696 with 50 cells, 0.700 in the limit
```

### Candidate B - Gas-liquid contactor (bubble column, packed column)

**Idea.** Counter-current stripping gas takes up tritium across the liquid boundary layer. The published model is Malara's 1-D axial-dispersion pair of ODEs [Malara 1995], recently re-implemented as a fuel-cycle block [Delaporte-Mathurin 2026]. Malara also gives closed forms for the efficiency when tritium is dilute in the gas.

**State variables.** Liquid tritium concentration c_T(z) and gas mole fraction y_T2(z); a few axial nodes are enough for a system model.

**Equations** [Malara 1995, eqs. 1, 2, 8], with $z = 0$ at the bottom of the column, where the gas enters:

```{math}
\epsilon_l E_l \frac{d^2 c_T}{dz^2} + u_l \frac{dc_T}{dz} - J_T a = 0
```

```{math}
\frac{1}{RT} \left( - \epsilon_g E_g \frac{d^2 (P y_{T_2})}{dz^2} + \frac{d (u_g P y_{T_2})}{dz} \right) - \frac{1}{2} J_T a = 0
```

```{math}
J_T = h_l \left( c_T - K_s \left( P y_{T_2} \right)^{0.5} \right)
```

The model only needs the product $a h_l$, which Malara correlates directly. The re-implementation splits it with the interfacial area of spherical bubbles [Delaporte-Mathurin 2026]:

```{math}
a = \frac{6 \epsilon_g}{d_b}
```

**Closed forms, tritium dilute in the gas.** With plug flow in both phases the liquid equation integrates to a number-of-transfer-units form [Malara 1995, eqs. 13, 26]. It is the same expression as the liquid-limited contactor result of [Alberghi 2022, eq. 51]:

```{math}
\eta = 1 - \exp(-\phi_l) \; , \quad \phi_l = \frac{(a h_l) H}{u_l}
```

With axial dispersion in the liquid, and a mean gas velocity along the column [Malara 1995, eqs. 13, 29-31, 34]:

```{math}
\eta = 1 - \frac{4 \, Ma}{(Ma + 1)^2 e^{\lambda_{(+)}} - (Ma - 1)^2 e^{-\lambda_{(-)}}}
```

```{math}
Ma = \left( 1 + \frac{4 \phi_l}{Bo_l} \right)^{1/2} \; , \quad \lambda_{(\pm)} = \frac{Bo_l (Ma \mp 1)}{2} \; , \quad Bo_l = \frac{u_l H}{(1 - \epsilon_g) E_l}
```

Neither closed form depends on the inlet concentration. With a non-negligible gas back-pressure, Sieverts' law makes the equilibrium line curved, so the two ODEs must be integrated.

**In Python.**

```python
def flux_to_gas(c, h_l, solubility, pressure, y_t2):
    """Local flux from liquid to gas, J_T [mol/m2/s]."""
    return h_l * (c - solubility * np.sqrt(pressure * y_t2))


def interfacial_area(gas_holdup, bubble_diameter):
    return 6 * gas_holdup / bubble_diameter


def efficiency_plug_flow(phi_l):
    return 1 - np.exp(-phi_l)


def efficiency_dispersion(phi_l, bodenstein):
    ma = np.sqrt(1 + 4 * phi_l / bodenstein)
    growing = (ma + 1) ** 2 * np.exp(bodenstein * (ma - 1) / 2)
    decaying = (ma - 1) ** 2 * np.exp(-bodenstein * (ma + 1) / 2)
    return 1 - 4 * ma / (growing - decaying)
```

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| T, P_in | temperature, gas inlet pressure | 623 K, 0.5 MPa | [Delaporte-Mathurin 2026, Table 1] |
| H, D_col | column height, width | 3 m, 0.5 m | [Delaporte-Mathurin 2026, Table 1] |
| liquid flow | PbLi through one column, half of the blanket flow | 560 kg/s | [Malara 1995, p. 696] |
| gas flow | purge gas per column | 10 mol/s | [Malara 1995, Table 2] |
| gas flow, re-implementation | purge gas | 0.19 mol/s | [Delaporte-Mathurin 2026, Table 1] |
| reference case | average gas hold-up; average a h_l; bubble diameter | 0.04; 1.21e-2 1/s; 1.6 mm | [Malara 1995, p. 696] |
| eta (numerical) | 1 m and 3 m columns at 10 mol/s | 7.8 % to 8.2 %; 22.8 % to 23.6 % | [Malara 1995, Table 2] |
| eta (closed form) | 1 m and 3 m columns at 10 mol/s | 8.55 %; 26.8 % | [Malara 1995, Table 2] |
| eta (re-implementation) | single 3 m column at 0.19 mol/s; peak value for 1 m to 5 m columns | about 10 %; 2.5 % to above 13 % | [Delaporte-Mathurin 2026] |
| proposed system | three 4.5 m columns in series per line, two lines | about 42 % per column, 80 % overall | [Malara 1995, p. 698] |
| eta (experiment) | packed columns | up to 30-31 % | [Diaz-Alvarez 2021, citing Alpy 2000 and Utili 2016] |
| eta (ITER TBM, foreseen) | gas-liquid contactor | about 44 % | [Diaz-Alvarez 2021, citing Ricapito 2015] |

**What it shows that a residence time cannot.** Efficiency against column height, diameter and gas rate, including the optimum diameter caused by axial dispersion. It also gives the tritium partial pressure in the strip gas, which sizes the downstream gas clean-up.

**Main limitation.** Hold-up, bubble size, dispersion and a h_l come from correlations printed in [Malara 1995, eqs. 18-22, 35], with no validity range stated and no surface tension given for the Bond number. The authors of the re-implementation state they could not reproduce Malara's own results [Delaporte-Mathurin 2026]. The example below shows the same gap: the quoted reference-case values give about 11 % for a 3 m column, against the 26.8 % printed in Malara's Table 2.

**As a PathSim block.** Three blocks cover this candidate, in rising order of detail:

| Block | Model | Use it when |
|---|---|---|
| `BubbleColumnExtractor` | Closed-form efficiency above, with one hold-up state | Tritium is dilute in the gas |
| `BubbleColumnStaged` | Well-mixed stages with the gas balance as an algebraic constraint | The back-pressure of tritium in the gas matters |
| `GasLiquidContactor` | The full pair of ODEs with Malara's correlations, as a boundary value problem | Column height, diameter and gas flow are the design variables |

A simplified listing of `BubbleColumnExtractor`. The state is the tritium held in the liquid, $I$, which leaves after the residence time $\tau_r = (1 - \epsilon_g) A H / Q$; the efficiency splits the outflow:

```{math}
\frac{dI}{dt} = \sum_i u_i - \frac{I}{\tau_r}
```

```python
class BubbleColumnExtractor(DynamicalSystem):
    """Bubble column with a closed-form efficiency and one hold-up state."""

    input_port_labels = None  # any number of inflows, summed [mol/s]
    output_port_labels = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

    def __init__(
        self,
        height,
        diameter,
        flow_rate,
        gas_holdup,
        volumetric_transfer_coefficient,
        dispersion_coefficient=0.0,
        initial_value=0.0,
    ):
        cross_section = np.pi * diameter**2 / 4
        self.tau = (1 - gas_holdup) * cross_section * height / flow_rate  # [s]

        # a h_l is per liquid volume here, so phi_l = a h_l tau
        phi_l = volumetric_transfer_coefficient * self.tau
        if dispersion_coefficient == 0:
            self.efficiency = efficiency_plug_flow(phi_l)
        else:
            u_l = flow_rate / cross_section
            bodenstein = u_l * height / ((1 - gas_holdup) * dispersion_coefficient)
            self.efficiency = efficiency_dispersion(phi_l, bodenstein)

        def outputs(x, u, t):
            outflow = x[0] / self.tau
            eta = self.efficiency
            return np.array([x[0], eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=lambda x, u, t: np.sum(u) - x / self.tau,
            func_alg=outputs,
            initial_value=np.array([initial_value]),
        )
```

Malara's reference column, with the hold-up and transfer coefficient quoted in the paper and its density of PbLi at 623 K:

```python
density = 10.45e3 * (1 - 1.61e-4 * 623)  # [kg/m3]
column = BubbleColumnExtractor(
    height=3.0,
    diameter=0.5,
    flow_rate=560 / density,
    gas_holdup=0.04,
    volumetric_transfer_coefficient=1.21e-2,
)
print(f"{column.tau:.1f} s, {column.efficiency:.3f}")  # 9.5 s, 0.109
```

### Candidate C - Droplet or film against vacuum (vacuum sieve tray, liquid-vacuum contactor)

**Idea.** Droplets fall through vacuum and lose tritium by diffusion to their surface. A rigid-sphere diffusion solution gives efficiency from droplet size and fall time. For films, the liquid-vacuum contactor relations give efficiency from a contact parameter.

**State variables.** None for the efficiency (algebraic). The blocks add the hold-up of the liquid in flight or in the film.

**Equations, droplets** [Mertens 2016, eqs. 1, 2; Okino 2012, eqs. 1.1, 1.9], the release from a rigid sphere after Crank, the time of flight from a nozzle, and the droplet diameter from the nozzle diameter $D_0$:

```{math}
\eta = 1 - \frac{6}{\pi^2} \sum_{n=1}^{\infty} \frac{1}{n^2} \exp\left( - \frac{4 D n^2 \pi^2 t}{d_d^2} \right)
```

```{math}
t_\mathrm{fall} = \frac{- v_n + \sqrt{v_n^2 + 2 g h_\mathrm{fall}}}{g}
```

```{math}
d_d \cong 1.89 \, D_0
```

**Equations, film against vacuum** [Alberghi 2022, eqs. 15, 18, 42, 51, 52], with tau = H K_t / (v r):

```{math}
C = \frac{K_t}{K_r} \frac{1}{K_{s,l} \sqrt{p_l}}
```

```{math}
J^* = \frac{\left( \sqrt{1 + 4/C} - 1 \right)^2}{4/C}
```

```{math}
\eta_\mathrm{LLR} = 1 - e^{-\tau}
```

```{math}
\eta_\mathrm{SLR} = 1 - \frac{1}{\tau / C(0) + 1}
```

**In Python.**

```python
GRAVITY = 9.81  # [m/s2]


def fall_time(nozzle_velocity, fall_height):
    v = nozzle_velocity
    return (-v + np.sqrt(v**2 + 2 * GRAVITY * fall_height)) / GRAVITY


def efficiency_droplet(diffusivity, time, droplet_diameter, n_terms=200):
    """Fraction released from a rigid sphere after the given time."""
    n = np.arange(1, n_terms + 1)
    exponent = -4 * diffusivity * n**2 * np.pi**2 * time / droplet_diameter**2
    return 1 - 6 / np.pi**2 * np.sum(np.exp(exponent) / n**2)


def droplet_diameter(nozzle_diameter):
    return 1.89 * nozzle_diameter


# film against vacuum
def contact_parameter(k_t, k_r, c):
    """C = K_t / (K_r c), with c = K_s,l sqrt(p_l) the bulk concentration."""
    return k_t / (k_r * c)


def flux_film(contact):
    """Dimensionless flux J* through liquid transport and surface recombination."""
    return (np.sqrt(1 + 4 / contact) - 1) ** 2 / (4 / contact)


def efficiency_film_liquid_limited(tau):
    return 1 - np.exp(-tau)


def efficiency_film_surface_limited(tau, contact_inlet):
    return 1 - 1 / (tau / contact_inlet + 1)
```

The droplet functions return the published tables:

```python
# 1.2 mm droplets leaving at 4 m/s, 0.5 m and 5 m falls
for diffusivity in (1.23e-9, 5.04e-9, 3.4e-7):
    etas = [
        efficiency_droplet(diffusivity, fall_time(4.0, h), 1.2e-3) for h in (0.5, 5.0)
    ]
    print(
        ", ".join(f"{eta:.1%}" for eta in etas)
    )  # 6.5%, 15.6% / 12.8%, 30.2% / 78.0%, 99.9%

# 0.4 mm and 1.0 mm nozzles, 1 m tank, fitted diffusivity
for nozzle, time in ((0.4e-3, 0.245), (1.0e-3, 0.238)):
    print(
        f"{efficiency_droplet(3.4e-7, time, droplet_diameter(nozzle)):.3f}"
    )  # 0.998 / 0.747
```

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| d_d, v_n | droplet diameter, nozzle exit speed | 1.2 mm, 4 m/s | [Diaz-Alvarez 2021, Table 2.1] |
| D (D in PbLi, 400 C) | literature diffusivities | 1.23e-9 and 5.04e-9 m2/s | [Diaz-Alvarez 2021, Table 2.1, citing Reiter and Edao] |
| D_eff | "quasi-dispersion coefficient" fitted to the Kyoto deuterium droplet tests, 400 C; about 300 times the literature diffusivity | 3.4e-7 m2/s | [Okino 2013] |
| validity of D_eff | nozzle diameters of the tests | 0.4 to 1.0 mm | [Mertens 2016, p. 542] |
| eta (1 m tank, fitted D_eff) | 0.4, 0.6, 0.8, 1.0 mm nozzles | 0.998, 0.951, 0.850, 0.747 | [Mertens 2016, Table 1 and p. 545] |
| eta (0.5 m / 5 m fall) | with the three D values above | 6.5 / 15.6 %; 12.8 / 30.2 %; 78.0 / 99.9 % | [Diaz-Alvarez 2021, Table 2.1] |
| eta (measured) | 1.2 mm droplets, about 0.5 m fall | at most 1.2 % (from abstract) | [Diaz-Alvarez 2021] |
| eta (DEMO requirement) | minimum for the extraction system | 80 % (from abstract) | [Diaz-Alvarez 2021] |
| Regime bounds for C | liquid-limited below about 2e-3; surface-limited above about 4e1 | - | [Alberghi 2022] |

**What it shows that a residence time cannot.** The strong dependence on droplet size, fall height and the effective diffusivity. It exposes the two-orders-of-magnitude spread between optimistic and measured performance.

**Main limitation.** The rigid-sphere model assumes diffusion control, and its efficiency rests on one fitted parameter. The fitted diffusivity comes from ratios between droplet sizes, not from an absolute release, and holds only inside the range of the tests [Okino 2013; Mertens 2016]. The KIT experiment, outside that range, suggests either a far lower mass transfer or a surface-limited process [Diaz-Alvarez 2021]. No surface recombination data for PbLi or FLiBe free surfaces were found.

**As a PathSim block.** `VacuumSieveTray` takes the droplet route. The state is the tritium in flight, which lands after the time of flight; the efficiency splits what lands. A simplified listing:

```python
class VacuumSieveTray(DynamicalSystem):
    """Breeder droplets that release tritium while they fall through vacuum."""

    input_port_labels = None  # any number of inflows, summed [mol/s]
    output_port_labels = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

    def __init__(
        self,
        droplet_diameter,
        fall_height,
        nozzle_velocity,
        diffusivity,
        n_terms=200,
        initial_value=0.0,
    ):
        self.fall_time = fall_time(nozzle_velocity, fall_height)
        self.efficiency = efficiency_droplet(
            diffusivity, self.fall_time, droplet_diameter, n_terms
        )

        def outputs(x, u, t):
            outflow = x[0] / self.fall_time
            eta = self.efficiency
            return np.array([x[0], eta * outflow, (1 - eta) * outflow, 0.0])

        super().__init__(
            func_dyn=lambda x, u, t: np.sum(u) - x / self.fall_time,
            func_alg=outputs,
            initial_value=np.array([initial_value]),
        )


tray = VacuumSieveTray(
    droplet_diameter=droplet_diameter(1.0e-3),
    fall_height=1.0,
    nozzle_velocity=3.03,
    diffusivity=3.4e-7,
)
print(f"{tray.fall_time:.3f} s, {tray.efficiency:.3f}")  # 0.238 s, 0.747
```

`LiquidVacuumContactor` takes the film route (in review, [pull request 190](https://github.com/pathsim/pathsim-fusion/pull/190)). The film of thickness $r$ and height $H$ is split into `n_cells` well-mixed cells. Each loses tritium through its free surface at the flux $J = K_t (c - c_s) = K_r c_s^2$, liquid transport in series with recombination, which is $K_t c J^*$ in the notation above:

```{math}
\frac{dc_k}{dt} = \frac{N v}{H} (c_{k-1} - c_k) - \frac{1}{r} J(c_k)
```

```python
class LiquidVacuumContactor(DynamicalSystem):
    """Breeder film whose free surface faces vacuum."""

    input_port_labels = None  # any number of inflows, summed [mol/s]
    output_port_labels = {"inventory": 0, "extracted": 1, "residual": 2, "loss": 3}

    def __init__(
        self,
        height,
        film_thickness,
        film_width,
        velocity,
        mass_transfer_coefficient,
        recombination_coefficient,
        n_cells,
        initial_value=0.0,
    ):
        k_t, k_r = mass_transfer_coefficient, recombination_coefficient
        flow_rate = velocity * film_thickness * film_width  # [m3/s]
        volume = height * film_thickness * film_width  # [m3]
        cell_volume = volume / n_cells
        specific_area = 1 / film_thickness  # free surface per liquid volume [1/m]

        def flux(c):
            c = np.maximum(c, 0.0)
            # surface concentration from K_t (c - c_s) = K_r c_s^2
            c_surface = 2 * c / (1 + np.sqrt(1 + 4 * k_r / k_t * c))
            return k_t * (c - c_surface)

        def rhs(c, u, t):
            c_upstream = np.concatenate(([np.sum(u) / flow_rate], c[:-1]))
            return flow_rate / cell_volume * (c_upstream - c) - specific_area * flux(c)

        def outputs(c, u, t):
            extracted = cell_volume * specific_area * np.sum(flux(c))
            return np.array(
                [cell_volume * np.sum(c), extracted, flow_rate * c[-1], 0.0]
            )

        super().__init__(
            func_dyn=rhs,
            func_alg=outputs,
            initial_value=np.full(n_cells, initial_value / volume),
        )
```

**Recommendation.** Start with candidate A, because it is closed-form, covers both PbLi and FLiBe, and reuses the same flux law as the blanket wall (FC-10) and heat exchanger (FC-13).

## Unverified leads

- Ricapito et al., "Tritium processing for the European test blanket systems", Fusion Sci. Technol. 67, 543-546 (2015), doi 10.13182/FST14-T75: seen only in the Diaz-Alvarez reference list, as the source of the 44 % figure.
- A search snippet for a Fusion Science and Technology paper on a conceptual vacuum sieve tray design (https://www.ans.org/pubs/journals/fst/article-12442/) stated 45 % collection efficiency for a 1 m single-stage tray at 500 C. The page was not opened, and title and authors are not confirmed.
- Okino 2016 (https://doi.org/10.1016/j.fusengdes.2015.10.004), cited by Mertens 2016 for reabsorption by neighbouring droplets, was not read.
- A packed-column HTU correlation fitted to PbLi data (for example in Alpy 2000 or the Melodie loop papers) was not found.
- The reference-case values quoted in Malara 1995 (hold-up 0.04, a h_l of 1.21e-2 1/s), its printed correlations and its Table 2 do not agree with each other in our own arithmetic. The sources of the correlations (Yoshida 1988, Sotelo 1994) were not read; they would settle the forms and the validity ranges.
- The equations of Okino 2012, Okino 2013 and Mertens 2016 were read from the text layer of the PDFs and not checked against the rendered pages.
- The Humrickhouse 2015 and Alberghi 2022 equations and tables of candidate A were not re-checked against the PDFs.

## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (read as preprint, https://www.osti.gov/servlets/purl/1236843)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (read at https://www.osti.gov/servlets/purl/1454407)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751
- [Malara 1995] C. Malara. Tritium extraction from Pb-17Li by bubble columns. Fusion Technology 28 (3P1), 693-699 (1995). https://doi.org/10.13182/FST95-A30485 (read from a scan)
- [Diaz-Alvarez 2021] E. Diaz-Alvarez. Experimental study on deuterium extraction from liquid Pb-Li with the vacuum sieve tray technique for the European DEMO fusion reactor. Doctoral thesis, KIT (2021). https://publikationen.bibliothek.kit.edu/1000142627
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Okino 2012] F. Okino, K. Noborio, Y. Yamamoto, S. Konishi. Vacuum sieve tray for tritium extraction from liquid Pb-17Li. Fusion Engineering and Design 87, 1014-1018 (2012). https://doi.org/10.1016/j.fusengdes.2012.02.071 (read; text layer only)
- [Okino 2013] F. Okino, K. Noborio, R. Kasada, S. Konishi. Enhanced mass transfer of deuterium extracted from falling liquid Pb-17Li droplets. Fusion Science and Technology 64, 543-548 (2013). https://doi.org/10.13182/FST12-546 (read; text layer only)
- [Mertens 2016] M. Mertens, D. Demange, L. Frances. Model and simulation of a vacuum sieve tray for T extraction from liquid PbLi breeding blankets. Fusion Engineering and Design 112, 541-547 (2016). https://doi.org/10.1016/j.fusengdes.2016.05.038 (read; text layer only)
- [Alpy 2000] N. Alpy, A. Terlain, V. Lorentz. Hydrogen extraction from Pb-17Li: results with a 800 mm high packed column. Fusion Engineering and Design 49-50, 775-780 (2000). https://doi.org/10.1016/S0920-3796(00)00461-0 (record only; value as quoted in Diaz-Alvarez 2021)
- [Utili 2016] M. Utili, A. Aiello, L. Laffi, A. Malavasi, I. Ricapito. Investigation on efficiency of gas liquid contactor used as tritium extraction unit for HCLL-TBM Pb-16Li loop. Fusion Engineering and Design 109-111, 1-6 (2016). https://doi.org/10.1016/j.fusengdes.2016.03.067 (record only; value as quoted in Diaz-Alvarez 2021)
- [Ricapito 2011] I. Ricapito, A. Ciampichetti, R. Lasser, Y. Poitevin, M. Utili. Tritium extraction from liquid Pb-16Li: a critical review of candidate technologies for ITER and DEMO applications. Fusion Science and Technology 60, 1159-1162 (2011). https://doi.org/10.13182/FST11-A12621 (record only)
- [Garcinuno 2017] B. Garcinuno, D. Rapisarda, I. Fernandez-Berceruelo, D. Jimenez-Rey, J. Sanz, C. Moreno, I. Palermo, A. Ibarra. Design and fabrication of a permeator against vacuum prototype for small scale testing at lead-lithium facility. Fusion Engineering and Design 124, 871-875 (2017). https://doi.org/10.1016/j.fusengdes.2017.02.060 (record only)
- [D'Auria 2017] V. D'Auria, S. Dulla, P. Ravetto, L. Savoldi, M. Utili, R. Zanino. Tritium extraction from lithium-lead in the EU DEMO blanket using permeator against vacuum. Fusion Science and Technology 71, 537-543 (2017). https://doi.org/10.1080/15361055.2017.1291252 (record only)
