---
id: FC-11
title: "Tritium extraction system"
aka: "TES"
order: 110
status: extended
caption: "The system recovers tritium from the breeder before it reaches the heat exchanger."
summary: "Takes the bred tritium out of the breeder, between the blanket outlet and the heat exchanger. Whatever it fails to remove is carried on to the heat exchanger and drives the permeation losses there."
receives: "Breeder carrying bred tritium, from the breeding blanket (FC-10)"
sends: "Extracted tritium to the inner fuel cycle; cleaner breeder to the heat exchanger (FC-13)"
technologies:
  - key: A
    name: "Permeator against vacuum"
    anchor: a-permeator-against-vacuum
    how: "The breeder flows through metal tubes. Tritium crosses the tube wall into a vacuum."
    reported: "3 % to 70 % for PbLi, depending on the diffusivity and solubility data, and 42 % for a FLiBe design in models; 0.1 % to 39 % predicted for a small prototype; a niobium mock-up in flowing PbLi measured permeation but no efficiency."
    blocks: ["PermeatorAgainstVacuum"]
  - key: B
    name: "Gas-liquid contactor"
    anchor: b-gas-liquid-contactor
    how: "An inert gas bubbles up through the breeder, or the breeder runs down a packed column, and the gas carries the tritium away."
    reported: "26 % on average and up to 44 % measured in a packed column with deuterium at TRIEX-II, 20 % to 31 % in an earlier packed column; 8 % to 27 % per column in models."
    blocks: ["BubbleColumnExtractor", "BubbleColumnStaged", "GasLiquidContactor"]
  - key: C
    name: "Vacuum sieve tray"
    anchor: c-vacuum-sieve-tray
    how: "The breeder falls through a vacuum as droplets, which release tritium during the fall."
    reported: "75 % to 99.8 % predicted with a fitted diffusivity; at most 1.2 % measured at KIT."
    blocks: ["VacuumSieveTray"]
  - key: D
    name: "Liquid-vacuum contactor"
    anchor: d-liquid-vacuum-contactor
    how: "The breeder runs as a film whose free surface faces a vacuum."
    reported: "No measurement found; 1.4 % to 11 % predicted for 500 free-surface channels in DEMO conditions."
    blocks: ["LiquidVacuumContactor"]
---
## What it does

The tritium extraction system (TES) sits in the breeder loop between the blanket outlet and the heat exchanger. It splits the bred tritium into an extracted stream, sent to the inner fuel cycle, and a residual carried on with the breeder to the heat exchanger [Humrickhouse 2015].

Its performance is one number, the extraction efficiency: the fraction of the tritium entering with the breeder that is removed in one pass,

$$
\eta = 1 - \frac{c_\mathrm{out}}{c_\mathrm{in}}
\label{efficiency}
$$

::source[Malara 1995, eq. 26, rearranged]{status=verified}

The same definition is used for the permeator against vacuum [D'Auria 2017, p. 538].

:::where
- $c_\mathrm{in}$: tritium concentration in the breeder entering the system [mol/m³]
- $c_\mathrm{out}$: tritium concentration in the breeder leaving it [mol/m³]
:::

The extracted stream is the fuel the plant breeds. The residual sets the tritium pressure in the heat exchanger, and so the permeation into the coolant [Humrickhouse 2015].

Four technologies are proposed: a permeator against vacuum, a gas-liquid contactor, and liquid exposed directly to vacuum as droplets or as a film [Alberghi 2022; Diaz-Alvarez 2021]. None has been demonstrated at plant scale, and published efficiencies for the same technology differ by more than an order of magnitude.

## L0 model

At L0 the extraction system is a residence time with a fixed efficiency [Meschini 2023]. The tritium inventory $I$ of the system leaves at the rate $I / \tau$; a loss fraction $\epsilon$ of that outflow and radioactive decay are removed as well:

$$
\frac{dI}{dt} = \sum_i u_i - (1 + \epsilon) \, \frac{I}{\tau} - \lambda I
\label{l0-balance}
$$

::source[Meschini 2023, eqs. A.3, A.13, rearranged]{status=verified}

and the efficiency splits that outflow between the two outlets:

$$
y_\mathrm{extracted} = \eta \, \frac{I}{\tau} \; , \qquad y_\mathrm{residual} = (1 - \eta) \, \frac{I}{\tau}
\label{l0-outlets}
$$

::source[Meschini 2023, Table A.12]{status=verified}

:::where
- $I$: tritium inventory of the extraction system [mol]
- $u_i$: the tritium inflows, summed [mol/s]
- $\tau$: residence time [s]
- $\epsilon$: non-radioactive loss, as a fraction of the outflow [-]
- $\lambda$: decay constant of tritium [1/s]
- $\eta$: extraction efficiency, as in [](#eq:efficiency) [-]
- $y_\mathrm{extracted}$: tritium sent to the inner fuel cycle [mol/s]
- $y_\mathrm{residual}$: tritium that stays in the breeder [mol/s]
:::

Both parameters are inputs. The ARC study varies the efficiency over 0.7 ± 0.3 and the residence time over 1 h to 240 h around 24 h [Meschini 2023, Tables 4, 5]. The model says nothing about what sets either number, which is what the L1 models add.

::block{name=TritiumExtractionSystem}

```python title="The L0 block"
from pathsim_fusion import TritiumExtractionSystem

# ARC sensitivity study: 24 h residence time, efficiency 0.7
tes = TritiumExtractionSystem(tau=24 * 3600, efficiency=0.7)
```

Every L1 block below has the same four output ports (`inventory`, `extracted`, `residual`, `loss`), so it replaces the L0 block in a fuel cycle without rewiring.

## L1 models

### A. Permeator against vacuum

The breeder flows through a bank of parallel metal tubes with a vacuum outside. Tritium has to cross three resistances in series to leave: the boundary layer of the liquid at the wall, the change of solubility from liquid to metal, and diffusion through the tube wall. The model treats each tube as plug flow and solves for the concentration along it [Humrickhouse 2015].

It assumes an isothermal tube, zero tritium pressure on the vacuum side, no tritium held in the wall, and fully developed turbulent flow.

#### Liquid that follows Sieverts' law (PbLi)

In PbLi, as in the metal wall, the dissolved concentration goes with the square root of the tritium pressure. The three resistances then add up to a flux that is linear in the bulk concentration [Humrickhouse 2015, eqs. 8, 9]:

$$
J = K_T \, c \, \frac{\zeta}{1 + \zeta}
\label{pav-flux}
$$

::source[Humrickhouse 2015, eq. 8 (INL preprint)]{status=verified}

$$
\zeta = \frac{2 \, \Phi_s}{K_T \, K_{S,l} \, d \, \ln(d_o / d)}
\label{pav-zeta}
$$

::source[Humrickhouse 2015, eq. 9 (INL preprint)]{status=verified}

:::where
- $J$: tritium flux through the wall, per unit of inner wall area [mol/m²/s]
- $c$: bulk tritium concentration in the liquid [mol/m³]
- $K_T$: mass-transfer coefficient of the liquid boundary layer [m/s]
- $\Phi_s$: permeability of the tube wall [mol/m/s/Pa$^{1/2}$]
- $K_{S,l}$: Sieverts constant of the liquid [mol/m³/Pa$^{1/2}$]
- $d$, $d_o$: inner and outer tube diameter [m]
:::

The dimensionless number $\zeta$ compares how easily tritium permeates the wall with how easily it reaches the wall. For $\zeta \gg 1$ the liquid boundary layer limits and $J \to K_T c$. For $\zeta \ll 1$ the wall limits and $J \to K_T c \, \zeta$.

A balance over a slice of tube gives the concentration along it [Humrickhouse 2015, eq. 16]:

$$
\frac{dc}{dz} = - \frac{4 K_T}{v \, d} \, \frac{\zeta}{1 + \zeta} \, c
\label{pav-profile}
$$

::source[Humrickhouse 2015, eq. 16 (INL preprint)]{status=verified}

and integrating over the tube length gives the efficiency in closed form [Humrickhouse 2015, eqs. 19, 20]:

$$
\eta = 1 - \exp\left( - \frac{\tau^* \zeta}{1 + \zeta} \right)
\label{pav-eta}
$$

::source[Humrickhouse 2015, eq. 19 (INL preprint)]{status=verified}

$$
\tau^* = \frac{4 K_T L}{v \, d}
\label{pav-tau}
$$

::source[Humrickhouse 2015, eq. 20 (INL preprint)]{status=verified}

:::where
- $z$: distance along the tube [m]
- $v$: liquid velocity in the tube [m/s]
- $L$: tube length [m]
- $\tau^*$: number of transfer units of the liquid side, written $\tau$ in the source [-]
:::

The mass-transfer coefficient comes from a Sherwood correlation [Humrickhouse 2015, eqs. 22, 23]:

$$
\mathrm{Sh} = \frac{K_T \, d}{D_l} = \alpha \, \mathrm{Re}^{\beta} \, \mathrm{Sc}^{\gamma}
\label{pav-sherwood}
$$

::source[Humrickhouse 2015, eqs. 22, 23 (INL preprint)]{status=verified}

:::where
- $D_l$: diffusivity of tritium in the liquid [m²/s]
- $\mathrm{Re} = \rho v d / \mu$: Reynolds number, with $\rho$ the density and $\mu$ the viscosity of the liquid [-]
- $\mathrm{Sc} = \mu / (\rho D_l)$: Schmidt number [-]
- $\alpha$, $\beta$, $\gamma$: coefficients of the correlation; 0.023, 0.83, 1/3 in the Linton-Sherwood form [-]
:::

#### Liquid that follows Henry's law (FLiBe)

In FLiBe the dissolved concentration goes with the pressure itself, while the wall still follows Sieverts' law. The flux is then not linear in the concentration, and the efficiency depends on how much tritium comes in. The balance along the tube becomes [Rader 2018, eqs. 11, 12, 15]:

$$
\frac{dc}{dz} = \frac{8 K_T \, c^*}{v \, d} \left( 1 - \sqrt{\frac{c}{c^*} + 1} \right)
\label{pav-henry-profile}
$$

::source[Rader 2018, eq. 12 (OSTI accepted manuscript)]{status=verified}

$$
c^* = \frac{1}{K_H} \left( \frac{\Phi_s}{K_T \, d \, \ln(d_o / d)} \right)^2 , \qquad \xi = \frac{c^*}{c_\mathrm{in}}
\label{pav-xi}
$$

::source[Rader 2018, eqs. 11, 15 (OSTI accepted manuscript)]{status=verified}

:::where
- $K_H$: Henry constant of the liquid [mol/m³/Pa]
- $c^*$: the concentration at which the liquid and the wall resist equally, written $\alpha$ in the source [mol/m³]
- $\xi$: that concentration relative to the inlet concentration [-]
:::

Its solution uses the Lambert function $\mathcal{W}$ [Rader 2018, eqs. 17, 14]:

$$
\eta = 1 - \xi \left\{ \mathcal{W}\!\left[ e^{\, b - \tau^* - 1} \right]^2 + 2 \, \mathcal{W}\!\left[ e^{\, b - \tau^* - 1} \right] \right\}
\label{pav-henry-eta}
$$

::source[Rader 2018, eq. 17 (OSTI accepted manuscript)]{status=verified}

$$
b = \sqrt{\frac{1}{\xi} + 1} + \ln\left( \sqrt{\frac{1}{\xi} + 1} - 1 \right)
\label{pav-henry-b}
$$

::source[Rader 2018, eq. 14 (OSTI accepted manuscript)]{status=verified}

It has two limits [Rader 2018, eqs. 18, 19]. When the liquid limits ($\xi \gg 1$) the Sieverts result with $\zeta \to \infty$ comes back, $\eta = 1 - e^{-\tau^*}$. When the wall limits ($\sqrt{\xi} \ll 1$ and $\tau^* < 1 / \sqrt{\xi}$):

$$
\eta = 1 - \left( 1 - \tau^* \sqrt{\xi} \right)^2
\label{pav-henry-limit}
$$

::source[Rader 2018, eq. 19 (OSTI accepted manuscript)]{status=verified}

#### Wall limited by its surface

The relations above take diffusion through the wall as the slow step in the metal. If recombination at the vacuum-side surface is slow instead, the local flux falls below [](#eq:pav-flux). For a plane wall of thickness $t$, with $J^* = J / (\zeta K_T c)$, the flux divided by $D_s K_{S,s} \sqrt{p_l} / t$ as in the source [Alberghi 2022, eqs. 32, 66]:

$$
J^* = \frac{\left( \sqrt{1 + 4 W (\zeta + 1)} - 1 \right)^2}{4 W (\zeta + 1)^2} , \qquad W = \frac{K_r \, K_{S,s} \, t \, \sqrt{p_l}}{D_s}
\label{pav-surface}
$$

::source[Alberghi 2022, eq. 32; W as defined on p. 2, with p_l for p_g (PoliTO postprint)]{status=verified}

$$
\eta_\mathrm{SLR} = 1 - \frac{1}{\tau^* \zeta \, W_\mathrm{in} + 1}
\label{pav-surface-eta}
$$

::source[Alberghi 2022, eq. 66 (PoliTO postprint)]{status=verified}

:::where
- $W$: permeation parameter, large when the surface is fast [-]
- $K_r$: recombination coefficient of the surface
- $K_{S,s}$: Sieverts constant of the wall metal
- $D_s$: diffusivity of tritium in the wall metal [m²/s]
- $p_l$: tritium pressure in equilibrium with the liquid [Pa]
- $\eta_\mathrm{SLR}$: efficiency in the surface-limited regime, with $W_\mathrm{in}$ the value of $W$ at the inlet [-]
:::

For a wall between two gases, Alberghi finds it diffusion-limited for $W$ above about 400 and surface-limited below about 0.07 [Alberghi 2022, p. 3]; with a liquid on one side the boundaries between regimes depend on $\zeta$ as well. Because $W$ falls with the local tritium pressure, the outlet end of a tube can turn surface-limited while the inlet is not [Alberghi 2022].

#### The same relations in Python

```python title="Permeator relations as functions"
import numpy as np
from scipy.special import lambertw


def mass_transfer_coefficient(
    diffusivity, v, d, density, viscosity, alpha=0.023, beta=0.83, gamma=1 / 3
):
    """K_T from the Sherwood correlation [m/s]."""
    reynolds = density * v * d / viscosity
    schmidt = viscosity / (density * diffusivity)
    return alpha * reynolds**beta * schmidt**gamma * diffusivity / d


def transfer_units(k_t, length, v, d):
    """tau* = 4 K_T L / (v d) [-]."""
    return 4 * k_t * length / (v * d)


# Sieverts liquid (PbLi)
def zeta(permeability, k_t, solubility, d, d_o):
    """Permeation through the wall over transport to the wall [-]."""
    return 2 * permeability / (k_t * solubility * d * np.log(d_o / d))


def flux_sieverts(c, k_t, zeta):
    """Flux through the wall at the bulk concentration c [mol/m2/s]."""
    return k_t * c * zeta / (1 + zeta)


def efficiency_sieverts(tau, zeta):
    return 1 - np.exp(-tau * zeta / (1 + zeta))


# Henry liquid (FLiBe)
def concentration_scale(permeability, k_t, solubility, d, d_o):
    """c*, the concentration at which liquid and wall resist equally [mol/m3]."""
    return (permeability / (k_t * d * np.log(d_o / d))) ** 2 / solubility


def flux_henry(c, k_t, c_star):
    return 2 * k_t * c_star * (np.sqrt(1 + c / c_star) - 1)


def efficiency_henry(tau, xi):
    b = np.sqrt(1 / xi + 1) + np.log(np.sqrt(1 / xi + 1) - 1)
    w = lambertw(np.exp(b - tau - 1)).real
    return 1 - xi * (w**2 + 2 * w)


# wall limited by its surface
def flux_surface_limited(w, zeta):
    """Local flux divided by zeta * K_T * c, J* [-]."""
    return (np.sqrt(1 + 4 * w * (zeta + 1)) - 1) ** 2 / (4 * w * (zeta + 1) ** 2)


def efficiency_surface_limited(tau, zeta, w_inlet):
    return 1 - 1 / (tau * zeta * w_inlet + 1)
```

The functions return the two published designs of the table below:

```python title="Check against the published designs"
# RAFM permeator for PbLi: K_T = 0.46 mm/s, 37.3 m tubes of 1 cm, 1.77 m/s, zeta = 0.45
tau = transfer_units(k_t=0.46e-3, length=37.3, v=1.77, d=0.01)
print(f"{efficiency_sieverts(tau, zeta=0.45):.2f}")  # 0.70

# nickel permeator for FLiBe: K_T = 0.171 mm/s, 50 m tubes of 25.4 mm, 2.5 m/s, xi = 174
tau = transfer_units(k_t=0.171e-3, length=50, v=2.5, d=25.4e-3)
print(f"{efficiency_henry(tau, xi=174):.3f}")  # 0.416, the paper gives 0.415
```

#### Published values

| Case | Conditions | Result | Source |
|---|---|---|---|
| Sherwood coefficients | Linton-Sherwood: 0.023, 0.83, 1/3 | Six published sets differ by about a factor of two in $K_T$ | [Humrickhouse 2015, Tables I, IV] |
| PbLi Schmidt number | 470 °C | 40 to 150 | [Humrickhouse 2015, eq. 29] |
| PbLi flow | DEMO-like case based on ARIES-CS | 26 000 kg/s | [Humrickhouse 2015, eq. 31] |
| Niobium permeator, PbLi | 730 °C, about 6180 tubes of 5 m, 5 m/s | $\eta$ = 0.7, $\zeta$ = 124.1, volume 3.4 m³ | [Humrickhouse 2015, Table III] |
| RAFM steel permeator, PbLi | 470 °C, 1 cm tubes, about 19 400 tubes of 37.3 m, 1.77 m/s | $\eta$ = 0.7 (optimistic bound), $\zeta$ = 0.45, $K_T$ about 0.46 mm/s, volume 69 m³ | [Humrickhouse 2015, Tables III, IV] |
| Same, pessimistic PbLi data | Same geometry | $\eta$ about 0.03 | [Humrickhouse 2015, Table IV] |
| Nickel permeator, FLiBe | 50 m tubes of 25.4 mm, wall 0.25 mm, 2.5 m/s, 973 K | $\eta$ = 0.415, $K_T$ = 0.171 mm/s, Sh = 837, Sc = 595, $\xi$ = 174 | [Rader 2018, Tables I, III] |
| Niobium permeator, PbLi, DCLL for ARIES-CS | 26.6 t/s at 973 K, 7690 tubes of 5 m and 10 mm outer diameter, $h_l$ = 3.5 mm/s assumed | $\eta$ = 0.69 | [Ricapito 2011, Table II, citing Merrill and Wong 2007] |
| Prototype for the CIEMAT PbLi loop | 7 channels, 1.26 m² of membrane, 2 kg/s and 39 kg/s | Vanadium 21 % to 39 %; α-iron 0.1 % to 28 %, depending on the PbLi solubility data | [Garcinuno 2017, Table 3] |

:::discrepancy[Material data move the answer more than the model does]
With the same geometry and the same equations, the efficiency of the steel permeator for PbLi is 70 % with one set of published diffusivity and solubility data for tritium in PbLi and 3 % with another [Humrickhouse 2015, Table IV]. A study with this model has to state which property set it uses, and should sample the spread.
:::

:::note[How far this has been checked]
The FLiBe solution was verified against a numerical model in TRANSFORM to within 5 %, not against an experiment [Rader 2018]. No measured efficiency of a permeator against vacuum at relevant scale was found.
:::

#### As a PathSim block

The closed forms above are steady. A fuel cycle model also needs the tritium held in the tubes, so the block splits the tubes along their length into $N$ well-mixed cells. Each cell is the stirred-tank balance of [Hattab 2026, eq. 23], divided by the cell volume: it receives the liquid of the cell upstream, its outflow leaves at the cell concentration, and it loses tritium through its wall at the local flux. For a tube cell of length $L/N$ the flow over the cell volume is $N v / L$ and the wall area over the volume is $4/d$:

$$
\frac{dc_k}{dt} = \frac{N v}{L} \left( c_{k-1} - c_k \right) - \frac{4}{d} \, J(c_k) , \qquad k = 1 \ldots N
\label{pav-cells}
$$

::source[own construction, built on Hattab 2026, eq. 23, with the flux of Humrickhouse 2015, eq. 8]{status=own}

:::where
- $c_k$: tritium concentration in cell $k$, the state of the block [mol/m³]
- $c_0 = \sum_i u_i / Q$: concentration at the inlet, from the tritium inflows $u_i$ and the volumetric flow $Q$ of the liquid
- $J$: the flux of [](#eq:pav-flux) for a Sieverts liquid, or its Henry counterpart
:::

As $N$ grows the steady efficiency tends to the closed forms. A simplified listing of `PermeatorAgainstVacuum`, built on the functions above (the block in the package adds the Jacobian):

```python title="PermeatorAgainstVacuum, simplified"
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

            def flux(c):
                return flux_sieverts(c, k_t, z)
        else:
            c_star = concentration_scale(permeability, k_t, solubility, d, d_o)

            def flux(c):
                return flux_henry(np.maximum(c, 0.0), k_t, c_star)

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

Run on its own with a constant inflow, the steel permeator settles close to the closed-form 0.70. The wall data are set so that $\zeta = 0.45$; for a Sieverts liquid the efficiency depends on the wall only through $\zeta$.

```python title="Run the block"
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

::block{name=PermeatorAgainstVacuum}

**What it adds to L0.** The efficiency responds to flow, temperature, tube size and wall material. The model shows which resistance limits extraction, and so which design change helps. For FLiBe the efficiency depends on the inlet concentration, so it changes during start-up and load following.

#### Built or operated

- TRIEX-II, ENEA Brasimone: the niobium mock-up PAV-ONE, 16 U-tubes in a vacuum chamber, ran in flowing PbLi at about 450 °C and 1.2 kg/s with 170 to 360 Pa of hydrogen. It permeated about 1e-8 mol/s, the first operation of a permeator against vacuum in flowing PbLi; no efficiency is reported [Papa 2023].
- CIEMAT: a rectangular multi-channel permeator with vanadium membranes and a steel structure was designed for the CIEMAT lead-lithium loop, which carries 1.5 % of the mass flow of one DEMO DCLL loop [Garcinuno 2017].
- INL: the TEX loop was designed in 2021 to measure the efficiency of vacuum permeator membranes in PbLi [Taylor 2021].
- No permeator against vacuum operated with FLiBe was found.

#### Further reading

- [Papa 2023]: the TRIEX-II test campaign, with permeated fluxes and partial-pressure drops.
- [Taylor 2021]: design of a PbLi loop for permeator tests, with a summary of the TRITEX and CLIPPER loops.
- [Urgorri 2023]: analytical efficiency of a permeator and of a free surface against vacuum in a DEMO-like loop; a sufficiently permeable membrane needs about ten times fewer channels than a free surface.
- [D'Auria 2017]: permeator against vacuum for the EU DEMO lithium-lead blanket. Channels several tens of metres long reach 80 %; niobium is the best membrane, and surface effects change the required length by up to a factor of 3.

### B. Gas-liquid contactor

An inert purge gas is brought into contact with the breeder, as bubbles rising through a column of liquid or as gas flowing up a packed column that the liquid runs down. Tritium leaves the liquid across its boundary layer and is carried out by the gas. The published model is a pair of ordinary differential equations along the column, with axial dispersion in both phases [Malara 1995], recently re-implemented as a fuel cycle block [Delaporte-Mathurin 2026].

#### Balances along the column

With $z = 0$ at the bottom, where the gas enters, the liquid balance, the gas balance and the flux between them are [Malara 1995, eqs. 1, 2, 8]:

$$
\epsilon_l E_l \frac{d^2 c}{dz^2} + u_l \frac{dc}{dz} - J \, a = 0
\label{glc-liquid}
$$

::source[Malara 1995, eq. 1]{status=verified}

$$
\frac{1}{R T} \left( - \epsilon_g E_g \frac{d^2 (P y)}{dz^2} + \frac{d (u_g P y)}{dz} \right) - \frac{1}{2} J \, a = 0
\label{glc-gas}
$$

::source[Malara 1995, eq. 2]{status=verified}

$$
J = h_l \left( c - K_{S,l} \sqrt{P y} \right)
\label{glc-flux}
$$

::source[Malara 1995, eq. 8]{status=verified}

:::where
- $c$: tritium concentration in the liquid [mol/m³]
- $y$: mole fraction of T$_2$ in the gas [-]
- $P$: gas pressure, which falls with height by the weight of the liquid [Pa]
- $u_l$, $u_g$: superficial velocities of liquid and gas [m/s]
- $\epsilon_l$, $\epsilon_g$: volume fractions of liquid and gas, $\epsilon_g$ being the gas hold-up [-]
- $E_l$, $E_g$: axial dispersion coefficients of liquid and gas [m²/s]
- $h_l$: mass-transfer coefficient of the liquid boundary layer [m/s]
- $a$: interfacial area per unit of column volume [1/m]
- $K_{S,l}$: Sieverts constant of the liquid [mol/m³/Pa$^{1/2}$]
- $R$, $T$: gas constant and temperature
:::

The factor ½ in [](#eq:glc-gas) is there because two tritium atoms leave the liquid for each T$_2$ molecule in the gas. The model only needs the product $a h_l$, which Malara correlates directly. The re-implementation splits it with the area of spherical bubbles of diameter $d_b$, $a = 6 \epsilon_g / d_b$ [Delaporte-Mathurin 2026].

#### Closed forms when tritium is dilute in the gas

When the gas carries so little tritium that its back-pressure can be neglected, the liquid equation can be solved on its own. With plug flow in both phases it gives a number-of-transfer-units form [Malara 1995, eqs. 13, 26], the same expression as the liquid-limited contactor of [Alberghi 2022, eq. 51]:

$$
\eta = 1 - e^{-\phi_l} , \qquad \phi_l = \frac{(a h_l) \, H}{u_l}
\label{glc-plug}
$$

::source[Malara 1995, eqs. 13, 26]{status=verified}

With axial dispersion in the liquid, and a mean gas velocity along the column [Malara 1995, eqs. 13, 29-31, 34]:

$$
\eta = 1 - \frac{4 \, Ma}{(Ma + 1)^2 \, e^{\lambda_{(+)}} - (Ma - 1)^2 \, e^{-\lambda_{(-)}}}
\label{glc-dispersion}
$$

::source[Malara 1995, eqs. 31, 34]{status=verified}

$$
Ma = \sqrt{1 + \frac{4 \phi_l}{Bo_l}} , \qquad \lambda_{(\pm)} = \frac{Bo_l \, (Ma \mp 1)}{2} , \qquad Bo_l = \frac{u_l H}{(1 - \epsilon_g) \, E_l}
\label{glc-groups}
$$

::source[Malara 1995, eqs. 13, 29, 30]{status=verified}

:::where
- $H$: height of the column [m]
- $\phi_l$: number of transfer units of the liquid [-]
- $Bo_l$: Bodenstein number of the liquid, large for plug flow, small for a well-mixed column [-]
:::

Neither closed form depends on the inlet concentration. When the back-pressure of tritium in the gas is not negligible, Sieverts' law bends the equilibrium line and the two balances have to be integrated together.

#### The same relations in Python

```python title="Contactor relations as functions"
def flux_to_gas(c, h_l, solubility, pressure, y_t2):
    """Local flux from liquid to gas, J [mol/m2/s]."""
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

#### Published values

| Case | Conditions | Result | Source |
|---|---|---|---|
| Reference column | 623 K, gas inlet at 0.5 MPa, 3 m high, 0.5 m wide | | [Malara 1995, Table 2] |
| Liquid flow | PbLi through one column, half of the blanket flow | 560 kg/s | [Malara 1995, p. 696] |
| Gas flow | Purge gas per column | 10 mol/s | [Malara 1995, Table 2] |
| Gas flow in the re-implementation | Purge gas | 0.19 mol/s | [Delaporte-Mathurin 2026, Table 1] |
| Reference-case values | Average gas hold-up; average $a h_l$; bubble diameter | 0.04; 1.21 × 10⁻² 1/s; 1.6 mm | [Malara 1995, p. 696] |
| Efficiency, numerical | 1 m and 3 m columns at 10 mol/s | 7.8 % to 8.2 %; 22.8 % to 23.6 % | [Malara 1995, Table 2] |
| Efficiency, closed form | 1 m and 3 m columns at 10 mol/s | 8.55 %; 26.8 % | [Malara 1995, Table 2] |
| Efficiency, re-implementation | 3 m column at 0.19 mol/s; peak for 1 m to 5 m columns | About 10 %; 2.5 % to above 13 % | [Delaporte-Mathurin 2026] |
| Proposed system | Three 4.5 m columns in series per line, two lines | About 42 % per column, 80 % overall | [Malara 1995, p. 698] |
| Efficiency, measured | Packed columns | Up to 30 % to 31 % | [Diaz-Alvarez 2021, Sec. 2.1, citing Alpy 2000 and Utili 2016] |
| Efficiency, measured | 800 mm packed column, argon, five tests | 20 % to 31 % | [Ricapito 2011, Table I, citing Alpy 2000] |
| Efficiency foreseen for the ITER test blanket | Gas-liquid contactor | About 44 % | [Diaz-Alvarez 2021, Sec. 2.1, citing Ricapito 2015] |

:::discrepancy[The reference case of the source paper does not reproduce]
With the gas hold-up and transfer coefficient that Malara quotes for the reference column, the plug-flow closed form [](#eq:glc-plug) gives 11 % for the 3 m column. Malara's Table 2 prints 26.8 % for his closed form with dispersion, although dispersion can only lower the plug-flow value. The example below shows the calculation. By our own arithmetic the printed correlations, the quoted reference values and Table 2 do not agree with each other, and the authors of the re-implementation also report that they could not reproduce the paper's results [Delaporte-Mathurin 2026].

The correlations for hold-up, bubble size, dispersion and $a h_l$ are printed without a validity range, and no surface tension is given for the Bond number [Malara 1995, eqs. 18-22, 35]. Malara prints the Galilei number as $g D^3 / \nu_l$ [Malara 1995, eq. 23]; the source of the hold-up and $a h_l$ correlations defines it as $g D^3 / \nu_l^2$ and fitted them to water, glycol, methanol and salt solutions in columns of 15 cm to 60 cm [Akita 1973, eqs. 5, 11, 18, Tables I, II], far from liquid PbLi. The gas dispersion correlation $E_g = 0.2 D^2 u_{g0}$ has units of m³/s as printed, not the m²/s of $E_g$ in [](#eq:glc-gas) [Malara 1995, eq. 19 and nomenclature]. Treat the absolute efficiency of this model as uncertain by a factor of two to three until the original correlations have been checked.
:::

#### As PathSim blocks

Three blocks cover this technology, in rising order of detail:

| Block | Model | Use it when |
|---|---|---|
| `BubbleColumnExtractor` | The closed forms [](#eq:glc-plug) and [](#eq:glc-dispersion), with one hold-up state | Tritium is dilute in the gas |
| `BubbleColumnStaged` | Well-mixed stages, with the gas balance as an algebraic constraint | The back-pressure of tritium in the gas matters |
| `GasLiquidContactor` | The full balances [](#eq:glc-liquid) to [](#eq:glc-flux) with Malara's correlations, as a boundary value problem | Column height, diameter and gas flow are the design variables |

In `BubbleColumnExtractor` the state is the tritium held in the liquid of the column, $I$, which leaves after the residence time of the liquid; the efficiency splits the outflow as in [](#eq:l0-outlets):

$$
\frac{dI}{dt} = \sum_i u_i - \frac{I}{\tau_r} , \qquad \tau_r = \frac{(1 - \epsilon_g) \, A \, H}{Q}
\label{glc-holdup}
$$

::source[own construction, built on Meschini 2023 eq. 20]{status=own}

:::where
- $A$: cross-section of the column [m²]
- $Q$: volumetric flow of the liquid [m³/s]
- $\tau_r$: residence time of the liquid in the column [s]
:::

```python title="BubbleColumnExtractor, simplified"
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

```python title="The reference column"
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

::block{name=BubbleColumnExtractor}

::block{name=BubbleColumnStaged}

::block{name=GasLiquidContactor}

**What it adds to L0.** Efficiency against column height, diameter and gas rate, including the optimum diameter of 0.4 m to 0.5 m that axial dispersion causes [Malara 1995, p. 697]. It also gives the tritium content of the purge gas, which sizes the gas clean-up downstream.

#### Built or operated

- TRIEX-II, ENEA Brasimone: a packed column with deuterium dissolved in PbLi and helium with 0.5 % hydrogen as stripping gas, at 450 °C. It extracted 26 % on average at 0.6 kg/s of PbLi and 100 Nl/h of gas, and up to 44 % at 0.2 kg/s [Utili 2022].
- Earlier packed columns, including an 800 mm column, reached 30 % to 31 % [Diaz-Alvarez 2021, citing Alpy 2000 and Utili 2016]. Bubble columns suffered from bubble coalescence and low interfacial area in the Melodie campaign [Ricapito 2011].
- No bubble column operated with a breeder was found.

#### Further reading

- [Utili 2022]: the TRIEX-II facility and its first gas-liquid contactor results.
- [Alpy 2000]: hydrogen extraction from Pb-17Li in an 800 mm packed column (record only).
- [Utili 2016]: efficiency of a gas-liquid contactor for the HCLL test blanket loop (record only).
- [Ricapito 2011]: review of candidate extraction technologies for ITER and DEMO, which favours packed columns for the ITER test blanket and permeators for DEMO.

### C. Vacuum sieve tray

The breeder is pushed through a plate of small nozzles and falls through a vacuum chamber as droplets. During the fall, tritium diffuses to the surface of each droplet and leaves. The model treats a droplet as a rigid sphere with zero concentration at its surface [Mertens 2016].

#### Release from a falling droplet

The fraction released after a time $t$ is the classical series for diffusion out of a sphere [Mertens 2016, eq. 1; Okino 2012, eq. 1.1]:

$$
\eta = 1 - \frac{6}{\pi^2} \sum_{n=1}^{\infty} \frac{1}{n^2} \exp\left( - \frac{4 D \, n^2 \pi^2 \, t}{d_d^2} \right)
\label{vst-series}
$$

::source[Mertens 2016, eq. 1, rearranged]{status=verified}

The time available is the time of flight from the nozzle to the pool below [Mertens 2016, eq. 2]:

$$
t_\mathrm{fall} = \frac{- v_n + \sqrt{v_n^2 + 2 g \, h}}{g}
\label{vst-fall}
$$

::source[Mertens 2016, eq. 2]{status=verified}

and the droplet size follows from the nozzle size, by the break-up of the jet [Okino 2012, eq. 1.9]:

$$
d_d \cong 1.89 \, D_0
\label{vst-diameter}
$$

::source[Okino 2012, eq. 1.9]{status=verified}

:::where
- $D$: diffusivity of tritium in the liquid [m²/s]
- $d_d$: droplet diameter [m]
- $D_0$: nozzle diameter; the relation was measured for 0.4 mm to 1.0 mm [m]
- $v_n$: velocity of the liquid at the nozzle [m/s]
- $h$: height of the fall [m]
- $g$: acceleration of gravity [m/s²]
:::

The efficiency does not depend on the concentration or on the solubility [Mertens 2016, p. 544]. Everything rests on $D$.

#### The same relations in Python

```python title="Droplet relations as functions"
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
```

The functions return the published tables:

```python title="Check against the published tables"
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

#### Published values

| Case | Conditions | Result | Source |
|---|---|---|---|
| Droplet and nozzle | Droplet diameter; nozzle exit speed | 1.2 mm; 4 m/s | [Diaz-Alvarez 2021, Table 2.1] |
| Diffusivity in PbLi, literature | 400 °C | 1.23 × 10⁻⁹ and 5.04 × 10⁻⁹ m²/s | [Diaz-Alvarez 2021, Table 2.1, citing Reiter and Edao]; the first is [Reiter 1991, eq. 4] at 673 K |
| Diffusivity fitted to droplet tests | Kyoto deuterium tests, 400 °C; about 300 times the literature value | 3.4 × 10⁻⁷ m²/s | [Okino 2013] |
| Range of the fit | Nozzle diameters of the tests | 0.4 mm to 1.0 mm | [Mertens 2016, p. 542] |
| Efficiency, 0.5 m and 5 m falls | With the three diffusivities above | 6.5 % and 15.6 %; 12.8 % and 30.2 %; 78.0 % and 99.9 % | [Diaz-Alvarez 2021, Table 2.1] |
| Efficiency, 1 m tank, fitted diffusivity | 0.4, 0.6, 0.8 and 1.0 mm nozzles | 0.998, 0.951, 0.850, 0.747 | [Mertens 2016, Table 1 and p. 545] |
| Efficiency, measured | 1.2 mm droplets, about 0.5 m fall | At most 1.2 % | [Diaz-Alvarez 2021, Sec. 6.2] |
| Efficiency required for DEMO | Minimum for the extraction system | 80 % | [Diaz-Alvarez 2021, Sec. 2.1] |

:::discrepancy[Predicted and measured efficiency differ by a factor of sixty or more]
The high efficiencies come from one fitted number. The Kyoto tests found that droplets release deuterium about 300 times faster than the literature diffusivity allows, and expressed this as an effective diffusivity of 3.4 × 10⁻⁷ m²/s [Okino 2013]. That value was fitted to ratios between droplet sizes, not to an absolute amount released, and holds only for nozzles of 0.4 mm to 1.0 mm [Mertens 2016]. With it, [](#eq:vst-series) predicts 75 % to 99.8 %.

The later experiment at KIT, with 1.2 mm droplets just outside that range, measured at most 1.2 % [Diaz-Alvarez 2021]. With the literature diffusivities the same equation gives 6.5 % to 30 %. Which value of $D$ applies at plant scale is not known, so the efficiency of this block is an assumption, not a prediction.
:::

#### As a PathSim block

`VacuumSieveTray` keeps the tritium in flight as its state. It lands after the time of flight, and the efficiency splits what lands, as in [](#eq:l0-outlets) with $\tau = t_\mathrm{fall}$. A simplified listing:

```python title="VacuumSieveTray, simplified"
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

::block{name=VacuumSieveTray}

**What it adds to L0.** The strong dependence on droplet size and fall height, and a way to carry the spread between optimistic and measured performance through a plant study by changing one parameter.

#### Built or operated

- Kyoto University: Pb-17Li droplets from nozzles of 0.4 mm to 1.0 mm at 400 °C to 500 °C and 3 m/s fell through vacuum. Droplet sizes matched the Plateau-Rayleigh theory, and deuterium release was measured during the fall [Okino 2012; Okino 2013].
- KIT: a vacuum sieve tray experiment with 1.2 mm droplets and a fall of about 0.5 m extracted at most 1.2 % of the deuterium; the author concludes that either the effective diffusivity is about 5 × 10⁻¹² m²/s or release is limited by the surface [Diaz-Alvarez 2021, abstract and Sec. 6.2].

#### Further reading

- [Okino 2013]: the deuterium release tests that gave the fitted diffusivity.
- [Diaz-Alvarez 2021]: design, operation and results of the KIT experiment.

### D. Liquid-vacuum contactor

The breeder runs down a surface as a thin film with its free side open to vacuum. Tritium crosses the film and then has to recombine into molecules at the free surface to leave. The model puts these two steps in series [Alberghi 2022].

#### Flux through the film and its surface

Liquid transport brings tritium to the surface at the rate $K_t (c - c_s)$, and recombination removes it at the rate $K_r c_s^2$. Setting the two equal and eliminating the surface concentration $c_s$ gives the flux relative to the liquid-limited one, $J^* = J / (K_t c)$ [Alberghi 2022, eqs. 15, 18, 42]:

$$
J^* = \frac{\left( \sqrt{1 + 4 / C} - 1 \right)^2}{4 / C} , \qquad C = \frac{K_t}{K_r \, c}
\label{lvc-flux}
$$

::source[Alberghi 2022, eqs. 18, 15 (PoliTO postprint)]{status=verified}

:::where
- $K_t$: mass-transfer coefficient of the liquid film [m/s]
- $K_r$: recombination coefficient of the free surface, for $J = K_r c_s^2$ [m⁴/mol/s]
- $c$: bulk concentration in the film, $K_{S,l} \sqrt{p_l}$ in the source [mol/m³]
- $C$: contact parameter; small when the liquid limits, large when the surface limits [-]
:::

The efficiency of a film of height $H$ and thickness $r$ has a closed form in each limit [Alberghi 2022, eqs. 51, 52]:

$$
\eta_\mathrm{LLR} = 1 - e^{-\tau^*} , \qquad \eta_\mathrm{SLR} = 1 - \frac{1}{\tau^* / C_\mathrm{in} + 1} , \qquad \tau^* = \frac{H K_t}{v \, r}
\label{lvc-eta}
$$

::source[Alberghi 2022, eqs. 51, 52 and p. 7 for tau (PoliTO postprint)]{status=verified}

:::where
- $\eta_\mathrm{LLR}$: efficiency when the liquid limits, $C$ below about 2 × 10⁻³ [-]
- $\eta_\mathrm{SLR}$: efficiency when the surface limits, $C$ above about 40, with $C_\mathrm{in}$ its value at the inlet [-]
- $v$: velocity of the film [m/s]
:::

#### The same relations in Python

```python title="Film relations as functions"
def contact_parameter(k_t, k_r, c):
    """C = K_t / (K_r c) [-]."""
    return k_t / (k_r * c)


def flux_film(contact):
    """Flux relative to the liquid-limited flux, J* [-]."""
    return (np.sqrt(1 + 4 / contact) - 1) ** 2 / (4 / contact)


def efficiency_film_liquid_limited(tau):
    return 1 - np.exp(-tau)


def efficiency_film_surface_limited(tau, contact_inlet):
    return 1 - 1 / (tau / contact_inlet + 1)
```

:::caution[No data for the key parameter]
No recombination coefficient for a free surface of PbLi or FLiBe was found, and no measured efficiency of a film contactor. The model can show which regime a design is in for an assumed $K_r$; it cannot yet say what the efficiency will be.
:::

#### As a PathSim block

Like the permeator, `LiquidVacuumContactor` it splits the film into $N$ well-mixed cells, each the stirred-tank balance of [Hattab 2026, eq. 23] divided by the cell volume and losing tritium through its free surface; for a film of thickness $r$ the free surface over the volume is $1/r$:

$$
\frac{dc_k}{dt} = \frac{N v}{H} \left( c_{k-1} - c_k \right) - \frac{1}{r} \, J(c_k) , \qquad J = K_t \, (c - c_s) = K_r \, c_s^2
\label{lvc-cells}
$$

::source[own construction, built on Hattab 2026, eq. 23, with the flux of Alberghi 2022, eqs. 15, 18]{status=own}

```python title="LiquidVacuumContactor, simplified"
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

::block{name=LiquidVacuumContactor}

#### Built or operated

- No hardware found. TRIEX-II at ENEA Brasimone is designed to qualify liquid-vacuum contactors as well as gas-liquid contactors and permeators, but its first tests used a packed column [Utili 2022].

#### Further reading

- [Urgorri 2023]: analytical efficiency of extraction through a free PbLi surface, compared with a permeator. For 500 channels of 80 × 5 mm² and 5 m it predicts 11.4 % in WCLL and 1.5 % in DCLL conditions [Urgorri 2023, Table 1].
- [Utili 2022]: the facility planned for contactor tests.

## Choosing a model

| | States | Needs | Efficiency depends on inlet concentration | Standing of the numbers |
|---|---|---|---|---|
| L0 `TritiumExtractionSystem` | 1 | An efficiency and a residence time | No | Inputs, by assumption |
| A `PermeatorAgainstVacuum` | $N$ cells | Geometry, flow, wall permeability, liquid solubility | Only for a Henry liquid (FLiBe) | Verified against another code; property data dominate |
| B `BubbleColumnExtractor` | 1 | Geometry, flow, hold-up, $a h_l$, dispersion | No | Source paper not reproducible |
| B `BubbleColumnStaged` | $N$ stages and $N$ constraints | As above, with gas flow, pressure and solubility | Yes | As above |
| B `GasLiquidContactor` | Boundary value problem | Geometry, flows, temperature, pressure | Yes | As above |
| C `VacuumSieveTray` | 1 | Droplet size, fall height, nozzle speed, diffusivity | No | Rests on a fitted diffusivity that a later experiment contradicts |
| D `LiquidVacuumContactor` | $N$ cells | Film geometry, $K_t$, $K_r$ | Yes | No data for $K_r$ |

Start with the permeator against vacuum. It is closed-form, covers both PbLi and FLiBe, and uses the same series-resistance flux as the blanket wall (FC-10) and the heat exchanger (FC-13).

## Not yet verified

- The 44 % foreseen for the ITER test blanket is from Ricapito et al., "Tritium processing for the European test blanket systems", Fusion Sci. Technol. 67, 543-546 (2015), doi 10.13182/FST14-T75, seen only in the reference list of Diaz-Alvarez 2021.
- A search snippet for a Fusion Science and Technology paper on a conceptual vacuum sieve tray design (https://www.ans.org/pubs/journals/fst/article-12442/) stated 45 % collection efficiency for a 1 m single-stage tray at 500 °C. The page was not opened, and title and authors are not confirmed.
- Okino 2016 (https://doi.org/10.1016/j.fusengdes.2015.10.004), cited by Mertens 2016 for reabsorption by neighbouring droplets, was not read.
- A packed-column correlation for the height of a transfer unit fitted to PbLi data (for example in Alpy 2000) was not found.
- Yoshida 1988 and Sotelo 1994, which Malara cites for the dispersion, hold-up, $a h_l$ and bubble-size correlations [Malara 1995, eqs. 18-22, 35], were not read. The hold-up and $a h_l$ correlations were checked in [Akita 1973]; the bubble-size paper of Akita and Yoshida (1974) is not held.

## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis for extraction of tritium from DCLL blankets. Fusion Science and Technology 68, 295-302 (2015). https://doi.org/10.13182/FST14-941 (full text read as preprint INL/CON-14-32207, https://www.osti.gov/servlets/purl/1236843; equation numbers may differ from the journal version)
- [Rader 2018] J.D. Rader, M.S. Greenwood, P.W. Humrickhouse. Verification of Modelica-based models with analytical solutions for tritium diffusion. Nuclear Technology 203, 58-65 (2018). https://doi.org/10.1080/00295450.2018.1431505 (full text read as accepted manuscript, https://www.osti.gov/servlets/purl/1454407; equation numbers may differ from the journal version)
- [Alberghi 2022] C. Alberghi, L. Candido, M. Utili, M. Zucchetti. Development of new analytical tools for tritium transport modelling. Fusion Engineering and Design 177, 113083 (2022). https://doi.org/10.1016/j.fusengdes.2022.113083 (full text read as postprint, https://iris.polito.it/handle/11583/2957914; equation numbers may differ from the journal version)
- [Delaporte-Mathurin 2026] R. Delaporte-Mathurin, R. MacDonald, J. Dark, M. Rother, T. Zulfiqar, K.B. Woller. Physics-informed tritium fuel cycle modelling workflow for fusion reactors. arXiv:2603.25751 (2026). https://arxiv.org/abs/2603.25751
- [Hattab 2026] F. Hattab, Y. Igitkhanov, V. Narcisi, A. Santucci, F. Giannetti, G.V. Centomani, P.A. Staniec, R. Kembleton, T. Giegerich. Analysis and modelling of Inner Fuel Cycle performance using exhaust bypass and Direct Internal Recycling. Fusion Engineering and Design 225, 115668 (2026). https://doi.org/10.1016/j.fusengdes.2026.115668 (eq. 23 read)
- [Malara 1995] C. Malara. Tritium extraction from Pb-17Li by bubble columns. Fusion Technology 28 (3P1), 693-699 (1995). https://doi.org/10.13182/FST95-A30485 (read from a scan)
- [Diaz-Alvarez 2021] E. Diaz-Alvarez. Experimental study on deuterium extraction from liquid Pb-Li with the vacuum sieve tray technique for the European DEMO fusion reactor. Doctoral thesis, KIT (2021). https://publikationen.bibliothek.kit.edu/1000142627
- [Meschini 2023] S. Meschini, S.E. Ferry, R. Delaporte-Mathurin, D.G. Whyte. Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants. Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Okino 2012] F. Okino, K. Noborio, Y. Yamamoto, S. Konishi. Vacuum sieve tray for tritium extraction from liquid Pb-17Li. Fusion Engineering and Design 87, 1014-1018 (2012). https://doi.org/10.1016/j.fusengdes.2012.02.071 (full text read)
- [Okino 2013] F. Okino, K. Noborio, R. Kasada, S. Konishi. Enhanced mass transfer of deuterium extracted from falling liquid Pb-17Li droplets. Fusion Science and Technology 64, 543-548 (2013). https://doi.org/10.13182/FST12-546 (full text read)
- [Mertens 2016] M. Mertens, D. Demange, L. Frances. Model and simulation of a vacuum sieve tray for T extraction from liquid PbLi breeding blankets. Fusion Engineering and Design 112, 541-547 (2016). https://doi.org/10.1016/j.fusengdes.2016.05.038 (full text read)
- [Alpy 2000] N. Alpy, A. Terlain, V. Lorentz. Hydrogen extraction from Pb-17Li: results with a 800 mm high packed column. Fusion Engineering and Design 49-50, 775-780 (2000). https://doi.org/10.1016/S0920-3796(00)00461-0 (record only; values as quoted in Diaz-Alvarez 2021 and Ricapito 2011)
- [Utili 2016] M. Utili, A. Aiello, L. Laffi, A. Malavasi, I. Ricapito. Investigation on efficiency of gas liquid contactor used as tritium extraction unit for HCLL-TBM Pb-16Li loop. Fusion Engineering and Design 109-111, 1-6 (2016). https://doi.org/10.1016/j.fusengdes.2016.03.067 (record only; value as quoted in Diaz-Alvarez 2021)
- [Ricapito 2011] I. Ricapito, A. Ciampichetti, R. Lasser, Y. Poitevin, M. Utili. Tritium extraction from liquid Pb-16Li: a critical review of candidate technologies for ITER and DEMO applications. Fusion Science and Technology 60, 1159-1162 (2011). https://doi.org/10.13182/FST11-A12621
- [Garcinuno 2017] B. Garcinuno, D. Rapisarda, I. Fernandez-Berceruelo, D. Jimenez-Rey, J. Sanz, C. Moreno, I. Palermo, A. Ibarra. Design and fabrication of a permeator against vacuum prototype for small scale testing at lead-lithium facility. Fusion Engineering and Design 124, 871-875 (2017). https://doi.org/10.1016/j.fusengdes.2017.02.060
- [D'Auria 2017] V. D'Auria, S. Dulla, P. Ravetto, L. Savoldi, M. Utili, R. Zanino. Tritium extraction from lithium-lead in the EU DEMO blanket using permeator against vacuum. Fusion Science and Technology 71, 537-543 (2017). https://doi.org/10.1080/15361055.2017.1291252
- [Papa 2023] F. Papa, A. Venturini, D. Martelli, M. Utili. Tritium extraction from lithium-lead eutectic alloy: experimental characterization of a permeator against vacuum mock-up at 450 °C. Energies 16, 3022 (2023). https://doi.org/10.3390/en16073022 (full text read)
- [Utili 2022] M. Utili, C. Alberghi, L. Candido, F. Papa, M. Tarantino, A. Venturini. TRIEX-II: an experimental facility for the characterization of the tritium extraction unit of the WCLL blanket of ITER and DEMO fusion reactors. Nuclear Fusion 62, 066036 (2022). https://doi.org/10.1088/1741-4326/ac5c74 (full text read as accepted manuscript, https://iris.polito.it/handle/11583/2959685)
- [Taylor 2021] C.N. Taylor, P.W. Humrickhouse, T.F. Fuerst, R.J. Pawelko, M. Shimada. Conceptual design for a blanket tritium extraction test stand. INL/CON-20-60486, Idaho National Laboratory (2021). https://inldigitallibrary.inl.gov/sites/sti/sti/Sort_40762.pdf (full text read)
- [Akita 1973] K. Akita, F. Yoshida. Gas holdup and volumetric mass transfer coefficient in bubble columns. Effects of liquid properties. Industrial and Engineering Chemistry Process Design and Development 12, 76-80 (1973). https://doi.org/10.1021/i260045a015
- [Reiter 1991] F. Reiter. Solubility and diffusivity of hydrogen isotopes in liquid Pb-17Li. Fusion Engineering and Design 14, 207-211 (1991). https://doi.org/10.1016/0920-3796(91)90003-9
- [Urgorri 2023] F.R. Urgorri, B. Garcinuño, C. Moreno, D. Rapisarda. Theoretical evaluation of the tritium extraction from liquid metal flows through a free surface and through a permeable membrane. Nuclear Fusion 63, 046025 (2023). https://doi.org/10.1088/1741-4326/acbec7
