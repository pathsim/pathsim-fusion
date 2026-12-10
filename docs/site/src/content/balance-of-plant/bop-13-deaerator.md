---
id: BoP-13
title: "Deaerator"
order: 130
status: notes
summary: "The deaerator is an open (direct-contact) feedwater heater sitting on a large storage tank. Extraction steam is mixed directly with the condensate."
---
## What it is

The deaerator is an open (direct-contact) feedwater heater sitting on a large storage tank. Extraction steam is mixed directly with the condensate. Heating the water to its boiling point drives dissolved oxygen and other gases out, which protects the steam generator from corrosion.

Inputs are condensate from the low-pressure heaters, heating steam from a turbine extraction, and drains from the high-pressure heaters. Outputs are saturated feedwater to the feed pump and a small vent of steam carrying the gases. The tank also gives the feed pump its suction head (NPSH) and a buffer of several minutes of water [Banda 2015].

For dynamics it matters because it is the largest water inventory in the cycle and it floats at extraction pressure. If turbine load drops fast, the pressure decays and the hot stored water flashes; too fast a decay can starve the feed pump of NPSH and trip it [Banda 2015]. EU-DEMO designers name the deaerator, with the turbine, as the component needing stable conditions through pulse and dwell [Bubelis 2017].

## L0 model

No states. Perfect mixing to saturated liquid at a prescribed pressure.

- Inputs: condensate `m_c`, `h_c`; drains `m_d`, `h_d`; steam enthalpy `h_s`; pressure `p` (Pa).
- Outputs: heating steam demand `m_s` (kg/s), feedwater flow `m_fw` at `h_l^{sat}(p)`.

$$
\dot m_{fw} = \dot m_c + \dot m_d + \dot m_s - \dot m_{vent}
$$

::source[own construction, built on Banda 2015]{status=own}

$$
\dot m_{fw}\,h_l^{sat}(p) + \dot m_{vent}\,h_v^{sat}(p) = \dot m_c h_c + \dot m_d h_d + \dot m_s h_s
$$

::source[own construction, built on Banda 2015]{status=own}

Standard steady balances with the two closure assumptions stated in [Banda 2015]: deaerated water leaves as saturated liquid at deaerator pressure, and vent steam has the enthalpy of saturated vapour at deaerator pressure.

Parameters: `p` from the extraction pressure schedule; `m_vent` small (often set to zero). No sourced typical numbers.

Leaves out: storage, pressure decay and flashing, level, NPSH margin.

## L1 model options

### L1-A: Equilibrium two-phase tank, states pressure and liquid volume

Idea: one vessel in liquid-vapour equilibrium. Total mass and energy balances give pressure and level. These are the ThermoPower `DrumEquilibrium` equations; a deaerator is the same vessel with extra inlets and negligible wall heat (adaptation by this document).

States: `p`, `V_l`.

$$
\frac{dM}{dt} = \dot m_c + \dot m_d + \dot m_s - \dot m_{fw} - \dot m_{vent}
$$

::source[own construction, built on ThermoPower Water.mo DrumEquilibrium]{status=own}

$$
\frac{dE}{dt} = \dot m_c h_c + \dot m_d h_d + \dot m_s h_s - \dot m_{fw} h_l - \dot m_{vent} h_v
$$

::source[own construction, built on ThermoPower Water.mo DrumEquilibrium]{status=own}

$$
M = \rho_l V_l + \rho_v (V - V_l), \qquad E = \rho_l V_l h_l + \rho_v (V - V_l) h_v - pV + M_m c_m T_s
$$

::source[ThermoPower Water.mo, not held (source code, not a publication)]{status=unverified}

[ThermoPower Water.mo, `DrumEquilibrium`]. Steam inflow from the extraction line can be driven by the pressure difference to the turbine port (own choice), which makes the tank self-regulating: more cold condensate lowers `p` and draws more steam.

NPSH available at the feed pump (standard relation, source not opened; consistent with the role described in [Banda 2015]):

$$
\mathrm{NPSH}_a = \frac{p - p_{sat}(T_{suction})}{\rho g} + z_{tank} - h_{loss}
$$

::source[standard relation, no source read]{status=unverified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| `V` | tank volume | sized for minutes of feed flow | [Banda 2015] qualitative; no number confirmed |
| `M_m c_m` | metal heat capacity | geometry | [ThermoPower Water.mo] |
| `z_tank` | elevation above pump | plant layout | [Banda 2015] qualitative |

Adds over L0: pressure decay and flashing on load drop, level excursions, steam self-regulation, NPSH margin signal.

Limitation: assumes the whole inventory is at saturation. In a real pressure decay the suction pipe water lags the tank, which is exactly when NPSH is lost; that needs a transport delay in the downcomer.

### L1-B: Lumped transient model with suction pipe (Banda)

Idea: mass and energy balances over three lumped sections: deaerator head, storage tank, and feed-pump suction pipe. Built in Flownex and exercised on a turbine trip, where steam supply stops abruptly, level dips, pressure decays and condensate inflow then rises [Banda 2015]. Gas stripping is treated with Henry's and Raoult's laws and a "flash efficiency" of 0.986 for the first stage [Banda 2015].

States: pressure, tank level, suction-pipe temperature profile (or a delay).

Governing equations are the same balances as L1-A applied per section; the thesis equations are implemented through Flownex components and are not reproduced here.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| flash efficiency | correction on first-stage equilibrium | 0.986 | [Banda 2015] |
| turbine-trip response | level dip at about 20 s, recovery near 78 s (their plant case) | case specific | [Banda 2015] |

Adds over L1-A: NPSH transient at the pump inlet; dissolved-gas performance.

Limitation: valid only up to the onset of pump cavitation (stated for the underlying model in search-summary form); plant-specific geometry.

### L1-C: Non-equilibrium degasifier (ThermoSysPro)

Idea: ThermoSysPro composes its `Degasifier` from a `DegasifierVolume` on top of a `DynamicDrum`, with lumped pipe pressure losses on steam and water lines, and outputs level [ThermoSysPro Degasifier]. The drum has separate liquid and vapour energy balances, so subcooled storage is possible.

Adds: subcooling of the stored water after cold-condensate surges. Limitation: the documentation page lists only components, not equations, so details must come from the library source or the book.

Start with L1-A: it is two states, reuses the equilibrium-vessel block, and already shows the pressure-decay behaviour that DEMO studies flag as the deaerator's weak point.

## Unverified leads

- I. Opris, "A deaerator model" (University Politehnica of Bucharest): the model Banda adapts; seen as a citation only.
- Yao et al., Applied Energy 376 (2024): new deaerator model reported 1-2 % more accurate dynamically than a lumped model (search snippet from the RePEc listing; not opened).
- A marine deaerator Modelica model in Energy Reports (2022) with static error within 2 % (search snippet; not opened).
- Typical storage capacity "about 5 to 10 minutes of full-load feed flow": recalled industry rule, not confirmed in any opened source.

## References

- [Banda 2015] R. B. Banda, "Modelling of the deaerator system in Flownex", MSc dissertation, University of Cape Town, December 2015. https://open.uct.ac.za/bitstreams/b486729d-a379-47d6-a795-5932571adeb3/download
- [ThermoPower Water.mo] F. Casella et al., ThermoPower library, model `DrumEquilibrium` ("two state variables the pressure p and the liquid volume Vl"). https://raw.githubusercontent.com/casella/ThermoPower/master/ThermoPower/Water.mo (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [ThermoSysPro Degasifier] ThermoSysPro 4.2 documentation, `WaterSteam.Volumes.Degasifier`. https://build.openmodelica.org/Documentation/ThermoSysPro.WaterSteam.Volumes.Degasifier.html
- [Bubelis 2017] E. Bubelis, W. Hering, S. Perez-Martin, EUROfusion preprint WPBOP-CPR(17) 17230. https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPBOPCPR17_17230_submitted-4.pdf
