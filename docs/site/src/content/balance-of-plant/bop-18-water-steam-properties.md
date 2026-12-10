---
id: BoP-18
title: "WaterSteamProperties"
order: 180
status: notes
summary: "Every steam-cycle block needs water and steam properties: temperature from pressure and enthalpy, density, entropy, saturation values. This component is the shared property service."
---
## What it is

Every steam-cycle block needs water and steam properties: temperature from pressure and enthalpy, density, entropy, saturation values. This component is the shared property service. It has no physics of its own, but it sets the accuracy and much of the run time of the whole model.

It takes a pair of state variables and returns the others. Because streams carry pressure and specific enthalpy, the natural calls are functions of (p, h); isentropic turbine expansions need (p, s). Dynamic volume blocks also need partial derivatives of density.

Three families exist. IAPWS-95 is the scientific reference equation (one Helmholtz function, slow). IAPWS-IF97 is the industrial formulation: five regions, each with its own fast equation [IF97 2007]. Table look-up methods (SBTL, bicubic, TTSE) precompute a grid and interpolate, and are faster still [SBTL 2015; CoolProp Tabular]. CoolProp is an open library offering all three [Bell 2014; CoolProp IF97].

## L0 model

No states. Simplest useful closures:

- Liquid: constant density and specific heat, `h = c_p (T - T_ref)`.
- Saturation: a one-dimensional table or fit of `T_sat(p)`, `h_l(p)`, `h_v(p)`, `rho_l(p)`, `rho_v(p)`.
- Steam: ideal gas with the water gas constant `R = 0.461526 kJ/(kg K)` [IF97 2007, eq. 1].

$$
h_{liq} = c_p\,(T - T_{ref}), \qquad \rho_{steam} = \frac{p}{R\,T}
$$

::source[standard relation, no source read]{status=unverified}

(Textbook closures; own selection.)

Parameters: critical point `T_c = 647.096 K`, `p_c = 22.064 MPa`, `rho_c = 322 kg/m3` [IF97 2007, eqs. 2-4].

Leaves out: real-gas behaviour, which is large at 250 bar; the ideal-gas form is unusable for the supercritical steam generator and HP turbine of the reference plant.

## L1 model options

### L1-A: IAPWS-IF97 evaluated directly

Idea: use the standard region equations and the supplied backward equations.

Structure [IF97 2007]:
- Valid for 273.15 K to 1073.15 K up to 100 MPa, and 1073.15 K to 2273.15 K up to 50 MPa.
- Region 1 (liquid) and region 2 (vapour): Gibbs free energy `g(p,T)`. Region 3 (near-critical and dense supercritical): Helmholtz free energy `f(rho,T)`. Region 4: saturation-pressure equation `p_s(T)`. Region 5 (high temperature): `g(p,T)`.
- Backward equations `T(p,h)` and `T(p,s)` for regions 1 and 2, and `T_s(p)` for region 4, avoid iteration.

Region boundaries: region 1/3 at the isotherm 623.15 K; region 2/3 along the B23 curve. The release gives it as π = n1 + n2 θ + n3 θ² (Eq. 5) and θ = n4 + [(π - n5)/n3]^(1/2) (Eq. 6), valid from 623.15 K at 16.5292 MPa to 863.15 K at 100 MPa; Eq. 6 solved for pressure, with n3, n4, n5 of its Table 1 rounded, reads [IF97 2007]:

$$
p_{B23}(T) = 1.0193\times10^{-3}\,(T - 572.545)^{2} + 13.919 \ \ \text{MPa}, \quad 623.15 \le T \le 863.15\ \text{K}
$$

::source[IF97 2007, eq. 6 solved for pressure, coefficients of Table 1 rounded]{status=verified}

Consequence for the reference plant (own calculation from the formula above): at 25 MPa the boundary is at about 676.8 K (404 C). Feedwater heated from 320 C to 540 C at 250 bar therefore passes region 1 up to 350 C, region 3 from 350 C to about 404 C, then region 2. Region 3 is unavoidable, and it is the one region written in (rho, T), so (p, h) calls there need iteration or the supplementary backward equations.

| Item | Meaning | Value | Source |
|---|---|---|---|
| speed vs older IFC-67 | regions 1, 2, 4 combined | 5.1 times faster | [IF97 2007, eq. 38] |
| accuracy | relative to IAPWS-95 | within tolerances set per region; consistent across boundaries within stated tolerances | [IF97 2007] |
| near-critical behaviour | uncertainty of `c_p` and speed of sound | "increase drastically when approaching the critical point" | [IF97 2007, sec. 12] |
| derivative continuity | `c_p`, `s`, `w` | values match across region boundaries but derivatives do not ("structural kinks") | [CoolProp IF97] |

Adds over L0: correct real-fluid properties everywhere the plant operates.

Limitation: derivative kinks at region boundaries can upset implicit ODE solvers; region 3 is slower; metastable states only partly covered.

### L1-B: Spline-based table look-up (SBTL)

Idea: IAPWS guideline G13-15. Precompute bi-quadratic spline tables on transformed variables; property calls and their inverses become direct evaluations with continuous first derivatives. Provided as functions of (v, u) and of (p, h) [SBTL 2015].

| Item | Value | Source |
|---|---|---|
| speed-up of `p(v,u)` vs iterative IF97 | 130 (region 1), 271 (region 2), 161 (region 3), 19.6 (region 4), 470 (region 5) | [SBTL 2015, Table 7] |
| speed-up of `T(v,u)` | 161, 250, 158, 20.6, 442 | [SBTL 2015, Table 7] |
| speed-up of `u(p,v)` | 2.0, 6.4, 2.8, 5.6, 3.2 | [SBTL 2015, Table 7] |
| deviation of speed of sound near critical point | larger there, below 0.02 % | [SBTL 2015, Table 4 note] |

Adds over L1-A: large speed gain where IF97 would iterate; smooth functions; (v,u) inputs suit volume blocks whose natural states are mass and internal energy.

Limitation: must build or obtain the tables; fixed range; small-quality two-phase states at low pressure show larger deviations in (p,h) functions [SBTL 2015].

### L1-C: CoolProp back ends (HEOS, IF97, tabular)

Idea: call an existing open library through its low-level interface.

- `HEOS` uses the IAPWS-95 Helmholtz formulation; `IF97` is a faster industrial back end [CoolProp IF97].
- Tabular back ends `BICUBIC`, `TTSE` and `SVDSBTL` interpolate precomputed (p,h) and (p,T) tables; they need the low-level interface, otherwise overhead dominates [CoolProp Tabular].
- TTSE is a second-order Taylor expansion from the nearest grid node; bicubic fits a surface over each cell [CoolProp Tabular].

| Item | Value | Source |
|---|---|---|
| default grid | 200 x 200 cells over the full fluid range | [CoolProp Tabular] |
| table size | about 20 MB per fluid | [CoolProp Tabular] |
| near-critical accuracy | cells can be coarse near the critical point; interpolation there can be the limiting error; raise `TABULAR_NX/NY` | [CoolProp Tabular] |
| tables straddling the IF97 B23 boundary | average the derivative kink into the interpolant, giving percent-class error | [CoolProp IF97] |

Adds: no implementation effort; easy cross-checks between formulations; other fluids if needed.

Limitation: external dependency and call overhead; tabular accuracy must be checked around the 250 bar pseudo-critical region, where `c_p` peaks sharply.

### L1-D: Plant-specific reduced fits (own suggestion)

Idea: because each block works in a narrow window, fit low-order polynomials or 1-D tables per block (saturation line for condenser and heaters; liquid `rho(p,h)` for the feed train; a 2-D table for the steam generator). Generate them from L1-A or L1-C. No literature source; an engineering shortcut.

Adds: fastest and smooth. Limitation: silent extrapolation errors outside the fitted window.

Start with L1-C using the CoolProp `IF97` back end through the low-level interface, validated against `HEOS` at 250 bar between 350 C and 420 C: it needs no table generation, and it exposes early whether the region 3 crossing causes solver trouble before investing in SBTL.

## Unverified leads

- IAPWS supplementary releases with backward equations for region 3, `v(p,T)`, `T(p,h)`, `v(p,h)`: known to exist (a NIST page on "Supplementary backward equations p(h,s) for region 3" appeared in search); documents not opened.
- Relative speed of IF97 versus IAPWS-95 in CoolProp: no number confirmed.
- Kunick et al., SBTL in RELAP-7 (INL report, https://inldigitallibrary.inl.gov/sites/sti/sti/Sort_1213.pdf): search result only.
- Modelica.Media `WaterIF97` (used by ThermoPower as `StandardWater`): implementation document at doc.modelica.org appeared in search; not opened.

## References

- [IF97 2007] IAPWS, "Revised Release on the IAPWS Industrial Formulation 1997 for the Thermodynamic Properties of Water and Steam", Lucerne, August 2007 (R7-97(2012)). https://iapws.org/documents/release/IF97-Rev.download
- [SBTL 2015] IAPWS, "Guideline on the Fast Calculation of Steam and Water Properties with the Spline-Based Table Look-Up Method (SBTL)", G13-15, Stockholm, July 2015. https://iapws.org/documents/release/SBTL.download
- [CoolProp Tabular] CoolProp documentation, "Tabular Interpolation". https://coolprop.org/coolprop/Tabular.html
- [CoolProp IF97] CoolProp documentation, "IF97 Steam/Water Properties". https://coolprop.org/fluid_properties/IF97.html (source text read at https://coolprop.org/_sources/fluid_properties/IF97.rst.txt)
- [Bell 2014] I. H. Bell, J. Wronski, S. Quoilin, V. Lemort, "Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical Property Library CoolProp", Ind. Eng. Chem. Res. 53(6), 2498-2508, 2014. https://doi.org/10.1021/ie4033999 (Crossref record confirmed; paper itself not read).
- [Wagner 2000] W. Wagner et al., "The IAPWS Industrial Formulation 1997 for the Thermodynamic Properties of Water and Steam", J. Eng. Gas Turbines Power 122(1), 150-184, 2000. https://doi.org/10.1115/1.483186 (Crossref record confirmed; not read; the release document above was used instead).
