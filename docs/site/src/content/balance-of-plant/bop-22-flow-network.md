---
id: BoP-22
title: "FlowNetwork"
aka: "pressure-flow network solve"
order: 220
status: notes
summary: "In a real loop nobody prescribes the flow. Flow settles where pump head equals the pressure lost in pipes, exchangers and valves."
---
## What it is

In a real loop nobody prescribes the flow. Flow settles where pump head equals the pressure lost in pipes, exchangers and valves. The flow network block finds that balance for all connected components at once.

It takes the pressure-flow laws of every branch (pipe, valve, pump) and the boundary pressures. It returns a pressure at every junction and a flow in every branch. Mass must balance at each junction.

There are two families of method. Steady "algebraic" solvers find the balance at each instant by iteration. Dynamic solvers give each junction a small compressible volume, or each branch some fluid inertia, and let ordinary differential equations settle the balance. Plant system codes use a staggered arrangement: pressures in volumes ("nodes"), flows in the connections between them ("branches") [Hänninen 2008].

## L0 model

Prescribed flow with pressure bookkeeping. No states, no solve.

Inputs: imposed m_dot [kg/s]; component pressure drops. Outputs: pressures along the loop, required pump head.

$$
\dot{m}_{branch} = \dot{m}_{set}, \qquad p_{k+1} = p_k - \Delta p_k(\dot{m}_{set}), \qquad \Delta p_{pump} = \sum_k \Delta p_k
$$

::source[own construction]{status=own}

Own construction. This is how the ARC primary loop was driven in the RELAP5-3D study, where the FLiBe flow is imposed through a time-dependent junction "simulating the presence of a pump" [Colliva 2025].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| m_dot_set | FLiBe flow per loop | 815 kg/s | [Colliva 2025] Table 3.18 |
| Δp channels | swirl-tube channels | 350 kPa/m at 2 m/s | [Kuang 2018] Table 10 |
| pumping power | ARC in-vessel circuits | 3.05 MW total | [Kuang 2018] Table 12 |

Leaves out: any feedback of pressure on flow; flow splits between parallel paths; trips.

## L1 model options

### L1-A: Algebraic nodal network (global gradient method)

Idea: at each time step solve the steady hydraulic equations for all junction heads and branch flows by Newton-type iteration. This is the method of the EPANET water-network solver [EPANET manual], attributed there to Todini and Pilati.

States: none (algebraic unknowns H_i, Q_ij).

$$
H_i - H_j = h_{ij} = r\,Q_{ij}\,|Q_{ij}|^{\,n-1} + m\,Q_{ij}\,|Q_{ij}|
$$

::source[EPANET manual, eqs. 12.1 and 12.3]{status=verified}

$$
\sum_j Q_{ij} - D_i = 0, \quad i = 1,\dots,N
$$

::source[EPANET manual, eq. 12.4]{status=verified}

$$
\mathbf{A}\,\mathbf{H} = \mathbf{F}, \qquad A_{ii} = \sum_j \frac{1}{g_{ij}}, \quad A_{ij} = -\frac{1}{g_{ij}}, \qquad g_{ij} = n\,r\,|Q_{ij}|^{n-1} + \frac{\partial r}{\partial Q_{ij}}\,|Q_{ij}|^{n} + 2m\,|Q_{ij}|
$$

::source[EPANET manual, eqs. 12.5 to 12.8]{status=verified}

$$
Q_{ij} \leftarrow Q_{ij} - \frac{1}{g_{ij}}\big(y_{ij} - (H_i - H_j)\big), \qquad y_{ij} = \big(r|Q_{ij}|^{n} + m|Q_{ij}|^2\big)\,\mathrm{sgn}(Q_{ij})
$$

::source[EPANET manual, eqs. 12.11 and 12.12 with 12.1]{status=verified}

From [EPANET manual], chapter 12 "Analysis Algorithms", Eqs. 12.1 to 12.12; the term with ∂r/∂Q vanishes for a constant resistance coefficient. The PDF manual prints the flow update as Δq_ij = (h_Lij - h_i + h_j)/g_ij (Eq. 12.12), which is the difference form above; the H_i + H_j read on the online documentation page in an earlier session is not in the PDF. Pumps enter as branches with negative head loss, h = -ω²(h_0 - r(Q/ω)^n). Near zero flow the manual caps the gradient with a linear relation.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| r, n | branch resistance and exponent | n = 2 for turbulent friction and valves | [EPANET manual]; BoP-2, BoP-8 |
| m | minor-loss coefficient | from fittings | [EPANET manual] |
| D_i | external demand at node i | 0 in a closed loop | - |

Adds over L0: flow and flow split are results; pump and valve changes propagate instantly.
Limitation: an algebraic loop inside every time step; incompressible; no inertia, so pump coastdown has no fluid-momentum contribution; written for water of constant density.

### L1-B: Staggered node-branch dynamic network (system-code approach)

Idea: nodes are volumes with mass and energy balances and a pressure state; branches carry a momentum equation or an algebraic resistance. APROS solves "pressures, void fractions and enthalpies ... in the defined calculation control volumes (nodes)" and velocities "in control volumes between nodes (branches)" with a staggered discretisation [Hänninen 2008]. TRANSFORM and Modelica.Fluid use a finite-volume method with a staggered grid for the momentum balances [Greenwood 2020].

States: p_i and h_i per node; optionally w_ij per branch.

$$
V_i\left(\frac{\partial\rho}{\partial p}\frac{dp_i}{dt} + \frac{\partial\rho}{\partial h}\frac{dh_i}{dt}\right) = \sum_j \dot{m}_{ji}
$$

::source[ThermoPower source, not held (source code, not a publication)]{status=unverified}

$$
\frac{L_{ij}}{A_{ij}}\frac{dw_{ij}}{dt} = p_i - p_j - \Delta p_{stat,ij} - \Delta p_{fric,ij}(w_{ij}) + \Delta p_{pump,ij}
$$

::source[own construction, built on ThermoPower source Flow1DFV]{status=own}

The node equation is the `Flow1DFV` mass-derivative form and the branch equation is its momentum balance, rearranged, with a pump term added by me [ThermoPower source]. In ThermoPower the dynamic momentum term can be switched off "to avoid the fast oscillations that can arise from its coupling with the mass balance (sound wave dynamics)" and compressibility can be lumped at the inlet, outlet or middle of a pipe [ThermoPower source].

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| APROS model levels | homogeneous, 5-equation drift-flux, 6-equation two-fluid, mixable in one model | - | [Hänninen 2008] |
| linearisation | velocities solved directly, no velocity matrix; pressure equation solved as linear system | - | [Hänninen 2008] Sec. 3 |
| practical size limit of Modelica system models | about 1e5 to 3e5 equations | - | [Greenwood 2020] |
| loop inertia L/A | ARC primary pipe | 30 m / 0.126 m2 = 240 per metre | my calculation from [Colliva 2025] |

Adds over L1-A: no algebraic loop; pressure and flow transients; works for compressible steam and gas; natural home for tanks and pressurisers as nodes.
Limitation: liquid nodes are nearly incompressible, so the ODEs are very stiff (acoustic time scales); needs an implicit solver or artificially softened compressibility.

### L1-C: Incompressible loop-momentum model (one flow state per independent loop)

Idea: for a liquid loop, treat the liquid as incompressible. Sum the branch momentum equations around each independent loop. Each loop has one flow state; pressures follow algebraically from a reference node (the pressuriser). Own construction from the branch equation above.

States: w_loop for each independent loop; pump speed if coastdown is modelled.

$$
\left(\sum_k \frac{L_k}{A_k}\right)\frac{dw}{dt} = \rho\,g\,H_{pump}(w,\,\omega) - \sum_k K_k\,\frac{w\,|w|}{2\rho A_k^2} - \oint \rho\,g\,dz
$$

::source[own construction]{status=own}

$$
p_k = p_{ref} - \sum_{j \le k}\left(\Delta p_j + \frac{L_j}{A_j}\frac{dw}{dt}\right)
$$

::source[own construction]{status=own}

Loss terms use Δp = kρv²/2 [Kuang 2018]. The buoyancy integral gives natural circulation when the pump stops.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| p_ref | pressuriser pressure | 10 bar (FLiBe outlet) | [Colliva 2025] |
| ARC parallel circuits | upper and lower divertor, inboard and outboard main chamber, plus tank bypass | - | [Kuang 2018] Sec. 5 |
| loops | primary heat-transport loops | 3 parallel | [Colliva 2025] |

Adds over L0: flow coastdown with fluid inertia; natural circulation; no stiffness and no algebraic loop for a single loop.
Limitation: parallel branches still need an algebraic split or one state per branch; not valid for steam lines.

How this maps onto signal-flow blocks (own remark): in a block-diagram tool, alternate "pressure-state" blocks (tanks, volumes: inputs are flows, output is pressure) with "flow-state or flow-algebraic" blocks (pipes, valves, pumps: inputs are the two pressures, output is flow). That is exactly the node-branch staggering of L1-B and avoids algebraic loops.

Fusion-specific points: salt loops are low-pressure and single-phase, so L1-C fits the primary side well; the supercritical steam side is compressible and needs L1-B; pulsed operation makes the pressuriser level, and hence p_ref, move every cycle.

Start with L1-C for the FLiBe loops and L1-B (momentum term off) for the steam side; together they close the hydraulics without an iterative solve.

## Unverified leads

- Todini and Pilati, gradient algorithm for pipe networks (the EPANET page cites "Todini and Pilati (1987)" without a full reference; other summaries give 1988). Original not opened.
- RELAP5 semi-implicit scheme (NUREG/CR-5535 Vol. 1): nrc.gov returned HTTP 403; only Vol. 7 (assessment summaries) was retrieved, which does not contain the numerics.
- Casella and Leva, "Modelling of thermo-hydraulic power generation processes using Modelica", Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, DOI 10.1080/13873950500071082: abstract only; recommended by [Greenwood 2020] for fluid modelling details.
- Franke et al. (2009) papers on Modelica stream connectors and Modelica.Fluid: not opened.

## References

- [EPANET manual] L. A. Rossman, H. Woo, M. Tryby, F. Shang, R. Janke, T. Haxton, "EPANET 2.2 User Manual", US EPA, EPA/600/R-20/133, 2020, chapter 12 "Analysis Algorithms" (PDF read; equation numbers are those of the PDF). Online copy: https://epanet-manual.readthedocs.io/en/latest/analysis_algorithms.html
- [Hänninen 2008] M. Hänninen, J. Ylijoki, "The one-dimensional separate two-phase flow model of APROS", VTT Research Notes 2443, Espoo, 2008. https://sarjaweb.vtt.fi/pdf/tiedotteet/2008/T2443.pdf
- [Greenwood 2020] M. S. Greenwood, B. R. Betzler, A. L. Qualls, J. Yoo, C. Rabiti, "Demonstration of the Advanced Dynamic System Modeling Tool TRANSFORM in a Molten Salt Reactor Application via a Model of the Molten Salt Demonstration Reactor", Nuclear Technology 206(3) (2020). https://www.osti.gov/servlets/purl/1543221 ; library at https://github.com/ORNL-Modelica/TRANSFORM-Library
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo`, `Flow1DFV`. https://github.com/casella/ThermoPower (source code, not a publication; not held. Published equivalent: F. Casella, A. Leva, Math. Comput. Model. Dyn. Syst. 12(1) (2006) 19-33, paywalled; their 2003 Modelica conference paper is held and prints only the continuous 1-D balances and a non-equilibrium drum)
- [Colliva 2025] F. Colliva, PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [Kuang 2018] A. Q. Kuang et al., Fusion Eng. Des. 137 (2018) 221-242. https://arxiv.org/pdf/1809.10555
