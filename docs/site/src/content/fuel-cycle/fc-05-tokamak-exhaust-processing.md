---
id: FC-5
title: "Tokamak exhaust processing"
aka: "TEP / fuel clean-up / EPS"
order: 50
status: notes
summary: "The exhaust processing system receives the pumped torus exhaust that is not recycled directly. Its job is to recover every hydrogen isotope and release an almost tritium-free waste gas."
receives: "Pumped torus exhaust that is not recycled directly: D-T, helium, seeding gases, tritiated impurities"
sends: "Pure hydrogen isotopes to isotope separation or rebalancing (FC-6, FC-7); detritiated waste gas to gas detritiation (FC-16)"
---
## What it is

The exhaust processing system receives the pumped torus exhaust that is not recycled directly. Its job is to recover every hydrogen isotope and release an almost tritium-free waste gas. In ITER the required overall detritiation factor is at least 10^8 [ITER PDD 2001]. Tritium loss to the vent detritiation system must stay below about 10^-5 g/h [Bornschein 2005].

The feed is unburnt D-T with some protium, helium ash, plasma enhancement gases (Ar, Xe, Ne, N2) and tritiated impurities such as water and hydrocarbons [Schwenzer 2024; ITER PDD 2001]. One product is a pure hydrogen-isotope stream (Q2), sent to isotope separation or rebalancing. The other is a detritiated waste gas sent to exhaust detritiation [Day 2022]. EU-DEMO also returns the plasma enhancement gases for re-use [Day 2022].

All designs start with Pd-Ag permeators: hot palladium-silver membranes that only hydrogen can cross [ITER PDD 2001; Day 2022]. Catalytic reactors then crack water and hydrocarbons, and a second permeator recovers the freed hydrogen [ITER PDD 2001; Schwenzer 2024]. ITER adds a final counter-current membrane reactor (PERMCAT) that swaps residual tritium for protium [ITER PDD 2001; Munakata 2005]. This three-step process is the CAPER process, tested at Tritium Laboratory Karlsruhe with more than 300 g of tritium [Bornschein 2005]. EU-DEMO replaces the last step with getter beds and a third permeator [Schwenzer 2024].

## L1 candidates

The literature does not offer a ready 0-D model of the whole TEP. Published models are 1-D: a finite-volume permeator model in Aspen Custom Modeler [Hörstensmeyer 2020; Schwenzer 2024] and a 1-D counter-current PERMCAT model [Munakata 2005]. Both candidates below are lumped reductions and are labelled where they are my own construction.

### Candidate A: lumped Pd-Ag permeator stage (rate-based, 0-D or few-node)

Idea: each permeator stage is one well-mixed retentate gas volume that loses hydrogen through the membrane by Sieverts-law permeation. This is the 1-D retentate model of [Schwenzer 2024, section 4.3.1] collapsed to a single node; the lumping is my own. Use two or three nodes in series if the single node is too pessimistic.

State variables: retentate atomic hold-ups N_H, N_D, N_T and inert hold-up N_inert per stage (mol); optionally permeate-side hold-ups.

Permeation flux of atomic isotope i (i = H, D, T) [Schwenzer 2024, eq. 4.20]:

$$
j_i = \frac{Pe_i}{s}\left( z_{i,\mathrm{ret}}\sqrt{p_{Q_2,\mathrm{ret}}} - z_{i,\mathrm{perm}}\sqrt{p_{Q_2,\mathrm{perm}}} \right)
$$

::source[Schwenzer 2024, eq. 4.20]{status=verified}

Permeability as the product of Sieverts constant and diffusivity, with Arrhenius temperature dependence [Schwenzer 2024, section 4.3.1 and Table B.9]:

$$
Pe_i = K_{s,i} D_i = a_i \exp\!\left(\frac{b_i}{R T}\right)
$$

::source[Schwenzer 2024, p. 55 and Table B.9]{status=verified}

Lumped retentate balance per isotope (own lumping of the dynamic species balance that [Schwenzer 2024] solves per volume element):

$$
\frac{dN_i}{dt} = F_{\mathrm{feed}}\, z_{i,\mathrm{feed}} - F_{\mathrm{bleed}}\, z_{i,\mathrm{ret}} - A\, j_i
$$

::source[own construction, built on Schwenzer 2024 eq. 4.2 and eq. 4.20]{status=own}

Retentate pressure from the hold-up by the ideal gas law, as in the gas-volume model of [Schwenzer 2024, section 4.3.7], which states the law in words; the form with atomic hold-ups is own construction:

$$
p_{\mathrm{ret}} = \frac{\left(N_{\mathrm{inert}} + \tfrac{1}{2}\sum_i N_i\right) R T}{V_{\mathrm{ret}}}
$$

::source[own construction, built on Schwenzer 2024 section 4.3.7]{status=own}

Tritium dissolved in the foil, linear profile between the two surfaces [Schwenzer 2022]:

$$
N_{T,\mathrm{foil}} = \tfrac{1}{2}\, V_{\mathrm{foil}} \left( c_{\mathrm{lum}} + c_{\mathrm{perm}} \right), \qquad c = K_s \sqrt{p_{T_2}}
$$

::source[Schwenzer 2022, p. 668]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| a_H, b_H | Pd-Ag permeability of H | 5.58e-8 mol m^-1 s^-1 Pa^-0.5, -6304 J/mol | [Schwenzer 2024, Table B.9], data of [Serra 1998] |
| a_D, b_D | Pd-Ag permeability of D | 3.43e-8 mol m^-1 s^-1 Pa^-0.5, -6156 J/mol | [Schwenzer 2024, Table B.9], data of [Serra 1998] |
| Pe_T | Pd-Ag permeability of T | Pe_H / 2.1 (extrapolated from protium by the square root of the mass ratio) | [Schwenzer 2024, Table B.9] |
| K_s | Sieverts constant, D in Pd-25Ag at 450 C | 0.567 mol m^-3 Pa^-0.5 | [Schwenzer 2022] citing [Serra 1998] |
| s | foil thickness | 125 um | [Schwenzer 2022, Table II; Hörstensmeyer 2020] |
| l, d | tube length, inner diameter | 0.5 m, 10 mm | [Schwenzer 2022, Table II; Day 2022] |
| T | foil temperature | 723.15 K | [Schwenzer 2024, Table A.1] |
| p_ret, p_perm | feed and permeate pressure | 2e5 Pa, 1e3 Pa | [Schwenzer 2022, Table II; Day 2022] |
| n_tubes | tubes in stage 1, stage 2 | 31 and 4 (pre-concept design); 40 and 6 (simulator reference case) | [Schwenzer 2022; Day 2022]; [Schwenzer 2024, Table A.1] |
| F_feed | EU-DEMO feed | 89 Pa m^3/s test case; torus throughput 430 Pa m^3/s at 80 % direct recycling | [Schwenzer 2024, section 5.2.4]; [Schwenzer 2022] |
| - | hydrogen separation per stage, overall | > 95 % per stage; well above 99 % overall | [Schwenzer 2022]; [Day 2022] |
| - | permeator tritium inventory | 0.146 g (both stages) | [Schwenzer 2022, Table II] |
| V | inlet manifold, converter, permeate volumes | 5 L, 10 L, 1 m^3 | [Schwenzer 2024, section 5.2.4] |

What it shows that a residence time cannot: recovery depends on feed pressure, inert content and membrane area. Reducing helium in the feed raises the permeated flow and the permeate pressure [Schwenzer 2024, section 5.2.4]. Overloading gives "break-through", where H, D and T separate between permeate and retentate [Schwenzer 2024, section 5.2.4]. The model also gives the foil and gas inventories separately.

Main limitation: a single mixed node under-predicts recovery compared with the plug-flow tube, so the node count needs a quick convergence check. Surface poisoning and coking are ignored; ITER reports CO poisoning as reversible [ITER PDD 2001]. I could not confirm whether the Table B.9 permeability refers to moles of atoms or molecules.

### Candidate B: decontamination-factor chain with first-order stages (own construction)

Idea: represent the three (ITER) or four (EU-DEMO) process steps as tanks in series. Each tank has a time constant and sends a fraction 1/DF of its tritium onward to the next step and the rest to the product line. It is the L0 model with physically anchored parameters and an explicit loss path. No paper writes TEP this way; the structure is mine and the numbers are published.

State variables: tritium inventory I_k of each step k.

Stage balance (own construction, same form as the L0 residence-time model of [Meschini 2023]):

$$
\frac{dI_k}{dt} = \dot m_{k-1\rightarrow k} - \frac{I_k}{\tau_k} - \lambda I_k
$$

::source[own construction]{status=own}

Split of the stage outflow between product and the next clean-up step (own construction):

$$
\dot m_{k\rightarrow k+1} = \frac{1}{DF_k}\,\frac{I_k}{\tau_k}, \qquad \dot m_{k\rightarrow \mathrm{product}} = \left(1 - \frac{1}{DF_k}\right)\frac{I_k}{\tau_k}
$$

::source[own construction]{status=own}

Overall decontamination factor of steps in series (definition, own statement):

$$
DF_{\mathrm{tot}} = \prod_k DF_k
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| DF_tot | overall detritiation factor, ITER | >= 1e8, demonstrated in CAPER | [ITER PDD 2001]; [Bornschein 2005] |
| - | concentration range covered | about 130 g/m^3 down to about 1e-4 g/m^3 | [Bornschein 2005] |
| DF_2 | impurity-processing step | about 1000, needs regular permeator regeneration because of coking | [Bornschein 2007] |
| tau_2 | impurity-processing time constant | 1.6 +/- 0.15 min | [Schwenzer 2022] citing [Bornschein 2007] |
| tau_cracker | converter residence time assumed for EU-DEMO | 17.5 min, giving 6 g of tritium at 0.34 g/min | [Schwenzer 2022] |
| eta | getter and PEG-removal recovery efficiency, EU-DEMO | 90 % each (assumed) | [Schwenzer 2024, Table A.1] |
| - | waste-gas tritium, ITER | < 1 mCi/d | [ITER PDD 2001] |
| I_EPS | EU-DEMO exhaust processing inventory | 6.1 g | [Schwenzer 2022, Table VIII] |

What it shows that a residence time cannot: the tritium that leaves the inner loop toward detritiation, and how it responds if one step degrades. It also separates the fast permeator path from the slower impurity loop.

Main limitation: the DF values are fixed inputs. In reality they depend on flow, composition and membrane condition, and the PERMCAT factor depends on the protium swamping ratio. I found no closed-form relation for that dependence.

### Which to start with

Start with Candidate A for the front-end permeator, because it is the only step with a published rate law and parameter set, and wrap the downstream steps as Candidate B stages.

## Unverified leads

- B. Bornschein, M. Glugla, K. Günther, R. Lässer, T. L. Le, K. H. Simon, S. Welte, "Tritium tests with a technical PERMCAT for final clean-up of ITER exhaust gases", Fusion Engineering and Design (2003), pp. 51-56. An index record and search snippet state laboratory PERMCAT decontamination factors up to 10^5. I could not confirm the volume number or a DOI, and did not see the publisher page.
- A 2-D PERMCAT model with axial dispersion by Munakata and Demange was listed as a SOFT 2010 abstract (P3-157). I did not open it and found no journal version.
- I recall papers by Demange, Glugla and Welte on PERMCAT parametric studies and on the swamping-ratio dependence of the decontamination factor. I could not confirm any of them in this session, so no relation is given.
- I recall that isotope effects in Pd-Ag permeation are often approximated by an inverse square-root mass scaling. The only confirmed statement here is the tritium factor in [Schwenzer 2024, Table B.9], attributed there to Fujita et al., J. Nucl. Sci. Technol. 17, 436 (1980), which I did not open.
- H. Yoshida et al., "ITER R&D: Auxiliary Systems", Fusion Engineering and Design 55, 313-323 (2001), is cited by [ITER PDD 2001] for the 10^8 factor. Not opened.
- Tritium decay constant lambda: no source opened in this session printed the half-life (I recall about 12.3 years). Take it from the existing L0 library.

## References

- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc
- [Schwenzer 2022] J. C. Schwenzer, C. Day, T. Giegerich, A. Santucci, "Operational Tritium Inventories in the EU-DEMO Fuel Cycle", Fusion Science and Technology 78(8), 664-675 (2022). https://doi.org/10.1080/15361055.2022.2101834 (full text read)
- [Schwenzer 2024] J. C. Schwenzer, "A Process Simulator for the Prediction and Optimization of the Operation of the Fuel Cycle of a Fusion Power Plant", Dissertation, Karlsruhe Institute of Technology (2024). https://doi.org/10.5445/IR/1000175224 (full text read)
- [Day 2022] C. Day et al., "The pre-concept design of the DEMO tritium, matter injection and vacuum systems", Fusion Engineering and Design 179, 113139 (2022). https://doi.org/10.1016/j.fusengdes.2022.113139 (full text read)
- [Hörstensmeyer 2020] Y. N. Hörstensmeyer, S. Tosti, A. Santucci, G. Bruni, "Permeator Simulations for the EU-DEMO Fuel Cycle", Fusion Science and Technology 76(3), 232-237 (2020). https://doi.org/10.1080/15361055.2019.1705690 (full text read)
- [Serra 1998] E. Serra, M. Kemali, A. Perujo, D. K. Ross, "Hydrogen and deuterium in Pd-25 pct Ag alloy: permeation, diffusion, solubilization, and surface reaction", Metallurgical and Materials Transactions A 29, 1023 (1998). https://doi.org/10.1007/s11661-998-1011-3 (full text read)
- [Bornschein 2005] B. Bornschein et al., "Successful Experimental Verification of the Tokamak Exhaust Processing Concept of ITER with the CAPER Facility", Fusion Science and Technology 48(1), 11-16 (2005). https://doi.org/10.13182/FST05-A870 (full text read)
- [Munakata 2005] K. Munakata, B. Bornschein, D. Corneli, M. Glugla, "Numerical Simulation of Membrane Reactor for Detritiation of Plasma Exhaust Gas", Fusion Science and Technology 48(1), 17-22 (2005). https://doi.org/10.13182/FST05-A871 (full text read)
- [Bornschein 2007] B. Bornschein, D. Corneli, M. Glugla, K. Günther, T. L. Le, K. H. Simon, "Experimental validation of a method for performance monitoring of the impurity processing stage in the TEP system of ITER", Fusion Engineering and Design 82(15-24), 2133 (2007). https://doi.org/10.1016/j.fusengdes.2006.12.010 (full text read)
- [ITER PDD 2001] ITER Final Design Report, Plant Description Document, Chapter 3.1 "Tritium Plant and Detritiation", G A0 FDR 1 01-07-13 R1.0 (2001). https://www.fusion.qst.go.jp/ITER/FDR/PDD/PDD_3_1_Tritium.pdf (full text read)
- [Glugla 2007] M. Glugla, A. Antipenkov, S. Beloglazov, C. Caldwell-Nichols et al., "The ITER tritium systems", Fusion Engineering and Design 82(5-14), 472-487 (2007). Record seen at https://scholarhub.vn/publication/The-ITER-tritium-systems/01c25ff9-c164-42d2-9834-ae165de63e6e (background only; no number taken from it; DOI not seen)
