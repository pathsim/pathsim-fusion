"""
Constants of the toolbox, in one place for every block.

Physical constants come from ``scipy.constants`` (CODATA 2018). Nuclear and
species data carry their source. Numerical constants carry the measurement
they come from. The GasLiquidContactor measurements use
GasLiquidContactor(P_in=2e5, L=1, D=0.1, T=623) with flow_l=1 and
flow_g=1e-4, where Bo_g ~ 3e5 and the gas transfer number is k ~ 2.3e-3/c_T_in.
"""

import numpy as np
import scipy.constants as _codata

# PHYSICAL CONSTANTS ====================================================================

GAS_CONSTANT = _codata.R  # molar gas constant [J/(mol K)]
AVOGADRO = _codata.N_A  # Avogadro constant [1/mol]
ELEMENTARY_CHARGE = _codata.e  # elementary charge [C], also J per eV
BOLTZMANN_EV = _codata.physical_constants["Boltzmann constant in eV/K"][0]  # [eV/K]
GRAVITY = _codata.g  # standard acceleration of gravity [m/s2]
YEAR = _codata.Julian_year  # Julian year [s]

# NUCLEAR DATA ==========================================================================

# Half-life of tritium, 4500 +- 8 d (Lucas and Unterweger, J. Res. NIST 105, 541 (2000))
TRITIUM_HALF_LIFE = 12.32 * YEAR  # [s]
TRITIUM_DECAY_CONSTANT = np.log(2) / TRITIUM_HALF_LIFE  # [1/s]

# Mean energy of the tritium beta decay (ENSDF)
TRITIUM_MEAN_BETA_ENERGY = 5.69e3 * ELEMENTARY_CHARGE  # [J]

# Energy released per D-T fusion reaction, from the atomic masses (AME2020)
DT_FUSION_ENERGY = 17.589e6 * ELEMENTARY_CHARGE  # [J]

# SPECIES ===============================================================================

# Species of the multi-species blocks, counted as atoms [mol]
SPECIES = ("H", "D", "T", "He", "Z")

# Gas molecules per atom of each species: the hydrogen isotopes are diatomic
MOLECULES_PER_ATOM = np.array([0.5, 0.5, 0.5, 1.0, 1.0])

# NUMERICAL CONSTANTS ===================================================================

# Gas transfer number above which GasLiquidContactor uses the closed-form gas-limited limit
# instead of the BVP solve. The limit deviates from the solve by 3.2/k in the
# efficiency (C-C), 0.3% at k=1e3 where eff ~ 4e-5. The solve converges up to
# k ~ 2e4, so the switch keeps a margin of 20.
GAS_LIQUID_CONTACTOR_GAS_LIMITED_K = 1e3

# Cap on the gas Bodenstein number Bo_g. The gas hold-up scales with the purge
# flow, so Bo_g = L / (0.2 D^2 eps_g) grows without bound as flow_g -> 0 (3e5 at
# flow_g = 1e-4, 3e8 at 1e-7 for the case above). The gas dispersion layer at the
# outlet then gets thinner than the mesh can follow and the solve runs out of
# nodes. Above 1e6 the gas is plug flow to well below the solver tolerance, so
# Bo_g is capped there. Measured with the case above: converges for every
# c_T_in from 1e-5 to 1e-1 and flow_g from 1e-4 to 1e-12 mol/s, where a cap of
# 1e7 fails near k ~ 100 and no cap fails from flow_g ~ 3e-7. Against the
# uncapped solve where that converges, the efficiency changes by up to 9e-5
# (relative) under O-C, at k = 180, growing as about 0.66 k (1/cap - 1/Bo_g) for
# k > 1, and by under 5e-7 under C-C. Both stay below (1 + k) / cap.
GAS_LIQUID_CONTACTOR_BO_G_MAX = 1e6

# Lower bound of the gas inlet mole fraction scaled by the equilibrium ratio,
# w = y_T2 / nu. At a T2-free gas inlet under O-C the Sieverts square root is
# singular at xi=0 and the collocation does not reach its tolerance for
# c_T_in >= 1e-3. With this bound O-C converges for c_T_in from 1 to 2e-7 and
# the efficiency is unchanged to 9 digits.
GAS_LIQUID_CONTACTOR_W_IN_MIN = 1e-12

# Initial GasLiquidContactor mesh: geometric node spacing from GAS_LIQUID_CONTACTOR_MESH_EDGE_SPACING up to 0.1
# at both ends, for the gas inlet layer (width ~1/k) and the gas outlet layer
# (width ~1/Bo_g). Against an equidistant mesh this needs 3-8x fewer nodes and
# a tenth of the solve time, and the C-C solve converges up to k ~ 2e4 instead
# of 2e3.
GAS_LIQUID_CONTACTOR_MESH_EDGE_SPACING = 1e-8
GAS_LIQUID_CONTACTOR_MESH_EDGE_NODES = 30
