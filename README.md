<p align="center">
  <img src="https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/source/logos/fusion_logo.png" width="300" alt="PathSim-Fusion Logo" />
</p>

<p align="center">
  <strong>Fusion fuel cycle and balance-of-plant blocks for PathSim</strong>
</p>

<p align="center">
  <a href="https://pypi.org/project/pathsim-fusion/"><img src="https://img.shields.io/pypi/v/pathsim-fusion" alt="PyPI"></a>
  <img src="https://img.shields.io/github/license/pathsim/pathsim-fusion" alt="License">
  <a href="https://codecov.io/gh/pathsim/pathsim-fusion"><img src="https://codecov.io/gh/pathsim/pathsim-fusion/branch/master/graph/badge.svg" alt="Coverage"></a>
</p>

<p align="center">
  <a href="https://pathsim.org">Homepage</a> &bull;
  <a href="https://docs.pathsim.org/fusion">Documentation</a> &bull;
  <a href="https://github.com/pathsim/pathsim-fusion">GitHub</a>
</p>

---

PathSim-Fusion extends the [PathSim](https://github.com/pathsim/pathsim)
simulation framework with specialized blocks. All blocks follow the standard
PathSim block interface and can be connected into simulation diagrams.

## Blocks

| Block | Description | Key Parameters |
|-------|-------------|----------------|
| `IonisationChamber` | Flow-through tritium ionisation chamber (signal = ε(c)·c, flux passes through) | `detection_efficiency`, `func_efficiency`, `detection_threshold` |
| `Bubbler4` | Four-vial tritium sampling bubbler (soluble + insoluble chains, catalytic conversion, scheduled vial replacement) | `conversion_efficiency`, `vial_efficiency`, `replacement_times` |
| `GasLiquidContactor` | Counter-current bubble-column gas–liquid contactor for tritium extraction from LiPb (Malara 1995, on `BVP1D`) | `P_in`, `L`, `D`, `T`, `BCs` |
| `FuelCycleComponent` | Lumped fuel cycle component with a residence time (dI/dt = inflows + S − (1+ε)·I/τ − λ·I; outputs inventory, outflow, loss) | `tau`, `loss_fraction`, `decay_constant`, `source_term`, `initial_value` |
| `BreedingBlanket` | Breeding blanket, residence time model (outputs inventory, outflow, loss) | `tau` |
| `WellMixedBlanket` | L1 breeding blanket: well-mixed breeder losing tritium through the wall to the coolant, Henry (FLiBe) or Sieverts (PbLi) liquid; L0 blanket ports plus `permeated` | `volume`, `flow_rate`, `wall_area`, `permeability`, `solubility_law`, `solubility` |
| `PlasmaFacingComponent` | First wall or divertor, residence time model | `tau` |
| `PlasmaFacingDelayLag` | L1 plasma facing component: dead time (Erlang chain) then first-order lag before tritium leaves the wall; L0 ports | `dead_time`, `lag_time`, `n_stages`, `steady_fraction` |
| `PlasmaFacingImplantation` | L1 plasma facing component: steady implantation, recycling and permeation with a temperature gradient (Doyle and Brice 1985, `Function`); outputs inventory, permeation, recycled, loss | `area`, `thickness`, `implantation_depth`, `plasma_side_temperature`, `coolant_side_temperature`, `recombination_prefactor` |
| `PlasmaFacingTrapping` | L1 plasma facing component: mobile and trapped inventories per trap type (Meschini 2025); L0 ports plus `mobile_inventory`, `trapped_inventory` | `tau`, `temperature`, `trap_capacity`, `detrapping_energy` |
| `TokamakExhaustProcessing` | Exhaust processing (fuel cleanup), residence time model | `tau` |
| `ExhaustDecontaminationChain` | L1 exhaust processing: K decontamination steps in series, each with a residence time and a decontamination factor; L0 ports plus `waste` | `residence_times`, `decontamination_factors` |
| `PalladiumSilverPermeator` | L1 exhaust processing: Pd-Ag permeator, hydrogen isotopes permeate into vacuum by Sieverts' law, N nodes held near the feed pressure by their outflow (Hörstensmeyer 2020); one port per species (H, D, T, He, Z) | `n_tubes`, `feed_pressure`, `permeate_pressure`, `permeability_h`, `permeability_d`, `permeability_t`, `outflow_conductance`, `n_cells` |
| `DetritiationSystem` | Detritiation system, residence time model | `tau` |
| `TritiumExtractionSystem` | Tritium extraction, residence time model with an extraction efficiency (outlets `extracted`, `residual`) | `tau`, `efficiency` |
| `PermeatorAgainstVacuum` | L1 tritium extraction: breeder through tubes into vacuum, N cells, Henry (FLiBe) or Sieverts (PbLi) liquid; L0 extraction ports | `length`, `inner_diameter`, `velocity`, `n_tubes`, `permeability`, `solubility_law`, `solubility`, `n_cells` |
| `VacuumSieveTray` | L1 tritium extraction: droplets releasing tritium during their fall (Mertens 2016); L0 extraction ports | `droplet_diameter`, `fall_height`, `nozzle_velocity`, `diffusivity` |
| `BubbleColumnExtractor` | L1 tritium extraction: bubble column with closed-form efficiency and axial dispersion (Malara 1995 Eq. 34); L0 extraction ports | `height`, `diameter`, `flow_rate`, `volumetric_transfer_coefficient`, `dispersion_coefficient` |
| `BubbleColumnStaged` | L1 tritium extraction: staged bubble column with gas back-pressure (DAE); L0 extraction ports plus `y_T2_out` | `gas_flow_rate`, `gas_pressure`, `solubility`, `n_cells` |
| `LiquidVacuumContactor` | L1 tritium extraction: breeder film with its free surface against vacuum, N cells, liquid transport in series with surface recombination (Alberghi 2022); L0 extraction ports | `height`, `film_thickness`, `velocity`, `mass_transfer_coefficient`, `recombination_coefficient`, `n_cells` |
| `HeatExchangerPermeation` | Heat exchanger tritium holdup with a permeated fraction (outlets `permeated`, `returned`) | `tau`, `permeation_fraction` |
| `SteamGeneratorPermeation` | L1 steam generator permeation from coolant gas partial pressure, smooth from surface- to diffusion-limited (Franza 2013, Alberghi 2022); no hold-up | `area`, `wall_thickness`, `permeability`, `recombination_coefficient`, `permeation_reduction_factor` |
| `DoubleWallPermeation` | L1 double-wall heat exchanger: liquid cells against the back-pressure of a swept gas gap, outer-wall leak as `loss`; L0 heat exchanger ports | `gap_volume`, `gap_pressure`, `sweep_flow`, `outer_wall_permeability`, `outer_wall_recombination_coefficient`, `n_cells` |
| `FusionChamberPump` | Fusion chamber vacuum pump with direct internal recycling (outlets `recycled`, `exhaust`) | `tau`, `dir_fraction` |
| `BatchCryopump` | L1 fusion chamber pump: staggered cryopumps that alternately pump and regenerate (scheduled phases); L0 pump ports plus `max_pump_inventory` | `n_pumps`, `pumping_time`, `regeneration_time`, `release_time`, `dir_fraction` |
| `ChamberPumpingVolume` | L1 fusion chamber pump: well-mixed gas volume pumped through N ports (Teichmann 2024 Eq. 8), one port per species (H, D, T, He, Z), pressure output | `volume`, `temperature`, `n_ports`, `pumping_speed` |
| `IsotopeSeparationSystem` | Isotope separation, residence time model with a waste fraction (outlets `product`, `waste`) | `tau`, `waste_fraction` |
| `CryogenicDistillationShortcut` | L1 isotope separation: column lumped into one hold-up per species, top/bottom split from the Fenske equation on a light/heavy key; H, D, T ports in, top and bottom per species out | `residence_time`, `distillate_fraction`, `relative_volatility`, `n_stages`, `n_light` |
| `CryogenicDistillationColumn` | L1 isotope separation: equilibrium-stage column (condenser, trays, reboiler) with constant relative volatilities and constant molal hold-ups; H, D, T ports in, top and bottom per species out | `n_stages`, `feed_stage`, `relative_volatility`, `reflux_ratio`, `distillate_fraction`, `stage_holdup` |
| `StorageAndManagement` | Fuel storage: accumulates its inflows, withdrawals are negative inflows, decays | `decay_constant`, `initial_value` |
| `HydrideBed` | L1 tritium storage: metal hydride bed (uranium, ZrCo) with an energy balance, van 't Hoff plateau and delivery through an outlet conductance; inputs `inflow`, `heater_power`, `p_down`, `deliver` | `plateau_intercept`, `plateau_slope`, `conductance`, `plateau_end`, `heat_capacity`, `heat_transfer_coefficient` |
| `HydrideBedDeliveryLag` | L1 tritium storage: delivered flow follows the demand through a first-order lag with saturation (Gómez-Pérez 2026) | `time_constant`, `gain`, `max_flow`, `low_inventory` |
| `Plasma` | Plasma fuel holdup, residence time model | `tau` |
| `PlasmaBurnRelations` | L1 plasma: steady split of the injected tritium into burn, exhaust and implantation in the first wall and divertor through the tritium burn efficiency (Meschini 2023) | `burn_efficiency`, `first_wall_fraction`, `divertor_fraction` |
| `CoreParticleBalance` | L1 plasma: core particle balance per species with the D-T burn from the Bosch-Hale reactivity; outputs exhaust, burn rate, fusion power and ash dilution | `plasma_volume`, `ion_temperature`, `particle_confinement_time`, `helium_confinement_time` |
| `FuellingSystem` | Fuelling system, residence time model | `tau` |
| `PelletFuellingSplit` | L1 fuelling: pellet freezing delay (N tanks), then a split between plasma, vacuum vessel and fuel line pumps (Coleman 2019); L0 fuelling ports plus `vessel_gas`, `recovered` | `freeze_time`, `n_tanks`, `fuelling_efficiency`, `pump_efficiency` |
| `PelletInjectionLine` | L1 fuelling: manifold, liquefier and extruder hold-ups, losses and dwell returned to the manifold, gas puff passed through (Schwenzer 2024); L0 fuelling outputs plus `puff_out` | `manifold_residence_time`, `liquefier_residence_time`, `extruder_residence_time`, `n_cells`, `loss_fraction` |
| `DirectInternalRecycling` | Direct internal recycling loop, residence time model | `tau` |
| `DirectRecyclingSplit` | L1 direct recycling: fixed share of H, D, T permeated, cut-off below an upstream pressure (Schwenzer 2024); one port per species | `efficiency`, `cutoff_pressure` |
| `MetalFoilPump` | L1 direct recycling: superpermeating foil into a pumped downstream volume (Peters 2020); one port per species, plus `p_d` and inventories | `area`, `volume`, `sticking_upstream`, `sticking_downstream`, `absorbed_flux`, `pumping_speed` |
| `IsotopeAdjustmentSystem` | Isotope adjustment system, residence time model | `tau` |
| `FuelBufferVessel` | L1 isotope adjustment: fuel buffer vessel per species (H, D, T, He, Z), on-off pressure control of make-up and discharge, make-up D/T split steering the T/D ratio | `volume`, `pressure_low`, `pressure_high`, `pressure_max`, `makeup_flow`, `discharge_flow`, `isotope_ratio_setpoint`, `ratio_gain` |
| `IsotopeRebalancingUnit` | L1 isotope adjustment: cycle-averaged TCAP rebalancing columns, hold-up per isotope with τ = t_cycle/f_exch, light and heavy products | `cycle_time`, `exchange_fraction`, `light_fractions` |
| `SecondaryPump` | Backing and roughing pumps, residence time model | `tau` |
| `LiquidRingPumpCascade` | L1 secondary pump: ring line and transfer line of a liquid ring pump train, per species (H, D, T, He, Z), bypass holding the ring pressure in dwell (Schwenzer 2024) | `ring_volume`, `transfer_volume`, `ring_pumping_speed`, `transfer_pumping_speed`, `minimum_ring_pressure` |
| `CoolantPurification` | Coolant purification system, residence time model | `tau` |
| `BypassCoolantPurification` | L1 coolant purification: a bypass fraction of the coolant flow is cleaned (Franza 2013 Eq. 3.6); L0 ports plus HT `partial_pressure` | `coolant_mass`, `coolant_flow`, `bypass_fraction`, `efficiency`, `leak_rate` |
| `RegenerativeSorptionBed` | L1 coolant purification: staggered sorption beds (LDF, linear isotherm, N nodes) that adsorb then regenerate on a schedule; L0 ports plus `bed_inventory` | `bed_mass`, `n_beds`, `n_nodes`, `ldf_coefficient`, `isotherm_constant`, `adsorption_time`, `regeneration_time`, `release_time` |
| `WaterDetritiationSystem` | Water detritiation system, residence time model | `tau` |
| `WaterDetritiationCECE` | L1 water detritiation: electrolyser plus quasi-steady exchange column (Kremser factor); L0 ports plus `release` to the stack | `n_stages`, `separation_factor`, `electrolysis_separation_factor`, `gas_flow`, `liquid_flow`, `iss_flow`, `electrolyser_holdup` |
| `WaterDetritiationStagedColumn` | L1 water detritiation: electrolyser plus dynamic exchange column of N stages; L0 ports plus `release` to the stack | `n_stages`, `separation_factor`, `gas_flow`, `liquid_flow`, `iss_flow`, `stage_holdup`, `electrolyser_holdup` |
| `GasDetritiationSystem` | Gas detritiation system, residence time model | `tau` |
| `GasDetritiationOxidiserDryer` | L1 gas detritiation: catalyst converts HT to HTO, two dryer beds swap when full of water and the regenerating bed releases its tritium to WDS; HT and HTO ports | `conversion_factor`, `decontamination_factor`, `water_inflow`, `bed_capacity`, `regeneration_time` |
| `GasDetritiationWetScrubber` | L1 gas detritiation: counter-current water scrubber with the Kremser decontamination factor (Perevezentsev 2009), HT passes through; HT and HTO ports | `n_stages`, `separation_factor`, `vapour_flow`, `water_flow`, `liquid_holdup` |
| `AirDetritiationSystem` | Air detritiation system, residence time model | `tau` |
| `AirDetritiationRoom` | L1 air detritiation: room air with HT→HTO conversion (TMAP8 val-2c), lumped paint wall and a clean-up unit; HT/HTO sources and `cleanup_flow` in, `outflow` plus `release_ht`/`release_hto` to the stack | `volume`, `cleanup_efficiency`, `conversion_rate_constant`, `wall_area`, `partition_hto` |
| `Stack` | Stack: accumulates the tritium released to the environment | `decay_constant`, `initial_value` |
| `StackReleaseDose` | L1 stack: cumulative release, HT and HTO released per accounting period (reset each period) and the dose they give; L0 stack ports plus `cumulative_ht`, `cumulative_hto`, `dose` | `dose_factor_ht`, `dose_factor_hto`, `accounting_period`, `decay_constant` |
| `StackPlumeDose` | L1 stack: dose rate downwind from a sector-averaged Gaussian plume (IAEA SRS-19) for the HT and HTO released | `stack_height`, `distance`, `wind_speed`, `wind_fraction`, `sigma_coefficient`, `sigma_exponent`, `breathing_rate`, `dose_coefficient_ht`, `dose_coefficient_hto` |
| `PulsedPowerSource` | Pulse and dwell thermal power schedule with linear ramps and decay heat in the dwell; outputs power and plasma state (defaults: ARC-like cycle, Colliva 2025) | `P_pulse`, `f_dwell`, `t_burn`, `t_dwell`, `t_ramp_up`, `t_ramp_down`, `t_start` |
| `ShaftGenerator` | Turbine-generator shaft speed and grid frequency from the single-mass swing equation; inputs mechanical and electrical power (defaults: ARC-class 307.1 MW, 60 Hz, H = 4 s) | `H`, `D`, `S_base`, `f_0`, `omega_0` |
| `TurbineGovernor` | Steam turbine governor (TGOV1): droop, valve lag with non-windup limits, reheat lead-lag; inputs speed and load reference, outputs mechanical power and valve position (defaults: 5 % droop, ARC HP share) | `R`, `T_v`, `T_rh`, `F_HP`, `D_t`, `V_min`, `V_max`, `P_base`, `P_init` |

## Install

```bash
pip install pathsim-fusion
```

Water and steam properties (IAPWS-IF97, for the balance-of-plant physics) need an optional extra:

```bash
pip install pathsim-fusion[water]
```

## Quick Example

```python
from pathsim import Simulation, Connection
from pathsim.blocks import Constant, Source, Scope
from pathsim_fusion import IonisationChamber

flux = Source(lambda t: 1e-3 * float(t > 1))  # tritium flux, step at t = 1
flow = Constant(0.5)  # carrier gas flow rate
ic = IonisationChamber(detection_efficiency=0.9)
sco = Scope(labels=["flux", "signal"])

sim = Simulation(
    blocks=[flux, flow, ic, sco],
    connections=[
        Connection(flux, ic["flux_in"], sco[0]),
        Connection(flow, ic["flow_rate"]),
        Connection(ic["signal"], sco[1]),
    ],
    dt=0.01,
)
sim.run(5)
sco.plot()
```

## Development

```bash
pip install -e ".[test,lint]" mypy
ruff check .                # lint
ruff format .               # format
mypy src/pathsim_fusion    # type check
pytest tests/ -v            # run tests
pytest tests/ --cov=pathsim_fusion --cov-report=term-missing   # tests with coverage
```

## License

MIT
