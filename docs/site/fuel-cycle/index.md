# Fuel cycle

The tritium fuel cycle is split into eighteen components. Each has an L0
block, a residence time model, and one or more L1 blocks that replace it with
lumped physics. A component page gives the candidate L1 models found in the
literature, with their equations, typical values and sources.

L1 blocks marked "in review" are open pull requests on the repository.

| | Component | L0 block | L1 blocks |
|---|---|---|---|
| [FC-1](fc-01-plasma.md) | Plasma (as seen by the fuel cycle) | `Plasma` | in review |
| [FC-2](fc-02-fuelling-system.md) | Fuelling system | `FuellingSystem` | in review |
| [FC-3](fc-03-fusion-chamber-pump.md) | Fusion chamber pump (torus vacuum pumping) | `FusionChamberPump` | in review |
| [FC-4](fc-04-direct-internal-recycling.md) | Direct internal recycling (DIR) | `DirectInternalRecycling` | in review |
| [FC-5](fc-05-tokamak-exhaust-processing.md) | Tokamak exhaust processing (TEP / fuel clean-up / EPS) | `TokamakExhaustProcessing` | in review |
| [FC-6](fc-06-isotope-separation-system.md) | Isotope separation system (ISS) | `IsotopeSeparationSystem` | in review |
| [FC-7](fc-07-isotope-adjustment-system.md) | Isotope adjustment / isotope rebalancing | `IsotopeAdjustmentSystem` | in review |
| [FC-8](fc-08-storage-and-management.md) | Storage and management / storage and delivery system (SDS) | `StorageAndManagement` | in review |
| [FC-9](fc-09-secondary-pump.md) | Secondary pump (backing / roughing pumps) | `SecondaryPump` | in review |
| [FC-10](fc-10-breeding-blanket.md) | Breeding blanket | `BreedingBlanket` | in review |
| [FC-11](fc-11-tritium-extraction-system.md) | Tritium extraction system | `TritiumExtractionSystem` | `BubbleColumnExtractor`, `BubbleColumnStaged`, `GasLiquidContactor`, `PermeatorAgainstVacuum`, `VacuumSieveTray` |
| [FC-12](fc-12-coolant-purification.md) | Coolant purification system | `CoolantPurification` | in review |
| [FC-13](fc-13-heat-exchanger-permeation.md) | Heat exchanger permeation | `HeatExchangerPermeation` | in review |
| [FC-14](fc-14-plasma-facing-component.md) | Plasma facing components | `PlasmaFacingComponent` | in review |
| [FC-15](fc-15-water-detritiation-system.md) | Water detritiation system (WDS) | `WaterDetritiationSystem` | in review |
| [FC-16](fc-16-gas-detritiation-system.md) | Gas detritiation system (glovebox and process vent detritiation) | `GasDetritiationSystem` | in review |
| [FC-17](fc-17-air-detritiation-system.md) | Air detritiation system (room and building atmosphere) | `AirDetritiationSystem` | in review |
| [FC-18](fc-18-stack.md) | Stack (environmental release accounting) | `Stack` | in review |

```{toctree}
:hidden:

fc-01-plasma
fc-02-fuelling-system
fc-03-fusion-chamber-pump
fc-04-direct-internal-recycling
fc-05-tokamak-exhaust-processing
fc-06-isotope-separation-system
fc-07-isotope-adjustment-system
fc-08-storage-and-management
fc-09-secondary-pump
fc-10-breeding-blanket
fc-11-tritium-extraction-system
fc-12-coolant-purification
fc-13-heat-exchanger-permeation
fc-14-plasma-facing-component
fc-15-water-detritiation-system
fc-16-gas-detritiation-system
fc-17-air-detritiation-system
fc-18-stack
```
