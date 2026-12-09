"""
PathSim-Fusion: Fusion fuel cycle and balance-of-plant blocks for PathSim

Specialized simulation blocks for the PathSim framework. All blocks follow
the standard PathSim block interface and can be connected into simulation
diagrams.
"""

try:
    from ._version import version as __version__
except ImportError:
    __version__ = "unknown"

# Pure-Python blocks — eager.
from .power import PulsedPowerSource, ShaftGenerator, TurbineGovernor
from .tritium import (
    GLC,
    AirDetritiationRoom,
    AirDetritiationSystem,
    BatchCryopump,
    BreedingBlanket,
    BubbleColumnExtractor,
    BubbleColumnStaged,
    Bubbler4,
    ChamberPumpingVolume,
    BypassCoolantPurification,
    CoolantPurification,
    CoreParticleBalance,
    CryogenicDistillationColumn,
    CryogenicDistillationShortcut,
    DetritiationSystem,
    DirectInternalRecycling,
    DirectRecyclingSplit,
    ExhaustDecontaminationChain,
    FuelBufferVessel,
    DoubleWallPermeation,
    FuelCycleComponent,
    FuellingSystem,
    FusionChamberPump,
    GasDetritiationOxidiserDryer,
    GasDetritiationSystem,
    GasDetritiationWetScrubber,
    GasLiquidContactor,
    HeatExchangerPermeation,
    HydrideBed,
    HydrideBedDeliveryLag,
    IonisationChamber,
    IsotopeAdjustmentSystem,
    IsotopeRebalancingUnit,
    IsotopeSeparationSystem,
    PelletFuellingSplit,
    PelletInjectionLine,
    MetalFoilPump,
    PalladiumSilverPermeator,
    LiquidRingPumpCascade,
    LiquidVacuumContactor,
    PermeatorAgainstVacuum,
    Plasma,
    PlasmaBurnRelations,
    PlasmaFacingComponent,
    RegenerativeSorptionBed,
    PlasmaFacingDelayLag,
    PlasmaFacingImplantation,
    PlasmaFacingTrapping,
    SecondaryPump,
    Stack,
    SteamGeneratorPermeation,
    StackPlumeDose,
    StackReleaseDose,
    StorageAndManagement,
    TokamakExhaustProcessing,
    TritiumExtractionSystem,
    VacuumSieveTray,
    WaterDetritiationCECE,
    WaterDetritiationStagedColumn,
    WaterDetritiationSystem,
    WellMixedBlanket,
)

__all__ = [
    "GLC",
    "AirDetritiationRoom",
    "AirDetritiationSystem",
    "BatchCryopump",
    "BreedingBlanket",
    "BubbleColumnExtractor",
    "BubbleColumnStaged",
    "Bubbler4",
    "ChamberPumpingVolume",
    "BypassCoolantPurification",
    "CoolantPurification",
    "CoreParticleBalance",
    "CryogenicDistillationColumn",
    "CryogenicDistillationShortcut",
    "DetritiationSystem",
    "DirectInternalRecycling",
    "DirectRecyclingSplit",
    "ExhaustDecontaminationChain",
    "FuelBufferVessel",
    "DoubleWallPermeation",
    "FuelCycleComponent",
    "FuellingSystem",
    "FusionChamberPump",
    "GasDetritiationOxidiserDryer",
    "GasDetritiationSystem",
    "GasDetritiationWetScrubber",
    "GasLiquidContactor",
    "HeatExchangerPermeation",
    "HydrideBed",
    "HydrideBedDeliveryLag",
    "IonisationChamber",
    "IsotopeAdjustmentSystem",
    "IsotopeRebalancingUnit",
    "IsotopeSeparationSystem",
    "PelletFuellingSplit",
    "PelletInjectionLine",
    "MetalFoilPump",
    "PalladiumSilverPermeator",
    "LiquidRingPumpCascade",
    "LiquidVacuumContactor",
    "PermeatorAgainstVacuum",
    "Plasma",
    "PlasmaBurnRelations",
    "PlasmaFacingComponent",
    "PlasmaFacingDelayLag",
    "PlasmaFacingImplantation",
    "PlasmaFacingTrapping",
    "PulsedPowerSource",
    "RegenerativeSorptionBed",
    "SecondaryPump",
    "ShaftGenerator",
    "Stack",
    "SteamGeneratorPermeation",
    "StackPlumeDose",
    "StackReleaseDose",
    "StorageAndManagement",
    "TokamakExhaustProcessing",
    "TritiumExtractionSystem",
    "TurbineGovernor",
    "VacuumSieveTray",
    "WaterDetritiationCECE",
    "WaterDetritiationStagedColumn",
    "WaterDetritiationSystem",
    "WellMixedBlanket",
    "__version__",
]

# If you add blocks that depend on a native package (e.g. pybamm, jsbsim,
# casadi, …) put them in their own submodule and re-export them defensively
# here so the toolbox still imports when the heavy dependency is missing
# (e.g. in Pyodide). Pair this with a PEP 508 environment marker in
# pyproject.toml — see the comment there for an example.
#
# try:
#     from .native_block import HeavyBlock
#     __all__ += ["HeavyBlock"]
# except ImportError:
#     pass
