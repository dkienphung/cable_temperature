"""Cable current-temperature model after Riba & Llauradó, Materials 2022, 15, 6814."""
from .bundle import WireBundle
from .cables import CABLE_70, CABLE_150, CableSpec, get_cable
from .model import CableThermalModel, ModelOptions, SimulationResult, StepProfile, TemperatureRangeWarning, tdma

__all__ = ["CABLE_70", "CABLE_150", "CableSpec", "get_cable", "CableThermalModel", "ModelOptions",
           "SimulationResult", "StepProfile", "TemperatureRangeWarning", "WireBundle", "tdma"]
__version__ = "1.0.0"
