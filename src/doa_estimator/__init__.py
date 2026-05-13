"""Modern DOA estimation utilities."""

from .array import ArrayGeometry, speed_of_light, steering_matrix, steering_vector
from .estimation import (
    bartlett_spectrum,
    capon_spectrum,
    estimate_doa_peaks,
    music_spectrum,
    sample_covariance,
)
from .simulation import create_signal, simulate_narrowband_snapshots
from .workflows import EstimationResult, run_dynamic_demo, run_static_demo

__all__ = [
    "ArrayGeometry",
    "EstimationResult",
    "bartlett_spectrum",
    "capon_spectrum",
    "create_signal",
    "estimate_doa_peaks",
    "music_spectrum",
    "run_dynamic_demo",
    "run_static_demo",
    "sample_covariance",
    "simulate_narrowband_snapshots",
    "speed_of_light",
    "steering_matrix",
    "steering_vector",
]
