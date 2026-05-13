"""High-level workflows that replace the legacy MATLAB scripts."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from numpy.random import Generator
from numpy.typing import NDArray

from .array import ArrayGeometry
from .estimation import (
    bartlett_spectrum,
    capon_spectrum,
    estimate_doa_peaks,
    music_spectrum,
    sample_covariance,
)
from .simulation import simulate_narrowband_snapshots


@dataclass(frozen=True, slots=True)
class EstimationResult:
    """Spectrum and peak estimates for one algorithm."""

    method: str
    scan_angles_degrees: NDArray[np.float64]
    spectrum: NDArray[np.float64]
    estimated_angles_degrees: NDArray[np.float64]


def run_static_demo(
    source_angles_degrees: Sequence[float] = (-20.0, 25.0),
    source_frequencies_hz: Sequence[float] | None = None,
    phases_degrees: Sequence[float] | None = None,
    *,
    sensor_count: int = 8,
    wavelength: float = 1.0,
    duration_seconds: float = 1.0,
    sample_rate_hz: float = 1024.0,
    snr_db: float = 25.0,
    scan_start: float = -90.0,
    scan_stop: float = 90.0,
    scan_step: float = 0.5,
    rng: int | Generator | None = 0,
) -> dict[str, EstimationResult]:
    """Run a deterministic static DOA simulation with three estimators."""

    angles = np.asarray(source_angles_degrees, dtype=np.float64)
    if angles.ndim != 1 or angles.size == 0:
        raise ValueError("source_angles_degrees must be a non-empty 1D sequence")

    frequencies = np.asarray(
        source_frequencies_hz if source_frequencies_hz is not None else _default_frequencies(angles.size),
        dtype=np.float64,
    )
    phases = np.asarray(
        phases_degrees if phases_degrees is not None else np.zeros(angles.size, dtype=np.float64),
        dtype=np.float64,
    )
    if frequencies.size != angles.size or phases.size != angles.size:
        raise ValueError("source_frequencies_hz and phases_degrees must match source_angles_degrees in length")
    if scan_step <= 0:
        raise ValueError("scan_step must be positive")

    geometry = ArrayGeometry(sensor_count=sensor_count, sensor_spacing=wavelength / 2.0)
    scan_angles = np.arange(scan_start, scan_stop + scan_step / 2.0, scan_step, dtype=np.float64)
    snapshots = simulate_narrowband_snapshots(
        source_angles_degrees=angles,
        source_frequencies_hz=frequencies,
        phases_degrees=phases,
        duration_seconds=duration_seconds,
        sample_rate_hz=sample_rate_hz,
        geometry=geometry,
        wavelength=wavelength,
        snr_db=snr_db,
        rng=rng,
    )
    covariance = sample_covariance(snapshots)

    bartlett = bartlett_spectrum(covariance, scan_angles, geometry, wavelength)
    capon = capon_spectrum(covariance, scan_angles, geometry, wavelength)
    music = music_spectrum(covariance, angles.size, scan_angles, geometry, wavelength)

    return {
        "bartlett": EstimationResult(
            method="bartlett",
            scan_angles_degrees=scan_angles,
            spectrum=bartlett,
            estimated_angles_degrees=estimate_doa_peaks(scan_angles, bartlett, angles.size),
        ),
        "capon": EstimationResult(
            method="capon",
            scan_angles_degrees=scan_angles,
            spectrum=capon,
            estimated_angles_degrees=estimate_doa_peaks(scan_angles, capon, angles.size),
        ),
        "music": EstimationResult(
            method="music",
            scan_angles_degrees=scan_angles,
            spectrum=music,
            estimated_angles_degrees=estimate_doa_peaks(scan_angles, music, angles.size),
        ),
    }


def run_dynamic_demo(
    trajectory_angles_degrees: Sequence[Sequence[float]] = (
        (-25.0, 10.0),
        (-20.0, 15.0),
        (-15.0, 20.0),
    ),
    source_frequencies_hz: Sequence[float] | None = None,
    phases_degrees: Sequence[float] | None = None,
    *,
    sensor_count: int = 8,
    wavelength: float = 1.0,
    duration_seconds: float = 1.0,
    sample_rate_hz: float = 1024.0,
    snr_db: float = 25.0,
    scan_start: float = -90.0,
    scan_stop: float = 90.0,
    scan_step: float = 0.5,
    rng_seed: int = 0,
) -> list[dict[str, EstimationResult]]:
    """Run a small deterministic dynamic DOA scenario."""

    trajectory = [np.asarray(step, dtype=np.float64) for step in trajectory_angles_degrees]
    if not trajectory:
        raise ValueError("trajectory_angles_degrees must not be empty")

    source_count = trajectory[0].size
    if source_count == 0:
        raise ValueError("trajectory steps must not be empty")
    if any(step.ndim != 1 or step.size != source_count for step in trajectory):
        raise ValueError("each trajectory step must be a 1D sequence with consistent source counts")

    frequencies = source_frequencies_hz if source_frequencies_hz is not None else _default_frequencies(source_count)
    phases = phases_degrees if phases_degrees is not None else np.zeros(source_count, dtype=np.float64)

    results: list[dict[str, EstimationResult]] = []
    for offset, step in enumerate(trajectory):
        results.append(
            run_static_demo(
                source_angles_degrees=step,
                source_frequencies_hz=frequencies,
                phases_degrees=phases,
                sensor_count=sensor_count,
                wavelength=wavelength,
                duration_seconds=duration_seconds,
                sample_rate_hz=sample_rate_hz,
                snr_db=snr_db,
                scan_start=scan_start,
                scan_stop=scan_stop,
                scan_step=scan_step,
                rng=rng_seed + offset,
            )
        )
    return results


def _default_frequencies(source_count: int) -> NDArray[np.float64]:
    return 120.0 + 35.0 * np.arange(source_count, dtype=np.float64)
