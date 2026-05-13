"""Signal generation and snapshot simulation utilities."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.random import Generator
from numpy.typing import ArrayLike, NDArray

from .array import ArrayGeometry, steering_matrix


def create_signal(
    frequency_hz: float,
    phase_degrees: float,
    duration_seconds: float,
    sample_rate_hz: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Create a real sinusoid and its time axis."""

    if frequency_hz <= 0:
        raise ValueError("frequency_hz must be positive")
    if duration_seconds <= 0:
        raise ValueError("duration_seconds must be positive")
    if sample_rate_hz <= 2 * frequency_hz:
        raise ValueError("sample_rate_hz must be greater than twice frequency_hz")

    sample_count = int(round(duration_seconds * sample_rate_hz))
    if sample_count < 2:
        raise ValueError("duration_seconds and sample_rate_hz must produce at least two samples")

    time_axis = np.arange(sample_count, dtype=np.float64) / sample_rate_hz
    phase_radians = np.deg2rad(float(phase_degrees))
    signal = np.sin(2 * np.pi * frequency_hz * time_axis + phase_radians)
    return time_axis, signal


def simulate_narrowband_snapshots(
    source_angles_degrees: ArrayLike,
    source_frequencies_hz: ArrayLike,
    phases_degrees: ArrayLike,
    duration_seconds: float,
    sample_rate_hz: float,
    geometry: ArrayGeometry,
    wavelength: float,
    snr_db: float,
    rng: int | Generator | None = None,
) -> NDArray[np.complex128]:
    """Simulate complex narrowband snapshots at a uniform linear array."""

    source_angles = np.atleast_1d(np.asarray(source_angles_degrees, dtype=np.float64))
    source_frequencies = np.atleast_1d(np.asarray(source_frequencies_hz, dtype=np.float64))
    phases = np.atleast_1d(np.asarray(phases_degrees, dtype=np.float64))
    if source_angles.size == 0:
        raise ValueError("at least one source angle is required")
    if not (source_angles.size == source_frequencies.size == phases.size):
        raise ValueError("angles, frequencies, and phases must have matching lengths")
    if wavelength <= 0:
        raise ValueError("wavelength must be positive")
    if duration_seconds <= 0:
        raise ValueError("duration_seconds must be positive")
    if sample_rate_hz <= 2 * np.max(source_frequencies):
        raise ValueError("sample_rate_hz must exceed twice the highest source frequency")

    generator = _coerce_generator(rng)
    sample_count = int(round(duration_seconds * sample_rate_hz))
    if sample_count < 2:
        raise ValueError("duration_seconds and sample_rate_hz must produce at least two samples")

    time_axis = np.arange(sample_count, dtype=np.float64) / sample_rate_hz
    phases_radians = np.deg2rad(phases)[:, np.newaxis]
    sources = np.exp(
        1j * (2 * np.pi * source_frequencies[:, np.newaxis] * time_axis[np.newaxis, :] + phases_radians)
    )
    mixing = steering_matrix(source_angles, geometry, wavelength)
    clean_snapshots = mixing @ sources

    signal_power = float(np.mean(np.abs(clean_snapshots) ** 2))
    noise_power = signal_power / (10 ** (snr_db / 10))
    noise_sigma = np.sqrt(noise_power / 2.0)
    noise = noise_sigma * (
        generator.standard_normal(clean_snapshots.shape) + 1j * generator.standard_normal(clean_snapshots.shape)
    )
    return clean_snapshots + noise


def _coerce_generator(rng: int | Generator | None) -> Generator:
    return np.random.default_rng(rng)


__all__ = ["create_signal", "simulate_narrowband_snapshots"]
