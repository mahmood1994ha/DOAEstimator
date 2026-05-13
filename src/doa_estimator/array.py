"""Array geometry and steering helpers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

speed_of_light = 299_792_458.0


@dataclass(frozen=True, slots=True)
class ArrayGeometry:
    """Uniform linear array geometry."""

    sensor_count: int
    sensor_spacing: float

    def __post_init__(self) -> None:
        if self.sensor_count < 2:
            raise ValueError("sensor_count must be at least 2")
        if self.sensor_spacing <= 0:
            raise ValueError("sensor_spacing must be positive")

    @property
    def sensor_positions(self) -> NDArray[np.float64]:
        """Physical sensor positions along the array axis."""

        return np.arange(self.sensor_count, dtype=np.float64) * self.sensor_spacing


def steering_vector(
    angle_degrees: float,
    geometry: ArrayGeometry,
    wavelength: float,
) -> NDArray[np.complex128]:
    """Return a steering vector for one scan angle."""

    if wavelength <= 0:
        raise ValueError("wavelength must be positive")

    angle_radians = np.deg2rad(float(angle_degrees))
    phase = -2j * np.pi * geometry.sensor_positions * np.sin(angle_radians) / wavelength
    return np.exp(phase)


def steering_matrix(
    angles_degrees: ArrayLike,
    geometry: ArrayGeometry,
    wavelength: float,
) -> NDArray[np.complex128]:
    """Return one steering vector per scan or source angle."""

    if wavelength <= 0:
        raise ValueError("wavelength must be positive")

    angles = np.atleast_1d(np.asarray(angles_degrees, dtype=np.float64))
    if angles.size == 0:
        raise ValueError("angles_degrees must not be empty")

    positions = geometry.sensor_positions[:, np.newaxis]
    angle_radians = np.deg2rad(angles)[np.newaxis, :]
    phase = -2j * np.pi * positions * np.sin(angle_radians) / wavelength
    return np.exp(phase)
