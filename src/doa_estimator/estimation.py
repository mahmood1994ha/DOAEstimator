"""DOA spectrum estimation algorithms."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .array import ArrayGeometry, steering_matrix


def sample_covariance(snapshots: ArrayLike) -> NDArray[np.complex128]:
    """Estimate a spatial covariance matrix from array snapshots."""

    snapshot_matrix = np.asarray(snapshots, dtype=np.complex128)
    if snapshot_matrix.ndim != 2:
        raise ValueError("snapshots must be a 2D array with shape (sensors, samples)")
    if snapshot_matrix.shape[1] < 2:
        raise ValueError("at least two samples are required to estimate covariance")

    return snapshot_matrix @ snapshot_matrix.conj().T / snapshot_matrix.shape[1]


def bartlett_spectrum(
    covariance_matrix: ArrayLike,
    scan_angles_degrees: ArrayLike,
    geometry: ArrayGeometry,
    wavelength: float,
) -> NDArray[np.float64]:
    """Compute the conventional Bartlett beamformer spectrum."""

    covariance = _validate_covariance(covariance_matrix, geometry)
    steering = steering_matrix(scan_angles_degrees, geometry, wavelength)
    numerator = np.einsum("ik,ij,jk->k", steering.conj(), covariance, steering, optimize=True)
    denominator = np.sum(steering.conj() * steering, axis=0).real
    spectrum = numerator / denominator
    return np.real_if_close(spectrum, tol=1000).astype(np.float64)


def capon_spectrum(
    covariance_matrix: ArrayLike,
    scan_angles_degrees: ArrayLike,
    geometry: ArrayGeometry,
    wavelength: float,
) -> NDArray[np.float64]:
    """Compute the Capon/MVDR spatial spectrum."""

    covariance = _stabilize_covariance(_validate_covariance(covariance_matrix, geometry))
    steering = steering_matrix(scan_angles_degrees, geometry, wavelength)
    solved = np.linalg.solve(covariance, steering)
    denominator = np.sum(steering.conj() * solved, axis=0)
    spectrum = 1.0 / np.maximum(np.real_if_close(denominator).real, np.finfo(np.float64).eps)
    return spectrum.astype(np.float64)


def music_spectrum(
    covariance_matrix: ArrayLike,
    source_count: int,
    scan_angles_degrees: ArrayLike,
    geometry: ArrayGeometry,
    wavelength: float,
) -> NDArray[np.float64]:
    """Compute the MUSIC pseudo-spectrum."""

    covariance = _stabilize_covariance(_validate_covariance(covariance_matrix, geometry))
    if source_count < 1 or source_count >= geometry.sensor_count:
        raise ValueError("source_count must be in the range [1, sensor_count - 1]")

    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    del eigenvalues
    noise_subspace = eigenvectors[:, : geometry.sensor_count - source_count]
    steering = steering_matrix(scan_angles_degrees, geometry, wavelength)
    projection = noise_subspace.conj().T @ steering
    denominator = np.sum(np.abs(projection) ** 2, axis=0)
    spectrum = 1.0 / np.maximum(denominator, np.finfo(np.float64).eps)
    return spectrum.astype(np.float64)


def estimate_doa_peaks(
    scan_angles_degrees: ArrayLike,
    spectrum: ArrayLike,
    source_count: int,
) -> NDArray[np.float64]:
    """Pick the strongest local maxima from a spatial spectrum."""

    angles = np.asarray(scan_angles_degrees, dtype=np.float64)
    values = np.asarray(spectrum, dtype=np.float64)
    if angles.ndim != 1 or values.ndim != 1 or angles.size != values.size:
        raise ValueError("scan angles and spectrum must be 1D arrays with matching lengths")
    if source_count < 1:
        raise ValueError("source_count must be positive")

    candidate_indices = [
        index
        for index in range(values.size)
        if values[index] >= (values[index - 1] if index > 0 else -np.inf)
        and values[index] >= (values[index + 1] if index < values.size - 1 else -np.inf)
    ]
    if not candidate_indices:
        candidate_indices = [int(np.argmax(values))]

    ordered_candidates = sorted(candidate_indices, key=values.__getitem__, reverse=True)
    if len(ordered_candidates) < source_count:
        global_ranking = np.argsort(values)[::-1]
        for index in global_ranking:
            if int(index) not in ordered_candidates:
                ordered_candidates.append(int(index))
            if len(ordered_candidates) >= source_count:
                break

    selected = np.array(ordered_candidates[:source_count], dtype=np.int64)
    return np.sort(angles[selected])


def _validate_covariance(
    covariance_matrix: ArrayLike,
    geometry: ArrayGeometry,
) -> NDArray[np.complex128]:
    covariance = np.asarray(covariance_matrix, dtype=np.complex128)
    expected_shape = (geometry.sensor_count, geometry.sensor_count)
    if covariance.shape != expected_shape:
        raise ValueError(f"covariance_matrix must have shape {expected_shape}")
    return covariance


def _stabilize_covariance(covariance: NDArray[np.complex128]) -> NDArray[np.complex128]:
    loading = np.trace(covariance).real / covariance.shape[0]
    if loading <= 0:
        loading = 1.0
    return covariance + (loading * 1e-9) * np.eye(covariance.shape[0], dtype=np.complex128)
