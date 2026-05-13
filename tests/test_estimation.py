import numpy as np
import pytest

from doa_estimator import (
    ArrayGeometry,
    bartlett_spectrum,
    capon_spectrum,
    estimate_doa_peaks,
    music_spectrum,
    sample_covariance,
    simulate_narrowband_snapshots,
)


def _scenario():
    geometry = ArrayGeometry(sensor_count=8, sensor_spacing=0.5)
    angles = np.array([-20.0, 25.0])
    scan_angles = np.arange(-90.0, 90.5, 0.5)
    snapshots = simulate_narrowband_snapshots(
        source_angles_degrees=angles,
        source_frequencies_hz=[120.0, 155.0],
        phases_degrees=[0.0, 45.0],
        duration_seconds=1.0,
        sample_rate_hz=1024.0,
        geometry=geometry,
        wavelength=1.0,
        snr_db=30.0,
        rng=123,
    )
    covariance = sample_covariance(snapshots)
    return geometry, angles, scan_angles, covariance


def test_sample_covariance_matches_manual_formula() -> None:
    snapshots = np.array([[1.0 + 1.0j, 2.0 - 1.0j], [0.0 + 0.0j, 3.0 + 0.0j]])
    expected = snapshots @ snapshots.conj().T / 2
    np.testing.assert_allclose(sample_covariance(snapshots), expected)


def test_sample_covariance_validates_input_shape() -> None:
    with pytest.raises(ValueError):
        sample_covariance(np.array([1.0, 2.0, 3.0]))
    with pytest.raises(ValueError):
        sample_covariance(np.array([[1.0 + 0.0j]]))


def test_bartlett_spectrum_resolves_known_sources() -> None:
    geometry, angles, scan_angles, covariance = _scenario()
    spectrum = bartlett_spectrum(covariance, scan_angles, geometry, wavelength=1.0)
    estimated = estimate_doa_peaks(scan_angles, spectrum, source_count=2)
    np.testing.assert_allclose(estimated, angles, atol=1.0)


def test_capon_spectrum_resolves_known_sources() -> None:
    geometry, angles, scan_angles, covariance = _scenario()
    spectrum = capon_spectrum(covariance, scan_angles, geometry, wavelength=1.0)
    estimated = estimate_doa_peaks(scan_angles, spectrum, source_count=2)
    np.testing.assert_allclose(estimated, angles, atol=1.0)


def test_music_spectrum_resolves_known_sources() -> None:
    geometry, angles, scan_angles, covariance = _scenario()
    spectrum = music_spectrum(covariance, source_count=2, scan_angles_degrees=scan_angles, geometry=geometry, wavelength=1.0)
    estimated = estimate_doa_peaks(scan_angles, spectrum, source_count=2)
    np.testing.assert_allclose(estimated, angles, atol=0.5)


def test_music_validates_source_count() -> None:
    geometry, _, scan_angles, covariance = _scenario()
    with pytest.raises(ValueError):
        music_spectrum(covariance, source_count=0, scan_angles_degrees=scan_angles, geometry=geometry, wavelength=1.0)


def test_estimate_doa_peaks_prefers_local_maxima() -> None:
    scan_angles = np.array([-20.0, -10.0, 0.0, 10.0, 20.0])
    spectrum = np.array([1.0, 4.0, 2.0, 5.0, 1.0])
    estimated = estimate_doa_peaks(scan_angles, spectrum, source_count=2)
    np.testing.assert_allclose(estimated, [-10.0, 10.0])
