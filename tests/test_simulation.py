import numpy as np
import pytest

from doa_estimator import ArrayGeometry, create_signal, simulate_narrowband_snapshots


def test_create_signal_returns_time_axis_and_waveform() -> None:
    time_axis, signal = create_signal(
        frequency_hz=5.0,
        phase_degrees=0.0,
        duration_seconds=1.0,
        sample_rate_hz=100.0,
    )
    assert time_axis.shape == signal.shape == (100,)
    np.testing.assert_allclose(time_axis[:3], [0.0, 0.01, 0.02])
    np.testing.assert_allclose(signal[0], 0.0)


def test_create_signal_rejects_invalid_sampling() -> None:
    with pytest.raises(ValueError):
        create_signal(10.0, 0.0, 1.0, 20.0)


def test_simulate_narrowband_snapshots_is_deterministic_with_seed() -> None:
    geometry = ArrayGeometry(sensor_count=4, sensor_spacing=0.5)
    first = simulate_narrowband_snapshots(
        source_angles_degrees=[-10.0, 20.0],
        source_frequencies_hz=[100.0, 140.0],
        phases_degrees=[0.0, 45.0],
        duration_seconds=1.0,
        sample_rate_hz=512.0,
        geometry=geometry,
        wavelength=1.0,
        snr_db=15.0,
        rng=7,
    )
    second = simulate_narrowband_snapshots(
        source_angles_degrees=[-10.0, 20.0],
        source_frequencies_hz=[100.0, 140.0],
        phases_degrees=[0.0, 45.0],
        duration_seconds=1.0,
        sample_rate_hz=512.0,
        geometry=geometry,
        wavelength=1.0,
        snr_db=15.0,
        rng=7,
    )
    assert first.shape == (4, 512)
    np.testing.assert_allclose(first, second)
