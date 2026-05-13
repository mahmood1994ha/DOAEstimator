import numpy as np
import pytest

from doa_estimator import ArrayGeometry, steering_matrix, steering_vector


def test_array_geometry_rejects_invalid_values() -> None:
    with pytest.raises(ValueError):
        ArrayGeometry(sensor_count=1, sensor_spacing=0.5)
    with pytest.raises(ValueError):
        ArrayGeometry(sensor_count=4, sensor_spacing=0.0)


def test_steering_vector_is_unity_at_broadside() -> None:
    geometry = ArrayGeometry(sensor_count=4, sensor_spacing=0.5)
    vector = steering_vector(0.0, geometry, wavelength=1.0)
    np.testing.assert_allclose(vector, np.ones(4, dtype=np.complex128))


def test_steering_matrix_matches_stacked_vectors() -> None:
    geometry = ArrayGeometry(sensor_count=4, sensor_spacing=0.5)
    angles = np.array([-30.0, 10.0, 45.0])
    matrix = steering_matrix(angles, geometry, wavelength=1.0)
    expected = np.column_stack([steering_vector(angle, geometry, wavelength=1.0) for angle in angles])
    np.testing.assert_allclose(matrix, expected)
