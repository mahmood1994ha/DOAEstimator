import numpy as np

from doa_estimator import run_dynamic_demo, run_static_demo


def test_run_static_demo_returns_all_estimators() -> None:
    results = run_static_demo(source_angles_degrees=(-20.0, 25.0), rng=11)
    assert set(results) == {"bartlett", "capon", "music"}
    for result in results.values():
        assert result.scan_angles_degrees.ndim == 1
        assert result.spectrum.shape == result.scan_angles_degrees.shape
    np.testing.assert_allclose(results["music"].estimated_angles_degrees, [-20.0, 25.0], atol=0.5)


def test_run_dynamic_demo_tracks_each_step() -> None:
    results = run_dynamic_demo(
        trajectory_angles_degrees=((-25.0, 10.0), (-20.0, 15.0), (-15.0, 20.0)),
        rng_seed=21,
    )
    assert len(results) == 3
    np.testing.assert_allclose(results[0]["music"].estimated_angles_degrees, [-25.0, 10.0], atol=0.5)
    np.testing.assert_allclose(results[1]["music"].estimated_angles_degrees, [-20.0, 15.0], atol=0.5)
    np.testing.assert_allclose(results[2]["music"].estimated_angles_degrees, [-15.0, 20.0], atol=0.5)
