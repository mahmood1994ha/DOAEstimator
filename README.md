# DOA Estimator

`DOAEstimator` is now a maintained Python package for narrowband direction-of-arrival estimation with a uniform linear array. It replaces the original 2020 MATLAB prototype with a typed, testable, documented codebase built around NumPy.

## Why Python

Python is the best fit for this project because it is easier to maintain than MATLAB in typical engineering teams, works well in CI, has strong scientific tooling, and supports modern packaging, testing, and documentation practices.

## Scope

The maintained rewrite focuses on the stable 2D functionality from the original repository:

- steering-vector generation for uniform linear arrays
- snapshot simulation for narrowband sources
- spatial covariance estimation
- Bartlett beamforming
- Capon / MVDR beamforming
- MUSIC pseudo-spectrum estimation
- deterministic static and dynamic demos

The old 3D MATLAB experiments were intentionally dropped from the maintained surface because they were incomplete and tightly coupled to local helper code.

## Installation

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[dev]'
```

## Quick start

```python
import numpy as np

from doa_estimator import (
    ArrayGeometry,
    estimate_doa_peaks,
    music_spectrum,
    sample_covariance,
    simulate_narrowband_snapshots,
)

geometry = ArrayGeometry(sensor_count=8, sensor_spacing=0.5)
scan_angles = np.arange(-90.0, 90.5, 0.5)
snapshots = simulate_narrowband_snapshots(
    source_angles_degrees=[-20.0, 25.0],
    source_frequencies_hz=[120.0, 155.0],
    phases_degrees=[0.0, 45.0],
    duration_seconds=1.0,
    sample_rate_hz=1024.0,
    geometry=geometry,
    wavelength=1.0,
    snr_db=25.0,
    rng=0,
)
covariance = sample_covariance(snapshots)
music = music_spectrum(
    covariance,
    source_count=2,
    scan_angles_degrees=scan_angles,
    geometry=geometry,
    wavelength=1.0,
)
angles = estimate_doa_peaks(scan_angles, music, source_count=2)
print(angles)
```

## Command-line demos

```bash
doa-estimator static-demo
doa-estimator dynamic-demo
python -m doa_estimator static-demo --angles -15 20
```

Both commands emit JSON so they can be used in scripts or CI smoke checks.

## Development

Run the test suite:

```bash
. .venv/bin/activate
pytest
```

## Project layout

| Path | Purpose |
| --- | --- |
| `src/doa_estimator/array.py` | Array geometry and steering-vector helpers |
| `src/doa_estimator/simulation.py` | Signal generation and narrowband snapshot simulation |
| `src/doa_estimator/estimation.py` | Covariance, Bartlett, Capon, and MUSIC estimators |
| `src/doa_estimator/workflows.py` | High-level maintained replacements for the old MATLAB demos |
| `src/doa_estimator/cli.py` | JSON-emitting command-line interface |
| `tests/` | Unit and integration coverage for the public package surface |
| `docs/architecture.md` | Design notes and maintenance guidance |

## Maintenance notes

- The public API is intentionally small and fully covered by tests.
- Estimators use Hermitian eigendecomposition and light covariance regularization for numerical stability.
- Simulation helpers are deterministic when you pass a random seed.
