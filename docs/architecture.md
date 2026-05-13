# Architecture

## Design goals

The rewrite keeps the repository focused on a small, reliable problem:

1. model a uniform linear array
2. simulate narrowband source snapshots
3. estimate a covariance matrix
4. evaluate DOA spectra with Bartlett, Capon, or MUSIC
5. extract the strongest angle peaks

## Module boundaries

### `doa_estimator.array`

Contains the `ArrayGeometry` value object and steering-vector helpers. This module owns array-specific validation so the estimator and simulation modules can assume a consistent geometry model.

### `doa_estimator.simulation`

Contains the deterministic signal and snapshot generators. The narrowband simulator produces complex sensor data, which matches the assumptions of the beamforming algorithms better than the original ad-hoc script code.

### `doa_estimator.estimation`

Contains the numerical core:

- `sample_covariance`
- `bartlett_spectrum`
- `capon_spectrum`
- `music_spectrum`
- `estimate_doa_peaks`

The estimator functions accept explicit inputs instead of relying on workspace state, which makes them easy to test and reuse.

### `doa_estimator.workflows`

Provides thin, maintained replacements for the original one-off MATLAB simulations. These workflows are deterministic and return structured results rather than plotting directly.

### `doa_estimator.cli`

Wraps the workflow layer and prints JSON so the package remains scriptable without adding plotting or notebook dependencies.

## Numerical choices

- Sensor spacing defaults to half a wavelength in the high-level workflows to avoid grating lobes in the common case.
- Capon and MUSIC apply a very small diagonal loading term before matrix inversion or eigendecomposition to improve numerical stability without changing the public API.
- Peak extraction prefers local maxima first, then falls back to the strongest remaining bins if the scan grid is too coarse.

## Deliberate non-goals

- No incomplete 3D support.
- No plotting dependency in the core package.
- No hidden global state or script-local helper functions.
