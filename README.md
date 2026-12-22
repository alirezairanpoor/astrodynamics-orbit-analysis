# Astrodynamics: Orbit Propagation, Determination & Trajectory Analysis

This repository documents a study and implementation project in astrodynamics based on two primary references:

- Oliver Montenbruck & Eberhard Gill — *Satellite Orbits: Models, Methods and Applications*
- Howard D. Curtis — *Orbital Mechanics for Engineering Students*

The project combines theoretical study with Python-based computational exercises and reusable implementations in orbital mechanics, flight dynamics, orbit propagation, and orbit determination.

The computational work is based on Montenbruck & Gill. Methods from Curtis may be added later for broader trajectory and interplanetary analysis.

## Project Objective

The project progresses from fundamental orbital mechanics and physical modeling toward increasingly realistic numerical propagation, measurement modeling, orbit determination, and trajectory analysis.

Reusable methods developed through the exercises are collected in a common Python package, allowing later problems to extend and reuse previously implemented functionality.

The long-term objective is to develop the accumulated work into a compact astrodynamics analysis toolkit covering both Earth-orbit flight dynamics and interplanetary trajectory problems.

## Current Scope

The repository currently includes implementations related to:

- Keplerian orbital mechanics
- Orbital state and element transformations
- Orbital maneuvers and basic orbit design
- Coordinate and reference-frame transformations
- Time-system calculations
- Preliminary orbit determination
- Earth gravity and perturbation models
- Sun and Moon ephemerides
- Atmospheric drag and solar radiation pressure
- Numerical orbit propagation
- Satellite tracking and measurement modeling
- Light-time solutions and media corrections
- State transition matrices and variational equations
- Batch least-squares and Kalman filter orbit determination

## Repository Structure

```text
astrodynamics-orbit-analysis/
│
├── exercises/
│   ├── chapter_02/
│   ├── chapter_03/
│   ├── chapter_04/
│   ├── chapter_05/
│   ├── chapter_06/
│   ├── chapter_07/
│   └── chapter_08/
│
├── src/
│   └── satellite_orbits/
│       ├── astrodynamics/
│       │   ├── keplerian/
│       │   ├── orbit_design/
│       │   ├── orbit_determination/
│       │   ├── perturbations/
│       │   └── propagation/
│       ├── coordinates/
│       ├── ephemerides/
│       ├── observations/
│       ├── time_systems/
│       └── constants.py
│
├── README.md
├── LICENSE
├── .gitignore
└── pyproject.toml
```

### `exercises/`

Chapter-based computational exercises and numerical studies.

Each exercise contains a `solution.py` and a `README.md`. The scripts reuse functionality from the common source package and print their results next to the values published in the textbook. Any discrepancy is investigated and documented in the exercise README rather than tuned away.

| Chapter | Exercises |
|---|---|
| 2 Introductory Astrodynamics | 2.1 Hohmann orbit raising · 2.2 Kepler's equation · 2.3 Osculating elements · 2.4 Topocentric satellite motion · 2.5 Sun-synchronous repeat orbit · 2.6 Initial orbit determination |
| 3 Force Model | 3.1 Gravity field · 3.2 Moon ephemerides · 3.3 Accelerations · 3.4 Orbit perturbations |
| 4 Numerical Integration | 4.1 Fourth-order Runge–Kutta · 4.2 Fourth-order Gauss–Jackson · 4.3 Stepsize control for eccentric orbits |
| 5 Time and Reference Systems | 5.1 ICRS to ITRS · 5.2 Velocity in the Earth-fixed frame · 5.3 Geodetic coordinates |
| 6 Satellite Tracking and Observation Models | 6.1 Light-time iteration · 6.2 Range rate modeling · 6.3 GPS user clock error · 6.4 Tropospheric refraction |
| 7 Linearization | 7.1 State transition matrix |
| 8 Orbit Determination and Parameter Estimation | 8.1 Givens rotations · 8.2 Least-squares orbit determination · 8.3 Extended Kalman filter |

Chapters 1 and 9 of the textbook contain no exercises.

Run an exercise from the repository root, for example:

```bash
python exercises/chapter_08/ex_08_02_least_squares_orbit_determination/solution.py
```

### `src/satellite_orbits/`

Reusable functions and models developed throughout the project.

- **`astrodynamics/keplerian/`** — Kepler's equation, conversions between state vectors and orbital elements, mean anomaly propagation.
- **`astrodynamics/orbit_design/`** — sun-synchronous conditions, draconic period relations, orbital maneuvers.
- **`astrodynamics/orbit_determination/`** — preliminary orbit determination from two position vectors, least-squares estimation with Givens rotations, Kalman filter measurement update.
- **`astrodynamics/perturbations/`** — Earth gravity field and its gradient, point-mass gravity gradient, third-body attraction, atmospheric drag, solar radiation pressure, secular J2 rates.
- **`astrodynamics/propagation/`** — analytical Keplerian propagation, numerical integrators, the equation of motion they advance, and the variational equations of the state transition matrix.
- **`coordinates/`** — inertial, Earth-fixed, geodetic and topocentric frames.
- **`ephemerides/`** — Sun and Moon positions, Chebyshev evaluation, interpolation of tabulated ephemerides.
- **`observations/`** — ground-station states, light-time solutions, range and range rate models, ionospheric and tropospheric corrections, azimuth-elevation-range model with partial derivatives.
- **`time_systems/`** — Modified Julian Date, Greenwich hour angle and IAU 1982 mean sidereal time.

## Installation

Python 3.11 or newer is recommended.

From the repository root:

```bash
pip install -e .
```

This installs the local `satellite_orbits` package in editable mode, together with its dependencies (NumPy, PyERFA and Matplotlib), so that the exercise scripts can use the reusable modules under `src/`.

## Conventions

- Lengths are in kilometres and times in seconds throughout the package, with conversions confined to the exercise scripts where a textbook table uses other units.
- Angles are in radians in all function signatures. Degrees appear only in printed output.
- Functions take explicit physical parameters rather than reading global constants, so that a model can be exercised with alternative values.
- Comments and documentation are in English.

## Status

All exercises of Montenbruck & Gill are implemented: Chapters 2 to 8, 24 exercises in total.

The package in `src/satellite_orbits/` covers the full chain from force model and numerical propagation through measurement models and linearization to batch and sequential orbit determination. Further work, such as the applications of Chapter 9 or methods from Curtis, can build on it directly.

## License

The source code in this repository is released under the MIT License.

The referenced textbooks and their contents remain the intellectual property of their respective authors and publishers.