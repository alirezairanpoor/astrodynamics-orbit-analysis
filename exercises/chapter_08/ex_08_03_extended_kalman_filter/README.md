# Exercise 8.3 — Orbit Determination by Extended Kalman Filter

## Objective

Process the measurements of Exercise 8.2 sequentially in an extended
Kalman filter, giving a state estimate at each measurement time.
After every time update and every measurement update, compare the
actual position and velocity error against the standard deviations
from the covariance matrix.

Reference: Montenbruck and Gill, Satellite Orbits,
Exercise 8.3, page 291.

## Method

The filter starts at the injection epoch with the nominal state of
Exercise 8.2 and an a priori standard deviation of 10 km and 10 m/s
per axis.

Time update (equation 8.109): the latest estimate is propagated to
the next measurement time together with the transition matrix of
that leg, and the covariance is mapped with it:

    P- = Phi P+ Phi^T

Measurement update (equation 8.110), done as three consecutive scalar
updates for A, E and rho, as the hint suggests. For a scalar
observation the gain needs a division instead of a 3x3 inversion.
The measurement model is re-evaluated before each scalar update, so
each one linearizes at the latest estimate. This re-linearization is
what makes the filter "extended".

Force model, Earth rotation and measurement weights are those of
Exercise 8.2.

## Reusable Functions

New module:

    src/satellite_orbits/astrodynamics/orbit_determination/
        kalman_scalar_update.py

All other functions are those of Exercise 8.2, unchanged.

## Results

    t [min]  Update   d|r| [m]   s(|r|) [m]  d|v| [m/s]  s(|v|) [m/s]
        20   t         9321.4      29905.8     10.2672       24.0682
        20   A         1112.5      22177.0      8.3433       19.8879
        20   E          478.5      18155.2      8.6400       18.8681
        20   rho         50.1       1623.6      8.5100       12.2137
        40   t        10309.2      14727.9      8.9616       12.1528
        40   rho        241.4       2713.8      0.3552        2.5002
        60   rho         52.0       2767.3      0.0414        1.1352
       120   rho         43.6       3153.0      0.0105        0.4571

s(|r|) and s(|v|) are the square roots of the traces of the position
and velocity blocks of P.

The standard deviations agree with the textbook table in every row
to within 0.2 m and 0.0001 m/s. The actual errors agree closely in the first
updates and then differ by a few tens of metres, as expected from
the rounding of the tabulated measurements discussed in Exercise 8.2.

## Interpretation

- The 10 km and 10 m/s epoch uncertainty grows to 30 km and 24 m/s
  by the first measurement time.
- Two angles and a range give a three-dimensional position fix, so
  the first set of observations reduces the position sigma to
  1.6 km. The velocity is not observed by a single position fix and
  improves only after the second set.
- Without measurement or model errors the filter reaches an actual
  accuracy of tens of metres and about 1 cm/s, far inside its
  statistical uncertainty of about 3 km and 0.5 m/s.
- After 01:00 the position sigma after each update grows slightly,
  from 2.8 to 3.2 km. The satellite climbs from 6600 to 25700 km
  range, and a 0.01 deg angle error corresponds to 1.2 km at the
  first epoch but 4.5 km at the last, so each new set of angles
  fixes the position less tightly.

## Comparison with the Textbook

- Standard deviations: largest difference from the textbook table
  over all 24 updates is 0.2 m and 0.0001 m/s.
- Final actual errors of 43.6 m and 0.0105 m/s, against 52.3 m and
  0.0089 m/s in the textbook; both are below 2 percent of the
  corresponding sigma.