# Exercise 8.2 — Least-Squares Orbit Determination

## Objective

Determine the achieved injection state of a satellite in
geostationary transfer orbit from six sets of azimuth, elevation and
range measurements taken at Bangalore, starting from the nominal
injection state of the launcher agency. Report the number of
iterations and the accuracy of the estimate.

Reference: Montenbruck and Gill, Satellite Orbits,
Exercise 8.2, page 290.

## Method

The unknown is the epoch state x0 = (r0, v0) at injection,
1995/03/30 00:00 UTC. The measurement model is non-linear in x0, so
it is linearized about the current estimate and the fit is iterated
(Section 8.1.1):

1. Propagate the current x0 to each measurement time together with
   the state transition matrix Phi(t, t0).
2. Model A, E and rho and form the residuals z - h(x0).
3. Form the partials with respect to the epoch state
   (equation 7.5):

       dz/dx0 = (dz/dr(t), 0) * Phi(t, t0)

   The second block is zero because angles and range do not depend
   on the velocity at the measurement time.

4. Weight each residual by 1 / sigma and accumulate it with Givens
   rotations; solve for the correction and update x0.
5. Repeat until the correction is negligible against the
   statistical uncertainty.

As the hint recommends, the model is Keplerian, and precession,
nutation, UT1-UTC, light time and refraction are ignored. The Earth
rotation angle is GMST from the IAU 1982 expression.

## Measurement Weights

The exercise gives sigma_A = 0.01 deg * cos(E). This is the accuracy
of the cross-elevation angle A cos(E), so the azimuth itself is
weighted with 0.01 deg / cos(E). This reading reproduces the
standard deviations printed in the textbook to four digits; the
literal product 0.01 deg * cos(E) would give 225, 649 and 605 m
instead of 277, 737 and 830 m.

## Reusable Functions

New modules:

    src/satellite_orbits/time_systems/mjd_to_gmst.py
    src/satellite_orbits/astrodynamics/perturbations/
        central_gravity_gradient.py
    src/satellite_orbits/astrodynamics/propagation/
        propagate_variational_equations.py
    src/satellite_orbits/observations/az_el_range_model.py

and givens_least_squares from Exercise 8.1.

- mjd_to_gmst: the existing mjd_to_greenwich_hour_angle is a linear
  approximation that differs by about 0.0001 deg in 1995, worth
  about 6 m of range here. With the IAU 1982 expression the true
  orbit of the hint reproduces the tabulated measurements to their
  printed resolution.
- central_gravity_gradient: point-mass acceleration and the
  analytical gradient of equation 7.56.
- propagate_variational_equations: RK4 propagation of the state and
  Phi between two epochs, built on the Chapter 7 functions.
- az_el_range_model: modelled A, E, rho and their partials with
  respect to the inertial position (Section 7.4). The station is
  given in Cartesian coordinates; its geodetic latitude and
  longitude define the local horizon.

## Results

    Iteration 1 residuals: 0.06-0.11 deg, 5-87 km in range
    Iteration 2 residuals: 0.001 deg, up to 66 m in range
    Iteration 3 residuals: zero to the printed digits

    Parameter        A priori          Final       sigma
    x [m]       -6335000.0000   -6345001.0287    276.9381
    y [m]       -3728000.0000   -3723009.7218    737.0092
    z [m]        -579000.0000    -579991.4472    829.8325
    vx [m/s]        2168.0000       2169.0039      0.6520
    vy [m/s]       -9263.0000      -9265.9963      0.5226
    vz [m/s]       -1079.5000      -1078.9900      0.3695

Two corrections bring the estimate to its final value; the third
iteration only confirms convergence, as in the textbook. The
accuracy is about 1 km in position and 1 m/s in velocity.

## Difference from the Textbook

The textbook's final state equals the true state of the hint to the
metre. This implementation ends 13 m and 11 mm/s away from it. The
tabulated measurements are rounded to 0.001 deg and 1 m; at a range
of 20000 km, 0.0005 deg alone is 170 m. The difference is below
0.05 sigma in every component, so it is consistent with the rounding
of the input data. The textbook's own first correction differs from
this one by up to 10 m per axis, which points to the same cause.

## Comparison with the Textbook

- Standard deviations: 276.94, 737.01, 829.83 m and 0.6520, 0.5226,
  0.3695 m/s, against 276.9, 737.0, 829.8 m and the same velocity
  values in the textbook.
- Estimate minus true state, in units of sigma: between -0.013 and
  +0.027 in every component.
- Two correcting iterations and a third that changes the state by
  less than 1 cm, as in the textbook.