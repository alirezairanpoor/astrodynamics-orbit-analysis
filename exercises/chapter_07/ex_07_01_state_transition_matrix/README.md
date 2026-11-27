# Exercise 7.1 — State Transition Matrix

## Objective

Compute the state transition matrix of a near-circular LEO orbit
over one day for three force models — Keplerian motion, Earth
oblateness (J2) and a 10x10 gravity field — and assess how well the
two simplified matrices can replace the rigorous one in a
differential correction process.

Reference: Montenbruck and Gill, Satellite Orbits,
Exercise 7.1, pages 255-256.

## Physical Background

The state transition matrix

    Phi(t, t0) = dy(t) / dy(t0)

maps a small change of the epoch state into the resulting change of
the state at time t. Orbit determination needs it to translate
residuals at the measurement times into a correction of the epoch
state (equation 7.5).

Differentiating the equation of motion dy/dt = f(t, y) with respect
to y(t0) and exchanging the order of differentiation gives the
variational equations (7.41, 7.42):

    dPhi/dt = F * Phi,    Phi(t0, t0) = 1

    F = [[0, 1], [da/dr, da/dv]]

The upper blocks come from dr/dt = v and hold for any force model.
The gravity gradient da/dr carries the dynamics; da/dv vanishes for
gravitational forces. Because F must be evaluated on the actual
trajectory, the state and the 36 matrix elements are integrated
together as one 42-component system.

For Keplerian motion an analytical solution exists (Section 7.1).
Integrating the variational equations with a point-mass field gives
the same matrix, which is what is done here; the result reproduces
the analytical matrix printed in the textbook.

## Inputs

    a = R + 650 km, e = 0.001, i = 51 deg, RAAN = AOP = M = 0

Initial epoch J2000, propagation over 86400 s.
Gravity model: JGM-3 coefficients of Table 3.3.
Earth orientation: rotation about the z-axis only, as in
total_acceleration.

## Reusable Functions

New modules introduced by this exercise:

    src/satellite_orbits/astrodynamics/perturbations/
        gravity_gradient_cunningham.py
    src/satellite_orbits/astrodynamics/propagation/
        variational_equations_derivative.py
        symplectic_inverse.py

gravity_gradient_cunningham returns the acceleration and the 3x3
gradient in the Earth-fixed frame. The gradient is formed from a
central difference quotient of the Cunningham acceleration
(Section 7.6), not from the analytical recurrences of Section 7.3.1.
In the inertial frame it transforms as a matrix:

    G_eci = U^T G_ecef U

variational_equations_derivative is force-model agnostic: it takes
any callable returning the acceleration and its gradients, so the
same function will serve the orbit determination of Chapter 8.

symplectic_inverse implements equation 7.36. For any purely
gravitational force Phi is symplectic and its inverse follows from a
rearrangement of blocks. It does not hold with drag.

## Normalization

Following the hint, time is scaled by the mean motion,
tau = n * t. Velocities are then in km per unit of tau, which
rescales the matrix as

    Phi_scaled = D Phi D^-1,    D = diag(1, 1, 1, 1/n, 1/n, 1/n)

so that all four blocks have comparable magnitude. The scaled matrix
is still symplectic, since D^T J D = J / n.

## Accuracy Measure

An approximate matrix Phi~ is judged by

    M = 1 - Phi * Phi~^-1        (equation 7.109)

If Phi~ were exact, M would vanish. An element of 0.1 means a
differential correction removes 90 percent of the residual per
iteration; values near 1 mean the correction is useless and the
iteration diverges.

## Results

    Normalized state transition matrix, 10x10 model, t = 1 day:
    [[-279.76407   -0.61436   -0.77129   -1.97749 -176.76893 -218.58107]
     [   5.44482    0.46365    0.46751    0.67732    2.85186    4.76224]
     [ -20.31822    0.40525    0.58659    0.64261  -12.3259   -16.24932]
     [   9.2634     0.69774    0.76639    1.06876    5.85009    7.23465]
     [-176.39697    0.19895   -0.98557   -1.26867 -111.02562 -137.36309]
     [-216.94819   -0.92156   -0.14293   -1.46183 -136.56211 -168.92834]]

    Model        max |M| after 1 day   valid until (m < 0.1)
    J2                 0.18                 17.85 h
    Keplerian          1.01                  2.29 h

All three matrices agree with the textbook to five or six
significant digits. The Keplerian matrix shows the wrong sign in the
dominant elements of the third and fourth rows, as noted in the
textbook.

## Interpretation

The large elements, of order 280, sit in the first column and in the
velocity columns: an epoch error in the along-track direction or in
velocity grows secularly through the change of the orbital period.

A Keplerian matrix ignores the nodal regression and perigee rotation
caused by J2. After one day these have rotated the orbit far enough
that the predicted sensitivity points in the wrong direction, so a
differential correction with this matrix would diverge. Adding only
J2 already captures the dominant effect, and the remaining
higher-order terms affect the matrix at the 0.18 level after a day.

This is the practical reason why orbit determination programs
integrate the variational equations with at least C2,0, while the
trajectory itself uses the full force model.

## Verification

- First row of the 10x10 matrix against the textbook, relative
  tolerance 1e-5.
- Accuracy measures 0.18 (J2) and 1.01 (Keplerian) to 0.01.
- Validity times of 2.29 h and 17.85 h, matching the textbook
  statements of slightly more than two hours and almost 18 hours.
- Symplectic inverse against numerical inversion: 4e-7, limited by
  the difference-quotient gradient and the integration error.

## Scope and Limitations

- Rotation-only Earth orientation; precession, nutation and polar
  motion are ignored. At J2000 their effect on the result is at the
  sixth significant digit.
- Fixed-step RK4 with a 10 s step. The 10x10 case takes about one
  minute, dominated by the six extra gravity evaluations per call
  for the difference quotient.
- Sensitivity matrices for force model parameters (Section 7.2.2)
  are not computed.
