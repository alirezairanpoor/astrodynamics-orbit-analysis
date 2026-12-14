# Exercise 8.1 — Givens Rotations

## Objective

Fit a second-order polynomial to seven measurements taken at
non-equidistant times, using a least-squares estimation in which
each data equation is processed by Givens rotations.

Reference: Montenbruck and Gill, Satellite Orbits,
Exercise 8.1, page 289.

## Background

Inserting the measurements into

    z(t) = c0 + c1 t + c2 t^2        (equation 8.121)

gives an overdetermined linear system A x = b with seven equations
and three unknowns.

Forming the normal equations A^T A x = A^T b squares the condition
number of the problem. The orthogonal transformation methods of
Section 8.2 avoid this: they reduce A to an upper triangular matrix
R while transforming b into d, and the solution follows from R x = d
by back substitution.

With Givens rotations the reduction is done one data equation at a
time. Each new row is rotated against the rows of R so that its
elements become zero one after the other. A rotation does not change
the sum of squared residuals, so the least-squares solution is
preserved. The pair (R, d) is the square-root information form of
the problem: R^T R is the information matrix, and the covariance of
the estimate is R^-1 R^-T.

## Reusable Functions

New module:

    src/satellite_orbits/astrodynamics/orbit_determination/
        givens_least_squares.py

- givens_accumulate(R, d, a, b, sigma): adds one weighted data
  equation a x = b.
- solve_upper_triangular(R, d): back substitution.
- square_root_information_covariance(R): covariance R^-1 R^-T.

The same functions carry the batch least-squares orbit
determination of Exercise 8.2, with the measurement partials as data
equations.

## Results

    R6 = [[+2.6458 +2.1355 +2.4697]
          [+0.     +1.405  +2.3719]
          [+0.     +0.     +0.6179]]
    d6 = [+8.4059 +4.9335 +3.4646]

    c = (+2.749198, -5.954657, +5.607247)

Every intermediate R and d printed in the textbook (R0 to R3) is
reproduced to four decimals.

## Comparison with the Textbook

- R6 and d6 differ from the printed values by at most 5e-5, below
  the rounding of the four printed decimals.
- The coefficients agree with the textbook to all six printed
  decimals and with numpy.linalg.lstsq to machine precision.
