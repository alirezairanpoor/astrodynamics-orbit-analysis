import numpy as np

from satellite_orbits.astrodynamics.orbit_determination.givens_least_squares import (
    givens_accumulate,
    solve_upper_triangular,
)


def main() -> None:
    # Inputs: measurements at non-equidistant times.
    # Source: Montenbruck and Gill, Exercise 8.1, page 289.
    times = np.array([0.04, 0.32, 0.51, 0.73, 1.03, 1.42, 1.60])
    measurements = np.array([2.63, 1.18, 1.16, 1.54, 2.65, 5.41, 7.67])

    # Model z(t) = c0 + c1 t + c2 t^2 (equation 8.121).
    number_of_parameters = 3

    # Square-root information form, starting without a priori
    # information.
    R = np.zeros((number_of_parameters, number_of_parameters))
    d = np.zeros(number_of_parameters)

    np.set_printoptions(precision=4, suppress=True, sign="+")

    print("Exercise 8.1 - Givens Rotations")
    print("Quadratic fit z(t) = c0 + c1 t + c2 t^2")

    for index, (t, z) in enumerate(zip(times, measurements)):

        # One row of A x = b.
        row = np.array([1.0, t, t**2])

        R, d = givens_accumulate(R, d, row, z)

        print()
        print(f"After data equation {index}:")
        print("R =")
        print(R)
        print("d =", d)

    coefficients = solve_upper_triangular(R, d)

    np.set_printoptions(precision=6, sign="+")

    print()
    print("Solution c = R^-1 d:")
    print(coefficients)

    # Independent check: the same fit by numpy's least squares.
    design_matrix = np.column_stack((
        np.ones_like(times),
        times,
        times**2,
    ))

    reference, *_ = np.linalg.lstsq(
        design_matrix,
        measurements,
        rcond=None,
    )

    # Reference values printed in the textbook.
    book_R6 = np.array([
        [2.6458, 2.1355, 2.4697],
        [0.0000, 1.4050, 2.3719],
        [0.0000, 0.0000, 0.6179],
    ])
    book_d6 = np.array([8.4059, 4.9335, 3.4646])
    book_coefficients = np.array([2.749198, -5.954657, 5.607247])

    print()
    print("Comparison with the textbook")
    print("Largest difference in R6: "
          f"{np.max(np.abs(R - book_R6)):.1e}")
    print("Largest difference in d6: "
          f"{np.max(np.abs(d - book_d6)):.1e}")
    print()
    print("          Givens        textbook      numpy lstsq")
    for name, value, book, numpy_value in zip(
        ("c0", "c1", "c2"),
        coefficients,
        book_coefficients,
        reference,
    ):
        print(
            f"{name:4s} {value:+13.6f} {book:+13.6f} "
            f"{numpy_value:+13.6f}"
        )


if __name__ == "__main__":
    main()