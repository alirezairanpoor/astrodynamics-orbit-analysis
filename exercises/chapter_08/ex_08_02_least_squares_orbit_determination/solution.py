import numpy as np

from satellite_orbits.constants import (
    FLATTENING_EARTH,
    MU_EARTH,
    R_EARTH,
    SECONDS_PER_DAY,
)
from satellite_orbits.astrodynamics.orbit_determination.givens_least_squares import (
    givens_accumulate,
    solve_upper_triangular,
    square_root_information_covariance,
)
from satellite_orbits.astrodynamics.perturbations.central_gravity_gradient import (
    central_gravity_gradient,
)
from satellite_orbits.astrodynamics.propagation.propagate_variational_equations import (
    propagate_variational_equations,
)
from satellite_orbits.coordinates import ecef_to_geodetic
from satellite_orbits.observations.az_el_range_model import (
    az_el_range_model,
)
from satellite_orbits.time_systems import calendar_to_mjd
from satellite_orbits.time_systems.mjd_to_gmst import mjd_to_gmst


def keplerian_acceleration_and_gradient(t, r_eci, v_eci):
    """Point-mass Earth: the model recommended by the exercise."""
    acceleration, gradient = central_gravity_gradient(r_eci, MU_EARTH)

    return acceleration, gradient, None


def wrap_angle(angle):
    """Map an angle difference to [-pi, pi)."""
    return (angle + np.pi) % (2.0 * np.pi) - np.pi


def main() -> None:
    # Inputs: Bangalore tracking of a satellite in GTO.
    # Source: Montenbruck and Gill, Exercise 8.2, page 290.
    station_ecef = np.array([1344.0, 6069.0, 1429.0])  # km

    mjd_epoch = calendar_to_mjd(1995, 3, 30)  # 00:00 UTC, injection

    # Measurement times [s since epoch] and A [deg], E [deg], rho [km].
    measurement_times = np.array([
        1200.0, 2400.0, 3600.0, 4800.0, 6000.0, 7200.0,
    ])

    measurements = np.array([
        [196.280, 49.179, 6606.330],
        [148.760, 55.273, 11459.583],
        [133.129, 53.164, 15939.297],
        [126.894, 52.313, 19747.028],
        [124.077, 52.575, 22978.426],
        [122.943, 53.574, 25728.145],
    ])

    # Nominal injection state from the launcher agency.
    r_apriori = np.array([-6335.0, -3728.0, -579.0])  # km
    v_apriori = np.array([2.1680, -9.2630, -1.0795])  # km/s

    # Measurement standard deviations given by the exercise.
    sigma_angle = np.radians(0.01)
    sigma_range = 0.010  # km

    max_iterations = 6
    max_step = 10.0  # s

    # Reference outputs: the true epoch state of the hint and the
    # standard deviations of the final estimate.
    r_true = np.array([-6345.0, -3723.0, -580.0])
    v_true = np.array([2.1690, -9.2660, -1.0790])
    book_sigma = np.array([276.9, 737.0, 829.8, 0.6520, 0.5226, 0.3695])

    station_longitude, station_latitude, _ = ecef_to_geodetic(
        station_ecef,
        R_EARTH,
        FLATTENING_EARTH,
    )

    measurements_rad = measurements.copy()
    measurements_rad[:, :2] = np.radians(measurements[:, :2])

    x = np.concatenate((r_apriori, v_apriori))

    print("Exercise 8.2 - Least-Squares Orbit Determination")
    print("Station: Bangalore, epoch 1995/03/30 00:00 UTC")
    print("Model: Keplerian orbit, no precession, nutation,")
    print("light time or refraction")

    covariance = None

    for iteration in range(1, max_iterations + 1):

        R = np.zeros((6, 6))
        d = np.zeros(6)

        residuals = []

        # One propagation leg per measurement: the transition
        # matrices are chained back to the epoch.
        r, v = x[:3], x[3:]
        transition_to_epoch = np.eye(6)
        t_previous = 0.0

        for t, observed in zip(measurement_times, measurements_rad):

            r, v, transition_leg = propagate_variational_equations(
                keplerian_acceleration_and_gradient,
                r,
                v,
                t_previous,
                t,
                max_step,
            )

            transition_to_epoch = transition_leg @ transition_to_epoch
            t_previous = t

            greenwich_hour_angle = mjd_to_gmst(
                mjd_epoch + t / SECONDS_PER_DAY
            )

            modelled, H_position = az_el_range_model(
                r,
                greenwich_hour_angle,
                station_ecef,
                station_longitude,
                station_latitude,
            )

            # dz/dy(t0) = dz/dy(t) Phi(t, t0), equation 7.5.
            # The measurements do not depend on velocity.
            H_state = np.hstack((H_position, np.zeros((3, 3))))
            H_epoch = H_state @ transition_to_epoch

            residual = observed - modelled
            residual[0] = wrap_angle(residual[0])
            residuals.append(residual)

            # The exercise gives sigma_A = 0.01 deg * cos(E): the
            # accuracy of the cross-elevation angle A cos(E). The
            # azimuth itself is therefore weighted with
            # 0.01 deg / cos(E), which reproduces the standard
            # deviations printed in the textbook.
            sigmas = (
                sigma_angle / np.cos(observed[1]),
                sigma_angle,
                sigma_range,
            )

            for row, value, sigma in zip(H_epoch, residual, sigmas):
                R, d = givens_accumulate(R, d, row, value, sigma)

        correction = solve_upper_triangular(R, d)
        covariance = square_root_information_covariance(R)

        residuals = np.array(residuals)

        print()
        print(f"Iteration {iteration}: residuals before correction")
        print("   t [min]     A [deg]     E [deg]       rho [m]")
        for t, residual in zip(measurement_times, residuals):
            print(
                f"{t / 60.0:10.0f} "
                f"{np.degrees(residual[0]):11.3f} "
                f"{np.degrees(residual[1]):11.3f} "
                f"{residual[2] * 1000.0:13.1f}"
            )

        x = x + correction

        print("Correction [m, m/s]:")
        print("  " + "  ".join(f"{c * 1000.0:+.4f}" for c in correction))

        # Stop once the correction is negligible against the
        # statistical uncertainty of the estimate.
        if np.all(
            np.abs(correction)
            < 1.0e-3 * np.sqrt(np.diag(covariance))
        ):
            break

    sigma = np.sqrt(np.diag(covariance))

    labels = ("x [m]", "y [m]", "z [m]",
              "vx [m/s]", "vy [m/s]", "vz [m/s]")

    x_apriori = np.concatenate((r_apriori, v_apriori))
    x_true = np.concatenate((r_true, v_true))

    print()
    print(f"Iterations: {iteration} (the last one only confirms "
          "convergence)")
    print()
    print("Parameter        A priori           Final          True"
          "      sigma   book sigma")
    for label, prior, final, true, s, book in zip(
        labels, x_apriori, x, x_true, sigma, book_sigma,
    ):
        print(
            f"{label:9s} {prior * 1000.0:15.4f} "
            f"{final * 1000.0:15.4f} {true * 1000.0:13.1f} "
            f"{s * 1000.0:10.4f} {book:12.4f}"
        )

    error = x - x_true

    print()
    print("Estimate minus true state, in units of sigma:")
    print("  " + "  ".join(f"{e / s:+.3f}" for e, s in zip(error, sigma)))


if __name__ == "__main__":
    main()