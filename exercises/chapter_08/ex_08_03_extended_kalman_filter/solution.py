import numpy as np

from satellite_orbits.constants import (
    FLATTENING_EARTH,
    MU_EARTH,
    R_EARTH,
    SECONDS_PER_DAY,
)
from satellite_orbits.astrodynamics.orbit_determination.kalman_scalar_update import (
    kalman_scalar_update,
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
    """Point-mass Earth: the model recommended by Exercise 8.2."""
    acceleration, gradient = central_gravity_gradient(r_eci, MU_EARTH)

    return acceleration, gradient, None


def wrap_angle(angle):
    """Map an angle difference to [-pi, pi)."""
    return (angle + np.pi) % (2.0 * np.pi) - np.pi


def main() -> None:
    # Inputs: measurements and auxiliary data of Exercise 8.2.
    # Source: Montenbruck and Gill, Exercises 8.2 and 8.3,
    # pages 290-291.
    station_ecef = np.array([1344.0, 6069.0, 1429.0])  # km

    mjd_epoch = calendar_to_mjd(1995, 3, 30)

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

    r_apriori = np.array([-6335.0, -3728.0, -579.0])
    v_apriori = np.array([2.1680, -9.2630, -1.0795])

    # A priori standard deviation: 10 km and 10 m/s per axis.
    P = np.diag([10.0**2] * 3 + [0.010**2] * 3)

    sigma_angle = np.radians(0.01)
    sigma_range = 0.010  # km

    max_step = 10.0  # s

    # True Keplerian orbit, used only to compute the actual errors.
    r_true = np.array([-6345.0, -3723.0, -580.0])
    v_true = np.array([2.1690, -9.2660, -1.0790])

    # Standard deviations printed in the textbook table, one row per
    # update in the order t, A, E, rho: s(|r|) [m], s(|v|) [m/s].
    book_sigmas = np.array([
        [29905.8, 24.0682], [22177.0, 19.8879],
        [18155.2, 18.8681], [1623.6, 12.2137],
        [14727.9, 12.1528], [12044.8, 10.1173],
        [8548.2, 7.7209], [2713.7, 2.5002],
        [5338.6, 2.2941], [4435.5, 1.9658],
        [3256.8, 1.5474], [2767.3, 1.1352],
        [3924.7, 1.0344], [3642.8, 0.9723],
        [2979.8, 0.8003], [2969.9, 0.7867],
        [3779.6, 0.7179], [3556.2, 0.6812],
        [3094.4, 0.5955], [3087.9, 0.5862],
        [3696.8, 0.5349], [3513.9, 0.5113],
        [3159.3, 0.4608], [3153.0, 0.4571],
    ])

    station_longitude, station_latitude, _ = ecef_to_geodetic(
        station_ecef,
        R_EARTH,
        FLATTENING_EARTH,
    )

    measurements_rad = measurements.copy()
    measurements_rad[:, :2] = np.radians(measurements[:, :2])

    x = np.concatenate((r_apriori, v_apriori))
    x_true = np.concatenate((r_true, v_true))
    t_previous = 0.0

    print("Exercise 8.3 - Orbit Determination by Extended Kalman Filter")
    print("A priori sigma: 10 km and 10 m/s per axis")
    print("Three scalar updates per epoch: A, E, rho")
    print()
    print("t [min]  Update   d|r| [m]   s(|r|) [m]  d|v| [m/s]  s(|v|) [m/s]")
    print("-" * 66)

    rows = []

    def report(t, label):
        error = x - x_true
        position_error = np.linalg.norm(error[:3]) * 1000.0
        velocity_error = np.linalg.norm(error[3:]) * 1000.0
        position_sigma = np.sqrt(np.trace(P[:3, :3])) * 1000.0
        velocity_sigma = np.sqrt(np.trace(P[3:, 3:])) * 1000.0

        rows.append((
            position_error,
            velocity_error,
            position_sigma,
            velocity_sigma,
        ))

        print(
            f"{t / 60.0:6.0f}   {label:5s} "
            f"{position_error:10.1f} {position_sigma:12.1f} "
            f"{velocity_error:11.4f} {velocity_sigma:13.4f}"
        )

    for t, observed in zip(measurement_times, measurements_rad):

        # Time update (equation 8.109): propagate the latest
        # estimate and map the covariance with the transition
        # matrix of this leg.
        r, v, transition = propagate_variational_equations(
            keplerian_acceleration_and_gradient,
            x[:3],
            x[3:],
            t_previous,
            t,
            max_step,
        )

        x = np.concatenate((r, v))
        P = transition @ P @ transition.T

        # The true orbit is propagated with the same model.
        r_true_t, v_true_t, _ = propagate_variational_equations(
            keplerian_acceleration_and_gradient,
            x_true[:3],
            x_true[3:],
            t_previous,
            t,
            max_step,
        )
        x_true = np.concatenate((r_true_t, v_true_t))

        t_previous = t

        report(t, "t")

        greenwich_hour_angle = mjd_to_gmst(
            mjd_epoch + t / SECONDS_PER_DAY
        )

        sigmas = (
            sigma_angle / np.cos(observed[1]),
            sigma_angle,
            sigma_range,
        )

        # Measurement update (equation 8.110) as three consecutive
        # scalar updates. The model is re-evaluated before each one,
        # so every update linearizes at the latest estimate.
        for component, (label, sigma) in enumerate(
            zip(("A", "E", "rho"), sigmas)
        ):
            modelled, H_position = az_el_range_model(
                x[:3],
                greenwich_hour_angle,
                station_ecef,
                station_longitude,
                station_latitude,
            )

            residual = observed[component] - modelled[component]

            if component == 0:
                residual = wrap_angle(residual)

            G = np.concatenate((H_position[component], np.zeros(3)))

            x, P = kalman_scalar_update(x, P, residual, G, sigma)

            report(t, label)

    rows = np.array(rows)

    print()
    print(
        "Final actual error:  "
        f"{rows[-1, 0]:.1f} m, {rows[-1, 1]:.4f} m/s"
    )
    print(
        "Final 1-sigma:       "
        f"{rows[-1, 2]:.1f} m, {rows[-1, 3]:.4f} m/s"
    )

    sigma_difference = rows[:, 2:] - book_sigmas

    print()
    print("Standard deviations minus textbook table, largest over all")
    print(
        "updates: "
        f"{np.max(np.abs(sigma_difference[:, 0])):.1f} m, "
        f"{np.max(np.abs(sigma_difference[:, 1])):.4f} m/s"
    )


if __name__ == "__main__":
    main()