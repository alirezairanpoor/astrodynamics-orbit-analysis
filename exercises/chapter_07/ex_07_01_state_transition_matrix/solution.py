from time import process_time

import numpy as np

from satellite_orbits.constants import R_EARTH, SECONDS_PER_DAY
from satellite_orbits.astrodynamics.keplerian.elements_to_states import (
    elements_to_states,
)
from satellite_orbits.astrodynamics.perturbations.gravity_gradient_cunningham import (
    gravity_gradient_cunningham,
)
from satellite_orbits.astrodynamics.perturbations.jgm3_gravity_model import (
    JGM3_MU,
    JGM3_RADIUS,
    load_jgm3_gravity_model,
)
from satellite_orbits.astrodynamics.propagation.integrate_rk4 import (
    integrate_rk4,
)
from satellite_orbits.astrodynamics.propagation.symplectic_inverse import (
    symplectic_inverse,
)
from satellite_orbits.astrodynamics.propagation.variational_equations_derivative import (
    variational_equations_derivative,
)
from satellite_orbits.time_systems import mjd_to_greenwich_hour_angle


def earth_rotation_matrix(greenwich_hour_angle):
    """ECI-to-ECEF rotation about the z-axis (rotation-only model)."""
    c = np.cos(greenwich_hour_angle)
    s = np.sin(greenwich_hour_angle)

    return np.array([
        [c, s, 0.0],
        [-s, c, 0.0],
        [0.0, 0.0, 1.0],
    ])


def accuracy_measure(transition_matrix, approximate_matrix):
    """Largest element of M = 1 - Phi * Phi_approx^-1 (equation 7.109)."""
    M = (
        np.eye(6)
        - transition_matrix @ symplectic_inverse(approximate_matrix)
    )

    return float(np.max(np.abs(M)))


def main() -> None:
    # Inputs: near-circular LEO orbit.
    # Source: Montenbruck and Gill, Exercise 7.1, page 255.
    semi_major_axis = R_EARTH + 650.0
    eccentricity = 0.001
    inclination = np.radians(51.0)
    raan = 0.0
    argument_of_perigee = 0.0
    mean_anomaly = 0.0

    # Initial epoch J2000.
    mjd_epoch = 51544.5

    duration = SECONDS_PER_DAY
    step_size = 10.0
    n_steps = int(round(duration / step_size))

    # Force models compared by the exercise: (n_max, m_max).
    models = {
        "Keplerian": (0, 0),
        "J2": (2, 0),
        "10x10": (10, 10),
    }

    # Accuracy threshold suggested by the textbook.
    threshold = 0.1

    C, S = load_jgm3_gravity_model()
    mu = JGM3_MU

    r0, v0 = elements_to_states(
        semi_major_axis,
        eccentricity,
        inclination,
        raan,
        argument_of_perigee,
        mean_anomaly,
        mu,
    )

    mean_motion = np.sqrt(mu / semi_major_axis**3)

    # Normalized time tau = n * t: velocities are expressed in
    # km per unit of tau, so that all blocks of Phi have similar
    # magnitude (hint of the exercise).
    scaling = np.diag([
        1.0, 1.0, 1.0,
        1.0 / mean_motion, 1.0 / mean_motion, 1.0 / mean_motion,
    ])
    scaling_inverse = np.linalg.inv(scaling)

    initial_state = np.concatenate((
        r0,
        v0,
        np.eye(6).ravel(),
    ))

    def make_acceleration_and_gradient(n_max, m_max):

        def acceleration_and_gradient(t, r_eci, v_eci):
            greenwich_hour_angle = mjd_to_greenwich_hour_angle(
                mjd_epoch + t / SECONDS_PER_DAY
            )
            U = earth_rotation_matrix(greenwich_hour_angle)

            a_ecef, gradient_ecef = gravity_gradient_cunningham(
                U @ r_eci,
                C,
                S,
                n_max,
                m_max,
                mu,
                JGM3_RADIUS,
            )

            # A gradient transforms as a matrix: G_eci = U^T G_ecef U.
            a_eci = U.T @ a_ecef
            gradient_eci = U.T @ gradient_ecef @ U

            return a_eci, gradient_eci, None

        return acceleration_and_gradient

    times = None
    histories = {}

    print("Exercise 7.1 - State Transition Matrix")
    print(
        f"a = R + 650 km, e = {eccentricity}, "
        f"i = {np.degrees(inclination):.0f} deg, epoch J2000"
    )
    print(f"RK4, step {step_size:.0f} s, duration 1 day")
    print()

    for name, (n_max, m_max) in models.items():

        acceleration_and_gradient = make_acceleration_and_gradient(
            n_max,
            m_max,
        )

        def derivative(t, state):
            return variational_equations_derivative(
                t,
                state,
                acceleration_and_gradient,
            )

        cpu_start = process_time()

        times, states = integrate_rk4(
            derivative,
            initial_state,
            duration,
            n_steps,
        )

        cpu_time = process_time() - cpu_start

        histories[name] = np.array([
            scaling @ row[6:].reshape(6, 6) @ scaling_inverse
            for row in states
        ])

        print(f"{name:10s} integrated in {cpu_time:6.1f} s CPU")

    np.set_printoptions(
        precision=5,
        suppress=True,
        linewidth=110,
    )

    for name in ("10x10", "J2", "Keplerian"):
        print()
        print(f"Normalized state transition matrix, {name} model:")
        print(histories[name][-1])

    # Check: the transition matrix of a purely gravitational force
    # is symplectic, so the block-rearranged inverse must agree
    # with a numerical inversion.
    reference = histories["10x10"][-1]

    symplectic_error = np.max(np.abs(
        symplectic_inverse(reference)
        - np.linalg.inv(reference)
    ))

    print()
    print(
        "Symplectic inverse vs numerical inverse, max difference: "
        f"{symplectic_error:.2e}"
    )

    # Accuracy of the approximate models at the end of the day.
    print()
    print("Model        max |M| after 1 day   valid until (m < 0.1)")
    print("-" * 56)

    final_measures = {}

    for name in ("J2", "Keplerian"):

        measures = np.array([
            accuracy_measure(rigorous, approximate)
            for rigorous, approximate in zip(
                histories["10x10"],
                histories[name],
            )
        ])

        exceeded = np.nonzero(measures > threshold)[0]

        if exceeded.size:
            valid_hours = times[exceeded[0]] / 3600.0
            valid_text = f"{valid_hours:6.2f} h"
        else:
            valid_text = "whole day"

        final_measures[name] = measures[-1]

        print(
            f"{name:10s} {measures[-1]:12.2f} "
            f"{valid_text:>23s}"
        )

    # Verification against the textbook.
    book_full_first_row = np.array([
        -279.76389, -0.61436, -0.77128,
        -1.97749, -176.76882, -218.58094,
    ])

    np.testing.assert_allclose(
        reference[0],
        book_full_first_row,
        rtol=1.0e-5,
        atol=1.0e-4,
    )

    if abs(final_measures["J2"] - 0.18) > 0.01:
        raise AssertionError("J2 accuracy measure check failed.")

    if abs(final_measures["Keplerian"] - 1.01) > 0.01:
        raise AssertionError("Keplerian accuracy measure check failed.")

    if symplectic_error > 1.0e-6:
        raise AssertionError("Symplectic property check failed.")

    print()
    print("Comparison with the textbook matrix: passed")
    print("Accuracy measures 0.18 and 1.01: passed")
    print("Symplectic inverse check: passed")


if __name__ == "__main__":
    main()
