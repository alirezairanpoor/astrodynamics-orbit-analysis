import numpy as np

from .integrate_rk4 import integrate_rk4
from .variational_equations_derivative import (
    variational_equations_derivative,
)


def propagate_variational_equations(
    acceleration_and_gradient,
    r_start: np.ndarray,
    v_start: np.ndarray,
    t_start: float,
    t_end: float,
    max_step: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Propagate a state and its state transition matrix between two
    epochs with fixed-step RK4.

    The transition matrix starts as the identity at t_start, so the
    result is Phi(t_end, t_start), the matrix that maps a change of
    the state at t_start to the change at t_end. This is the time
    update of a Kalman filter (equation 8.109) and, with t_start at
    the epoch, the partials needed by a least-squares fit
    (equation 7.5).

    Parameters
    ----------
    acceleration_and_gradient : callable
        Called as acceleration_and_gradient(t, r_eci, v_eci) with t
        on the same time scale as t_start. Returns (a_eci, da_dr,
        da_dv), where da_dv may be None.

    r_start, v_start : np.ndarray
        Position [km] and velocity [km/s] at t_start.

    t_start, t_end : float
        Start and end epochs [s].

    max_step : float
        Largest allowed step [s]. The interval is divided into the
        smallest number of equal steps not exceeding it.

    Returns
    -------
    tuple
        r_end : Position at t_end [km].
        v_end : Velocity at t_end [km/s].
        transition_matrix : Phi(t_end, t_start), shape (6, 6).
    """

    duration = t_end - t_start

    state = np.concatenate((
        np.asarray(r_start, dtype=float),
        np.asarray(v_start, dtype=float),
        np.eye(6).ravel(),
    ))

    if duration == 0.0:
        return state[:3], state[3:6], np.eye(6)

    if duration < 0.0:
        raise ValueError("Backward propagation is not supported.")

    n_steps = max(1, int(np.ceil(duration / max_step)))

    def derivative(t, y):
        # integrate_rk4 starts at t = 0; shift to the true epoch.
        return variational_equations_derivative(
            t_start + t,
            y,
            acceleration_and_gradient,
        )

    _, states = integrate_rk4(
        derivative,
        state,
        duration,
        n_steps,
    )

    final = states[-1]

    return (
        final[:3],
        final[3:6],
        final[6:].reshape(6, 6),
    )