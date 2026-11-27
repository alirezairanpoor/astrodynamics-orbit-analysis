import numpy as np


def variational_equations_derivative(
    t: float,
    state: np.ndarray,
    acceleration_and_gradient,
) -> np.ndarray:
    """
    Time derivative of the orbit state together with its state
    transition matrix.

    The extended state holds the position, the velocity and the
    6x6 state transition matrix Phi(t, t0) flattened row by row:

        y = (r, v, Phi)

    Differentiating y(t) with respect to y(t0) and changing the
    order of differentiation gives equation 7.41:

        dPhi/dt = F * Phi

    with the Jacobian of equation 7.42

        F = [[0, 1], [da/dr, da/dv]]

    The upper blocks follow from dr/dt = v, which does not depend on
    the force model. Only the lower blocks carry the dynamics.

    The state and the matrix must be integrated together, because
    the gradient has to be evaluated on the trajectory itself.

    Parameters
    ----------
    t : float
        Elapsed time since the initial epoch [s].

    state : np.ndarray
        Extended state, shape (42,): position [km], velocity
        [km/s], then Phi flattened row by row.

    acceleration_and_gradient : callable
        Called as acceleration_and_gradient(t, r_eci, v_eci).
        Returns a tuple (a_eci, da_dr, da_dv) in ECI, where the two
        gradients are 3x3 matrices. da_dv may be None for forces
        that do not depend on velocity.

    Returns
    -------
    np.ndarray
        Time derivative of the extended state, shape (42,).
    """

    state = np.asarray(state, dtype=float)

    if state.shape != (42,):
        raise ValueError("Extended state must have shape (42,).")

    r_eci = state[:3]
    v_eci = state[3:6]
    transition_matrix = state[6:].reshape(6, 6)

    a_eci, da_dr, da_dv = acceleration_and_gradient(
        t,
        r_eci,
        v_eci,
    )

    jacobian = np.zeros((6, 6))
    jacobian[:3, 3:] = np.eye(3)
    jacobian[3:, :3] = da_dr

    if da_dv is not None:
        jacobian[3:, 3:] = da_dv

    transition_matrix_rate = jacobian @ transition_matrix

    return np.concatenate((
        v_eci,
        a_eci,
        transition_matrix_rate.ravel(),
    ))
