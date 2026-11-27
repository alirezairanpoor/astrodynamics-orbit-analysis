import numpy as np


def symplectic_inverse(
    transition_matrix: np.ndarray,
) -> np.ndarray:
    """
    Invert a state transition matrix by rearranging its blocks.

    For any purely gravitational force the gravity gradient is
    symmetric and does not depend on velocity. The transition
    matrix is then symplectic, Phi^T J Phi = J (equation 7.52), and
    its inverse follows without a numerical matrix inversion
    (equation 7.36):

        Phi^-1 = [[ Phi_vv^T, -Phi_rv^T],
                  [-Phi_vr^T,  Phi_rr^T]]

    The result is wrong for drag or any other velocity-dependent
    force, where a numerical inversion must be used instead.

    Parameters
    ----------
    transition_matrix : np.ndarray
        State transition matrix, shape (6, 6), ordered as position
        then velocity.

    Returns
    -------
    np.ndarray
        Inverse transition matrix, shape (6, 6).
    """

    transition_matrix = np.asarray(transition_matrix, dtype=float)

    if transition_matrix.shape != (6, 6):
        raise ValueError("Transition matrix must have shape (6, 6).")

    phi_rr = transition_matrix[:3, :3]
    phi_rv = transition_matrix[:3, 3:]
    phi_vr = transition_matrix[3:, :3]
    phi_vv = transition_matrix[3:, 3:]

    inverse = np.empty((6, 6))
    inverse[:3, :3] = phi_vv.T
    inverse[:3, 3:] = -phi_rv.T
    inverse[3:, :3] = -phi_vr.T
    inverse[3:, 3:] = phi_rr.T

    return inverse
