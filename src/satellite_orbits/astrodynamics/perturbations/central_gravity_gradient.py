import numpy as np


def central_gravity_gradient(
    r: np.ndarray,
    mu: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Point-mass gravitational acceleration and its gradient with
    respect to position.

    Differentiating a = -mu r / r^3 with d(r^n)/dr = n r^(n-2) r^T
    gives equation 7.56:

        da/dr = -mu (1 / r^3 - 3 r r^T / r^5)

    The gradient is symmetric, so the state transition matrix of
    Keplerian motion is symplectic. It is the same in any frame
    whose origin is the attracting body, because a rotation R maps
    it to R G R^T, which has the same form in the rotated vector.

    Parameters
    ----------
    r : np.ndarray
        Position relative to the attracting body [km].

    mu : float
        Gravitational parameter [km^3/s^2].

    Returns
    -------
    tuple
        acceleration : Acceleration [km/s^2].
        gradient : 3x3 matrix da/dr [1/s^2].
    """

    r = np.asarray(r, dtype=float)

    distance = np.linalg.norm(r)

    if distance == 0.0:
        raise ValueError("Position must be nonzero.")

    acceleration = -mu * r / distance**3

    gradient = -mu * (
        np.eye(3) / distance**3
        - 3.0 * np.outer(r, r) / distance**5
    )

    return (
        acceleration,
        gradient,
    )