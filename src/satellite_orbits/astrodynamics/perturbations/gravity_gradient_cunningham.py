import numpy as np

from .gravity_acceleration_cunningham import (
    gravity_acceleration_cunningham,
)


def gravity_gradient_cunningham(
    r_ecef: np.ndarray,
    C: np.ndarray,
    S: np.ndarray,
    n_max: int,
    m_max: int,
    mu: float,
    earth_radius: float,
    step: float = 1.0e-3,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Compute the gravitational acceleration and its gradient
    with respect to position, both in the Earth-fixed frame.

    The gradient G = da/dr is the lower-left block of the
    variational equations (equation 7.42). It is obtained here from
    a central difference quotient of the Cunningham acceleration,
    as permitted by Section 7.6, rather than from the analytical
    recurrences of Section 7.3.1.

    A central difference has a truncation error of order
    (step / r)^2, about 1e-14 relative for a 1 m step at LEO
    distance, so the gradient is limited by rounding, not by the
    step. The acceleration does not depend on velocity, so da/dv
    is zero and is not returned.

    Parameters
    ----------
    r_ecef : np.ndarray
        Position in ECEF [km].

    C, S : np.ndarray
        Unnormalized gravity coefficients, indexed by [n, m].

    n_max : int
        Maximum degree.

    m_max : int
        Maximum order.

    mu : float
        Gravitational parameter [km^3/s^2].

    earth_radius : float
        Reference radius of the gravity model [km].

    step : float
        Position increment of the difference quotient [km].

    Returns
    -------
    tuple
        a_ecef : Acceleration in ECEF [km/s^2].
        gradient_ecef : 3x3 matrix da/dr in ECEF [1/s^2].
    """

    r_ecef = np.asarray(r_ecef, dtype=float)

    def acceleration(position):
        return gravity_acceleration_cunningham(
            position,
            C,
            S,
            n_max,
            m_max,
            mu,
            earth_radius,
        )

    a_ecef = acceleration(r_ecef)

    gradient_ecef = np.empty((3, 3))

    for k in range(3):
        offset = np.zeros(3)
        offset[k] = step

        # Column k holds the derivative with respect to
        # the k-th position component.
        gradient_ecef[:, k] = (
            acceleration(r_ecef + offset)
            - acceleration(r_ecef - offset)
        ) / (
            2.0 * step
        )

    return (
        a_ecef,
        gradient_ecef,
    )
