import numpy as np


def kalman_scalar_update(
    x: np.ndarray,
    P: np.ndarray,
    residual: float,
    G: np.ndarray,
    sigma: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Measurement update of a Kalman filter for a single scalar
    observation (equation 8.110).

        K = P G^T / (sigma^2 + G P G^T)
        x+ = x + K residual
        P+ = (1 - K G) P

    For a scalar observation the matrix to invert in the gain is a
    single number, so the inversion reduces to a division. Several
    uncorrelated observations taken at the same time can therefore
    be processed as consecutive scalar updates instead of one vector
    update.

    Parameters
    ----------
    x : np.ndarray
        State before the update, (n,).

    P : np.ndarray
        Covariance before the update, (n, n).

    residual : float
        Observed minus modelled value, z - g(x).

    G : np.ndarray
        Partial derivatives of the observation with respect to the
        state, (n,).

    sigma : float
        Standard deviation of the observation.

    Returns
    -------
    tuple
        x : Updated state, (n,).
        P : Updated covariance, (n, n).
    """

    x = np.asarray(x, dtype=float)
    P = np.asarray(P, dtype=float)
    G = np.asarray(G, dtype=float)

    P_G = P @ G

    innovation_variance = sigma**2 + G @ P_G

    K = P_G / innovation_variance

    x_updated = x + K * residual
    P_updated = (np.eye(x.size) - np.outer(K, G)) @ P

    return (
        x_updated,
        P_updated,
    )