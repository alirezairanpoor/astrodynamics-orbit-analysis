import numpy as np


def givens_accumulate(
    R: np.ndarray,
    d: np.ndarray,
    a: np.ndarray,
    b: float,
    sigma: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Add one data equation a x = b to a least-squares problem held
    in square-root information form, using Givens rotations.

    The problem so far is stored as the upper triangular matrix R
    and the vector d, such that the least-squares solution is the
    solution of R x = d (Section 8.2.3). A new equation is weighted
    by 1 / sigma and then rotated into R row by row: each rotation
    mixes row i of (R, d) with the new row so that the i-th element
    of the new row becomes zero. Rotations preserve the sum of
    squared residuals, so the loss function is unchanged while the
    new row is reduced to zero.

    Normal equations are never formed, which avoids squaring the
    condition number of the problem.

    Parameters
    ----------
    R : np.ndarray
        Upper triangular square-root information matrix, (m, m).
        Start from zeros when there is no a priori information.

    d : np.ndarray
        Transformed measurement vector, (m,).

    a : np.ndarray
        Coefficients of the new data equation, (m,).

    b : float
        Right-hand side of the new data equation.

    sigma : float
        Standard deviation of b, giving the weight 1 / sigma.

    Returns
    -------
    tuple
        R : Updated matrix, (m, m).
        d : Updated vector, (m,).
    """

    R = np.array(R, dtype=float)
    d = np.array(d, dtype=float)
    a = np.array(a, dtype=float) / sigma
    b = float(b) / sigma

    m = R.shape[0]

    for i in range(m):

        if a[i] == 0.0:
            continue

        h = np.hypot(R[i, i], a[i])
        c = R[i, i] / h
        s = a[i] / h

        R[i, i] = h

        R_row = R[i, i + 1:].copy()
        a_row = a[i + 1:].copy()

        R[i, i + 1:] = c * R_row + s * a_row
        a[i + 1:] = -s * R_row + c * a_row

        d_i = d[i]
        d[i] = c * d_i + s * b
        b = -s * d_i + c * b

    return (
        R,
        d,
    )


def solve_upper_triangular(
    R: np.ndarray,
    d: np.ndarray,
) -> np.ndarray:
    """
    Solve R x = d for upper triangular R by back substitution.

    Parameters
    ----------
    R : np.ndarray
        Upper triangular matrix, (m, m), nonzero diagonal.

    d : np.ndarray
        Right-hand side, (m,).

    Returns
    -------
    np.ndarray
        Solution x, (m,).
    """

    R = np.asarray(R, dtype=float)
    d = np.asarray(d, dtype=float)

    m = R.shape[0]
    x = np.zeros(m)

    for i in range(m - 1, -1, -1):
        x[i] = (
            d[i] - R[i, i + 1:] @ x[i + 1:]
        ) / R[i, i]

    return x


def square_root_information_covariance(
    R: np.ndarray,
) -> np.ndarray:
    """
    Covariance of the least-squares estimate from the square-root
    information matrix.

    The information matrix is R^T R, so the covariance is

        P = (R^T R)^-1 = R^-1 R^-T

    R^-1 is obtained column by column by back substitution against
    the unit vectors.

    Parameters
    ----------
    R : np.ndarray
        Upper triangular square-root information matrix, (m, m).

    Returns
    -------
    np.ndarray
        Covariance matrix, (m, m).
    """

    m = R.shape[0]

    R_inverse = np.column_stack([
        solve_upper_triangular(R, unit)
        for unit in np.eye(m)
    ])

    return R_inverse @ R_inverse.T