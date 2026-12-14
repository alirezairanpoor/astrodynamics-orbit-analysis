from math import floor, pi


def mjd_to_gmst(
    mjd_ut1: float,
) -> float:
    """
    Greenwich Mean Sidereal Time from the IAU 1982 expression.

    GMST is the Earth rotation angle measured from the mean equinox.
    The expression separates the integer day from the fraction of
    day: the polynomial is evaluated at 0h UT1, and the time of day
    is scaled by the ratio of sidereal to solar rate,
    1.002737909350795.

    Source: Montenbruck and Gill, equation 5.71 (Aoki et al. 1982).

    mjd_to_greenwich_hour_angle uses a linear approximation that
    differs from this expression by about 0.0001 deg in 1995, which
    is about 6 m of station position along the Earth rotation. Use
    this function where the rotation angle enters a measurement
    model at the metre level.

    Parameters
    ----------
    mjd_ut1 : float
        Modified Julian Date in UT1 [days].

    Returns
    -------
    float
        Greenwich Mean Sidereal Time [rad], in [0, 2 pi).
    """

    seconds_per_day = 86400.0
    mjd_j2000 = 51544.5

    mjd_0h = floor(mjd_ut1)
    ut1_seconds = seconds_per_day * (mjd_ut1 - mjd_0h)

    # Julian centuries since J2000 at 0h UT1 and at the epoch.
    t_0h = (mjd_0h - mjd_j2000) / 36525.0
    t = (mjd_ut1 - mjd_j2000) / 36525.0

    gmst_seconds = (
        24110.54841
        + 8640184.812866 * t_0h
        + 1.002737909350795 * ut1_seconds
        + (0.093104 - 6.2e-6 * t) * t * t
    )

    # Keep the fraction of a sidereal day.
    fraction = (gmst_seconds / seconds_per_day) % 1.0

    return 2.0 * pi * fraction