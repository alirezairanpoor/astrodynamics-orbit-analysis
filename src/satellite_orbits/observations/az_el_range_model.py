from math import cos, sin

import numpy as np

from satellite_orbits.coordinates.ecef_to_enz_rotation import (
    ecef_to_enz_rotation,
)
from satellite_orbits.coordinates.enz_to_az_el_range import (
    enz_to_az_el_range,
)


def az_el_range_model(
    r_eci: np.ndarray,
    greenwich_hour_angle: float,
    station_ecef: np.ndarray,
    station_longitude: float,
    station_latitude: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Modelled azimuth, elevation and range of a satellite seen from
    a ground station, and their partial derivatives with respect to
    the inertial satellite position.

    The chain of the measurement model is

        r_eci  ->  r_ecef = U r_eci  ->  s = E (r_ecef - R)
               ->  (A, E, rho)

    with U the Earth rotation about the z-axis and E the ENZ
    rotation of equation 6.28. The partials follow the same chain
    backwards (Section 7.4):

        dz/dr_eci = dz/ds * E * U

    In the ENZ frame, with s_h = sqrt(s_E^2 + s_N^2):

        drho/ds = s^T / rho
        dA/ds   = (s_N, -s_E, 0) / s_h^2
        dE/ds   = (-s_E s_Z, -s_N s_Z, s_h^2) / (rho^2 s_h)

    The azimuth row is singular at the zenith (s_h = 0), where the
    azimuth itself is undefined.

    Light time, aberration and refraction are not modelled.

    Parameters
    ----------
    r_eci : np.ndarray
        Satellite position in the inertial frame [km].

    greenwich_hour_angle : float
        Earth rotation angle at the measurement epoch [rad].

    station_ecef : np.ndarray
        Station position in the Earth-fixed frame [km].

    station_longitude, station_latitude : float
        Geodetic longitude and latitude of the station [rad].

    Returns
    -------
    tuple
        z : Modelled (azimuth [rad], elevation [rad], range [km]).
        H : 3x3 matrix dz/dr_eci, rows in the order of z.
    """

    c = cos(greenwich_hour_angle)
    s = sin(greenwich_hour_angle)

    earth_rotation = np.array([
        [c, s, 0.0],
        [-s, c, 0.0],
        [0.0, 0.0, 1.0],
    ])

    r_ecef = earth_rotation @ np.asarray(r_eci, dtype=float)

    s_enz = ecef_to_enz_rotation(
        r_ecef - station_ecef,
        station_longitude,
        station_latitude,
    )

    azimuth, elevation, range_km = enz_to_az_el_range(s_enz)

    s_east, s_north, s_zenith = s_enz
    horizontal_squared = s_east**2 + s_north**2
    horizontal = np.sqrt(horizontal_squared)

    d_azimuth = np.array([
        s_north,
        -s_east,
        0.0,
    ]) / horizontal_squared

    d_elevation = np.array([
        -s_east * s_zenith,
        -s_north * s_zenith,
        horizontal_squared,
    ]) / (range_km**2 * horizontal)

    d_range = s_enz / range_km

    d_z_d_s = np.array([
        d_azimuth,
        d_elevation,
        d_range,
    ])

    # The rotation applied to a relative vector is the same as to
    # a position, so E can be recovered column by column.
    enz_rotation = np.column_stack([
        ecef_to_enz_rotation(unit, station_longitude, station_latitude)
        for unit in np.eye(3)
    ])

    H = d_z_d_s @ enz_rotation @ earth_rotation

    z = np.array([
        azimuth,
        elevation,
        range_km,
    ])

    return (
        z,
        H,
    )