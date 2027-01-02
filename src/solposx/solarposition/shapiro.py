import pandas as pd
import numpy as np
from pvlib.tools import sind, cosd, acosd
from solposx.tools import _pandas_to_utc


def dot(x1, x2):
    return np.vecdot(x1, x2, axis=0)


def shapiro(times, latitude, longitude, *, eccentricity_correction=True):
    """
    Calculate solar position using Shapiro's algorithm.

    Shapiro's algorithm [1]_ has an accuracy of roughly 0.2 degrees
    around the year 2020.

    Parameters
    ----------
    times : pandas.DatetimeIndex
        Timestamps - must be localized. Prior to 1970 and far in
        the future UTC and UT1 may deviate significantly. For such use
        cases,  UT1 times should be provided.
    latitude : float
        Latitude in decimal degrees. Positive north of equator, negative
        to south. [degrees]
    longitude : float
        Longitude in decimal degrees. Positive east of prime meridian,
        negative to west. [degrees]
    eccentricity_correction : bool, default True
        If True, apply the eccentricity correction described in [1]_.

    Returns
    -------
    pandas.DataFrame
        DataFrame with the following columns (all values in degrees):

        - elevation : actual sun elevation (not accounting for refraction).
        - zenith : actual sun zenith (not accounting for refraction).
        - azimuth : sun azimuth, east of north.

    References
    ----------
    .. [1] F. R. Shapiro, "The position of the sun based on a simplified model,"
           Renewable Energy, vol. 184, pp. 176–181, Jan. 2022,
           :doi:`10.1016/j.renene.2021.11.084`.
    """
    times_utc = _pandas_to_utc(times)

    phi = longitude
    L = latitude
    alpha = 23.44  # earth axis tilt (degrees)
    s = np.degrees((2*np.pi / 24) * (366.2425 / 365.2425))  # earth rotation rate (degrees/hour)
    w = np.degrees(2 * np.pi / (365.2425 * 24))  # earth angular velocity (degrees/hour)
    phi_s = -150.75  # longitude of solar midnight on 2020 winter solstice (degrees)
    t_ref = pd.to_datetime("2020-12-21 10:03").tz_localize("UTC")

    t = (times_utc - t_ref) / pd.Timedelta(1, unit="h")
    wt = w * t

    if eccentricity_correction:
        e = 0.0167  # eccentricity of earth's orbit
        t_p = pd.to_datetime("2021-01-02 13:50").tz_localize("UTC")
        t_tp = (times_utc - t_p) / pd.Timedelta(1, unit="h")
        C = 2 * e / (1 + e**2)
        f = C * sind(w * t_tp)
        wt = wt + np.degrees(f)

    # Eqs 3, 4
    Z = np.array([
        -cosd(L) * sind(s*t + phi - phi_s),
        cosd(alpha) * cosd(L) * cosd(s*t + phi - phi_s) + sind(alpha) * sind(L),
        -sind(alpha) * cosd(L) * cosd(s*t + phi - phi_s) + cosd(alpha) * sind(L),
    ])
    S = np.array([sind(wt), -cosd(wt), np.zeros_like(wt)])
    zenith = acosd(dot(Z, S))  # Eq 5

    # Eqs 7, 8, 9
    U = np.array([0, -sind(alpha), -cosd(alpha)])
    H = U[:, np.newaxis] - np.dot(U, Z) * Z
    R = S - dot(S, Z)[np.newaxis, :] * Z

    # Eq 10
    term1 = dot(R, H)
    term2 = dot(Z, np.cross(R.T, H.T).T)
    azimuth = np.degrees(np.arctan2(term2, term1)) + 180

    result = pd.DataFrame(
        {
            "elevation": 90 - zenith,
            "zenith": zenith,
            "azimuth": azimuth,
        },
        index=times,
    )
    return result

