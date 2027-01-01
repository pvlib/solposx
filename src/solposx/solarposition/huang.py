import pandas as pd
import numpy as np
from pvlib.tools import sind, cosd, tand, asind, atand
from solposx.tools import _pandas_to_utc, _fractional_hour
from solposx import refraction


def huang(times, latitude, longitude, *, air_pressure=101325, temperature=12):
    """
    Calculate solar position using Huang's algorithm.

    Huang's algorithm [1]_ has a stated accuracy of 0.006 degrees
    for 2010–2510. This implementation corrects several
    typographical and other errors in the reference.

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
    air_pressure : float, default : 101325
        Annual average air pressure.
        The default value comes from SPA. [Pa]
    temperature : float, default : 12
        Annual average air temperature.
        The default value comes from SPA. [°C]

    Returns
    -------
    pandas.DataFrame
        DataFrame with the following columns (all values in degrees):

        - elevation : actual sun elevation (not accounting for refraction).
        - apparent_elevation : sun elevation, accounting for
          atmospheric refraction.
        - zenith : actual sun zenith (not accounting for refraction).
        - apparent_zenith : sun zenith, accounting for atmospheric
          refraction.
        - azimuth : sun azimuth, east of north.

    References
    ----------
    .. [1] W. Huang and B. Liu, "Solar Position Algorithm Based
       on the Kepler Equation," Applied Sciences, vol. 12, no. 11,
       p. 5449, May 2022, :doi:`10.3390/app12115449`. 
    """
    times_utc = _pandas_to_utc(times)

    Y = times_utc.year
    M = times_utc.month
    # Presumed error in reference: not handling this, which all other JD methods do
    mask = M <= 2
    M = np.where(mask, M+12, M)
    Y = np.where(mask, Y-1, Y)

    hour = _fractional_hour(times_utc)
    D = times_utc.day + hour / 24
    A = (Y / 100).astype(int)
    JD = (
        (365.25 * (Y + 4716)).astype(int) +
        (30.6001 * (M + 1)).astype(int) +
        D + 2 - A + (A/4).astype(int) - 1524.5
    )
    # Julian Century should be a factor of 100 different from Eq 2,
    # but it's not used that way here, so I guess it's just a bad name.
    JC = (JD - 2451545.0) / 365.24218968

    # mean longitude, eq 1
    L0 = 280.46645 + 360 * JC  # Eq 1
    # mean anomaly, Eq 5
    m = 357.52910 + 360 * (JD - 2451545.0) / 365.25963586
    # earth's orbit eccentricity, Eq 6
    # Error in reference: the reference does not define T;
    # I guess it is copied from Meeus, where T = JC/100
    e = 0.016708617 - 0.0000420388 * (JC/100)
    # eccentric anomaly, Eq 8
    E = np.degrees(np.arctan2(sind(m), cosd(m) - e))
    # true anomaly, Eq 9
    # Presumed error in reference: multiply or exponent 0.5
    v = 2 * atand(((1+e)/(1-e))**0.5 * tand(E/2))
    # sun's longitude, Eq 10
    Theta = L0  + v - m
    # longitude of the ascending node of moon's mean ecliptic orbit, Eq 12
    Omega = 125.04452 - 19.34177 * JC
    # apparent longitude, Eq 11
    lam = Theta - 0.00569 - 0.00478 * sind(Omega)
    # obliquity of ecliptic, Eq 16
    eps = (  # refer to Meeus, Eq 22.2 and page 144
        23 + (26 + 21.448/60)/60
        - 0.46816/3600 * JC
        + 9.20/3600 * cosd(Omega)
        + 0.57/3600 * cosd(2*L0)
    )
    # right ascension and declination, Eqs 14-15
    alpha = np.degrees(np.arctan2(cosd(eps)*sind(lam), cosd(lam)))
    delta = asind(sind(eps) * sind(lam))
    # hour angle, Eq 17
    utc = 0  # since we converted to UTC already
    # Presumed error in reference: longitude should not be multiplied by 15
    w = (
        L0 - alpha
        - 0.0057183 + (hour - 12) * 15
        + longitude - utc * 15
        - 17.2/3600 * sind(Omega)
        - 1.32/3600 * sind(2*L0)
    )
    # ground coordinates, Eqs 18-19
    altitude = asind(sind(delta)*sind(latitude) + cosd(delta)*cosd(latitude)*cosd(w))
    # Presumed error in reference: the azimuth equation makes no sense.
    # Assume phi should be the hour angle,
    # but even with that it lacks the quadrant selection...
    # azimuth = asind(cosd(delta)*sind(latitude)/cosd(altitude))
    azimuth = np.degrees(np.arctan2(
        -sind(w), (tand(delta) * cosd(latitude) - sind(latitude) * cosd(w))
    ))  # Taken from PSA

    # refraction correction, Eq 20
    delta_h = refraction.spa(altitude, air_pressure, temperature)

    result = pd.DataFrame(
        {
            "elevation": altitude,
            "apparent_elevation": altitude + delta_h,
            "zenith": 90 - altitude,
            "apparent_zenith": 90 - (altitude + delta_h),
            "azimuth": azimuth % 360,
        },
        index=times,
    )
    return result
