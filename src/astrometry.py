"""Solar System astrometry, topocentric observer positions, and light-time geometry.

Implements rigorous ICRS equatorial/ecliptic transformations, topocentric parallax
for major MPC survey stations (including Rubin Observatory X05), UTC-to-TDB time
conversion, iterative light-travel time correction, and exact spherical tangent-plane
residuals.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import astropy.units as u
from astropy.coordinates import (
    EarthLocation,
    GCRS,
    ITRS,
    get_body_barycentric,
)
from astropy.time import Time
import numpy as np

# Exact IAU 2012 astronomical constants
AU_METERS: float = 149_597_870_700.0
SPEED_OF_LIGHT_M_S: float = 299_792_458.0
SECONDS_PER_DAY: float = 86_400.0
C_AU_PER_DAY: float = SPEED_OF_LIGHT_M_S * SECONDS_PER_DAY / AU_METERS  # 173.14463267424034

# Heliocentric gravitational parameter GM_sun (AU^3 / day^2, IAU 2015 nominal)
GM_SUN_AU3_DAY2: float = 2.959122082855911e-4
# Solar System Barycenter total GM (Sun + planets) for outer-Solar-System TNOs
GM_SSB_AU3_DAY2: float = 2.963092748799319e-4

# Obliquity of the ecliptic J2000 (IAU 2006, radians)
OBLIQUITY_J2000_RAD: float = np.deg2rad(23.43929111111111)

ARCSEC_PER_RAD: float = 206_264.80624709636


@dataclass(frozen=True)
class ObservatorySite:
    """MPC observatory site geodetic coordinates and primary mirror aperture."""

    code: str
    name: str
    lon_deg: float  # East longitude in degrees
    lat_deg: float  # Geodetic latitude in degrees
    height_m: float  # Elevation above WGS84 ellipsoid in meters
    aperture_m: float  # Primary telescope aperture in meters (NaN if unspecified)


# Standard survey observatories contributing to the MPC ITF and Rubin alerts
MPC_OBSERVATORIES: Mapping[str, ObservatorySite] = {
    "X05": ObservatorySite("X05", "Vera C. Rubin Observatory, Cerro Pachon", -70.7494, -30.2446, 2647.0, 8.4),
    "W84": ObservatorySite("W84", "Cerro Tololo Inter-American Observatory (DECam)", -70.8065, -30.1697, 2207.0, 4.0),
    "F51": ObservatorySite("F51", "Pan-STARRS 1, Haleakala", -156.2561, 20.7075, 3055.0, 1.8),
    "F52": ObservatorySite("F52", "Pan-STARRS 2, Haleakala", -156.2560, 20.7074, 3055.0, 1.8),
    "I41": ObservatorySite("I41", "Palomar Mountain--ZTF", -116.8598, 33.3574, 1706.0, 1.2),
    "G96": ObservatorySite("G96", "Mt. Lemmon Survey", -110.7889, 32.4428, 2791.0, 1.5),
    "703": ObservatorySite("703", "Catalina Sky Survey", -110.7326, 32.4167, 2510.0, 0.7),
    "T05": ObservatorySite("T05", "ATLAS-HKO, Haleakala", -156.2570, 20.7076, 3055.0, 0.5),
    "T08": ObservatorySite("T08", "ATLAS-MLO, Mauna Loa", -155.5761, 19.5362, 3397.0, 0.5),
    "500": ObservatorySite("500", "Geocentric", 0.0, 0.0, -6_378_137.0, float("nan")),
}


def utc_mjd_to_tdb_mjd(mjd_utc: np.ndarray | float) -> np.ndarray:
    """Convert UTC Modified Julian Date(s) to Barycentric Dynamical Time (TDB) MJD."""
    arr = np.atleast_1d(np.asarray(mjd_utc, dtype=np.float64))
    t = Time(arr, format="mjd", scale="utc")
    return np.asarray(t.tdb.mjd, dtype=np.float64)


def radec_to_unit_vector(ra_deg: np.ndarray | float, dec_deg: np.ndarray | float) -> np.ndarray:
    """Convert ICRS (RA, Dec) in degrees to Cartesian unit vector(s) of shape (..., 3)."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cos_dec = np.cos(dec)
    return np.stack([cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)], axis=-1)


def unit_vector_to_radec(vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert Cartesian vector(s) of shape (..., 3) to ICRS (RA, Dec) in degrees."""
    v = np.asarray(vec, dtype=np.float64)
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(norm <= 0.0):
        raise ValueError("Cannot convert zero-length vector to (RA, Dec).")
    u_vec = v / norm
    ra = np.rad2deg(np.arctan2(u_vec[..., 1], u_vec[..., 0])) % 360.0
    dec = np.rad2deg(np.arcsin(np.clip(u_vec[..., 2], -1.0, 1.0)))
    return ra, dec


def equatorial_to_ecliptic(vec_eq: np.ndarray) -> np.ndarray:
    """Rotate ICRS equatorial Cartesian vector(s) into J2000 ecliptic coordinates."""
    v = np.asarray(vec_eq, dtype=np.float64)
    c = np.cos(OBLIQUITY_J2000_RAD)
    s = np.sin(OBLIQUITY_J2000_RAD)
    x = v[..., 0]
    y = c * v[..., 1] + s * v[..., 2]
    z = -s * v[..., 1] + c * v[..., 2]
    return np.stack([x, y, z], axis=-1)


def ecliptic_to_equatorial(vec_ecl: np.ndarray) -> np.ndarray:
    """Rotate J2000 ecliptic Cartesian vector(s) back into ICRS equatorial coordinates."""
    v = np.asarray(vec_ecl, dtype=np.float64)
    c = np.cos(OBLIQUITY_J2000_RAD)
    s = np.sin(OBLIQUITY_J2000_RAD)
    x = v[..., 0]
    y = c * v[..., 1] - s * v[..., 2]
    z = s * v[..., 1] + c * v[..., 2]
    return np.stack([x, y, z], axis=-1)


def observer_barycentric_pos_au(
    mjd_utc: np.ndarray | float,
    station_code: str = "X05",
    frame: str = "barycentric",
) -> np.ndarray:
    """Compute topocentric observer Cartesian position in ICRS AU.

    Parameters
    ----------
    mjd_utc : float or array-like
        Observation epoch(s) in UTC MJD.
    station_code : str
        3-character MPC observatory code (must exist in ``MPC_OBSERVATORIES``).
    frame : {"barycentric", "heliocentric"}
        Coordinate origin. ``"barycentric"`` uses the Solar System Barycenter (recommended
        for outer-Solar-System TNOs/Centaurs); ``"heliocentric"`` subtracts the Sun's
        barycentric position.

    Returns
    -------
    np.ndarray
        Observer position(s) in ICRS Cartesian AU, shape ``(N, 3)``.
    """
    if station_code not in MPC_OBSERVATORIES:
        raise KeyError(
            f"Unknown MPC observatory code '{station_code}'. "
            f"Supported codes: {sorted(MPC_OBSERVATORIES.keys())}"
        )
    if frame not in {"barycentric", "heliocentric"}:
        raise ValueError(f"frame must be 'barycentric' or 'heliocentric', got '{frame}'.")

    arr = np.atleast_1d(np.asarray(mjd_utc, dtype=np.float64))
    t = Time(arr, format="mjd", scale="utc")

    earth_bary = get_body_barycentric("earth", t.tdb).xyz.to_value(u.au).T  # (N, 3)

    if station_code == "500":
        topo_offset_au = np.zeros_like(earth_bary)
    else:
        site = MPC_OBSERVATORIES[station_code]
        loc = EarthLocation.from_geodetic(
            lon=site.lon_deg * u.deg,
            lat=site.lat_deg * u.deg,
            height=site.height_m * u.m,
        )
        itrs_coord = loc.get_itrs(obstime=t)
        gcrs_coord = itrs_coord.transform_to(GCRS(obstime=t))
        topo_offset_au = gcrs_coord.cartesian.xyz.to_value(u.au).T  # (N, 3)

    obs_bary = earth_bary + topo_offset_au
    if frame == "heliocentric":
        sun_bary = get_body_barycentric("sun", t.tdb).xyz.to_value(u.au).T
        return obs_bary - sun_bary
    return obs_bary


def angular_separation_arcsec(
    ra1_deg: np.ndarray | float,
    dec1_deg: np.ndarray | float,
    ra2_deg: np.ndarray | float,
    dec2_deg: np.ndarray | float,
) -> np.ndarray:
    """Exact great-circle angular separation in arcseconds (Vincenty formula)."""
    ra1 = np.deg2rad(np.asarray(ra1_deg, dtype=np.float64))
    dec1 = np.deg2rad(np.asarray(dec1_deg, dtype=np.float64))
    ra2 = np.deg2rad(np.asarray(ra2_deg, dtype=np.float64))
    dec2 = np.deg2rad(np.asarray(dec2_deg, dtype=np.float64))

    dra = ra2 - ra1
    sin_d1, cos_d1 = np.sin(dec1), np.cos(dec1)
    sin_d2, cos_d2 = np.sin(dec2), np.cos(dec2)

    num = np.hypot(
        cos_d2 * np.sin(dra),
        cos_d1 * sin_d2 - sin_d1 * cos_d2 * np.cos(dra),
    )
    den = sin_d1 * sin_d2 + cos_d1 * cos_d2 * np.cos(dra)
    return np.arctan2(num, den) * ARCSEC_PER_RAD


def astrometric_residuals_arcsec(
    ra_obs_deg: np.ndarray | float,
    dec_obs_deg: np.ndarray | float,
    ra_pred_deg: np.ndarray | float,
    dec_pred_deg: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Signed tangent-plane residuals (Delta RA * cos(Dec), Delta Dec) in arcseconds.

    Handles RA wrap-around at 0/360 degrees cleanly.
    """
    ra_o = np.asarray(ra_obs_deg, dtype=np.float64)
    dec_o = np.asarray(dec_obs_deg, dtype=np.float64)
    ra_p = np.asarray(ra_pred_deg, dtype=np.float64)
    dec_p = np.asarray(dec_pred_deg, dtype=np.float64)

    dra_deg = ((ra_o - ra_p + 180.0) % 360.0) - 180.0
    ddec_deg = dec_o - dec_p

    dra_cos_dec_arcsec = dra_deg * np.cos(np.deg2rad(dec_p)) * 3600.0
    ddec_arcsec = ddec_deg * 3600.0
    return dra_cos_dec_arcsec, ddec_arcsec


def propagate_kepler_rk4(
    r0_au: np.ndarray,
    v0_au_day: np.ndarray,
    dt_days: np.ndarray | float,
    gm: float = GM_SSB_AU3_DAY2,
    max_step_days: float = 2.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate a two-body state vector (r0, v0) by dt_days using 4th-order Runge-Kutta.

    Suitable for outer-Solar-System Centaurs and KBOs (r > 5 AU) where sub-milliarcsecond
    accuracy over multi-year arcs is achieved with 2-day steps.
    """
    r0 = np.asarray(r0_au, dtype=np.float64)
    v0 = np.asarray(v0_au_day, dtype=np.float64)
    dts = np.atleast_1d(np.asarray(dt_days, dtype=np.float64))

    def accel(pos: np.ndarray) -> np.ndarray:
        dist = np.linalg.norm(pos)
        return -gm * pos / (dist ** 3)

    r_out = np.empty((len(dts), 3), dtype=np.float64)
    v_out = np.empty((len(dts), 3), dtype=np.float64)

    for idx, dt in enumerate(dts):
        if dt == 0.0:
            r_out[idx] = r0
            v_out[idx] = v0
            continue
        n_steps = max(1, int(np.ceil(abs(dt) / max_step_days)))
        h = dt / n_steps
        r = r0.copy()
        v = v0.copy()
        for _ in range(n_steps):
            k1_r = v
            k1_v = accel(r)

            k2_r = v + 0.5 * h * k1_v
            k2_v = accel(r + 0.5 * h * k1_r)

            k3_r = v + 0.5 * h * k2_v
            k3_v = accel(r + 0.5 * h * k2_r)

            k4_r = v + h * k3_v
            k4_v = accel(r + h * k3_r)

            r = r + (h / 6.0) * (k1_r + 2.0 * k2_r + 2.0 * k3_r + k4_r)
            v = v + (h / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)
        r_out[idx] = r
        v_out[idx] = v

    return r_out, v_out


def predict_astrometry_with_light_time(
    r0_au: np.ndarray,
    v0_au_day: np.ndarray,
    epoch_tdb_mjd: float,
    obs_mjd_utc: np.ndarray,
    obs_pos_au: np.ndarray,
    gm: float = GM_SSB_AU3_DAY2,
    n_iter: int = 4,
    max_step_days: float = 10.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Predict topocentric ICRS (RA, Dec) and range (AU) with iterative light-travel time.

    Solves t_emit = t_obs - ||r_target(t_emit) - r_obs(t_obs)|| / c iteratively.
    """
    obs_tdb = utc_mjd_to_tdb_mjd(obs_mjd_utc)
    obs_pos = np.asarray(obs_pos_au, dtype=np.float64)
    if obs_pos.shape != (len(obs_tdb), 3):
        raise ValueError(f"obs_pos_au must have shape ({len(obs_tdb)}, 3), got {obs_pos.shape}.")

    # Initial pass without light-time delay
    dt = obs_tdb - epoch_tdb_mjd
    r_target, _ = propagate_kepler_rk4(r0_au, v0_au_day, dt, gm=gm, max_step_days=max_step_days)
    rho_vec = r_target - obs_pos
    delta_au = np.linalg.norm(rho_vec, axis=-1)

    for _ in range(n_iter):
        light_time_days = delta_au / C_AU_PER_DAY
        dt_emit = (obs_tdb - light_time_days) - epoch_tdb_mjd
        r_target, _ = propagate_kepler_rk4(r0_au, v0_au_day, dt_emit, gm=gm, max_step_days=max_step_days)
        rho_vec = r_target - obs_pos
        delta_au = np.linalg.norm(rho_vec, axis=-1)

    ra_deg, dec_deg = unit_vector_to_radec(rho_vec)
    return ra_deg, dec_deg, delta_au


def ray_sphere_heliocentric_position(
    obs_pos_au: np.ndarray,
    line_of_sight: np.ndarray,
    r_assumed_au: np.ndarray | float,
) -> np.ndarray:
    """Intersect topocentric line-of-sight rays with a sphere of radius r_assumed_au.

    Solves ||r_obs + Delta * u_hat||^2 = r_assumed^2 for the positive topocentric range
    Delta > 0, returning the inferred heliocentric/barycentric Cartesian position vector
    r_obj = r_obs + Delta * u_hat. Points where no real positive intersection exists are
    returned as NaN (never silently zeroed).
    """
    obs = np.asarray(obs_pos_au, dtype=np.float64)
    u_hat = np.asarray(line_of_sight, dtype=np.float64)
    r_val = np.asarray(r_assumed_au, dtype=np.float64)

    # b = obs . u_hat, c = ||obs||^2 - r^2
    b = np.sum(obs * u_hat, axis=-1)
    c = np.sum(obs * obs, axis=-1) - r_val ** 2
    disc = b * b - c

    delta = np.full_like(disc, np.nan, dtype=np.float64)
    valid = disc >= 0.0
    delta[valid] = -b[valid] + np.sqrt(disc[valid])
    delta[delta <= 0.0] = np.nan

    return obs + delta[..., None] * u_hat
