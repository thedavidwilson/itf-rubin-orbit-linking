"""Solar System astrometry, topocentric observer positions, and REBOUND orbit propagation.

Reuses battle-tested astronomy libraries rather than hand-rolled physics:
- ``astropy.coordinates`` & ``astropy.time`` for ICRS/BarycentricMeanEcliptic frame
  rotations, exact spherical separations and tangent-plane offsets, UTC/TDB time
  conversion, and WGS84 topocentric observer ephemerides.
- ``rebound`` (IAS15 15th-order Gauss-Radau integrator) for barycentric orbital
  propagation with iterative light-travel time correction.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

from astropy.constants import au as ASTROPY_AU, c as ASTROPY_C
from astropy.coordinates import (
    BarycentricMeanEcliptic,
    CartesianRepresentation,
    EarthLocation,
    GCRS,
    ICRS,
    SkyCoord,
    UnitSphericalRepresentation,
    angular_separation as astropy_angular_separation,
    get_body_barycentric,
    get_body_barycentric_posvel,
)
from astropy.time import Time
import astropy.units as u
import numpy as np
import rebound

# Exact IAU 2012 speed of light in AU / day derived from astropy.constants
C_AU_PER_DAY: float = float((ASTROPY_C / ASTROPY_AU).to_value(1 / u.day))

# Heliocentric gravitational parameter GM_sun (AU^3 / day^2, IAU 2015 nominal)
GM_SUN_AU3_DAY2: float = 2.959122082855911e-4
# Solar System Barycenter total GM (Sun + planets) for outer-Solar-System TNOs
GM_SSB_AU3_DAY2: float = 2.963092748799319e-4

ARCSEC_PER_RAD: float = float((1.0 * u.rad).to_value(u.arcsec))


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
    """Convert ICRS (RA, Dec) in degrees to Cartesian unit vector(s) via Astropy."""
    rep = UnitSphericalRepresentation(
        lon=np.asarray(ra_deg, dtype=np.float64) * u.deg,
        lat=np.asarray(dec_deg, dtype=np.float64) * u.deg,
    ).to_cartesian()
    xyz = np.asarray(rep.xyz.value, dtype=np.float64)
    return np.moveaxis(xyz, 0, -1)


def unit_vector_to_radec(vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert Cartesian vector(s) of shape (..., 3) to ICRS (RA, Dec) in degrees via Astropy."""
    v = np.asarray(vec, dtype=np.float64)
    norm = np.linalg.norm(v, axis=-1)
    if np.any(norm <= 0.0):
        raise ValueError("Cannot convert zero-length vector to (RA, Dec).")
    rep = CartesianRepresentation(v[..., 0], v[..., 1], v[..., 2])
    sph = rep.represent_as(UnitSphericalRepresentation)
    ra = np.asarray(sph.lon.to_value(u.deg), dtype=np.float64) % 360.0
    dec = np.asarray(sph.lat.to_value(u.deg), dtype=np.float64)
    return ra, dec


def equatorial_to_ecliptic(vec_eq: np.ndarray) -> np.ndarray:
    """Transform ICRS equatorial Cartesian vector(s) to BarycentricMeanEcliptic via Astropy."""
    v = np.asarray(vec_eq, dtype=np.float64)
    coord = ICRS(CartesianRepresentation(v[..., 0] * u.au, v[..., 1] * u.au, v[..., 2] * u.au))
    ecl = coord.transform_to(BarycentricMeanEcliptic())
    xyz = np.asarray(ecl.cartesian.xyz.to_value(u.au), dtype=np.float64)
    return np.moveaxis(xyz, 0, -1)


def ecliptic_to_equatorial(vec_ecl: np.ndarray) -> np.ndarray:
    """Transform BarycentricMeanEcliptic Cartesian vector(s) back to ICRS via Astropy."""
    v = np.asarray(vec_ecl, dtype=np.float64)
    coord = BarycentricMeanEcliptic(
        CartesianRepresentation(v[..., 0] * u.au, v[..., 1] * u.au, v[..., 2] * u.au)
    )
    eq = coord.transform_to(ICRS())
    xyz = np.asarray(eq.cartesian.xyz.to_value(u.au), dtype=np.float64)
    return np.moveaxis(xyz, 0, -1)


def observer_barycentric_pos_au(
    mjd_utc: np.ndarray | float,
    station_code: str = "X05",
    frame: str = "barycentric",
) -> np.ndarray:
    """Compute topocentric observer Cartesian position in ICRS AU via Astropy."""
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
        gcrs_coord = loc.get_itrs(obstime=t).transform_to(GCRS(obstime=t))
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
    """Exact great-circle angular separation in arcseconds via ``astropy.coordinates``."""
    sep_rad = astropy_angular_separation(
        np.deg2rad(np.asarray(ra1_deg, dtype=np.float64)),
        np.deg2rad(np.asarray(dec1_deg, dtype=np.float64)),
        np.deg2rad(np.asarray(ra2_deg, dtype=np.float64)),
        np.deg2rad(np.asarray(dec2_deg, dtype=np.float64)),
    )
    return np.asarray(sep_rad, dtype=np.float64) * ARCSEC_PER_RAD


def astrometric_residuals_arcsec(
    ra_obs_deg: np.ndarray | float,
    dec_obs_deg: np.ndarray | float,
    ra_pred_deg: np.ndarray | float,
    dec_pred_deg: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Signed tangent-plane residuals (Delta RA * cos(Dec), Delta Dec) via Astropy SkyCoord."""
    c_pred = SkyCoord(
        ra=np.asarray(ra_pred_deg, dtype=np.float64) * u.deg,
        dec=np.asarray(dec_pred_deg, dtype=np.float64) * u.deg,
        frame="icrs",
    )
    c_obs = SkyCoord(
        ra=np.asarray(ra_obs_deg, dtype=np.float64) * u.deg,
        dec=np.asarray(dec_obs_deg, dtype=np.float64) * u.deg,
        frame="icrs",
    )
    dra_cos_dec, ddec = c_pred.spherical_offsets_to(c_obs)
    return (
        np.asarray(dra_cos_dec.to_value(u.arcsec), dtype=np.float64),
        np.asarray(ddec.to_value(u.arcsec), dtype=np.float64),
    )


def propagate_orbit_rebound(
    r0_au: np.ndarray,
    v0_au_day: np.ndarray,
    dt_days: np.ndarray | float,
    gm: float = GM_SSB_AU3_DAY2,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate a barycentric state vector (r0, v0) using REBOUND's IAS15 integrator.

    Integrates forward and backward from ``dt = 0`` in sorted order using REBOUND's
    15th-order Gauss-Radau adaptive integrator (machine-precision energy conservation).
    """
    r0 = np.asarray(r0_au, dtype=np.float64)
    v0 = np.asarray(v0_au_day, dtype=np.float64)
    dts = np.atleast_1d(np.asarray(dt_days, dtype=np.float64))

    r_out = np.empty((len(dts), 3), dtype=np.float64)
    v_out = np.empty((len(dts), 3), dtype=np.float64)

    def _make_sim() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = gm
        sim.integrator = "ias15"
        sim.add(m=1.0)
        sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=float(r0[2]), vx=float(v0[0]), vy=float(v0[1]), vz=float(v0[2]))
        return sim

    # Handle zero, positive, and negative time offsets separately to avoid reversing IAS15 mid-run
    zero_idx = np.nonzero(dts == 0.0)[0]
    for idx in zero_idx:
        r_out[idx] = r0
        v_out[idx] = v0

    pos_idx = np.nonzero(dts > 0.0)[0]
    if len(pos_idx) > 0:
        order = pos_idx[np.argsort(dts[pos_idx])]
        sim = _make_sim()
        for idx in order:
            sim.integrate(float(dts[idx]), exact_finish_time=1)
            p = sim.particles[1]
            r_out[idx] = (p.x, p.y, p.z)
            v_out[idx] = (p.vx, p.vy, p.vz)

    neg_idx = np.nonzero(dts < 0.0)[0]
    if len(neg_idx) > 0:
        order = neg_idx[np.argsort(-dts[neg_idx])]  # integrate from 0 toward more negative times
        sim = _make_sim()
        for idx in order:
            sim.integrate(float(dts[idx]), exact_finish_time=1)
            p = sim.particles[1]
            r_out[idx] = (p.x, p.y, p.z)
            v_out[idx] = (p.vx, p.vy, p.vz)

    return r_out, v_out


# IAU 2015 reciprocal solar-to-planet mass ratios (Sun + 8 major planets for REBOUND N-body)
PLANET_MASSES_MSUN: Mapping[str, float] = {
    "mercury": 1.0 / 6_023_600.0,
    "venus": 1.0 / 408_523.71,
    "earth": 1.0 / 328_900.56,  # Earth-Moon barycenter mass ratio
    "mars": 1.0 / 3_098_708.0,
    "jupiter": 1.0 / 1_047.3486,
    "saturn": 1.0 / 3_497.898,
    "uranus": 1.0 / 22_902.98,
    "neptune": 1.0 / 19_412.24,
}


def propagate_orbit_rebound_nbody(
    r0_au: np.ndarray,
    v0_au_day: np.ndarray,
    epoch_tdb_mjd: float,
    dt_days: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate a barycentric ICRS state vector with full Sun + 8-planet N-body gravity.

    Initializes the Sun and all 8 major planets from ``astropy.coordinates.get_body_barycentric_posvel``
    at ``epoch_tdb_mjd`` and integrates the massless test particle with REBOUND's IAS15
    15th-order Gauss-Radau adaptive integrator.
    """
    r0 = np.asarray(r0_au, dtype=np.float64)
    v0 = np.asarray(v0_au_day, dtype=np.float64)
    dts = np.atleast_1d(np.asarray(dt_days, dtype=np.float64))

    t_ep = Time(float(epoch_tdb_mjd), format="mjd", scale="tdb")
    body_states: list[tuple[float, np.ndarray, np.ndarray]] = []
    sun_p, sun_v = get_body_barycentric_posvel("sun", t_ep)
    body_states.append(
        (1.0, sun_p.xyz.to_value(u.au), sun_v.xyz.to_value(u.au / u.day))
    )
    for name, mass in PLANET_MASSES_MSUN.items():
        bp, bv = get_body_barycentric_posvel(name, t_ep)
        body_states.append(
            (mass, bp.xyz.to_value(u.au), bv.xyz.to_value(u.au / u.day))
        )

    def _make_nbody_sim() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = GM_SUN_AU3_DAY2
        sim.integrator = "ias15"
        for m, pos, vel in body_states:
            sim.add(
                m=m,
                x=float(pos[0]), y=float(pos[1]), z=float(pos[2]),
                vx=float(vel[0]), vy=float(vel[1]), vz=float(vel[2]),
            )
        sim.add(
            m=0.0,
            x=float(r0[0]), y=float(r0[1]), z=float(r0[2]),
            vx=float(v0[0]), vy=float(v0[1]), vz=float(v0[2]),
        )
        return sim

    test_idx = len(body_states)
    r_out = np.empty((len(dts), 3), dtype=np.float64)
    v_out = np.empty((len(dts), 3), dtype=np.float64)

    for idx in np.nonzero(dts == 0.0)[0]:
        r_out[idx] = r0
        v_out[idx] = v0

    pos_idx = np.nonzero(dts > 0.0)[0]
    if len(pos_idx) > 0:
        order = pos_idx[np.argsort(dts[pos_idx])]
        sim = _make_nbody_sim()
        for idx in order:
            sim.integrate(float(dts[idx]), exact_finish_time=1)
            p = sim.particles[test_idx]
            r_out[idx] = (p.x, p.y, p.z)
            v_out[idx] = (p.vx, p.vy, p.vz)

    neg_idx = np.nonzero(dts < 0.0)[0]
    if len(neg_idx) > 0:
        order = neg_idx[np.argsort(-dts[neg_idx])]
        sim = _make_nbody_sim()
        for idx in order:
            sim.integrate(float(dts[idx]), exact_finish_time=1)
            p = sim.particles[test_idx]
            r_out[idx] = (p.x, p.y, p.z)
            v_out[idx] = (p.vx, p.vy, p.vz)

    return r_out, v_out


def predict_astrometry_with_light_time(
    r0_au: np.ndarray,
    v0_au_day: np.ndarray,
    epoch_tdb_mjd: float,
    obs_mjd_utc: np.ndarray,
    obs_pos_au: np.ndarray,
    gm: float = GM_SSB_AU3_DAY2,
    n_iter: int = 4,
    nbody: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Predict topocentric ICRS (RA, Dec) and range (AU) with iterative light-travel time.

    Uses REBOUND (IAS15) in either barycentric two-body (``nbody=False``) or full
    Sun + 8-planet N-body mode (``nbody=True``), iteratively solving
    ``t_emit = t_obs - ||r_target(t_emit) - r_obs(t_obs)|| / c``.
    """
    obs_tdb = utc_mjd_to_tdb_mjd(obs_mjd_utc)
    obs_pos = np.asarray(obs_pos_au, dtype=np.float64)
    if obs_pos.shape != (len(obs_tdb), 3):
        raise ValueError(f"obs_pos_au must have shape ({len(obs_tdb)}, 3), got {obs_pos.shape}.")

    def _prop(dt_arr: np.ndarray) -> np.ndarray:
        if nbody:
            rt, _ = propagate_orbit_rebound_nbody(r0_au, v0_au_day, epoch_tdb_mjd, dt_arr)
            return rt
        rt, _ = propagate_orbit_rebound(r0_au, v0_au_day, dt_arr, gm=gm)
        return rt

    dt = obs_tdb - epoch_tdb_mjd
    r_target = _prop(dt)
    rho_vec = r_target - obs_pos
    delta_au = np.linalg.norm(rho_vec, axis=-1)

    for _ in range(n_iter):
        light_time_days = delta_au / C_AU_PER_DAY
        dt_emit = (obs_tdb - light_time_days) - epoch_tdb_mjd
        r_target = _prop(dt_emit)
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
    Delta > 0. Points where no real positive intersection exists return NaN.
    """
    obs = np.asarray(obs_pos_au, dtype=np.float64)
    u_hat = np.asarray(line_of_sight, dtype=np.float64)
    r_val = np.asarray(r_assumed_au, dtype=np.float64)

    b = np.sum(obs * u_hat, axis=-1)
    c = np.sum(obs * obs, axis=-1) - r_val ** 2
    disc = b * b - c

    delta = np.full_like(disc, np.nan, dtype=np.float64)
    valid = disc >= 0.0
    delta[valid] = -b[valid] + np.sqrt(disc[valid])
    delta[delta <= 0.0] = np.nan

    return obs + delta[..., None] * u_hat
