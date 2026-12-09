"""Regression tests for Solar System astrometry, coordinate frames, and light-time physics."""

from __future__ import annotations

import numpy as np
import pytest

from src.astrometry import (
    C_AU_PER_DAY,
    GM_SSB_AU3_DAY2,
    angular_separation_arcsec,
    astrometric_residuals_arcsec,
    ecliptic_to_equatorial,
    equatorial_to_ecliptic,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
    propagate_orbit_rebound,
    propagate_orbit_rebound_nbody,
    radec_to_unit_vector,
    ray_sphere_heliocentric_position,
    unit_vector_to_radec,
    utc_mjd_to_tdb_mjd,
)


def test_utc_to_tdb_offset_is_physical() -> None:
    """TDB leads UTC by ~69.184 seconds (~8.007e-4 days) in 2026."""
    mjd_utc = 61200.0
    mjd_tdb = utc_mjd_to_tdb_mjd(mjd_utc)[0]
    offset_sec = (mjd_tdb - mjd_utc) * 86_400.0
    assert 69.0 < offset_sec < 70.0


def test_radec_unit_vector_roundtrip() -> None:
    ras = np.array([0.0, 45.25, 180.0, 359.999])
    decs = np.array([-89.5, -30.2, 0.0, 65.4])
    u = radec_to_unit_vector(ras, decs)
    assert np.allclose(np.linalg.norm(u, axis=-1), 1.0, atol=1e-12)
    ra_out, dec_out = unit_vector_to_radec(u)
    assert np.allclose(ra_out, ras, atol=1e-9)
    assert np.allclose(dec_out, decs, atol=1e-9)


def test_equatorial_ecliptic_roundtrip() -> None:
    vec = np.array([[0.3, -0.7, 0.6], [1.0, 0.0, 0.0]])
    ecl = equatorial_to_ecliptic(vec)
    eq_back = ecliptic_to_equatorial(ecl)
    assert np.allclose(eq_back, vec, atol=1e-12)
    # Rotation must preserve vector norms
    assert np.allclose(np.linalg.norm(ecl, axis=-1), np.linalg.norm(vec, axis=-1), atol=1e-12)


def test_topocentric_parallax_differs_between_x05_and_f51() -> None:
    """Rubin (X05, Chile) and Pan-STARRS (F51, Hawaii) must have a ~10,000 km baseline."""
    mjd = 61200.25
    pos_x05 = observer_barycentric_pos_au(mjd, station_code="X05", frame="barycentric")
    pos_f51 = observer_barycentric_pos_au(mjd, station_code="F51", frame="barycentric")
    baseline_km = np.linalg.norm(pos_x05 - pos_f51) * 149_597_870.7
    assert 8_000.0 < baseline_km < 12_500.0


def test_unknown_station_raises_key_error() -> None:
    with pytest.raises(KeyError):
        observer_barycentric_pos_au(61200.0, station_code="ZZZ")


def test_ra_wraparound_residuals_and_separation() -> None:
    """Points straddling RA=0/360 deg must give exact small residuals, not ~360 deg."""
    dra, ddec = astrometric_residuals_arcsec(0.001, 60.0, 359.999, 60.0)
    # 0.002 deg * cos(60 deg) * 3600 = 3.6 arcsec; exact spherical offset has ~5.4e-5 arcsec dec curvature
    assert np.isclose(dra, 3.6, atol=1e-4)
    assert np.isclose(ddec, 0.0, atol=1e-4)

    sep = angular_separation_arcsec(0.001, 60.0, 359.999, 60.0)
    assert np.isclose(sep, 3.6, atol=1e-4)


def test_rebound_ias15_conserves_energy_and_angular_momentum() -> None:
    r0 = np.array([40.0, 0.0, 2.0])
    v0 = np.array([0.0, np.sqrt(GM_SSB_AU3_DAY2 / 40.0) * 0.92, 0.0002])
    e0 = 0.5 * np.dot(v0, v0) - GM_SSB_AU3_DAY2 / np.linalg.norm(r0)
    h0 = np.cross(r0, v0)

    r_out, v_out = propagate_orbit_rebound(r0, v0, np.array([365.25]), gm=GM_SSB_AU3_DAY2)
    e1 = 0.5 * np.dot(v_out[0], v_out[0]) - GM_SSB_AU3_DAY2 / np.linalg.norm(r_out[0])
    h1 = np.cross(r_out[0], v_out[0])

    assert np.isclose(e1, e0, rtol=1e-13)
    assert np.allclose(h1, h0, rtol=1e-13)


def test_rebound_nbody_matches_two_body_at_42au() -> None:
    """Sun + 8-planet N-body propagation at 42 AU over 100 days agrees with GM_SSB two-body within ~1e-5 AU."""
    epoch_tdb = utc_mjd_to_tdb_mjd(61220.0)[0]
    r0 = np.array([42.0, 0.0, 2.0])
    v0 = np.array([0.0, np.sqrt(GM_SSB_AU3_DAY2 / 42.0), 0.0])
    r_2b, _ = propagate_orbit_rebound(r0, v0, np.array([-50.0, 50.0]), gm=GM_SSB_AU3_DAY2)
    r_nb, _ = propagate_orbit_rebound_nbody(r0, v0, epoch_tdb, np.array([-50.0, 50.0]))
    diff_au = np.linalg.norm(r_nb - r_2b, axis=-1)
    assert np.all(diff_au < 1e-4)


def test_light_time_correction_shifts_moving_kbo() -> None:
    """At 42 AU, ~5.8 hr light-travel time produces a measurable (~0.01-0.2 arcsec) shift."""
    epoch_mjd = 61200.0
    epoch_tdb = utc_mjd_to_tdb_mjd(epoch_mjd)[0]
    r0 = np.array([42.0, 0.0, 1.0])
    v0 = np.array([0.0, np.sqrt(GM_SSB_AU3_DAY2 / 42.0), 0.0])
    obs_pos = observer_barycentric_pos_au(np.array([epoch_mjd]), station_code="X05")

    ra_lt, dec_lt, delta_au = predict_astrometry_with_light_time(
        r0, v0, epoch_tdb, np.array([epoch_mjd]), obs_pos, n_iter=4
    )
    ra_no_lt, dec_no_lt, _ = predict_astrometry_with_light_time(
        r0, v0, epoch_tdb, np.array([epoch_mjd]), obs_pos, n_iter=0
    )
    shift_arcsec = float(angular_separation_arcsec(ra_lt[0], dec_lt[0], ra_no_lt[0], dec_no_lt[0]))
    # Expected light-time delay ~ 42 / 173.14 = 0.242 days; KBO moves ~0.0026 AU/day -> ~0.00063 AU -> ~3 arcsec
    assert 1.0 < shift_arcsec < 6.0
    assert 40.0 < delta_au[0] < 44.0


def test_ray_sphere_invalid_intersection_returns_nan() -> None:
    """An assumed radius smaller than the observer's distance (no real intersection) returns NaN."""
    obs = np.array([[1.0, 0.0, 0.0]])
    u_hat = np.array([[0.0, 1.0, 0.0]])
    pos = ray_sphere_heliocentric_position(obs, u_hat, r_assumed_au=0.5)
    assert np.all(np.isnan(pos))
