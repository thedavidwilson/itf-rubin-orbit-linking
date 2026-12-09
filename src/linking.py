"""Heliocentric orbit-plane linking for slow outer-Solar-System tracklets.

Projects topocentric astrometric detections (from MPC ITF and Rubin X05 orphan alerts)
onto a grid of assumed heliocentric/barycentric distances r0 and radial velocities rdot0
to remove Earth's parallactic reflex motion, then links multi-night tracklets in the
co-moving gnomonic tangent plane and refines candidate orbits via two-body least squares.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from src.astrometry import (
    ARCSEC_PER_RAD,
    GM_SSB_AU3_DAY2,
    angular_separation_arcsec,
    astrometric_residuals_arcsec,
    equatorial_to_ecliptic,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
    radec_to_unit_vector,
    ray_sphere_heliocentric_position,
    unit_vector_to_radec,
    utc_mjd_to_tdb_mjd,
)


@dataclass(frozen=True)
class CandidateLinkage:
    """A candidate multi-night linkage recovered by heliocentric orbit-plane linking."""

    linkage_id: str
    detection_ids: tuple[str, ...]
    n_detections: int
    n_nights: int
    arc_days: float
    r_init_au: float
    rms_arcsec: float
    max_resid_arcsec: float
    epoch_tdb_mjd: float
    r0_au: tuple[float, float, float]
    v0_au_day: tuple[float, float, float]
    mean_rate_arcsec_hr: float


def compute_observer_positions(df: pd.DataFrame, frame: str = "barycentric") -> np.ndarray:
    """Compute (N, 3) observer Cartesian positions in AU grouped by MPC station code."""
    if len(df) == 0:
        return np.empty((0, 3), dtype=np.float64)

    pos = np.full((len(df), 3), np.nan, dtype=np.float64)
    for stn, grp in df.groupby("stn", sort=False):
        idx = grp.index.to_numpy()
        # Map DataFrame index to positional row indices
        row_pos = df.index.get_indexer(idx)
        pos[row_pos] = observer_barycentric_pos_au(
            grp["mjd_utc"].to_numpy(dtype=np.float64),
            station_code=str(stn),
            frame=frame,
        )
    return pos


def gnomonic_project(
    unit_vecs: np.ndarray,
    ref_vec: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Project unit vectors onto a gnomonic tangent plane centered on ``ref_vec``.

    Returns (theta_x_arcsec, theta_y_arcsec). Points in the opposite hemisphere
    (dot product <= 0) return NaN.
    """
    ref = np.asarray(ref_vec, dtype=np.float64)
    ref = ref / np.linalg.norm(ref)

    # Construct orthonormal tangent basis (e_east, e_north)
    z_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    if abs(np.dot(ref, z_axis)) > 0.999:
        z_axis = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    e_x = np.cross(z_axis, ref)
    e_x = e_x / np.linalg.norm(e_x)
    e_y = np.cross(ref, e_x)

    u = np.asarray(unit_vecs, dtype=np.float64)
    denom = u @ ref
    valid = denom > 0.0

    tx = np.full(len(u), np.nan, dtype=np.float64)
    ty = np.full(len(u), np.nan, dtype=np.float64)
    tx[valid] = ((u[valid] @ e_x) / denom[valid]) * ARCSEC_PER_RAD
    ty[valid] = ((u[valid] @ e_y) / denom[valid]) * ARCSEC_PER_RAD
    return tx, ty


def build_intra_night_tracklets(
    detections: pd.DataFrame,
    max_dt_hours: float = 3.0,
    min_rate_arcsec_hr: float = 0.5,
    max_rate_arcsec_hr: float = 15.0,
) -> pd.DataFrame:
    """Group same-night detections into slow-moving outer-Solar-System tracklets.

    Targets Centaurs and KBOs moving at ~1-5 arcsec/hr (configurable via
    ``min_rate_arcsec_hr`` and ``max_rate_arcsec_hr``).
    """
    required = {"det_id", "mjd_utc", "ra_deg", "dec_deg", "stn"}
    missing = required - set(detections.columns)
    if missing:
        raise ValueError(f"detections DataFrame missing columns: {sorted(missing)}")

    df = detections.sort_values("mjd_utc").reset_index(drop=True)
    n = len(df)
    used = np.zeros(n, dtype=bool)
    tracklet_rows: list[dict[str, object]] = []
    trk_counter = 0

    mjds = df["mjd_utc"].to_numpy(dtype=np.float64)
    ras = df["ra_deg"].to_numpy(dtype=np.float64)
    decs = df["dec_deg"].to_numpy(dtype=np.float64)
    stns = df["stn"].astype(str).to_numpy()
    det_ids = df["det_id"].astype(str).to_numpy()

    for i in range(n):
        if used[i]:
            continue
        # Search subsequent detections within max_dt_hours at the same station
        dt_hr = (mjds[i + 1 :] - mjds[i]) * 24.0
        cand_mask = (dt_hr > 1e-4) & (dt_hr <= max_dt_hours) & (stns[i + 1 :] == stns[i]) & (~used[i + 1 :])
        cand_indices = np.nonzero(cand_mask)[0] + (i + 1)
        if len(cand_indices) == 0:
            continue

        seps = angular_separation_arcsec(ras[i], decs[i], ras[cand_indices], decs[cand_indices])
        rates = seps / ((mjds[cand_indices] - mjds[i]) * 24.0)
        good = (rates >= min_rate_arcsec_hr) & (rates <= max_rate_arcsec_hr)
        if not np.any(good):
            continue

        members = [i] + cand_indices[good].tolist()
        for m in members:
            used[m] = True

        trk_counter += 1
        span_hr = (mjds[members[-1]] - mjds[members[0]]) * 24.0
        total_sep = float(angular_separation_arcsec(ras[members[0]], decs[members[0]], ras[members[-1]], decs[members[-1]]))
        mean_rate = total_sep / span_hr if span_hr > 0.0 else float("nan")

        # Compute spherical centroid via unit-vector mean to avoid RA 0/360 wrap-around bugs
        mean_u = np.mean(radec_to_unit_vector(ras[members], decs[members]), axis=0)
        ra_mid_val, dec_mid_val = unit_vector_to_radec(mean_u)

        tracklet_rows.append(
            {
                "trk_id": f"TRK{trk_counter:05d}",
                "det_ids": tuple(det_ids[m] for m in members),
                "n_det": len(members),
                "mjd_mid": float(np.mean(mjds[members])),
                "ra_mid": float(ra_mid_val),
                "dec_mid": float(dec_mid_val),
                "stn": str(stns[i]),
                "rate_arcsec_hr": mean_rate,
            }
        )

    return pd.DataFrame(tracklet_rows)


def fit_barycentric_orbit(
    mjd_utc: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    obs_pos_au: np.ndarray,
    r_init_au: float,
    gm: float = GM_SSB_AU3_DAY2,
) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Fit a barycentric two-body state vector (r0, v0) to astrometric detections.

    Returns ``(r0_au, v0_au_day, epoch_tdb_mjd, rms_arcsec, max_resid_arcsec)``.
    """
    mjd = np.asarray(mjd_utc, dtype=np.float64)
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    obs = np.asarray(obs_pos_au, dtype=np.float64)

    tdb = utc_mjd_to_tdb_mjd(mjd)
    epoch_tdb = float(np.mean(tdb))

    # Initialize state vector from ray-sphere intersection at r_init_au
    u_hat = radec_to_unit_vector(ra, dec)
    r_pts = ray_sphere_heliocentric_position(obs, u_hat, r_init_au)
    if np.any(~np.isfinite(r_pts)):
        raise ValueError("Initial ray-sphere intersection produced non-finite positions.")

    dt = tdb - epoch_tdb
    # Linear fit for initial r0, v0
    design = np.column_stack([np.ones_like(dt), dt])
    coeffs, _, _, _ = np.linalg.lstsq(design, r_pts, rcond=None)
    r0_guess = coeffs[0]
    v0_guess = coeffs[1]
    x0 = np.concatenate([r0_guess, v0_guess])

    def residual_fn(x: np.ndarray) -> np.ndarray:
        r_vec = x[:3]
        v_vec = x[3:]
        ra_p, dec_p, _ = predict_astrometry_with_light_time(
            r_vec, v_vec, epoch_tdb, mjd, obs, gm=gm, n_iter=2
        )
        dra, ddec = astrometric_residuals_arcsec(ra, dec, ra_p, dec_p)
        return np.concatenate([dra, ddec])

    res = least_squares(residual_fn, x0, method="lm", max_nfev=60)
    r_fit = res.x[:3]
    v_fit = res.x[3:]

    ra_p, dec_p, _ = predict_astrometry_with_light_time(
        r_fit, v_fit, epoch_tdb, mjd, obs, gm=gm, n_iter=4
    )
    sep = angular_separation_arcsec(ra, dec, ra_p, dec_p)
    rms = float(np.sqrt(np.mean(sep ** 2)))
    max_resid = float(np.max(sep))
    return r_fit, v_fit, epoch_tdb, rms, max_resid


def link_heliocentric_tracklets(
    detections: pd.DataFrame,
    r_grid_au: Sequence[float] = (15.0, 25.0, 35.0, 45.0, 60.0),
    rdot_grid_au_day: Sequence[float] = (-0.002, 0.0, 0.002),
    cluster_tol_arcsec: float = 120.0,
    max_orbit_rms_arcsec: float = 1.5,
    min_nights: int = 3,
    min_arc_days: float = 10.0,
    min_sky_motion_arcsec: float = 3.0,
    seed_mask: np.ndarray | None = None,
) -> list[CandidateLinkage]:
    """Link multi-night detections via heliocentric orbit-plane projection and orbit fitting.

    Parameters
    ----------
    detections : pd.DataFrame
        Must contain columns ``det_id``, ``mjd_utc``, ``ra_deg``, ``dec_deg``, ``stn``.
    r_grid_au : sequence of float
        Trial barycentric distances (AU) spanning Centaurs and KBOs.
    rdot_grid_au_day : sequence of float
        Trial radial velocity grid (AU/day).
    cluster_tol_arcsec : float
        Maximum linear-track residual in the heliocentric gnomonic plane to form a
        candidate multi-night cluster before full two-body orbit refinement.
    max_orbit_rms_arcsec : float
        Maximum accepted astrometric RMS (arcsec) after barycentric light-time orbit fit.
    min_nights : int
        Minimum distinct observing nights (integer MJD bins) required.
    min_arc_days : float
        Minimum temporal arc length (days) required for a valid linkage.
    min_sky_motion_arcsec : float
        Minimum total sky displacement (arcsec) across the arc to reject static stars/AGN.
    seed_mask : np.ndarray of bool, optional
        Boolean mask (aligned with ``detections`` before sorting, or None for all rows)
        restricting pairwise track seeding while still matching inliers across all rows.
    """
    required = {"det_id", "mjd_utc", "ra_deg", "dec_deg", "stn"}
    missing = required - set(detections.columns)
    if missing:
        raise ValueError(f"detections DataFrame missing columns: {sorted(missing)}")

    if len(detections) < min_nights:
        return []

    sort_order = np.argsort(detections["mjd_utc"].to_numpy(dtype=np.float64), kind="mergesort")
    df = detections.iloc[sort_order].reset_index(drop=True)
    if seed_mask is not None:
        seed_sorted = np.asarray(seed_mask, dtype=bool)[sort_order]
    else:
        seed_sorted = np.ones(len(df), dtype=bool)
    mjd = df["mjd_utc"].to_numpy(dtype=np.float64)
    ra = df["ra_deg"].to_numpy(dtype=np.float64)
    dec = df["dec_deg"].to_numpy(dtype=np.float64)
    mags = (
        pd.to_numeric(df["mag"], errors="coerce").to_numpy(dtype=np.float64)
        if "mag" in df.columns
        else np.full(len(df), np.nan, dtype=np.float64)
    )
    det_ids = df["det_id"].astype(str).to_numpy()
    nights = np.floor(mjd).astype(np.int64)

    obs_pos = compute_observer_positions(df, frame="barycentric")
    u_hat = radec_to_unit_vector(ra, dec)
    t0 = float(np.mean(mjd))
    dt = mjd - t0

    best_by_detset: dict[frozenset[str], CandidateLinkage] = {}

    for r0 in r_grid_au:
        for rdot0 in rdot_grid_au_day:
            r_t = r0 + rdot0 * dt
            if np.any(r_t <= 1.5):
                continue

            bary_pos = ray_sphere_heliocentric_position(obs_pos, u_hat, r_t)
            valid = np.all(np.isfinite(bary_pos), axis=-1)
            if np.sum(valid) < min_nights:
                continue

            # Transform to J2000 ecliptic unit vectors and project onto gnomonic plane
            bary_ecl = equatorial_to_ecliptic(bary_pos[valid])
            bary_unit = bary_ecl / np.linalg.norm(bary_ecl, axis=-1, keepdims=True)
            ref_vec = np.mean(bary_unit, axis=0)
            tx, ty = gnomonic_project(bary_unit, ref_vec)

            valid_idx = np.nonzero(valid)[0]
            finite = np.isfinite(tx) & np.isfinite(ty)
            valid_idx = valid_idx[finite]
            tx = tx[finite]
            ty = ty[finite]
            dt_v = dt[valid_idx]
            nights_v = nights[valid_idx]

            n_v = len(valid_idx)
            if n_v < min_nights:
                continue

            # Seed linear tracks from each seed point i paired with any later point j (span >= 2 d)
            # using vectorized NumPy filtering on barycentric angular rate (<= 180 arcsec/day).
            seed_v = np.nonzero(seed_sorted[valid_idx])[0]
            seen_clusters: set[tuple[int, ...]] = set()
            for i_raw in seed_v:
                i = int(i_raw)
                span_all = dt_v - dt_v[i]
                cand_j = np.nonzero(span_all >= 2.0)[0]
                if len(cand_j) == 0:
                    continue
                vx_all = (tx[cand_j] - tx[i]) / span_all[cand_j]
                vy_all = (ty[cand_j] - ty[i]) / span_all[cand_j]
                slow_mask = np.hypot(vx_all, vy_all) <= 180.0
                cand_j = cand_j[slow_mask]
                vx_all = vx_all[slow_mask]
                vy_all = vy_all[slow_mask]

                for j_idx, vx, vy in zip(cand_j, vx_all, vy_all):
                    pred_x = tx[i] + vx * span_all
                    pred_y = ty[i] + vy * span_all
                    resid = np.hypot(tx - pred_x, ty - pred_y)

                    inliers = np.nonzero(resid <= cluster_tol_arcsec)[0]
                    if len(inliers) < min_nights:
                        continue
                    if len(np.unique(nights_v[inliers])) < min_nights:
                        continue
                    arc = float(np.max(dt_v[inliers]) - np.min(dt_v[inliers]))
                    if arc < min_arc_days:
                        continue

                    cluster_key = tuple(sorted(valid_idx[inliers].tolist()))
                    if cluster_key in seen_clusters:
                        continue
                    seen_clusters.add(cluster_key)

                    sel = np.array(cluster_key, dtype=np.int64)
                    # Reject stationary stars/AGN with negligible total sky displacement
                    total_disp = float(
                        angular_separation_arcsec(ra[sel[0]], dec[sel[0]], ra[sel[-1]], dec[sel[-1]])
                    )
                    if total_disp < min_sky_motion_arcsec:
                        continue

                    try:
                        r_fit, v_fit, epoch_tdb, rms, max_res = fit_barycentric_orbit(
                            mjd[sel], ra[sel], dec[sel], obs_pos[sel], r_init_au=r0
                        )
                    except (ValueError, RuntimeError):
                        continue

                    if rms > max_orbit_rms_arcsec:
                        continue

                    member_ids = tuple(det_ids[sel].tolist())
                    detset = frozenset(member_ids)
                    # Estimate mean sky rate across adjacent detections
                    if len(sel) >= 2:
                        dt_hr = np.diff(mjd[sel]) * 24.0
                        seps = angular_separation_arcsec(
                            ra[sel[:-1]], dec[sel[:-1]], ra[sel[1:]], dec[sel[1:]]
                        )
                        pos_dt = dt_hr > 1e-4
                        mean_rate = float(np.median(seps[pos_dt] / dt_hr[pos_dt])) if np.any(pos_dt) else float("nan")
                    else:
                        mean_rate = float("nan")

                    cand = CandidateLinkage(
                        linkage_id="",
                        detection_ids=member_ids,
                        n_detections=len(sel),
                        n_nights=int(len(np.unique(nights[sel]))),
                        arc_days=float(mjd[sel[-1]] - mjd[sel[0]]),
                        r_init_au=float(r0),
                        rms_arcsec=rms,
                        max_resid_arcsec=max_res,
                        epoch_tdb_mjd=epoch_tdb,
                        r0_au=(float(r_fit[0]), float(r_fit[1]), float(r_fit[2])),
                        v0_au_day=(float(v_fit[0]), float(v_fit[1]), float(v_fit[2])),
                        mean_rate_arcsec_hr=mean_rate,
                    )

                    prev = best_by_detset.get(detset)
                    if prev is None or cand.rms_arcsec < prev.rms_arcsec:
                        best_by_detset[detset] = cand

    # Deduplicate proper subsets when a superset achieves comparable or better RMS
    sorted_cands = sorted(
        best_by_detset.values(),
        key=lambda c: (-c.n_detections, c.rms_arcsec),
    )
    final_cands: list[CandidateLinkage] = []
    accepted_sets: list[frozenset[str]] = []
    for cand in sorted_cands:
        cset = frozenset(cand.detection_ids)
        if any(cset.issubset(aset) for aset in accepted_sets):
            continue
        accepted_sets.append(cset)
        final_cands.append(
            CandidateLinkage(
                linkage_id=f"LNK{len(final_cands) + 1:04d}",
                detection_ids=cand.detection_ids,
                n_detections=cand.n_detections,
                n_nights=cand.n_nights,
                arc_days=cand.arc_days,
                r_init_au=cand.r_init_au,
                rms_arcsec=cand.rms_arcsec,
                max_resid_arcsec=cand.max_resid_arcsec,
                epoch_tdb_mjd=cand.epoch_tdb_mjd,
                r0_au=cand.r0_au,
                v0_au_day=cand.v0_au_day,
                mean_rate_arcsec_hr=cand.mean_rate_arcsec_hr,
            )
        )

    return final_cands


def link_heliocentric_kdtree(
    detections: pd.DataFrame,
    r_grid_au: Sequence[float] = (18.0, 30.0, 42.0, 58.0),
    max_bary_rate_arcsec_day: float | None = None,
    min_pair_span_days: float = 2.0,
    max_pair_span_days: float = 18.0,
    cluster_tol_arcsec: float = 12.0,
    max_orbit_rms_arcsec: float = 0.50,
    min_nights: int = 5,
    min_arc_days: float = 14.0,
    min_sky_motion_arcsec: float = 3.0,
    max_mag_std: float | None = None,
    max_candidates_per_grid: int = 80,
) -> list[CandidateLinkage]:
    """Fast O(N log N) KD-tree heliocentric orbit-plane linker supporting intra-Rubin seeding.

    Projects all detections (both MPC ITF tracklets and Rubin X05 orphans) into the
    barycentric ecliptic gnomonic tangent plane at each trial distance ``r0``, builds a
    per-night ``scipy.spatial.cKDTree``, seeds slow-mover pairs directly across observing
    nights (enabling Rubin-only discoveries with no prior ITF history), and refines
    multi-night tracks via REBOUND (IAS15) least squares.
    """
    required = {"det_id", "mjd_utc", "ra_deg", "dec_deg", "stn"}
    missing = required - set(detections.columns)
    if missing:
        raise ValueError(f"detections DataFrame missing columns: {sorted(missing)}")

    if len(detections) < min_nights:
        return []

    df = detections.sort_values("mjd_utc").reset_index(drop=True)
    mjd = df["mjd_utc"].to_numpy(dtype=np.float64)
    ra = df["ra_deg"].to_numpy(dtype=np.float64)
    dec = df["dec_deg"].to_numpy(dtype=np.float64)
    mags = (
        pd.to_numeric(df["mag"], errors="coerce").to_numpy(dtype=np.float64)
        if "mag" in df.columns
        else np.full(len(df), np.nan, dtype=np.float64)
    )
    det_ids = df["det_id"].astype(str).to_numpy()
    nights = np.floor(mjd).astype(np.int64)
    unique_nights = np.unique(nights)
    if len(unique_nights) < min_nights:
        return []

    obs_pos = compute_observer_positions(df, frame="barycentric")
    u_hat = radec_to_unit_vector(ra, dec)
    t0 = float(np.mean(mjd))
    dt = mjd - t0

    best_by_detset: dict[frozenset[str], CandidateLinkage] = {}

    for r0 in r_grid_au:
        bary_pos = ray_sphere_heliocentric_position(obs_pos, u_hat, r0)
        valid = np.all(np.isfinite(bary_pos), axis=-1)
        if np.sum(valid) < min_nights:
            continue

        bary_ecl = equatorial_to_ecliptic(bary_pos[valid])
        bary_unit = bary_ecl / np.linalg.norm(bary_ecl, axis=-1, keepdims=True)
        ref_vec = np.mean(bary_unit, axis=0)
        tx_v, ty_v = gnomonic_project(bary_unit, ref_vec)

        valid_idx = np.nonzero(valid)[0]
        finite = np.isfinite(tx_v) & np.isfinite(ty_v)
        valid_idx = valid_idx[finite]
        tx_v = tx_v[finite]
        ty_v = ty_v[finite]
        dt_v = dt[valid_idx]
        nights_v = nights[valid_idx]

        # Build per-night KD-trees in gnomonic (tx, ty) arcsec coordinates
        night_indices: dict[int, np.ndarray] = {}
        night_pts: dict[int, np.ndarray] = {}
        night_dt_med: dict[int, float] = {}
        night_trees: dict[int, cKDTree] = {}
        for n_val in np.unique(nights_v):
            mask = nights_v == n_val
            idx_local = np.nonzero(mask)[0]
            pts = np.column_stack([tx_v[idx_local], ty_v[idx_local]])
            night_indices[int(n_val)] = idx_local
            night_pts[int(n_val)] = pts
            night_dt_med[int(n_val)] = float(np.median(dt_v[idx_local]))
            night_trees[int(n_val)] = cKDTree(pts)

        n_list = sorted(night_indices.keys())
        if len(n_list) < min_nights:
            continue

        seen_clusters: set[tuple[int, ...]] = set()
        fitted_this_grid = 0

        # Seed across pairs of nights separated by [min_pair_span_days, max_pair_span_days]
        for a_pos in range(len(n_list)):
            na = n_list[a_pos]
            pts_a = night_pts[na]
            idx_a = night_indices[na]
            dt_a = night_dt_med[na]

            for b_pos in range(a_pos + 1, len(n_list)):
                if fitted_this_grid >= max_candidates_per_grid:
                    break
                nb = n_list[b_pos]
                span_ab = night_dt_med[nb] - dt_a
                if span_ab < min_pair_span_days or span_ab > max_pair_span_days:
                    continue

                # Physical escape-velocity barycentric angular rate bound at r0:
                # omega_esc(r0) = sqrt(2 * GM_SSB) / r0^(3/2) rad/day (with 1.15x grid margin)
                if max_bary_rate_arcsec_day is None:
                    omega_max = 1.15 * (np.sqrt(2.0 * GM_SSB_AU3_DAY2) / (r0 ** 1.5)) * ARCSEC_PER_RAD
                else:
                    omega_max = max_bary_rate_arcsec_day
                max_sep = omega_max * span_ab
                neighbors = night_trees[nb].query_ball_point(pts_a, r=max_sep)

                pair_a_list: list[int] = []
                pair_b_list: list[int] = []
                for local_a, nb_list in enumerate(neighbors):
                    if not nb_list:
                        continue
                    for local_b in nb_list:
                        pair_a_list.append(local_a)
                        pair_b_list.append(local_b)

                if not pair_a_list:
                    continue

                pa = np.asarray(pair_a_list, dtype=np.int64)
                pb = np.asarray(pair_b_list, dtype=np.int64)
                idx_a_sel = idx_a[pa]
                idx_b_sel = night_indices[nb][pb]

                # Reject stationary pairs early in gnomonic plane (< 0.5 arcsec/day barycentric? No, KBOs move ~30-140 arcsec/day in barycentric frame!)
                dt_pair = dt_v[idx_b_sel] - dt_v[idx_a_sel]
                vx = (tx_v[idx_b_sel] - tx_v[idx_a_sel]) / dt_pair
                vy = (ty_v[idx_b_sel] - ty_v[idx_a_sel]) / dt_pair

                # Vectorized multi-night KD-tree vote counting across all other nights
                other_nights = [nk for nk in n_list if nk != na and nk != nb]
                hit_counts = np.full(len(pa), 2, dtype=np.int32)
                matched_per_night: dict[int, list[list[int]]] = {}

                for nk in other_nights:
                    dt_k = night_dt_med[nk] - dt_v[idx_a_sel]
                    pred_k = np.column_stack(
                        [tx_v[idx_a_sel] + vx * dt_k, ty_v[idx_a_sel] + vy * dt_k]
                    )
                    hits_k = night_trees[nk].query_ball_point(pred_k, r=cluster_tol_arcsec)
                    matched_per_night[nk] = hits_k
                    hit_counts += np.fromiter((1 if h else 0 for h in hits_k), dtype=np.int32, count=len(hits_k))

                promising = np.nonzero(hit_counts >= min_nights)[0]
                for p_i in promising:
                    if fitted_this_grid >= max_candidates_per_grid:
                        break
                    members_local = [int(idx_a_sel[p_i]), int(idx_b_sel[p_i])]
                    for nk in other_nights:
                        hits = matched_per_night[nk][p_i]
                        if hits:
                            # Take closest single detection on night nk
                            nk_idx = night_indices[nk][hits]
                            dt_k_exact = dt_v[nk_idx] - dt_v[idx_a_sel[p_i]]
                            px = tx_v[idx_a_sel[p_i]] + vx[p_i] * dt_k_exact
                            py = ty_v[idx_a_sel[p_i]] + vy[p_i] * dt_k_exact
                            best_h = int(np.argmin(np.hypot(tx_v[nk_idx] - px, ty_v[nk_idx] - py)))
                            members_local.append(int(nk_idx[best_h]))

                    sel_global = np.sort(valid_idx[np.asarray(members_local, dtype=np.int64)])
                    if len(np.unique(nights[sel_global])) < min_nights:
                        continue
                    arc = float(mjd[sel_global[-1]] - mjd[sel_global[0]])
                    if arc < min_arc_days:
                        continue

                    cluster_key = tuple(sel_global.tolist())
                    if cluster_key in seen_clusters:
                        continue
                    seen_clusters.add(cluster_key)

                    # Reject stationary stars/AGN
                    total_disp = float(
                        angular_separation_arcsec(
                            ra[sel_global[0]], dec[sel_global[0]], ra[sel_global[-1]], dec[sel_global[-1]]
                        )
                    )
                    if total_disp < min_sky_motion_arcsec:
                        continue

                    # Optional photometric consistency filter (rejects negative-flux dipoles & mismatched mags)
                    if max_mag_std is not None:
                        m_sel = mags[sel_global]
                        if np.any(~np.isfinite(m_sel)):
                            continue
                        if len(m_sel) >= 2 and float(np.std(m_sel)) > max_mag_std:
                            continue

                    fitted_this_grid += 1
                    try:
                        r_fit, v_fit, epoch_tdb, rms, max_res = fit_barycentric_orbit(
                            mjd[sel_global], ra[sel_global], dec[sel_global], obs_pos[sel_global], r_init_au=r0
                        )
                    except (ValueError, RuntimeError):
                        continue

                    if rms > max_orbit_rms_arcsec:
                        continue

                    # Reject unphysical hyperbolic/unbound random alignments (v > 1.05 * v_esc)
                    r_norm = float(np.linalg.norm(r_fit))
                    v_norm = float(np.linalg.norm(v_fit))
                    if r_norm <= 1.0 or v_norm > 1.05 * np.sqrt(2.0 * GM_SSB_AU3_DAY2 / r_norm):
                        continue

                    member_ids = tuple(det_ids[sel_global].tolist())
                    detset = frozenset(member_ids)
                    dt_hr = np.diff(mjd[sel_global]) * 24.0
                    seps = angular_separation_arcsec(
                        ra[sel_global[:-1]], dec[sel_global[:-1]], ra[sel_global[1:]], dec[sel_global[1:]]
                    )
                    pos_dt = dt_hr > 1e-4
                    mean_rate = float(np.median(seps[pos_dt] / dt_hr[pos_dt])) if np.any(pos_dt) else float("nan")

                    cand = CandidateLinkage(
                        linkage_id="",
                        detection_ids=member_ids,
                        n_detections=len(sel_global),
                        n_nights=int(len(np.unique(nights[sel_global]))),
                        arc_days=arc,
                        r_init_au=float(r0),
                        rms_arcsec=rms,
                        max_resid_arcsec=max_res,
                        epoch_tdb_mjd=epoch_tdb,
                        r0_au=(float(r_fit[0]), float(r_fit[1]), float(r_fit[2])),
                        v0_au_day=(float(v_fit[0]), float(v_fit[1]), float(v_fit[2])),
                        mean_rate_arcsec_hr=mean_rate,
                    )
                    prev = best_by_detset.get(detset)
                    if prev is None or cand.rms_arcsec < prev.rms_arcsec:
                        best_by_detset[detset] = cand

    sorted_cands = sorted(
        best_by_detset.values(),
        key=lambda c: (-c.n_detections, c.rms_arcsec),
    )
    final_cands: list[CandidateLinkage] = []
    accepted_sets: list[frozenset[str]] = []
    for cand in sorted_cands:
        cset = frozenset(cand.detection_ids)
        if any(cset.issubset(aset) for aset in accepted_sets):
            continue
        accepted_sets.append(cset)
        final_cands.append(
            CandidateLinkage(
                linkage_id=f"LNK{len(final_cands) + 1:04d}",
                detection_ids=cand.detection_ids,
                n_detections=cand.n_detections,
                n_nights=cand.n_nights,
                arc_days=cand.arc_days,
                r_init_au=cand.r_init_au,
                rms_arcsec=cand.rms_arcsec,
                max_resid_arcsec=cand.max_resid_arcsec,
                epoch_tdb_mjd=cand.epoch_tdb_mjd,
                r0_au=cand.r0_au,
                v0_au_day=cand.v0_au_day,
                mean_rate_arcsec_hr=cand.mean_rate_arcsec_hr,
            )
        )

    return final_cands
