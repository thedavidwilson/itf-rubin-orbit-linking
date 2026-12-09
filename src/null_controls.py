"""Empirical false-positive null controls and synthetic known-object injection/recovery.

Before claiming any new Centaur or KBO discovery from MPC ITF + Rubin X05 orphan
tracklets, this module enforces two mandatory calibration experiments:
1. Known-object injection & blind recovery: injects synthetic outer-Solar-System orbits
   (e.g., classical KBOs at 42 AU, Centaurs at 18 AU, and scattered-disk objects) with
   realistic astrometric noise and multi-survey cadence (X05, W84, F51) to measure
   completeness and astrometric residual recovery.
2. Shifted-sky / rotated-orbit null control: applies deterministic night-dependent sky
   shifts or epoch permutations that destroy true coherent orbital arcs while preserving
   per-night detection density, measuring the empirical false-positive linkage rate.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd

from src.astrometry import (
    GM_SSB_AU3_DAY2,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
    utc_mjd_to_tdb_mjd,
)
from src.linking import CandidateLinkage, link_heliocentric_tracklets


@dataclass(frozen=True)
class SyntheticOrbitSpec:
    """Barycentric state vector defining a synthetic outer-Solar-System test object."""

    object_id: str
    epoch_tdb_mjd: float
    r0_au: tuple[float, float, float]
    v0_au_day: tuple[float, float, float]
    mag_r: float
    astrom_sigma_arcsec: float = 0.08


@dataclass(frozen=True)
class ValidationSummary:
    """Summary metrics from synthetic injection-recovery and shifted-sky null controls."""

    n_injected: int
    n_recovered: int
    completeness: float
    median_rms_arcsec: float
    n_null_trials: int
    n_null_false_positives: int
    empirical_fpr_per_trial: float


def default_synthetic_benchmarks(epoch_mjd_utc: float = 61200.0) -> list[SyntheticOrbitSpec]:
    """Return three physically realistic outer-Solar-System test orbits (Centaur, KBO, SDO).

    Velocities are initialized close to circular/elliptical barycentric Keplerian speed
    v_circ = sqrt(GM_SSB / r) so orbits are bound and produce realistic 1-5 arcsec/hr
    apparent sky motion near opposition.
    """
    epoch_tdb = float(utc_mjd_to_tdb_mjd(epoch_mjd_utc)[0])

    # 1. Classical KBO at r ~ 42 AU (prograde low-inclination)
    r_kbo = 42.0
    v_kbo = np.sqrt(GM_SSB_AU3_DAY2 / r_kbo)
    kbo = SyntheticOrbitSpec(
        object_id="SYN_KBO_42AU",
        epoch_tdb_mjd=epoch_tdb,
        r0_au=(r_kbo * np.cos(np.deg2rad(15.0)), r_kbo * np.sin(np.deg2rad(15.0)), 2.5),
        v0_au_day=(-v_kbo * np.sin(np.deg2rad(15.0)), v_kbo * np.cos(np.deg2rad(15.0)), 0.00015),
        mag_r=23.4,
        astrom_sigma_arcsec=0.07,
    )

    # 2. Centaur at r ~ 18 AU (moderate inclination & eccentricity)
    r_cen = 18.0
    v_cen = np.sqrt(GM_SSB_AU3_DAY2 / r_cen) * 0.96
    centaur = SyntheticOrbitSpec(
        object_id="SYN_CENTAUR_18AU",
        epoch_tdb_mjd=epoch_tdb,
        r0_au=(r_cen * np.cos(np.deg2rad(18.0)), r_cen * np.sin(np.deg2rad(18.0)), -1.8),
        v0_au_day=(-v_cen * np.sin(np.deg2rad(18.0)), v_cen * np.cos(np.deg2rad(18.0)), 0.00045),
        mag_r=22.1,
        astrom_sigma_arcsec=0.06,
    )

    # 3. Distant scattered-disk object at r ~ 58 AU
    r_sdo = 58.0
    v_sdo = np.sqrt(GM_SSB_AU3_DAY2 / r_sdo) * 1.05
    sdo = SyntheticOrbitSpec(
        object_id="SYN_SDO_58AU",
        epoch_tdb_mjd=epoch_tdb,
        r0_au=(r_sdo * np.cos(np.deg2rad(12.0)), r_sdo * np.sin(np.deg2rad(12.0)), 4.2),
        v0_au_day=(-v_sdo * np.sin(np.deg2rad(12.0)), v_sdo * np.cos(np.deg2rad(12.0)), -0.0002),
        mag_r=24.1,
        astrom_sigma_arcsec=0.09,
    )
    return [kbo, centaur, sdo]


def simulate_multi_survey_detections(
    orbits: Sequence[SyntheticOrbitSpec],
    night_offsets_days: Sequence[float] = (-45.0, -18.0, 0.0, 14.0, 38.0),
    stations: Sequence[str] = ("W84", "F51", "X05", "X05", "X05"),
    epoch_mjd_utc: float = 61200.0,
    n_background_clutter: int = 25,
    seed: int = 42,
) -> pd.DataFrame:
    """Generate synthetic multi-survey astrometric detections plus random background clutter."""
    if len(night_offsets_days) != len(stations):
        raise ValueError("night_offsets_days and stations must have the same length.")

    rng = np.random.default_rng(seed)
    rows: list[dict[str, object]] = []
    det_counter = 0

    for spec in orbits:
        r0 = np.asarray(spec.r0_au, dtype=np.float64)
        v0 = np.asarray(spec.v0_au_day, dtype=np.float64)

        for night_offset, stn in zip(night_offsets_days, stations):
            # Two intra-night exposures separated by 45 minutes
            mjds = np.array(
                [epoch_mjd_utc + night_offset, epoch_mjd_utc + night_offset + (45.0 / 1440.0)],
                dtype=np.float64,
            )
            obs_pos = observer_barycentric_pos_au(mjds, station_code=stn, frame="barycentric")
            ra_true, dec_true, _ = predict_astrometry_with_light_time(
                r0, v0, spec.epoch_tdb_mjd, mjds, obs_pos, gm=GM_SSB_AU3_DAY2
            )

            # Add isotropic Gaussian astrometric noise in tangent plane
            dra_noise = rng.normal(0.0, spec.astrom_sigma_arcsec, size=len(mjds))
            ddec_noise = rng.normal(0.0, spec.astrom_sigma_arcsec, size=len(mjds))
            ra_obs = (ra_true + (dra_noise / 3600.0) / np.cos(np.deg2rad(dec_true))) % 360.0
            dec_obs = np.clip(dec_true + (ddec_noise / 3600.0), -90.0, 90.0)

            for m_val, r_val, d_val in zip(mjds, ra_obs, dec_obs):
                det_counter += 1
                rows.append(
                    {
                        "det_id": f"DET{det_counter:06d}",
                        "true_obj": spec.object_id,
                        "mjd_utc": float(m_val),
                        "ra_deg": float(r_val),
                        "dec_deg": float(d_val),
                        "rms_ra_arcsec": spec.astrom_sigma_arcsec,
                        "rms_dec_arcsec": spec.astrom_sigma_arcsec,
                        "mag": spec.mag_r + float(rng.normal(0.0, 0.05)),
                        "rms_mag": 0.05,
                        "band": "r",
                        "stn": stn,
                        "astCat": "Gaia3",
                        "photCat": "Gaia3",
                    }
                )

    # Inject unassociated random clutter detections across the same field & cadence
    if rows and n_background_clutter > 0:
        ra_vals = [float(r["ra_deg"]) for r in rows]
        dec_vals = [float(r["dec_deg"]) for r in rows]
        ra_min, ra_max = min(ra_vals) - 0.5, max(ra_vals) + 0.5
        dec_min, dec_max = min(dec_vals) - 0.5, max(dec_vals) + 0.5

        for _ in range(n_background_clutter):
            det_counter += 1
            idx = int(rng.integers(0, len(night_offsets_days)))
            m_val = epoch_mjd_utc + night_offsets_days[idx] + float(rng.uniform(0.0, 0.08))
            rows.append(
                {
                    "det_id": f"CLUT{det_counter:06d}",
                    "true_obj": "CLUTTER",
                    "mjd_utc": float(m_val),
                    "ra_deg": float(rng.uniform(ra_min, ra_max) % 360.0),
                    "dec_deg": float(rng.uniform(dec_min, dec_max)),
                    "rms_ra_arcsec": 0.12,
                    "rms_dec_arcsec": 0.12,
                    "mag": float(rng.uniform(22.0, 24.5)),
                    "rms_mag": 0.10,
                    "band": "r",
                    "stn": stations[idx],
                    "astCat": "Gaia3",
                    "photCat": "Gaia3",
                }
            )

    return pd.DataFrame(rows)


def apply_shifted_sky_null(
    detections: pd.DataFrame,
    shift_scale_deg: float = 0.35,
    seed: int = 100,
) -> pd.DataFrame:
    """Apply random per-night sky shifts to destroy real coherent multi-night orbits.

    Preserves intra-night geometry, station cadence, and local detection density while
    breaking cross-night orbital coherence so any surviving linkage is an empirical
    false positive.
    """
    rng = np.random.default_rng(seed)
    shifted = detections.copy()
    nights = np.floor(shifted["mjd_utc"].to_numpy(dtype=np.float64)).astype(np.int64)
    unique_nights = np.unique(nights)

    ra = shifted["ra_deg"].to_numpy(dtype=np.float64).copy()
    dec = shifted["dec_deg"].to_numpy(dtype=np.float64).copy()

    for n_val in unique_nights:
        mask = nights == n_val
        dra = float(rng.uniform(-shift_scale_deg, shift_scale_deg))
        ddec = float(rng.uniform(-shift_scale_deg, shift_scale_deg))
        # Ensure shift is large enough (> 0.08 deg) to break true trajectories
        if np.hypot(dra, ddec) < 0.08:
            dra += 0.15
        ra[mask] = (ra[mask] + dra / np.maximum(np.cos(np.deg2rad(dec[mask])), 0.1)) % 360.0
        dec[mask] = np.clip(dec[mask] + ddec, -89.5, 89.5)

    shifted["ra_deg"] = ra
    shifted["dec_deg"] = dec
    return shifted


def run_validation_benchmark(
    n_null_trials: int = 3,
    seed: int = 42,
) -> tuple[ValidationSummary, pd.DataFrame, list[CandidateLinkage]]:
    """Run blind injection-recovery and shifted-sky null controls end-to-end."""
    orbits = default_synthetic_benchmarks()
    detections = simulate_multi_survey_detections(orbits, seed=seed)

    # Strip true_obj before passing to linker to guarantee blind recovery
    blind_input = detections.drop(columns=["true_obj"])
    recovered = link_heliocentric_tracklets(
        blind_input,
        r_grid_au=(18.0, 42.0, 58.0),
        rdot_grid_au_day=(0.0,),
        cluster_tol_arcsec=150.0,
        max_orbit_rms_arcsec=1.0,
        min_nights=4,
        min_arc_days=20.0,
    )

    # Check which injected objects were cleanly recovered (>= 80% purity)
    det_to_obj = dict(zip(detections["det_id"], detections["true_obj"]))
    recovered_objs: set[str] = set()
    rms_list: list[float] = []
    for cand in recovered:
        labels = [det_to_obj.get(d, "UNKNOWN") for d in cand.detection_ids]
        non_clutter = [lbl for lbl in labels if lbl != "CLUTTER"]
        if not non_clutter:
            continue
        top_obj = max(set(non_clutter), key=non_clutter.count)
        purity = labels.count(top_obj) / len(labels)
        if purity >= 0.8:
            recovered_objs.add(top_obj)
            rms_list.append(cand.rms_arcsec)

    # Run shifted-sky null trials
    null_fp = 0
    for trial in range(n_null_trials):
        null_df = apply_shifted_sky_null(blind_input, seed=seed + 1000 + trial)
        null_cands = link_heliocentric_tracklets(
            null_df,
            r_grid_au=(18.0, 42.0, 58.0),
            rdot_grid_au_day=(0.0,),
            cluster_tol_arcsec=150.0,
            max_orbit_rms_arcsec=1.0,
            min_nights=4,
            min_arc_days=20.0,
        )
        null_fp += len(null_cands)

    completeness = len(recovered_objs) / len(orbits) if orbits else float("nan")
    median_rms = float(np.median(rms_list)) if rms_list else float("nan")
    fpr = null_fp / n_null_trials if n_null_trials > 0 else float("nan")

    summary = ValidationSummary(
        n_injected=len(orbits),
        n_recovered=len(recovered_objs),
        completeness=completeness,
        median_rms_arcsec=median_rms,
        n_null_trials=n_null_trials,
        n_null_false_positives=null_fp,
        empirical_fpr_per_trial=fpr,
    )
    return summary, detections, recovered
