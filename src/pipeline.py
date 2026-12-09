"""CLI entrypoint for the MPC ITF + Rubin X05 orphan orbit-linking pipeline."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.ades import export_ades_psv
from src.data_fetch import (
    download_mpc_itf,
    fetch_fink_rubin_orphans,
    filter_slow_itf_tracklets,
    load_mpc_itf_cone,
    load_mpc_itf_multi_cone,
)
from src.linking import link_heliocentric_kdtree, link_heliocentric_tracklets
from src.null_controls import apply_shifted_sky_null, run_validation_benchmark

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"


def run_benchmark_mode(out_dir: Path = DATA_DIR, n_null_trials: int = 3, seed: int = 42) -> int:
    """Execute offline synthetic injection-recovery and shifted-sky null controls."""
    out_dir.mkdir(parents=True, exist_ok=True)
    summary, detections, recovered = run_validation_benchmark(
        n_null_trials=n_null_trials, seed=seed
    )

    summary_df = pd.DataFrame(
        [
            {
                "n_injected": summary.n_injected,
                "n_recovered": summary.n_recovered,
                "completeness": round(summary.completeness, 4),
                "median_rms_arcsec": round(summary.median_rms_arcsec, 4),
                "n_null_trials": summary.n_null_trials,
                "n_null_false_positives": summary.n_null_false_positives,
                "empirical_fpr_per_trial": round(summary.empirical_fpr_per_trial, 4),
            }
        ]
    )
    summary_df.to_csv(out_dir / "validation_summary.csv", index=False)

    if recovered:
        first_cand = recovered[0]
        sub = detections[detections["det_id"].isin(first_cand.detection_ids)].copy()
        sub["trkSub"] = first_cand.linkage_id
        export_ades_psv(sub, out_dir / "sample_synthetic_linkage.psv")

    print(
        f"[benchmark] injected={summary.n_injected}, recovered={summary.n_recovered} "
        f"(completeness={summary.completeness:.1%}), median_rms={summary.median_rms_arcsec:.3f} arcsec, "
        f"null_fp={summary.n_null_false_positives}/{summary.n_null_trials} trials"
    )
    return 0


def run_live_mode(
    ra_deg: float = 345.0,
    dec_deg: float = -6.0,
    radius_deg: float = 1.0,
    itf_radius_deg: float | None = None,
    min_year: int = 2024,
    n_null_trials: int = 3,
    use_cached_fink: bool = False,
    out_dir: Path = DATA_DIR,
    seed: int = 42,
) -> int:
    """Pull live MPC ITF + Fink Rubin X05 orphan alerts and run heliocentric orbit linking."""
    out_dir.mkdir(parents=True, exist_ok=True)
    itf_rad = itf_radius_deg if itf_radius_deg is not None else max(radius_deg, 2.0)
    itf_gz = download_mpc_itf(out_dir / "raw" / "itf.txt.gz")
    print(f"[live] MPC ITF cached at {itf_gz} ({itf_gz.stat().st_size / 1e6:.1f} MB)")

    itf_df = load_mpc_itf_cone(
        itf_gz,
        ra_center_deg=ra_deg,
        dec_center_deg=dec_deg,
        radius_deg=itf_rad,
        min_year=min_year,
    )
    print(f"[live] MPC ITF detections in cone (ra={ra_deg}, dec={dec_deg}, r={itf_rad} deg, >= {min_year}): {len(itf_df)}")

    fink_cache = out_dir / "raw" / f"fink_ra{ra_deg:.1f}_dec{dec_deg:.1f}_r{radius_deg:.1f}.parquet"
    if use_cached_fink and fink_cache.exists():
        fink_orphans = pd.read_parquet(fink_cache)
        fink_raw_count = len(fink_orphans)
        print(f"[live] Loaded cached Fink Rubin X05 orphans: {len(fink_orphans)}")
    else:
        fink_orphans, fink_raw_count = fetch_fink_rubin_orphans(
            ra_center_deg=ra_deg,
            dec_center_deg=dec_deg,
            radius_arcsec=radius_deg * 3600.0,
        )
        fink_cache.parent.mkdir(parents=True, exist_ok=True)
        fink_orphans.to_parquet(fink_cache, index=False)
        print(f"[live] Fink Rubin X05 raw alerts: {fink_raw_count} -> single-epoch orphans: {len(fink_orphans)}")

    combined = pd.concat([itf_df, fink_orphans], ignore_index=True)
    combined = combined.sort_values("mjd_utc").reset_index(drop=True)
    combined.to_parquet(out_dir / "live_field_detections.parquet", index=False)

    # Filter MPC ITF tracklets to slow outer-Solar-System movers (<= 15 arcsec/hr) + singletons,
    # then seed from every slow ITF tracklet against all slow ITF tracklets AND all Rubin X05 orphans.
    itf_rep = filter_slow_itf_tracklets(itf_df, max_rate_arcsec_hr=15.0)
    link_input = pd.concat([itf_rep, fink_orphans], ignore_index=True).sort_values("mjd_utc").reset_index(drop=True)
    seed_mask = (link_input["source"] == "MPC_ITF").to_numpy()
    print(
        f"[live] Linking {len(link_input)} points ({int(seed_mask.sum())} slow ITF tracklet seeds "
        f"[from {itf_df['trk_orig'].nunique()} total ITF tracklets] + {int((~seed_mask).sum())} Rubin X05 orphans)"
    )

    candidates = link_heliocentric_tracklets(
        link_input,
        r_grid_au=(15.0, 25.0, 40.0, 55.0),
        rdot_grid_au_day=(0.0,),
        cluster_tol_arcsec=25.0,
        max_orbit_rms_arcsec=1.0,
        min_nights=4,
        min_arc_days=14.0,
        min_sky_motion_arcsec=3.0,
        seed_mask=seed_mask,
    )

    # Run empirical shifted-sky null controls on the exact same real-sky detection table
    null_fp = 0
    for trial in range(n_null_trials):
        null_df = apply_shifted_sky_null(link_input, seed=seed + 2000 + trial)
        null_cands = link_heliocentric_tracklets(
            null_df,
            r_grid_au=(15.0, 25.0, 40.0, 55.0),
            rdot_grid_au_day=(0.0,),
            cluster_tol_arcsec=25.0,
            max_orbit_rms_arcsec=1.0,
            min_nights=4,
            min_arc_days=14.0,
            min_sky_motion_arcsec=3.0,
            seed_mask=seed_mask,
        )
        null_fp += len(null_cands)

    # Record candidate table
    cand_rows: list[dict[str, object]] = []
    det_to_source = dict(zip(combined["det_id"], combined["source"]))
    det_to_stn = dict(zip(combined["det_id"], combined["stn"]))
    for c in candidates:
        sources = sorted({det_to_source.get(d, "UNKNOWN") for d in c.detection_ids})
        stations = sorted({det_to_stn.get(d, "???") for d in c.detection_ids})
        cand_rows.append(
            {
                "linkage_id": c.linkage_id,
                "n_detections": c.n_detections,
                "n_nights": c.n_nights,
                "arc_days": round(c.arc_days, 3),
                "r_init_au": c.r_init_au,
                "rms_arcsec": round(c.rms_arcsec, 4),
                "max_resid_arcsec": round(c.max_resid_arcsec, 4),
                "mean_rate_arcsec_hr": round(c.mean_rate_arcsec_hr, 3) if np.isfinite(c.mean_rate_arcsec_hr) else float("nan"),
                "sources": "+".join(sources),
                "stations": "+".join(stations),
                "detection_ids": ";".join(c.detection_ids),
            }
        )
    cand_df = pd.DataFrame(cand_rows)
    cand_df.to_csv(out_dir / "live_candidates.csv", index=False)

    if candidates:
        # Export all surviving candidates to ADES PSV for archival stamp vetting
        ades_parts: list[pd.DataFrame] = []
        for c in candidates:
            sub = combined[combined["det_id"].isin(c.detection_ids)].copy()
            sub["trkSub"] = c.linkage_id
            ades_parts.append(sub)
        export_ades_psv(pd.concat(ades_parts, ignore_index=True), out_dir / "live_candidates.psv")

    live_summary = pd.DataFrame(
        [
            {
                "ra_center_deg": ra_deg,
                "dec_center_deg": dec_deg,
                "radius_deg": radius_deg,
                "itf_radius_deg": itf_rad,
                "min_year": min_year,
                "n_itf_detections": len(itf_df),
                "n_itf_tracklets": int(itf_rep["trk_orig"].nunique()) if len(itf_rep) else 0,
                "n_fink_raw_alerts": fink_raw_count,
                "n_fink_orphans": len(fink_orphans),
                "n_linker_input": len(link_input),
                "n_candidates": len(candidates),
                "n_null_trials": n_null_trials,
                "n_null_false_positives": null_fp,
                "empirical_fpr_per_trial": round(null_fp / n_null_trials, 4) if n_null_trials > 0 else float("nan"),
            }
        ]
    )
    live_summary.to_csv(out_dir / "live_run_summary.csv", index=False)

    print(
        f"[live] Done: itf={len(itf_df)}, fink_orphans={len(fink_orphans)}, "
        f"linker_input={len(link_input)}, candidates={len(candidates)}, "
        f"null_fp={null_fp}/{n_null_trials} trials"
    )
    return 0


DEFAULT_SOUTHERN_ECLIPTIC_FIELDS: list[tuple[str, float, float]] = [
    ("AQR_345", 345.0, -6.0),
    ("AQR_337", 337.5, -9.0),
    ("CAP_330", 330.0, -12.0),
    ("CAP_322", 322.5, -14.5),
    ("CAP_315", 315.0, -17.0),
]

# 9 contiguous non-overlapping tiles (radius=1.5 deg -> 7.07 deg^2 each -> 63.6 deg^2 total)
# along the Southern ecliptic plane (beta ~ 0 deg, Sagittarius-Capricornus-Aquarius)
WIDE_SOUTHERN_ECLIPTIC_STRIP: list[tuple[str, float, float]] = [
    ("ECL_309", 309.0, -18.6),
    ("ECL_312", 312.5, -17.7),
    ("ECL_316", 316.0, -16.8),
    ("ECL_319", 319.5, -15.7),
    ("ECL_323", 323.0, -14.6),
    ("ECL_326", 326.5, -13.4),
    ("ECL_330", 330.0, -12.2),
    ("ECL_333", 333.5, -10.9),
    ("ECL_337", 337.0, -9.6),
]

# 16 off-ecliptic flanking tiles (beta ~ +/-3.5 deg, radius=1.5 deg -> 113.1 deg^2 new sky)
# targeting less-mined high-inclination KBOs, resonant TNOs, SDOs, and Centaurs
OFF_ECLIPTIC_DISCOVERY_STRIP: list[tuple[str, float, float]] = [
    ("ECLN_316", 316.0, -13.3),
    ("ECLN_319", 319.5, -12.2),
    ("ECLN_323", 323.0, -11.1),
    ("ECLN_326", 326.5, -9.9),
    ("ECLN_330", 330.0, -8.7),
    ("ECLN_333", 333.5, -7.4),
    ("ECLN_337", 337.0, -6.1),
    ("ECLN_340", 340.5, -4.7),
    ("ECLS_316", 316.0, -20.3),
    ("ECLS_319", 319.5, -19.2),
    ("ECLS_323", 323.0, -18.1),
    ("ECLS_326", 326.5, -16.9),
    ("ECLS_330", 330.0, -15.7),
    ("ECLS_333", 333.5, -14.4),
    ("ECLS_337", 337.0, -13.1),
    ("ECLS_340", 340.5, -11.7),
]

# 12 fresh 2026 tiles outside the 2025 Aquarius-Capricornus commissioning core (84.8 deg^2):
# 6 tiles in Scorpius (RA 238-255.5 deg) + 6 tiles in Pisces / Eastern Aquarius (RA 344-358 deg)
FRESH_2026_DISCOVERY_STRIP: list[tuple[str, float, float]] = [
    ("SCO_238", 238.0, -19.8),
    ("SCO_241", 241.5, -20.5),
    ("SCO_245", 245.0, -21.2),
    ("SCO_248", 248.5, -21.8),
    ("SCO_252", 252.0, -22.3),
    ("SCO_255", 255.5, -22.7),
    ("PSC_344", 344.0, -6.8),
    ("PSC_347", 347.5, -5.4),
    ("PSC_351", 351.0, -3.9),
    ("PSC_354", 354.5, -2.4),
    ("PSC_358", 358.0, -0.9),
    ("PSC_350S", 350.0, -9.5),
]


def run_sweep_mode(
    fields: list[tuple[str, float, float]] = DEFAULT_SOUTHERN_ECLIPTIC_FIELDS,
    radius_deg: float = 1.0,
    itf_radius_deg: float = 2.0,
    min_year: int = 2024,
    min_nights: int = 5,
    min_arc_days: float = 14.0,
    max_orbit_rms_arcsec: float = 0.50,
    cluster_tol_arcsec: float = 15.0,
    max_mag_std: float | None = None,
    n_null_trials: int = 3,
    use_cached_fink: bool = False,
    fetch_only: bool = False,
    use_kdtree_intra_rubin: bool = False,
    summary_prefix: str = "sweep",
    out_dir: Path = DATA_DIR,
    seed: int = 42,
) -> int:
    """Run a multi-field Southern ecliptic sweep across MPC ITF + Fink Rubin X05 fields."""
    out_dir.mkdir(parents=True, exist_ok=True)
    itf_gz = download_mpc_itf(out_dir / "raw" / "itf.txt.gz")
    print(f"[sweep] MPC ITF cached at {itf_gz} ({itf_gz.stat().st_size / 1e6:.1f} MB)", flush=True)

    # Fetch or load Fink Rubin X05 alerts for each field
    fink_by_field: dict[str, tuple[pd.DataFrame, int]] = {}
    for name, ra_c, dec_c in fields:
        fink_cache = out_dir / "raw" / f"fink_ra{ra_c:.1f}_dec{dec_c:.1f}_r{radius_deg:.1f}.parquet"
        if use_cached_fink and fink_cache.exists():
            df_f = pd.read_parquet(fink_cache)
            fink_by_field[name] = (df_f, len(df_f))
            print(f"[sweep] {name} ({ra_c}, {dec_c}): loaded {len(df_f)} cached Fink X05 alerts", flush=True)
        else:
            try:
                df_f, raw_n = fetch_fink_rubin_orphans(
                    ra_center_deg=ra_c,
                    dec_center_deg=dec_c,
                    radius_arcsec=radius_deg * 3600.0,
                    timeout=90,
                )
                fink_cache.parent.mkdir(parents=True, exist_ok=True)
                df_f.to_parquet(fink_cache, index=False)
                fink_by_field[name] = (df_f, raw_n)
                print(f"[sweep] {name} ({ra_c}, {dec_c}): fetched {raw_n} Fink X05 alerts -> {len(df_f)} orphans", flush=True)
            except Exception as exc:
                print(f"[sweep] WARNING: {name} ({ra_c}, {dec_c}) skipped after retries: {exc}", flush=True)
                continue

    if fetch_only:
        print("[sweep] --fetch-only complete; all field caches written to data/raw/.", flush=True)
        return 0

    # Restrict to fields that were successfully fetched/loaded
    active_fields = [(name, ra_c, dec_c) for name, ra_c, dec_c in fields if name in fink_by_field]
    itf_specs = [(name, ra_c, dec_c, itf_radius_deg) for name, ra_c, dec_c in active_fields]
    itf_by_field = load_mpc_itf_multi_cone(itf_gz, itf_specs, min_year=min_year)

    summary_rows: list[dict[str, object]] = []
    all_cand_rows: list[dict[str, object]] = []
    ades_parts: list[pd.DataFrame] = []
    cand_global_idx = 0

    for f_idx, (name, ra_c, dec_c) in enumerate(active_fields):
        itf_df = itf_by_field[name]
        fink_df, fink_raw_n = fink_by_field[name]
        itf_rep = filter_slow_itf_tracklets(itf_df, max_rate_arcsec_hr=15.0)

        combined = pd.concat([itf_df, fink_df], ignore_index=True).sort_values("mjd_utc").reset_index(drop=True)
        link_input = pd.concat([itf_rep, fink_df], ignore_index=True).sort_values("mjd_utc").reset_index(drop=True)
        seed_mask = (link_input["source"] == "MPC_ITF").to_numpy()
        x05_nights = int(fink_df["mjd_utc"].astype(int).nunique()) if len(fink_df) else 0

        print(
            f"[sweep] {name}: {len(itf_df)} ITF dets ({len(itf_rep)} slow seeds) + "
            f"{len(fink_df)} X05 alerts ({x05_nights} nights)",
            flush=True,
        )

        if (not use_kdtree_intra_rubin and len(itf_rep) == 0) or len(link_input) < min_nights:
            cands = []
            null_fp = 0
        elif use_kdtree_intra_rubin:
            cands = link_heliocentric_kdtree(
                link_input,
                r_grid_au=(18.0, 30.0, 42.0, 58.0),
                cluster_tol_arcsec=cluster_tol_arcsec,
                max_orbit_rms_arcsec=max_orbit_rms_arcsec,
                min_nights=min_nights,
                min_arc_days=min_arc_days,
                min_sky_motion_arcsec=3.0,
                max_mag_std=max_mag_std,
            )

            null_fp = 0
            for trial in range(n_null_trials):
                null_df = apply_shifted_sky_null(link_input, seed=seed + 5000 + f_idx * 100 + trial)
                null_cands = link_heliocentric_kdtree(
                    null_df,
                    r_grid_au=(18.0, 30.0, 42.0, 58.0),
                    cluster_tol_arcsec=cluster_tol_arcsec,
                    max_orbit_rms_arcsec=max_orbit_rms_arcsec,
                    min_nights=min_nights,
                    min_arc_days=min_arc_days,
                    min_sky_motion_arcsec=3.0,
                    max_mag_std=max_mag_std,
                )
                null_fp += len(null_cands)
        else:
            cands = link_heliocentric_tracklets(
                link_input,
                r_grid_au=(15.0, 25.0, 40.0, 55.0),
                rdot_grid_au_day=(0.0,),
                cluster_tol_arcsec=25.0,
                max_orbit_rms_arcsec=max_orbit_rms_arcsec,
                min_nights=min_nights,
                min_arc_days=14.0,
                min_sky_motion_arcsec=3.0,
                seed_mask=seed_mask,
            )

            null_fp = 0
            for trial in range(n_null_trials):
                null_df = apply_shifted_sky_null(link_input, seed=seed + 5000 + f_idx * 100 + trial)
                null_cands = link_heliocentric_tracklets(
                    null_df,
                    r_grid_au=(15.0, 25.0, 40.0, 55.0),
                    rdot_grid_au_day=(0.0,),
                    cluster_tol_arcsec=25.0,
                    max_orbit_rms_arcsec=max_orbit_rms_arcsec,
                    min_nights=min_nights,
                    min_arc_days=14.0,
                    min_sky_motion_arcsec=3.0,
                    seed_mask=seed_mask,
                )
                null_fp += len(null_cands)

        det_to_source = dict(zip(combined["det_id"], combined["source"]))
        det_to_stn = dict(zip(combined["det_id"], combined["stn"]))
        for c in cands:
            cand_global_idx += 1
            cid = f"SWP{cand_global_idx:04d}"
            sub = combined[combined["det_id"].isin(c.detection_ids)].copy()
            sub["trkSub"] = cid
            ades_parts.append(sub)
            sources = sorted({det_to_source.get(d, "UNKNOWN") for d in c.detection_ids})
            stations = sorted({det_to_stn.get(d, "???") for d in c.detection_ids})
            all_cand_rows.append(
                {
                    "field": name,
                    "linkage_id": cid,
                    "n_detections": c.n_detections,
                    "n_nights": c.n_nights,
                    "arc_days": round(c.arc_days, 3),
                    "r_init_au": c.r_init_au,
                    "rms_arcsec": round(c.rms_arcsec, 4),
                    "max_resid_arcsec": round(c.max_resid_arcsec, 4),
                    "mean_rate_arcsec_hr": round(c.mean_rate_arcsec_hr, 3) if np.isfinite(c.mean_rate_arcsec_hr) else float("nan"),
                    "ra_first_deg": round(float(sub["ra_deg"].iloc[0]), 6),
                    "dec_first_deg": round(float(sub["dec_deg"].iloc[0]), 6),
                    "mjd_first_utc": round(float(sub["mjd_utc"].iloc[0]), 6),
                    "sources": "+".join(sources),
                    "stations": "+".join(stations),
                    "detection_ids": ";".join(c.detection_ids),
                }
            )

        summary_rows.append(
            {
                "field": name,
                "ra_center_deg": ra_c,
                "dec_center_deg": dec_c,
                "radius_deg": radius_deg,
                "itf_radius_deg": itf_radius_deg,
                "min_nights": min_nights,
                "max_rms_arcsec": max_orbit_rms_arcsec,
                "n_itf_detections": len(itf_df),
                "n_itf_total_tracklets": int(itf_df["trk_orig"].nunique()) if len(itf_df) else 0,
                "n_itf_slow_seeds": len(itf_rep),
                "n_fink_alerts": fink_raw_n,
                "n_fink_orphans": len(fink_df),
                "n_x05_nights": x05_nights,
                "n_candidates": len(cands),
                "n_null_trials": n_null_trials,
                "n_null_false_positives": null_fp,
                "empirical_fpr_per_trial": round(null_fp / n_null_trials, 4) if n_null_trials > 0 else float("nan"),
            }
        )
        print(f"[sweep] {name} done: candidates={len(cands)}, null_fp={null_fp}/{n_null_trials}", flush=True)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(out_dir / f"{summary_prefix}_summary.csv", index=False)

    cand_df = pd.DataFrame(all_cand_rows)
    cand_df.to_csv(out_dir / f"{summary_prefix}_candidates.csv", index=False)

    if ades_parts:
        export_ades_psv(pd.concat(ades_parts, ignore_index=True), out_dir / f"{summary_prefix}_candidates.psv")

    tot_cands = int(summary_df["n_candidates"].sum())
    tot_fp = int(summary_df["n_null_false_positives"].sum())
    tot_trials = int(summary_df["n_null_trials"].sum())
    print(
        f"[sweep] COMPLETE across {len(fields)} fields: "
        f"total_itf_slow_seeds={int(summary_df['n_itf_slow_seeds'].sum())}, "
        f"total_x05_orphans={int(summary_df['n_fink_orphans'].sum())}, "
        f"total_candidates={tot_cands}, total_null_fp={tot_fp}/{tot_trials}",
        flush=True,
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="MPC ITF + Rubin X05 orphan tracklet heliocentric orbit-linking pipeline."
    )
    parser.add_argument(
        "--mode",
        choices=["benchmark", "live", "sweep", "wide-sweep", "discovery-hunt", "deep-hunt", "fresh-2026"],
        default="benchmark",
        help="Run benchmark, live, sweep, wide-sweep, discovery-hunt, deep-hunt, or fresh-2026 (Scorpius + Pisces).",
    )
    parser.add_argument("--ra", type=float, default=345.0, help="Target field RA center (deg) for live mode.")
    parser.add_argument("--dec", type=float, default=-6.0, help="Target field Dec center (deg) for live mode.")
    parser.add_argument("--radius-deg", type=float, default=1.0, help="Rubin cone search radius (deg).")
    parser.add_argument("--itf-radius-deg", type=float, default=2.0, help="MPC ITF cone radius (deg) for multi-season overlap.")
    parser.add_argument("--min-year", type=int, default=2024, help="Minimum MPC ITF year to include.")
    parser.add_argument("--min-nights", type=int, default=5, help="Minimum distinct nights required in sweep mode.")
    parser.add_argument("--max-rms", type=float, default=0.50, help="Maximum orbit RMS (arcsec) in sweep mode.")
    parser.add_argument("--use-cached-fink", action="store_true", help="Reuse cached Fink Parquet if present.")
    parser.add_argument("--fetch-only", action="store_true", help="Only fetch and cache Fink alerts in sweep mode.")
    parser.add_argument(
        "--n-null-trials",
        type=int,
        default=3,
        help="Number of shifted-sky null control trials.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible synthetic injection and null trials.",
    )
    args = parser.parse_args(argv)

    if args.mode == "benchmark":
        return run_benchmark_mode(n_null_trials=args.n_null_trials, seed=args.seed)
    if args.mode == "sweep":
        return run_sweep_mode(
            radius_deg=args.radius_deg,
            itf_radius_deg=args.itf_radius_deg,
            min_year=args.min_year,
            min_nights=args.min_nights,
            max_orbit_rms_arcsec=args.max_rms,
            n_null_trials=args.n_null_trials,
            use_cached_fink=args.use_cached_fink,
            fetch_only=args.fetch_only,
            seed=args.seed,
        )
    if args.mode == "wide-sweep":
        return run_sweep_mode(
            fields=WIDE_SOUTHERN_ECLIPTIC_STRIP,
            radius_deg=1.5,
            itf_radius_deg=2.5,
            min_year=args.min_year,
            min_nights=args.min_nights,
            max_orbit_rms_arcsec=args.max_rms,
            n_null_trials=args.n_null_trials,
            use_cached_fink=args.use_cached_fink,
            fetch_only=args.fetch_only,
            use_kdtree_intra_rubin=True,
            summary_prefix="wide_sweep",
            seed=args.seed,
        )
    if args.mode == "discovery-hunt":
        return run_sweep_mode(
            fields=OFF_ECLIPTIC_DISCOVERY_STRIP,
            radius_deg=1.5,
            itf_radius_deg=2.5,
            min_year=args.min_year,
            min_nights=args.min_nights,
            max_orbit_rms_arcsec=args.max_rms,
            n_null_trials=args.n_null_trials,
            use_cached_fink=args.use_cached_fink,
            fetch_only=args.fetch_only,
            use_kdtree_intra_rubin=True,
            summary_prefix="discovery_hunt",
            seed=args.seed,
        )
    if args.mode == "deep-hunt":
        return run_sweep_mode(
            fields=WIDE_SOUTHERN_ECLIPTIC_STRIP + OFF_ECLIPTIC_DISCOVERY_STRIP,
            radius_deg=1.5,
            itf_radius_deg=2.5,
            min_year=args.min_year,
            min_nights=4,
            max_orbit_rms_arcsec=0.15,
            cluster_tol_arcsec=8.0,
            max_mag_std=0.35,
            n_null_trials=1,
            use_cached_fink=True,
            fetch_only=False,
            use_kdtree_intra_rubin=True,
            summary_prefix="deep_hunt",
            seed=args.seed,
        )
    if args.mode == "fresh-2026":
        return run_sweep_mode(
            fields=FRESH_2026_DISCOVERY_STRIP,
            radius_deg=1.5,
            itf_radius_deg=2.5,
            min_year=args.min_year,
            min_nights=4,
            min_arc_days=10.0,
            max_orbit_rms_arcsec=0.15,
            cluster_tol_arcsec=8.0,
            max_mag_std=0.35,
            n_null_trials=1,
            use_cached_fink=args.use_cached_fink,
            fetch_only=args.fetch_only,
            use_kdtree_intra_rubin=True,
            summary_prefix="fresh_2026",
            seed=args.seed,
        )

    return run_live_mode(
        ra_deg=args.ra,
        dec_deg=args.dec,
        radius_deg=args.radius_deg,
        itf_radius_deg=args.itf_radius_deg,
        min_year=args.min_year,
        n_null_trials=args.n_null_trials,
        use_cached_fink=args.use_cached_fink,
        seed=args.seed,
    )


if __name__ == "__main__":
    raise SystemExit(main())
