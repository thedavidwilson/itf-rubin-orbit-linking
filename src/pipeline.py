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
)
from src.linking import link_heliocentric_tracklets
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="MPC ITF + Rubin X05 orphan tracklet heliocentric orbit-linking pipeline."
    )
    parser.add_argument(
        "--mode",
        choices=["benchmark", "live"],
        default="benchmark",
        help="Run offline synthetic validation benchmark or live archive pull.",
    )
    parser.add_argument("--ra", type=float, default=345.0, help="Target field RA center (deg) for live mode.")
    parser.add_argument("--dec", type=float, default=-6.0, help="Target field Dec center (deg) for live mode.")
    parser.add_argument("--radius-deg", type=float, default=1.0, help="Rubin cone search radius (deg) for live mode.")
    parser.add_argument("--itf-radius-deg", type=float, default=2.0, help="MPC ITF cone radius (deg) for multi-season overlap.")
    parser.add_argument("--min-year", type=int, default=2024, help="Minimum MPC ITF year to include in live mode.")
    parser.add_argument("--use-cached-fink", action="store_true", help="Reuse cached Fink Parquet if present.")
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
