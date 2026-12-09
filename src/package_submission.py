"""Package all 22 verified 2025 TNO recoveries with full 8-planet N-body REBOUND orbits.

Generates:
1. ``data/mpc_22_tno_nbody_summary.csv``: Verified 22-TNO catalog with full Sun + 8-planet
   N-body astrometric RMS, max residual, fitted barycentric distance, and arc lengths.
2. ``data/mpc_22_tno_recoveries.psv``: Clean, deduplicated MPC ADES PSV v2022 submission
   bundle with official ``provID`` designations.
3. ``figures/22_tno_recoveries_summary.png``: 3-panel publication figure for the RNAAS
   manuscript (37-tile 261.5 deg^2 footprint, 2025 LU2 139.7-day turnaround track, and
   N-body RMS residual distribution).
"""

from __future__ import annotations

from pathlib import Path

from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from src.ades import export_ades_psv
from src.astrometry import (
    angular_separation_arcsec,
    astrometric_residuals_arcsec,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
    utc_mjd_to_tdb_mjd,
)
from src.linking import fit_barycentric_orbit
from src.pipeline import (
    FRESH_2026_DISCOVERY_STRIP,
    OFF_ECLIPTIC_DISCOVERY_STRIP,
    WIDE_SOUTHERN_ECLIPTIC_STRIP,
)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
FIG_DIR = PROJECT_ROOT / "figures"

ALL_37_TILES = (
    WIDE_SOUTHERN_ECLIPTIC_STRIP
    + OFF_ECLIPTIC_DISCOVERY_STRIP
    + FRESH_2026_DISCOVERY_STRIP
)
TILE_COORDS = {name: (ra, dec) for name, ra, dec in ALL_37_TILES}


def fit_nbody_orbit(
    mjd_utc: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    obs_pos_au: np.ndarray,
    r_init_au: float = 40.0,
) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Refine a barycentric two-body fit into a full Sun + 8-planet N-body REBOUND orbit."""
    r2b, v2b, epoch_tdb, _, _ = fit_barycentric_orbit(
        mjd_utc, ra_deg, dec_deg, obs_pos_au, r_init_au=r_init_au
    )
    x0 = np.concatenate([r2b, v2b])

    def resid_fn(x: np.ndarray) -> np.ndarray:
        ra_p, dec_p, _ = predict_astrometry_with_light_time(
            x[:3], x[3:], epoch_tdb, mjd_utc, obs_pos_au, n_iter=2, nbody=True
        )
        dra, ddec = astrometric_residuals_arcsec(ra_deg, dec_deg, ra_p, dec_p)
        return np.concatenate([dra, ddec])

    res = least_squares(resid_fn, x0, method="lm", max_nfev=40)
    r_fit = res.x[:3]
    v_fit = res.x[3:]
    ra_p, dec_p, _ = predict_astrometry_with_light_time(
        r_fit, v_fit, epoch_tdb, mjd_utc, obs_pos_au, n_iter=4, nbody=True
    )
    sep = angular_separation_arcsec(ra_deg, dec_deg, ra_p, dec_p)
    return r_fit, v_fit, epoch_tdb, float(np.sqrt(np.mean(sep ** 2))), float(np.max(sep))


def collect_unique_detections(
    prov_id: str,
    field: str,
    seed_linkage_id: str,
    deep_cands: pd.DataFrame,
    fresh_cands: pd.DataFrame,
) -> pd.DataFrame:
    """Collect all unique Rubin X05 detections belonging to a verified TNO across overlapping linkages."""
    if seed_linkage_id.startswith("PSC_"):
        raw_id = seed_linkage_id.replace("PSC_", "")
        cands_df = fresh_cands
    else:
        raw_id = seed_linkage_id
        cands_df = deep_cands

    seed_row = cands_df[cands_df["linkage_id"] == raw_id].iloc[0]
    seed_set = set(str(seed_row["detection_ids"]).split(";"))

    # Merge any overlapping permutation linkages in the same field sharing >= 2 detections
    merged_ids = set(seed_set)
    for _, row in cands_df[cands_df["field"] == field].iterrows():
        dset = set(str(row["detection_ids"]).split(";"))
        if len(dset & seed_set) >= 2:
            merged_ids.update(dset)

    ra_c, dec_c = TILE_COORDS[field]
    tile_path = DATA_DIR / "raw" / f"fink_ra{ra_c:.1f}_dec{dec_c:.1f}_r1.5.parquet"
    tile_df = pd.read_parquet(tile_path)
    sub = tile_df[tile_df["det_id"].isin(merged_ids)].sort_values("mjd_utc").drop_duplicates("det_id").reset_index(drop=True)
    sub["provID"] = prov_id
    sub["trkSub"] = prov_id.replace(" ", "")[:7]
    return sub


def main() -> int:
    verified = pd.read_csv(DATA_DIR / "deep_hunt_verified_tnos.csv")
    deep_cands = pd.read_csv(DATA_DIR / "deep_hunt_candidates.csv")
    fresh_cands = pd.read_csv(DATA_DIR / "fresh_2026_candidates.csv")

    summary_rows: list[dict[str, object]] = []
    ades_parts: list[pd.DataFrame] = []
    lu2_data: dict[str, object] | None = None

    for _, row in verified.iterrows():
        prov_id = str(row["mpc_designation"])
        field = str(row["field"])
        lid = str(row["linkage_id"])
        sub = collect_unique_detections(prov_id, field, lid, deep_cands, fresh_cands)

        mjd = sub["mjd_utc"].to_numpy(dtype=np.float64)
        ra = sub["ra_deg"].to_numpy(dtype=np.float64)
        dec = sub["dec_deg"].to_numpy(dtype=np.float64)
        obs = observer_barycentric_pos_au(mjd, station_code="X05", frame="barycentric")

        r_fit, v_fit, ep_tdb, rms_nb, max_nb = fit_nbody_orbit(mjd, ra, dec, obs, r_init_au=40.0)
        r_bary = float(np.linalg.norm(r_fit))
        arc_days = float(mjd[-1] - mjd[0])
        n_nights = int(sub["mjd_utc"].astype(int).nunique())

        summary_rows.append(
            {
                "mpc_designation": prov_id,
                "field": field,
                "n_detections": len(sub),
                "n_nights": n_nights,
                "arc_days": round(arc_days, 3),
                "ra_first_deg": round(float(ra[0]), 6),
                "dec_first_deg": round(float(dec[0]), 6),
                "mjd_first_utc": round(float(mjd[0]), 5),
                "mjd_last_utc": round(float(mjd[-1]), 5),
                "mag_median": round(float(np.nanmedian(sub["mag"])), 2),
                "fitted_r_bary_au": round(r_bary, 2),
                "nbody_rms_arcsec": round(rms_nb, 4),
                "nbody_max_resid_arcsec": round(max_nb, 4),
                "mpc_v_mag": float(row["mpc_v_mag"]),
                "mpc_offset_arcmin": float(row["mpc_offset_arcmin"]),
                "mpc_status": str(row["mpc_status"]),
            }
        )
        ades_parts.append(sub)
        print(
            f"[nbody] {prov_id:10s} ({field:8s}): n={len(sub)} ({n_nights}n), arc={arc_days:6.2f}d, "
            f"r={r_bary:5.2f} AU, N-body RMS={rms_nb*1000:5.1f} mas, offset={row['mpc_offset_arcmin']:.2f}'",
            flush=True,
        )

        if prov_id == "2025 LU2":
            lu2_data = {
                "mjd": mjd,
                "ra": ra,
                "dec": dec,
                "r_fit": r_fit,
                "v_fit": v_fit,
                "ep_tdb": ep_tdb,
            }

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(DATA_DIR / "mpc_22_tno_nbody_summary.csv", index=False)

    all_ades = pd.concat(ades_parts, ignore_index=True)
    export_ades_psv(all_ades, DATA_DIR / "mpc_22_tno_recoveries.psv")
    print(
        f"[package] Exported {len(all_ades)} unique observations for {len(sum_df)} TNOs "
        f"(median N-body RMS = {sum_df['nbody_rms_arcsec'].median()*1000:.1f} mas)",
        flush=True,
    )

    # Render 3-panel publication-grade summary figure
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)

    # Panel A: Sky footprint of 37 tiles (Aquarius-Capricornus-Pisces + Scorpius inset note)
    ax0 = axes[0]
    for name, ra_c, dec_c in ALL_37_TILES:
        if ra_c > 280.0:
            circ = plt.Circle((ra_c, dec_c), 1.5, facecolor="steelblue", edgecolor="navy", alpha=0.14, lw=0.8)
            ax0.add_patch(circ)
    lov_mask = sum_df["mpc_offset_arcmin"] >= 0.4
    ax0.scatter(
        sum_df.loc[~lov_mask, "ra_first_deg"],
        sum_df.loc[~lov_mask, "dec_first_deg"],
        s=45,
        c="tab:blue",
        edgecolors="k",
        lw=0.6,
        label=f"Standard recovery (N={int((~lov_mask).sum())})",
        zorder=4,
    )
    ax0.scatter(
        sum_df.loc[lov_mask, "ra_first_deg"],
        sum_df.loc[lov_mask, "dec_first_deg"],
        s=110,
        marker="*",
        c="crimson",
        edgecolors="k",
        lw=0.6,
        label=f"Large LOV offset >=0.4' (N={int(lov_mask.sum())})",
        zorder=5,
    )
    for _, r in sum_df[lov_mask].iterrows():
        ax0.annotate(
            f"{r['mpc_designation']} ({r['mpc_offset_arcmin']:.1f}')",
            (r["ra_first_deg"], r["dec_first_deg"]),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=7.5,
            color="darkred",
        )
    ax0.set_xlim(354, 305)
    ax0.set_ylim(-23, 1.5)
    ax0.set_xlabel("ICRS Right Ascension (deg)")
    ax0.set_ylabel("ICRS Declination (deg)")
    ax0.set_title("(a) 261.5 deg² Rubin X05 Footprint & 22 TNOs")
    ax0.legend(loc="lower left", fontsize=8, frameon=True)
    ax0.grid(alpha=0.25)

    # Panel B: 2025 LU2 139.7-day turnaround track with full 8-planet N-body curve
    ax1 = axes[1]
    if lu2_data is not None:
        mjd_grid = np.linspace(float(lu2_data["mjd"][0]) - 2.0, float(lu2_data["mjd"][-1]) + 2.0, 120)
        obs_grid = observer_barycentric_pos_au(mjd_grid, station_code="X05", frame="barycentric")
        ra_mod, dec_mod, _ = predict_astrometry_with_light_time(
            lu2_data["r_fit"], lu2_data["v_fit"], float(lu2_data["ep_tdb"]), mjd_grid, obs_grid, nbody=True
        )
        ax1.plot(ra_mod, dec_mod, color="tab:orange", lw=1.8, label="REBOUND 8-planet N-body fit")
        ax1.scatter(lu2_data["ra"], lu2_data["dec"], s=45, c="black", zorder=5, label="Rubin X05 (7 dets, 5 nights)")
        ax1.annotate("Jun 27\n(Retrograde)", (lu2_data["ra"][0], lu2_data["dec"][0]), xytext=(10, -24), textcoords="offset points", fontsize=8)
        ax1.annotate("Nov 7–14\n(Prograde turn)", (lu2_data["ra"][-1], lu2_data["dec"][-1]), xytext=(-80, 14), textcoords="offset points", fontsize=8)
    ax1.invert_xaxis()
    ax1.set_xlabel("ICRS Right Ascension (deg)")
    ax1.set_ylabel("ICRS Declination (deg)")
    ax1.set_title("(b) 2025 LU2 139.7-Day Turnaround Arc")
    ax1.legend(loc="lower left", fontsize=8, frameon=True)
    ax1.grid(alpha=0.25)

    # Panel C: Full N-body astrometric RMS distribution across all 22 TNOs
    ax2 = axes[2]
    rms_mas = sum_df["nbody_rms_arcsec"].to_numpy() * 1000.0
    med_mas = float(np.median(rms_mas))
    ax2.hist(rms_mas, bins=np.linspace(0, 140, 15), color="teal", edgecolor="black", alpha=0.78)
    ax2.axvline(med_mas, color="crimson", ls="--", lw=1.8, label=f"Median = {med_mas:.1f} mas")
    ax2.set_xlabel("Full 8-Planet N-Body Astrometric RMS (mas)")
    ax2.set_ylabel("Number of Recovered TNOs")
    ax2.set_title("(c) Astrometric Precision (22 Verified TNOs)")
    ax2.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax2.grid(alpha=0.25)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_fig = FIG_DIR / "22_tno_recoveries_summary.png"
    fig.savefig(out_fig, dpi=200)
    plt.close(fig)
    print(f"[package] Saved publication figure to {out_fig}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
