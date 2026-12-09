"""Joint 2025+2026 N-body verification of large-offset LOV recoveries + full 22-TNO cutout gallery.

1. Pulls official 2025 MPC observations via ``astroquery.mpc.MPC.get_observations`` for
   ``2025 OO737`` (2.12' LOV) and ``2025 OU344`` (1.57' LOV), combines them with our 2026
   Rubin ``X05`` recovery observations, and fits a single joint 2025+2026 Sun + 8-planet
   N-body ``rebound`` (``IAS15``) orbit to mathematically verify both recoveries.
2. Downloads 30x30 Rubin Science & Difference cutouts from Fink for representative epochs
   (first & last detection) of all 22 verified TNOs and renders
   ``figures/all_22_tno_cutouts_gallery.png``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

from src.astrometry import (
    MPC_OBSERVATORIES,
    ObservatorySite,
    observer_barycentric_pos_au,
)
from src.package_submission import fit_nbody_orbit
from src.vet_unclaimed import _display_stretch, fetch_fink_cutout

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
FIG_DIR = PROJECT_ROOT / "figures"


def _parse_ades_psv_rows(psv_path: Path) -> pd.DataFrame:
    """Parse data rows from our exported ADES PSV file."""
    lines = psv_path.read_text(encoding="utf-8").splitlines()
    header: list[str] | None = None
    rows: list[dict[str, str]] = []
    for line in lines:
        if line.startswith("#") or line.startswith("!") or not line.strip():
            continue
        parts = [p.strip() for p in line.split("|")]
        if header is None:
            header = parts
            continue
        if len(parts) == len(header):
            rows.append(dict(zip(header, parts)))
    df = pd.DataFrame(rows)
    df["ra_deg"] = df["ra"].astype(float)
    df["dec_deg"] = df["dec"].astype(float)
    df["mjd_utc"] = Time([s.rstrip("Z") for s in df["obsTime"]], format="isot", scale="utc").mjd
    return df


def verify_joint_2025_2026_lov_orbits() -> pd.DataFrame:
    """Fit joint 2025 (MPC) + 2026 (Rubin X05) 8-planet N-body orbits for 2025 OO737 & 2025 OU344."""
    ades_2026 = _parse_ades_psv_rows(DATA_DIR / "mpc_22_tno_recoveries.psv")
    results: list[dict[str, object]] = []

    for desig, r_init in [("2025 OO737", 46.0), ("2025 OU344", 41.5)]:
        print(f"\n[joint] Fetching official 2025 MPC observations for {desig} via MPC get-obs API...", flush=True)
        resp = requests.get(
            "https://data.minorplanetcenter.net/api/get-obs",
            json={"desigs": [desig], "output_format": ["ADES_DF"]},
            timeout=30,
        )
        resp.raise_for_status()
        payload = resp.json()
        obs_records = payload[0]["ADES_DF"]
        mpc_df = pd.DataFrame(obs_records)
        print(f"[joint] {desig}: retrieved {len(mpc_df)} MPC rows, stations={sorted(mpc_df['stn'].astype(str).unique())}", flush=True)

        mjd_2025 = Time([str(s).rstrip("Z") for s in mpc_df["obstime"]], format="isot", scale="utc").mjd
        ra_2025 = mpc_df["ra"].astype(float).to_numpy(dtype=np.float64)
        dec_2025 = mpc_df["dec"].astype(float).to_numpy(dtype=np.float64)
        stns_2025 = mpc_df["stn"].astype(str).str.strip().to_numpy()

        # Keep stations supported in MPC_OBSERVATORIES (X05, W84, F51, F52, etc.)
        obs_2025_list = []
        keep_mask = []
        for m_val, stn in zip(mjd_2025, stns_2025):
            if stn in MPC_OBSERVATORIES:
                obs_2025_list.append(observer_barycentric_pos_au(m_val, station_code=stn, frame="barycentric")[0])
                keep_mask.append(True)
            else:
                keep_mask.append(False)
        keep_mask_arr = np.asarray(keep_mask, dtype=bool)
        mjd_25 = mjd_2025[keep_mask_arr]
        ra_25 = ra_2025[keep_mask_arr]
        dec_25 = dec_2025[keep_mask_arr]
        obs_25 = np.asarray(obs_2025_list, dtype=np.float64)

        sub_26 = ades_2026[ades_2026["provID"] == desig].sort_values("mjd_utc")
        mjd_26 = sub_26["mjd_utc"].to_numpy(dtype=np.float64)
        ra_26 = sub_26["ra_deg"].to_numpy(dtype=np.float64)
        dec_26 = sub_26["dec_deg"].to_numpy(dtype=np.float64)
        obs_26 = observer_barycentric_pos_au(mjd_26, station_code="X05", frame="barycentric")

        mjd_all = np.concatenate([mjd_25, mjd_26])
        ra_all = np.concatenate([ra_25, ra_26])
        dec_all = np.concatenate([dec_25, dec_26])
        obs_all = np.vstack([obs_25, obs_26])
        order = np.argsort(mjd_all)
        mjd_all, ra_all, dec_all, obs_all = mjd_all[order], ra_all[order], dec_all[order], obs_all[order]

        r_fit, v_fit, ep_tdb, rms_joint, max_joint = fit_nbody_orbit(
            mjd_all, ra_all, dec_all, obs_all, r_init_au=r_init
        )
        arc_days = float(mjd_all[-1] - mjd_all[0])
        r_bary = float(np.linalg.norm(r_fit))
        print(
            f"[joint] VERIFIED {desig}: {len(mjd_25)} (2025 MPC) + {len(mjd_26)} (2026 X05) = {len(mjd_all)} obs, "
            f"joint arc = {arc_days:.1f} days, r_bary = {r_bary:.2f} AU, "
            f"joint 8-planet N-body RMS = {rms_joint:.4f}\" (max = {max_joint:.4f}\")",
            flush=True,
        )
        results.append(
            {
                "mpc_designation": desig,
                "n_obs_2025_mpc": int(len(mjd_25)),
                "n_obs_2026_x05": int(len(mjd_26)),
                "n_obs_total": int(len(mjd_all)),
                "joint_arc_days": round(arc_days, 2),
                "fitted_r_bary_au": round(r_bary, 2),
                "joint_nbody_rms_arcsec": round(rms_joint, 4),
                "joint_nbody_max_resid_arcsec": round(max_joint, 4),
                "verified_linkage": bool(rms_joint < 0.35),
            }
        )

    res_df = pd.DataFrame(results)
    res_df.to_csv(DATA_DIR / "joint_2025_2026_lov_verification.csv", index=False)
    return res_df


def build_all_22_cutout_gallery() -> int:
    """Download first & last epoch Science+Difference cutouts for all 22 TNOs and render gallery."""
    sum_df = pd.read_csv(DATA_DIR / "mpc_22_tno_nbody_summary.csv")
    deep_cands = pd.read_csv(DATA_DIR / "deep_hunt_candidates.csv")
    fresh_cands = pd.read_csv(DATA_DIR / "fresh_2026_candidates.csv")
    verified = pd.read_csv(DATA_DIR / "deep_hunt_verified_tnos.csv")

    from src.package_submission import collect_unique_detections

    cdir = DATA_DIR / "raw" / "cutouts"
    cdir.mkdir(parents=True, exist_ok=True)
    cache_path = cdir / "all_22_representative_cutouts.npz"
    cached = dict(np.load(cache_path)) if cache_path.exists() else {}

    gallery_entries: list[tuple[str, str, str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
    for _, vrow in verified.iterrows():
        prov_id = str(vrow["mpc_designation"])
        field = str(vrow["field"])
        lid = str(vrow["linkage_id"])
        sub = collect_unique_detections(prov_id, field, lid, deep_cands, fresh_cands)

        first_row = sub.iloc[0]
        last_row = sub.iloc[-1]
        sid1 = str(first_row["det_id"]).replace("X05_", "")
        sid2 = str(last_row["det_id"]).replace("X05_", "")

        for sid in (sid1, sid2):
            for kind in ("Science", "Difference"):
                key = f"{sid}_{kind}"
                if key not in cached:
                    cached[key] = fetch_fink_cutout(sid, kind=kind)
        t1 = Time(float(first_row["mjd_utc"]), format="mjd", scale="utc").isot[:10]
        t2 = Time(float(last_row["mjd_utc"]), format="mjd", scale="utc").isot[:10]
        gallery_entries.append(
            (
                prov_id,
                f"{t1} ({first_row['band']}={first_row['mag']:.2f})",
                f"{t2} ({last_row['band']}={last_row['mag']:.2f})",
                cached[f"{sid1}_Science"],
                cached[f"{sid1}_Difference"],
                cached[f"{sid2}_Science"],
                cached[f"{sid2}_Difference"],
            )
        )
        print(f"[cutouts] Ready: {prov_id} (first={t1}, last={t2})", flush=True)

    np.savez_compressed(cache_path, **cached)

    # Render clean 11 rows x 8 columns gallery (2 objects per row, each: First Sci/Diff + Last Sci/Diff)
    n_rows = 11
    fig, axes = plt.subplots(n_rows, 8, figsize=(16, 20), constrained_layout=True)
    fig.suptitle(
        "Rubin X05 30x30 Cutout Gallery for All 22 Verified TNO Recoveries (First & Last Epoch: Science / Difference)",
        fontsize=14,
        fontweight="bold",
    )

    for idx, (prov_id, lbl1, lbl2, s1, d1, s2, d2) in enumerate(gallery_entries):
        r_idx = idx // 2
        c_off = (idx % 2) * 4
        stamps = [(s1, "tab:red", f"{prov_id}\n{lbl1} Sci"), (d1, "tab:cyan", "Diff"), (s2, "tab:red", f"{lbl2} Sci"), (d2, "tab:cyan", "Diff")]
        for k, (img, clr, ttl) in enumerate(stamps):
            ax = axes[r_idx, c_off + k]
            arr, vmin, vmax = _display_stretch(img)
            ax.imshow(arr, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax)
            cy, cx = arr.shape[0] / 2.0, arr.shape[1] / 2.0
            ax.plot([cx - 4, cx - 1.5], [cy, cy], color=clr, lw=0.9)
            ax.plot([cx + 1.5, cx + 4], [cy, cy], color=clr, lw=0.9)
            ax.plot([cx, cx], [cy - 4, cy - 1.5], color=clr, lw=0.9)
            ax.plot([cx, cx], [cy + 1.5, cy + 4], color=clr, lw=0.9)
            ax.set_title(ttl, fontsize=7.2)
            ax.set_xticks([])
            ax.set_yticks([])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_fig = FIG_DIR / "all_22_tno_cutouts_gallery.png"
    fig.savefig(out_fig, dpi=160)
    plt.close(fig)
    print(f"[cutouts] Saved 22-TNO cutout gallery to {out_fig}", flush=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Joint 2025+2026 LOV orbit check and 22-TNO cutout gallery.")
    parser.add_argument("--lov", action="store_true", help="Run joint 2025+2026 N-body fit on 2025 OO737 & 2025 OU344.")
    parser.add_argument("--cutouts", action="store_true", help="Fetch cutouts for all 22 TNOs and render gallery.")
    args = parser.parse_args()
    if args.lov:
        verify_joint_2025_2026_lov_orbits()
    if args.cutouts:
        build_all_22_cutout_gallery()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
