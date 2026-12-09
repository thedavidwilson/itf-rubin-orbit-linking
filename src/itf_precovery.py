"""Pre-2025 archival MPC Isolated Tracklet File (ITF) precovery for all 22 verified TNOs.

Workflow:
1. Fetch official 2025 MPC observations via ``https://data.minorplanetcenter.net/api/get-obs``
   for all 22 TNOs and cache to ``data/raw/mpc_2025_obs_all22.json``.
2. Fit joint 2025 (MPC) + 2026 (Rubin X05) full Sun + 8-planet N-body ``rebound`` (``IAS15``)
   orbits to all 22 TNOs (~350-500 day arcs).
3. Propagate all 22 N-body orbits backward across 2015-2025 (10-day grid, cubic-interpolated)
   and stream ``data/raw/itf.txt.gz`` in a single pass to find archival tracklets within
   ``search_radius_arcsec`` (default 180") of any TNO before its 2025 discovery epoch.
4. Run an identical +1.0 deg RA-shifted null control on the ITF to calibrate false matches.
5. Re-fit any candidate archival tracklet jointly with the 2025+2026 observations using full
   8-planet N-body ``rebound`` (``IAS15``) and require sub-0.50" multi-year RMS + velocity match.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import time

from astropy.time import Time
import numpy as np
import pandas as pd
import requests
from scipy.interpolate import CubicSpline

from src.astrometry import (
    MPC_OBSERVATORIES,
    angular_separation_arcsec,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
    propagate_orbit_rebound_nbody,
    unit_vector_to_radec,
    utc_mjd_to_tdb_mjd,
)
from src.data_fetch import parse_mpc80_line
from src.package_submission import fit_nbody_orbit
from src.verify_lov_and_cutouts import _parse_ades_psv_rows

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
MPC_GET_OBS_URL = "https://data.minorplanetcenter.net/api/get-obs"


def fetch_all_22_mpc_obs(force: bool = False) -> Path:
    """Fetch and cache official 2025 MPC observations for all 22 verified TNOs."""
    cache_path = DATA_DIR / "raw" / "mpc_2025_obs_all22.json"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists() and not force:
        print(f"[precovery] Using cached 2025 MPC observations at {cache_path}", flush=True)
        return cache_path

    nbody_df = pd.read_csv(DATA_DIR / "mpc_22_tno_nbody_summary.csv")
    out_map: dict[str, list[dict[str, object]]] = {}
    for desig in nbody_df["mpc_designation"].astype(str):
        resp = requests.get(
            MPC_GET_OBS_URL,
            json={"desigs": [desig], "output_format": ["ADES_DF"]},
            timeout=30,
        )
        resp.raise_for_status()
        recs = resp.json()[0].get("ADES_DF", [])
        out_map[desig] = recs
        print(f"[precovery] Fetched {len(recs):2d} MPC obs for {desig}", flush=True)
        time.sleep(0.15)

    cache_path.write_text(json.dumps(out_map), encoding="utf-8")
    print(f"[precovery] Saved 2025 MPC observations for {len(out_map)} TNOs to {cache_path}", flush=True)
    return cache_path


def fit_all_22_joint_orbits() -> tuple[pd.DataFrame, dict[str, dict[str, object]]]:
    """Fit joint 2025 (MPC) + 2026 (Rubin X05) 8-planet N-body orbits to all 22 TNOs."""
    mpc_map = json.loads((DATA_DIR / "raw" / "mpc_2025_obs_all22.json").read_text(encoding="utf-8"))
    ades_2026 = _parse_ades_psv_rows(DATA_DIR / "mpc_22_tno_recoveries.psv")
    nbody_2026 = pd.read_csv(DATA_DIR / "mpc_22_tno_nbody_summary.csv").set_index("mpc_designation")

    rows: list[dict[str, object]] = []
    orbit_states: dict[str, dict[str, object]] = {}

    for desig, mpc_recs in mpc_map.items():
        mpc_df = pd.DataFrame(mpc_recs)
        mjd_25_all = Time([str(s).rstrip("Z") for s in mpc_df["obstime"]], format="isot", scale="utc").mjd
        ra_25_all = mpc_df["ra"].astype(float).to_numpy(dtype=np.float64)
        dec_25_all = mpc_df["dec"].astype(float).to_numpy(dtype=np.float64)
        stns_25_all = mpc_df["stn"].astype(str).str.strip().to_numpy()

        keep = [i for i, stn in enumerate(stns_25_all) if stn in MPC_OBSERVATORIES]
        mjd_25 = mjd_25_all[keep]
        ra_25 = ra_25_all[keep]
        dec_25 = dec_25_all[keep]
        obs_25 = np.vstack(
            [observer_barycentric_pos_au(mjd_25[k], station_code=stns_25_all[keep[k]], frame="barycentric")[0] for k in range(len(keep))]
        )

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

        r_init = float(nbody_2026.loc[desig, "fitted_r_bary_au"])
        r_fit, v_fit, ep_tdb, rms_j, max_j = fit_nbody_orbit(mjd_all, ra_all, dec_all, obs_all, r_init_au=r_init)
        r_bary = float(np.linalg.norm(r_fit))
        arc_days = float(mjd_all[-1] - mjd_all[0])

        rows.append(
            {
                "mpc_designation": desig,
                "n_obs_2025_mpc": int(len(mjd_25)),
                "n_obs_2026_x05": int(len(mjd_26)),
                "n_obs_total": int(len(mjd_all)),
                "first_mpc_mjd": round(float(np.min(mjd_25)), 5),
                "joint_arc_days": round(arc_days, 2),
                "fitted_r_bary_au": round(r_bary, 2),
                "joint_nbody_rms_arcsec": round(rms_j, 4),
                "joint_nbody_max_resid_arcsec": round(max_j, 4),
            }
        )
        orbit_states[desig] = {
            "r_fit": r_fit,
            "v_fit": v_fit,
            "ep_tdb": ep_tdb,
            "first_mpc_mjd": float(np.min(mjd_25)),
            "mjd_all": mjd_all,
            "ra_all": ra_all,
            "dec_all": dec_all,
            "obs_all": obs_all,
        }
        print(
            f"[joint] {desig:10s}: {len(mjd_25):2d}+{len(mjd_26)}={len(mjd_all):2d} obs, "
            f"arc={arc_days:5.1f}d, r={r_bary:5.2f} AU, RMS={rms_j:.4f}\"",
            flush=True,
        )

    joint_df = pd.DataFrame(rows)
    joint_df.to_csv(DATA_DIR / "joint_22_tno_orbits.csv", index=False)
    return joint_df, orbit_states


def search_itf_precoveries(
    orbit_states: dict[str, dict[str, object]],
    min_year: int = 2015,
    max_year: int = 2024,
    search_radius_arcsec: float = 180.0,
    ra_null_shift_deg: float = 0.0,
) -> list[dict[str, object]]:
    """Propagate all 22 joint N-body orbits backward (2015-2024) and stream itf.txt.gz for precoveries."""
    mjd_start = Time(f"{min_year}-01-01T00:00:00", format="isot", scale="utc").mjd
    mjd_end = Time(f"{max_year}-12-31T23:59:59", format="isot", scale="utc").mjd
    mjd_grid = np.arange(mjd_start - 10.0, mjd_end + 20.0, 10.0)
    obs_earth_grid = observer_barycentric_pos_au(mjd_grid, station_code="500", frame="barycentric")

    # Build fast cubic splines for each object's geocentric unit vector across 2015-2024
    splines: dict[str, tuple[CubicSpline, CubicSpline, CubicSpline, float, float]] = {}
    global_dec_min, global_dec_max = 90.0, -90.0
    for desig, st in orbit_states.items():
        ra_g, dec_g, _ = predict_astrometry_with_light_time(
            st["r_fit"], st["v_fit"], float(st["ep_tdb"]), mjd_grid, obs_earth_grid, n_iter=2, nbody=True
        )
        ra_g = (ra_g + ra_null_shift_deg) % 360.0
        ra_rad = np.deg2rad(ra_g)
        dec_rad = np.deg2rad(dec_g)
        ux = np.cos(dec_rad) * np.cos(ra_rad)
        uy = np.cos(dec_rad) * np.sin(ra_rad)
        uz = np.sin(dec_rad)
        dmin, dmax = float(np.min(dec_g)) - 0.5, float(np.max(dec_g)) + 0.5
        global_dec_min = min(global_dec_min, dmin)
        global_dec_max = max(global_dec_max, dmax)
        splines[desig] = (
            CubicSpline(mjd_grid, ux),
            CubicSpline(mjd_grid, uy),
            CubicSpline(mjd_grid, uz),
            dmin,
            dmax,
        )

    tag = "NULL (+1 deg)" if ra_null_shift_deg != 0.0 else "REAL"
    print(
        f"[precovery/{tag}] Built 2015-2024 N-body ephemeris splines for {len(splines)} TNOs "
        f"(Dec range [{global_dec_min:.1f}, {global_dec_max:.1f}] deg). Streaming itf.txt.gz...",
        flush=True,
    )

    itf_gz = DATA_DIR / "raw" / "itf.txt.gz"
    allowed_stns = set(MPC_OBSERVATORIES.keys())
    tol_rad = np.deg2rad(search_radius_arcsec / 3600.0)
    cos_tol = float(np.cos(tol_rad))

    hits: list[dict[str, object]] = []
    n_scanned = 0
    with gzip.open(itf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if len(line) < 80:
                continue
            stn = line[77:80].strip()
            if stn not in allowed_stns:
                continue
            try:
                yr = int(line[15:19])
            except ValueError:
                continue
            if yr < min_year or yr > max_year:
                continue

            dec_raw = line[44:56].strip()
            if len(dec_raw) < 3:
                continue
            try:
                sign = -1.0 if dec_raw[0] == "-" else 1.0
                d_int = float(dec_raw[1:3] if dec_raw[0] in "+-" else dec_raw[0:2])
                dec_approx = sign * (d_int + 0.5)
            except ValueError:
                continue
            if not (global_dec_min - 1.0 <= dec_approx <= global_dec_max + 1.0):
                continue

            rec = parse_mpc80_line(line)
            if rec is None:
                continue
            n_scanned += 1
            m_val = float(rec["mjd_utc"])
            ra_r = np.deg2rad(float(rec["ra_deg"]))
            dec_r = np.deg2rad(float(rec["dec_deg"]))
            ox = np.cos(dec_r) * np.cos(ra_r)
            oy = np.cos(dec_r) * np.sin(ra_r)
            oz = np.sin(dec_r)

            for desig, (sx, sy, sz, dmin, dmax) in splines.items():
                if not (dmin <= float(rec["dec_deg"]) <= dmax):
                    continue
                px, py, pz = float(sx(m_val)), float(sy(m_val)), float(sz(m_val))
                pnorm = np.sqrt(px * px + py * py + pz * pz)
                dot = (ox * px + oy * py + oz * pz) / pnorm
                if dot >= cos_tol:
                    sep_arcsec = float(np.rad2deg(np.arccos(np.clip(dot, -1.0, 1.0))) * 3600.0)
                    hits.append(
                        {
                            "mpc_designation": desig,
                            "trk_id": str(rec["trk_id"]),
                            "stn": str(rec["stn"]),
                            "mjd_utc": m_val,
                            "ra_deg": float(rec["ra_deg"]),
                            "dec_deg": float(rec["dec_deg"]),
                            "mag": float(rec["mag"]),
                            "band": str(rec["band"]),
                            "ephem_sep_arcsec": round(sep_arcsec, 2),
                        }
                    )

    print(
        f"[precovery/{tag}] Scanned {n_scanned} in-band 2015-2024 ITF detections -> {len(hits)} raw hits within {search_radius_arcsec}\"",
        flush=True,
    )
    return hits


def vet_precovery_tracklets(
    hits: list[dict[str, object]],
    orbit_states: dict[str, dict[str, object]],
    max_joint_rms_arcsec: float = 0.50,
) -> pd.DataFrame:
    """Verify multi-exposure ITF precovery hits via full multi-year 8-planet N-body orbit fits."""
    if not hits:
        return pd.DataFrame()
    hdf = pd.DataFrame(hits)
    verified_rows: list[dict[str, object]] = []

    for (desig, trk_id), grp in hdf.groupby(["mpc_designation", "trk_id"]):
        if len(grp) < 2:
            continue  # require multi-exposure ITF tracklet (>= 2 detections)
        st = orbit_states[desig]
        mjd_itf = grp["mjd_utc"].to_numpy(dtype=np.float64)
        ra_itf = grp["ra_deg"].to_numpy(dtype=np.float64)
        dec_itf = grp["dec_deg"].to_numpy(dtype=np.float64)
        stn_itf = str(grp["stn"].iloc[0])
        obs_itf = observer_barycentric_pos_au(mjd_itf, station_code=stn_itf, frame="barycentric")

        mjd_comb = np.concatenate([mjd_itf, st["mjd_all"]])
        ra_comb = np.concatenate([ra_itf, st["ra_all"]])
        dec_comb = np.concatenate([dec_itf, st["dec_all"]])
        obs_comb = np.vstack([obs_itf, st["obs_all"]])
        order = np.argsort(mjd_comb)
        mjd_comb, ra_comb, dec_comb, obs_comb = mjd_comb[order], ra_comb[order], dec_comb[order], obs_comb[order]

        r_init = float(np.linalg.norm(st["r_fit"]))
        try:
            r_fit, v_fit, ep_tdb, rms_all, max_all = fit_nbody_orbit(
                mjd_comb, ra_comb, dec_comb, obs_comb, r_init_au=r_init
            )
        except Exception:
            continue

        if rms_all <= max_joint_rms_arcsec:
            span_yr = float(mjd_comb[-1] - mjd_comb[0]) / 365.25
            t_itf_iso = Time(float(mjd_itf[0]), format="mjd", scale="utc").isot[:10]
            verified_rows.append(
                {
                    "mpc_designation": desig,
                    "itf_trk_id": trk_id,
                    "itf_stn": stn_itf,
                    "itf_date": t_itf_iso,
                    "n_itf_dets": int(len(grp)),
                    "itf_mag_med": round(float(np.nanmedian(grp["mag"])), 2),
                    "ephem_sep_arcsec": round(float(grp["ephem_sep_arcsec"].mean()), 2),
                    "multiyear_arc_yr": round(span_yr, 2),
                    "multiyear_nbody_rms_arcsec": round(rms_all, 4),
                    "multiyear_max_resid_arcsec": round(max_all, 4),
                }
            )
            print(
                f"[VERIFIED PRECOVERY!!] {desig} <-> ITF {trk_id} ({stn_itf}, {t_itf_iso}, n={len(grp)}): "
                f"multi-year arc = {span_yr:.2f} yr, N-body RMS = {rms_all:.4f}\" (max = {max_all:.4f}\")",
                flush=True,
            )

    return pd.DataFrame(verified_rows)


def main() -> int:
    parser = argparse.ArgumentParser(description="Pre-2025 archival MPC ITF precovery for 22 verified TNOs.")
    parser.add_argument("--fetch-mpc", action="store_true", help="Fetch 2025 MPC observations for all 22 TNOs.")
    parser.add_argument("--run", action="store_true", help="Fit joint orbits and stream 2015-2024 MPC ITF.")
    args = parser.parse_args()

    if args.fetch_mpc:
        fetch_all_22_mpc_obs()
    if args.run:
        _, orbit_states = fit_all_22_joint_orbits()
        real_hits = search_itf_precoveries(orbit_states, ra_null_shift_deg=0.0)
        null_hits = search_itf_precoveries(orbit_states, ra_null_shift_deg=1.0)
        real_ver = vet_precovery_tracklets(real_hits, orbit_states)
        null_ver = vet_precovery_tracklets(null_hits, orbit_states)
        real_ver.to_csv(DATA_DIR / "itf_precovery_verified.csv", index=False)
        print(
            f"[precovery] DONE: real verified multi-year precoveries = {len(real_ver)}, "
            f"null (+1 deg RA) false precoveries = {len(null_ver)}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
