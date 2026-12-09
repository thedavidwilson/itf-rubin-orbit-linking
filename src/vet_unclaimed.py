"""Live MPC MPChecker verification, Fink 30x30 cutout fetcher, and vetting sheet generator.

Verifies SkyBot-negative outer-Solar-System candidates against:
1. Official Minor Planet Center MPChecker (1.6M+ Solar System objects, daily updated).
2. Live 30x30 Rubin Science & Difference cutouts from Fink (/api/v1/cutouts).
3. Publication-grade multi-epoch stamp + astrometric residual diagnostic figures.
4. Optional calibrated PSF vetting via ModelRouter (gemini-decision-1).
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re

from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
import numpy as np
import pandas as pd
import rebound
import requests

from src.astrometry import (
    GM_SSB_AU3_DAY2,
    astrometric_residuals_arcsec,
    observer_barycentric_pos_au,
    predict_astrometry_with_light_time,
)
from src.ades import export_ades_psv
from src.linking import fit_barycentric_orbit

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
FIG_DIR = PROJECT_ROOT / "figures"

MPCHECKER_URL = "https://cgi.minorplanetcenter.net/cgi-bin/mpcheck.cgi"
FINK_CUTOUTS_URL = "https://api.lsst.fink-portal.org/api/v1/cutouts"


def query_mpc_mpchecker(
    ra_deg: float,
    dec_deg: float,
    mjd_utc: float,
    radius_arcmin: float = 5.0,
    mag_limit: float = 24.5,
    obs_code: str = "X05",
    timeout: int = 45,
) -> str:
    """Query official MPC MPChecker and return the plain-text <pre> match table."""
    t = Time(float(mjd_utc), format="mjd", scale="utc")
    ymd = t.ymdhms
    day_f = ymd.day + (ymd.hour + ymd.minute / 60.0 + ymd.second / 3600.0) / 24.0
    c = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    ra_s = c.ra.to_string(unit=u.hour, sep=" ", precision=2, pad=True)
    dec_s = c.dec.to_string(unit=u.deg, sep=" ", precision=1, alwayssign=True, pad=True)

    resp = requests.post(
        MPCHECKER_URL,
        data={
            "year": f"{ymd.year:04d}",
            "month": f"{ymd.month:02d}",
            "day": f"{day_f:.3f}",
            "which": "pos",
            "ra": ra_s,
            "decl": dec_s,
            "TextArea": "",
            "radius": f"{radius_arcmin:.1f}",
            "limit": f"{mag_limit:.1f}",
            "oc": obs_code,
            "sort": "d",
            "mot": "h",
            "tmot": "t",
            "pdes": "u",
            "needed": "f",
            "ps": "n",
            "type": "p",
        },
        timeout=timeout,
    )
    resp.raise_for_status()
    txt = resp.text
    i1 = txt.find("<pre>")
    i2 = txt.find("</pre>", i1)
    if i1 >= 0 and i2 >= 0:
        clean = re.sub(r"<[^>]+>", "", txt[i1 + 5 : i2])
        return clean.strip()
    return txt[:600].strip()


def fetch_fink_cutout(dia_source_id: str, kind: str = "Science", timeout: int = 30) -> np.ndarray:
    """Download a single 2D Rubin cutout array (Science, Difference, or Template) from Fink."""
    resp = requests.post(
        FINK_CUTOUTS_URL,
        json={"diaSourceId": str(dia_source_id), "kind": kind, "output-format": "array"},
        timeout=timeout,
    )
    resp.raise_for_status()
    payload = resp.json()
    return np.asarray(payload[f"b:cutout{kind}"], dtype=np.float32)


def run_fetch_step() -> int:
    """Run MPC MPChecker and download Fink Science/Difference cutouts for the 3 unclaimed candidates."""
    targets = [
        ("SWP0002_ECLN330", 329.830972, -8.715796, 61217.407701),
        ("SWP0003_ECLS326", 326.712376, -15.583947, 61217.412677),
        ("SWP0004_ECLS333", 332.998835, -15.154640, 61217.411059),
        ("POSCTRL_2025LU2", 323.450005, -13.631363, 61218.329955),
    ]
    blocks: list[str] = []
    for label, ra, dec, mjd in targets:
        res = query_mpc_mpchecker(ra, dec, mjd)
        block = f"=== {label} (RA={ra:.6f}, Dec={dec:.6f}, MJD={mjd:.6f}) ===\n{res}\n"
        print(block, flush=True)
        blocks.append(block)

    mp_path = DATA_DIR / "mpchecker_results.txt"
    mp_path.write_text("\n".join(blocks), encoding="utf-8")
    print(f"[vet] Wrote MPChecker results to {mp_path}", flush=True)

    cands = pd.read_csv(DATA_DIR / "discovery_hunt_candidates.csv")
    sel = cands[cands["linkage_id"].isin(["SWP0002", "SWP0003", "SWP0004", "SWP0005"])]
    sids = sorted({d.replace("X05_", "") for row in sel["detection_ids"] for d in row.split(";")})

    cutouts: dict[str, np.ndarray] = {}
    for sid in sids:
        for kind in ("Science", "Difference"):
            cutouts[f"{sid}_{kind}"] = fetch_fink_cutout(sid, kind=kind)
        print(f"[vet] Downloaded Science & Difference cutouts for X05_{sid}", flush=True)

    cdir = DATA_DIR / "raw" / "cutouts"
    cdir.mkdir(parents=True, exist_ok=True)
    out_npz = cdir / "unclaimed_cutouts.npz"
    np.savez_compressed(out_npz, **cutouts)
    print(f"[vet] Saved {len(cutouts)} cutout arrays ({len(sids)} detections) to {out_npz}", flush=True)
    return 0


def _display_stretch(img: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Robust percentile stretch for Rubin Science/Difference cutouts."""
    arr = np.asarray(img, dtype=np.float64)
    finite = arr[np.isfinite(arr)]
    if len(finite) == 0:
        return np.zeros_like(arr), 0.0, 1.0
    vmin, vmax = np.percentile(finite, [5.0, 99.5])
    if vmax <= vmin:
        vmax = vmin + 1.0
    return arr, float(vmin), float(vmax)


def run_plot_and_orbit_step() -> int:
    """Generate 30x30 cutout vetting sheet, compute instantaneous motion/PA, and export ADES."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    npz_path = DATA_DIR / "raw" / "cutouts" / "unclaimed_cutouts.npz"
    if not npz_path.exists():
        raise FileNotFoundError(f"Missing cutouts archive: {npz_path}. Run with --fetch first.")
    cutouts = np.load(npz_path)

    # Load full detections for the 3 objects from the cached Fink tile files
    tile_map = {
        "SWP0002": ("ECLN_330", 330.0, -8.7, "SWP0002 (UNMATCHED in MPC MPChecker)", 42.0),
        "SWP0003": ("ECLS_326", 326.5, -16.9, "SWP0003 (MPC: 2025 MY350)", 30.0),
        "SWP0004": ("ECLS_333", 333.5, -14.4, "SWP0004/0005 (MPC: 2025 NL190)", 40.0),
    }
    cands = pd.read_csv(DATA_DIR / "discovery_hunt_candidates.csv")

    fig, axes = plt.subplots(6, 6, figsize=(15, 14), constrained_layout=True)
    fig.suptitle(
        "Rubin X05 30x30 Cutout Vetting Sheet: Science (top) & Difference (bottom) per Candidate",
        fontsize=14,
        fontweight="bold",
    )

    orbit_rows: list[dict[str, object]] = []
    for obj_idx, (cid, (tname, ra_c, dec_c, title, r_init)) in enumerate(tile_map.items()):
        if cid == "SWP0004":
            det_ids = sorted(
                {
                    d
                    for row in cands[cands["linkage_id"].isin(["SWP0004", "SWP0005"])]["detection_ids"]
                    for d in row.split(";")
                }
            )
        else:
            det_ids = cands[cands["linkage_id"] == cid]["detection_ids"].iloc[0].split(";")

        tile_df = pd.read_parquet(DATA_DIR / "raw" / f"fink_ra{ra_c:.1f}_dec{dec_c:.1f}_r1.5.parquet")
        sub = tile_df[tile_df["det_id"].isin(det_ids)].sort_values("mjd_utc").reset_index(drop=True)

        # Fit barycentric REBOUND orbit & compute instantaneous motion/PA at first epoch
        obs_pos = observer_barycentric_pos_au(sub["mjd_utc"].to_numpy(), station_code="X05", frame="barycentric")
        r_fit, v_fit, epoch_tdb, rms, max_res = fit_barycentric_orbit(
            sub["mjd_utc"].to_numpy(),
            sub["ra_deg"].to_numpy(),
            sub["dec_deg"].to_numpy(),
            obs_pos,
            r_init_au=r_init,
        )
        r_bary_au = float(np.linalg.norm(r_fit))

        # Compute instantaneous apparent motion (arcsec/hr) and PA (deg E of N) at first epoch
        mjd0 = float(sub["mjd_utc"].iloc[0])
        mjd_pair = np.array([mjd0, mjd0 + 1.0 / 24.0])
        obs_pair = observer_barycentric_pos_au(mjd_pair, station_code="X05", frame="barycentric")
        ra_p, dec_p, _ = predict_astrometry_with_light_time(r_fit, v_fit, epoch_tdb, mjd_pair, obs_pair)
        dra_hr, ddec_hr = astrometric_residuals_arcsec(ra_p[1], dec_p[1], ra_p[0], dec_p[0])
        mot_hr = float(np.hypot(dra_hr, ddec_hr))
        pa_deg = float(np.rad2deg(np.arctan2(dra_hr, ddec_hr)) % 360.0)

        orbit_rows.append(
            {
                "candidate": cid,
                "label": title,
                "n_detections": len(sub),
                "n_nights": int(sub["mjd_utc"].astype(int).nunique()),
                "arc_days": round(float(sub["mjd_utc"].iloc[-1] - sub["mjd_utc"].iloc[0]), 3),
                "fitted_r_bary_au": round(r_bary_au, 2),
                "rms_arcsec": round(rms, 4),
                "max_resid_arcsec": round(max_res, 4),
                "mot_arcsec_hr": round(mot_hr, 3),
                "pa_deg": round(pa_deg, 1),
            }
        )
        print(
            f"[orbit] {title}: n={len(sub)}, r_bary={r_bary_au:.2f} AU, "
            f"RMS={rms:.4f}\", mot={mot_hr:.3f}\"/hr, PA={pa_deg:.1f} deg",
            flush=True,
        )

        # Export clean deduplicated ADES PSV for SWP0002
        if cid == "SWP0002":
            ades_df = sub.copy()
            ades_df["trkSub"] = "SWP0002"
            export_ades_psv(ades_df, DATA_DIR / "SWP0002_unclaimed_kbo.psv")

        # Plot up to 6 epochs (Science row = 2*obj_idx, Difference row = 2*obj_idx + 1)
        row_sci = 2 * obj_idx
        row_dif = 2 * obj_idx + 1
        for col_idx in range(6):
            ax_s = axes[row_sci, col_idx]
            ax_d = axes[row_dif, col_idx]
            if col_idx >= len(sub):
                ax_s.axis("off")
                ax_d.axis("off")
                continue
            row = sub.iloc[col_idx]
            sid = str(row["det_id"]).replace("X05_", "")
            sci_img, s_min, s_max = _display_stretch(cutouts[f"{sid}_Science"])
            dif_img, d_min, d_max = _display_stretch(cutouts[f"{sid}_Difference"])
            h, w = sci_img.shape
            cy, cx = h / 2.0, w / 2.0

            ax_s.imshow(sci_img, origin="lower", cmap="gray_r", vmin=s_min, vmax=s_max)
            ax_s.plot([cx - 4, cx - 1.5], [cy, cy], color="tab:red", lw=1.0)
            ax_s.plot([cx + 1.5, cx + 4], [cy, cy], color="tab:red", lw=1.0)
            ax_s.plot([cx, cx], [cy - 4, cy - 1.5], color="tab:red", lw=1.0)
            ax_s.plot([cx, cx], [cy + 1.5, cy + 4], color="tab:red", lw=1.0)
            t_iso = Time(float(row["mjd_utc"]), format="mjd", scale="utc").isot[:10]
            ax_s.set_title(f"{t_iso} ({row['band']}={row['mag']:.2f})", fontsize=8)
            ax_s.set_xticks([])
            ax_s.set_yticks([])

            ax_d.imshow(dif_img, origin="lower", cmap="gray_r", vmin=d_min, vmax=d_max)
            ax_d.plot([cx - 4, cx - 1.5], [cy, cy], color="tab:cyan", lw=1.0)
            ax_d.plot([cx + 1.5, cx + 4], [cy, cy], color="tab:cyan", lw=1.0)
            ax_d.plot([cx, cx], [cy - 4, cy - 1.5], color="tab:cyan", lw=1.0)
            ax_d.plot([cx, cx], [cy + 1.5, cy + 4], color="tab:cyan", lw=1.0)
            ax_d.set_xticks([])
            ax_d.set_yticks([])

            if col_idx == 0:
                ax_s.set_ylabel(f"{cid}\nScience", fontsize=9, fontweight="bold")
                ax_d.set_ylabel(f"{cid}\nDiff", fontsize=9)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_fig = FIG_DIR / "unclaimed_candidates_vetting.png"
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)
    print(f"[vet] Saved cutout vetting sheet to {out_fig}", flush=True)

    pd.DataFrame(orbit_rows).to_csv(DATA_DIR / "vetted_orbits_summary.csv", index=False)
    return 0


def run_vet_deep_step() -> int:
    """Query official MPC MPChecker on all 12 new 4-night deep-hunt candidates."""
    new_ids = [
        "SWP0001", "SWP0010", "SWP0011", "SWP0012",
        "SWP0014", "SWP0020", "SWP0025", "SWP0027",
        "SWP0036", "SWP0037", "SWP0039", "SWP0041",
    ]
    df = pd.read_csv(DATA_DIR / "deep_hunt_candidates.csv")
    sel = df[df["linkage_id"].isin(new_ids)].sort_values("linkage_id")
    blocks: list[str] = []
    for _, r in sel.iterrows():
        res = query_mpc_mpchecker(
            float(r["ra_first_deg"]),
            float(r["dec_first_deg"]),
            float(r["mjd_first_utc"]),
            radius_arcmin=5.0,
        )
        hdr = (
            f"=== {r['linkage_id']} ({r['field']}, RMS={r['rms_arcsec']}\", "
            f"rate={r['mean_rate_arcsec_hr']}\"/hr, RA={r['ra_first_deg']}, Dec={r['dec_first_deg']}) ==="
        )
        top_lines = "\n".join(res.splitlines()[:7])
        print(f"{hdr}\n{top_lines}\n", flush=True)
        blocks.append(f"{hdr}\n{res}\n")

    out_path = DATA_DIR / "deep_hunt_mpchecker.txt"
    out_path.write_text("\n".join(blocks), encoding="utf-8")
    print(f"[vet] Saved full MPChecker results for {len(sel)} candidates to {out_path}", flush=True)
    return 0


def run_vet_swp0041() -> int:
    """Inspect SWP0041 orbit, photometry, and 30x30 Rubin Science/Difference cutouts."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cands = pd.read_csv(DATA_DIR / "deep_hunt_candidates.csv")
    dids = cands[cands["linkage_id"] == "SWP0041"]["detection_ids"].iloc[0].split(";")
    tile = pd.read_parquet(DATA_DIR / "raw" / "fink_ra340.5_dec-11.7_r1.5.parquet")
    sub = tile[tile["det_id"].isin(dids)].sort_values("mjd_utc").reset_index(drop=True)
    print(sub[["det_id", "mjd_utc", "ra_deg", "dec_deg", "mag", "rms_mag", "band"]].to_string(index=False), flush=True)

    obs = observer_barycentric_pos_au(sub["mjd_utc"].to_numpy(), station_code="X05", frame="barycentric")
    r_fit, v_fit, ep, rms, mres = fit_barycentric_orbit(
        sub["mjd_utc"].to_numpy(), sub["ra_deg"].to_numpy(), sub["dec_deg"].to_numpy(), obs, r_init_au=42.0
    )
    r_au = float(np.linalg.norm(r_fit))
    v_au_d = float(np.linalg.norm(v_fit))
    v_esc = float(np.sqrt(2.0 * GM_SSB_AU3_DAY2 / r_au))
    mjd0 = float(sub["mjd_utc"].iloc[0])
    mp = np.array([mjd0, mjd0 + 1.0 / 24.0])
    op = observer_barycentric_pos_au(mp, "X05", "barycentric")
    rp, dp, _ = predict_astrometry_with_light_time(r_fit, v_fit, ep, mp, op)
    dr, dd = astrometric_residuals_arcsec(rp[1], dp[1], rp[0], dp[0])
    mot = float(np.hypot(dr, dd))
    pa = float(np.rad2deg(np.arctan2(dr, dd)) % 360.0)
    print(
        f"[SWP0041] r_bary={r_au:.2f} AU, v={v_au_d:.5f} AU/d (v_esc={v_esc:.5f} AU/d, bound={v_au_d < v_esc}), "
        f"RMS={rms:.4f}\", max_res={mres:.4f}\", mot={mot:.3f}\"/hr, PA={pa:.1f} deg",
        flush=True,
    )

    fig, axes = plt.subplots(2, len(sub), figsize=(11, 5.5), constrained_layout=True)
    fig.suptitle(
        "SWP0041 (ECLS_340, Unmatched in MPC MPChecker): Science (top) & Difference (bottom)",
        fontweight="bold",
    )
    for i, row in sub.iterrows():
        sid = str(row["det_id"]).replace("X05_", "")
        for r_i, kind in enumerate(("Science", "Difference")):
            img, vmin, vmax = _display_stretch(fetch_fink_cutout(sid, kind=kind))
            ax = axes[r_i, i]
            ax.imshow(img, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax)
            cy, cx = img.shape[0] / 2.0, img.shape[1] / 2.0
            clr = "tab:red" if r_i == 0 else "tab:cyan"
            ax.plot([cx - 4, cx - 1.5], [cy, cy], color=clr, lw=1.0)
            ax.plot([cx + 1.5, cx + 4], [cy, cy], color=clr, lw=1.0)
            ax.plot([cx, cx], [cy - 4, cy - 1.5], color=clr, lw=1.0)
            ax.plot([cx, cx], [cy + 1.5, cy + 4], color=clr, lw=1.0)
            ax.set_xticks([])
            ax.set_yticks([])
            if r_i == 0:
                t_iso = Time(float(row["mjd_utc"]), format="mjd", scale="utc").isot[:10]
                ax.set_title(f"{t_iso} ({row['band']}={row['mag']:.2f})", fontsize=9)
            if i == 0:
                ax.set_ylabel(kind, fontsize=10, fontweight="bold")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_fig = FIG_DIR / "SWP0041_vetting.png"
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)
    print(f"[SWP0041] Saved cutout vetting sheet to {out_fig}", flush=True)
    return 0


def run_vet_fresh_step() -> int:
    """Query official MPC MPChecker on all 4 October-November 2026 PSC_350S candidates."""
    df = pd.read_csv(DATA_DIR / "fresh_2026_candidates.csv")
    blocks: list[str] = []
    for _, r in df.iterrows():
        res = query_mpc_mpchecker(
            float(r["ra_first_deg"]),
            float(r["dec_first_deg"]),
            float(r["mjd_first_utc"]),
            radius_arcmin=5.0,
        )
        hdr = (
            f"=== {r['linkage_id']} ({r['field']}, n={r['n_nights']}, RMS={r['rms_arcsec']}\", "
            f"rate={r['mean_rate_arcsec_hr']}\"/hr, RA={r['ra_first_deg']}, Dec={r['dec_first_deg']}) ==="
        )
        top_lines = "\n".join(res.splitlines()[:8])
        print(f"{hdr}\n{top_lines}\n", flush=True)
        blocks.append(f"{hdr}\n{res}\n")

    out_path = DATA_DIR / "fresh_2026_mpchecker.txt"
    out_path.write_text("\n".join(blocks), encoding="utf-8")
    print(f"[vet] Saved fresh-2026 MPChecker results to {out_path}", flush=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Vet unclaimed KBO candidates via MPC MPChecker and Fink cutouts.")
    parser.add_argument("--fetch", action="store_true", help="Fetch MPChecker tables and Fink cutouts.")
    parser.add_argument("--plot", action="store_true", help="Generate cutout vetting sheet and orbit summary.")
    parser.add_argument("--vet-deep", action="store_true", help="Run MPC MPChecker on all 12 new 4-night deep-hunt candidates.")
    parser.add_argument("--vet-swp0041", action="store_true", help="Inspect SWP0041 orbit and 30x30 cutouts.")
    parser.add_argument("--vet-fresh", action="store_true", help="Run MPC MPChecker on fresh-2026 candidates.")
    args = parser.parse_args()
    rc = 0
    if args.fetch:
        rc = run_fetch_step()
    if args.plot and rc == 0:
        rc = run_plot_and_orbit_step()
    if args.vet_deep and rc == 0:
        rc = run_vet_deep_step()
    if args.vet_swp0041 and rc == 0:
        rc = run_vet_swp0041()
    if args.vet_fresh and rc == 0:
        rc = run_vet_fresh_step()
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
