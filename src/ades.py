"""MPC ADES (Astrometry Data Exchange Standard) PSV v2022 exporter and validator."""

from __future__ import annotations

from pathlib import Path

from astropy.time import Time
import numpy as np
import pandas as pd

from src.astrometry import MPC_OBSERVATORIES

ADES_PSV_COLUMNS: tuple[str, ...] = (
    "provID",
    "trkSub",
    "mode",
    "stn",
    "obsTime",
    "ra",
    "dec",
    "rmsRA",
    "rmsDec",
    "astCat",
    "mag",
    "rmsMag",
    "band",
    "photCat",
    "notes",
)


def mjd_utc_to_ades_isot(mjd_utc: float) -> str:
    """Format a UTC MJD timestamp into MPC ADES ISO-8601 UTC string (YYYY-MM-DDThh:mm:ss.sssZ)."""
    t = Time(float(mjd_utc), format="mjd", scale="utc")
    return f"{t.isot}Z"


def validate_ades_dataframe(df: pd.DataFrame) -> list[str]:
    """Validate an astrometric observation table against MPC ADES constraints.

    Returns a list of human-readable error strings (empty if valid).
    """
    errors: list[str] = []
    required = {"trkSub", "stn", "mjd_utc", "ra_deg", "dec_deg"}
    missing = required - set(df.columns)
    if missing:
        errors.append(f"Missing required columns: {sorted(missing)}")
        return errors

    if len(df) == 0:
        errors.append("Observation table is empty.")
        return errors

    ra = df["ra_deg"].to_numpy(dtype=np.float64)
    dec = df["dec_deg"].to_numpy(dtype=np.float64)
    if np.any(~np.isfinite(ra)) or np.any((ra < 0.0) | (ra >= 360.0)):
        errors.append("RA values must be finite and in [0, 360) degrees.")
    if np.any(~np.isfinite(dec)) or np.any((dec < -90.0) | (dec > 90.0)):
        errors.append("Dec values must be finite and in [-90, +90] degrees.")

    if "stn" in df.columns:
        bad_stn = df["stn"].astype(str).str.len() != 3
        if bad_stn.any():
            errors.append("All MPC station codes ('stn') must be exactly 3 characters.")

    if "rms_ra_arcsec" in df.columns:
        rms_ra = df["rms_ra_arcsec"].to_numpy(dtype=np.float64)
        finite_rms = rms_ra[np.isfinite(rms_ra)]
        if np.any(finite_rms <= 0.0):
            errors.append("Astrometric uncertainties ('rms_ra_arcsec') must be strictly positive or NaN.")

    return errors


def export_ades_psv(
    observations: pd.DataFrame,
    out_path: Path | str,
    observer_name: str = "Automated ITF-Rubin Pipeline",
    measurer_name: str = "Automated ITF-Rubin Pipeline",
    telescope_design: str = "Reflector",
) -> Path:
    """Export validated candidate observations to MPC ADES Pipe-Separated Values (PSV) v2022.

    Emits a separate ``# observatory`` / ``# telescope`` header block per MPC station
    code so multi-survey linkages (e.g. W84 + F51 + X05) retain accurate per-telescope
    aperture metadata.
    """
    errors = validate_ades_dataframe(observations)
    if errors:
        raise ValueError("ADES validation failed: " + "; ".join(errors))

    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)

    lines: list[str] = ["# version=2022"]

    for stn, grp in observations.sort_values(["stn", "mjd_utc"]).groupby("stn", sort=True):
        stn_str = str(stn)
        site = MPC_OBSERVATORIES.get(stn_str)
        aperture_m = site.aperture_m if site is not None else float("nan")

        lines.extend(
            [
                "# observatory",
                f"! mpcCode {stn_str}",
                "# submitter",
                f"! name {observer_name}",
                "# observers",
                f"! name {observer_name}",
                "# measurers",
                f"! name {measurer_name}",
                "# telescope",
                f"! design {telescope_design}",
            ]
        )
        if np.isfinite(aperture_m):
            lines.append(f"! aperture {aperture_m:.1f}")
        lines.extend(
            [
                "! detector CCD",
                "# software",
                "! astrometry itf-rubin-orbit-linking v0.1.0",
                " | ".join(ADES_PSV_COLUMNS),
            ]
        )

        for _, row in grp.sort_values("mjd_utc").iterrows():
            prov_id = str(row.get("provID", "")).strip()
            trk_sub = str(row["trkSub"])[:7] if pd.notna(row["trkSub"]) else ""
            mode = str(row.get("mode", "CCD"))
            obs_time = mjd_utc_to_ades_isot(float(row["mjd_utc"]))
            ra_str = f"{float(row['ra_deg']):10.6f}"
            dec_str = f"{float(row['dec_deg']):+10.6f}"

            rms_ra_val = row.get("rms_ra_arcsec", np.nan)
            rms_dec_val = row.get("rms_dec_arcsec", np.nan)
            rms_ra = f"{float(rms_ra_val):.3f}" if np.isfinite(rms_ra_val) else ""
            rms_dec = f"{float(rms_dec_val):.3f}" if np.isfinite(rms_dec_val) else ""

            ast_cat = str(row.get("astCat", "Gaia3"))
            mag_val = row.get("mag", np.nan)
            rms_mag_val = row.get("rms_mag", np.nan)
            mag_str = f"{float(mag_val):.2f}" if np.isfinite(mag_val) else ""
            rms_mag_str = f"{float(rms_mag_val):.2f}" if np.isfinite(rms_mag_val) else ""
            band = str(row.get("band", "r")) if np.isfinite(mag_val) else ""
            phot_cat = str(row.get("photCat", "Gaia3")) if np.isfinite(mag_val) else ""
            notes = str(row.get("notes", ""))

            fields = [
                prov_id,
                trk_sub,
                mode,
                stn_str,
                obs_time,
                ra_str.strip(),
                dec_str.strip(),
                rms_ra,
                rms_dec,
                ast_cat,
                mag_str,
                rms_mag_str,
                band,
                phot_cat,
                notes,
            ]
            lines.append(" | ".join(fields))

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path
