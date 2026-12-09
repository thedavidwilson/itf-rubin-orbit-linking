"""Live data fetchers and parsers for MPC ITF and Rubin X05 orphan alerts.

Supports:
1. Streaming download and 80-column MPC astrometry parsing of the Minor Planet
   Center Isolated Tracklet File (https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz).
2. Zero-auth public queries to the Fink LSST/Rubin REST API
   (https://api.lsst.fink-portal.org/api/v1/conesearch) with strict TAI-to-UTC
   timescale conversion and single-epoch orphan filtering.
3. Parameterized Pitt-Google BigQuery SQL generation for bulk Rubin X05 orphan pulls.
"""

from __future__ import annotations

import gzip
from pathlib import Path
import time
from typing import Iterable

from astropy.time import Time
import astropy.units as u
import numpy as np
import pandas as pd
import requests

from src.astrometry import MPC_OBSERVATORIES, angular_separation_arcsec

MPC_ITF_URL = "https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz"
FINK_LSST_CONESEARCH_URL = "https://api.lsst.fink-portal.org/api/v1/conesearch"

FINK_DEFAULT_COLUMNS = (
    "r:diaSourceId,r:diaObjectId,r:ra,r:dec,r:midpointMjdTai,"
    "r:band,r:psfFlux,r:psfFluxErr,r:ssObjectId"
)


def mjd_tai_to_mjd_utc(mjd_tai: np.ndarray | float) -> np.ndarray:
    """Convert Rubin/LSST TAI MJD timestamps to UTC MJD (handling leap seconds exactly)."""
    arr = np.atleast_1d(np.asarray(mjd_tai, dtype=np.float64))
    t = Time(arr, format="mjd", scale="tai")
    return np.asarray(t.utc.mjd, dtype=np.float64)


def parse_mpc80_line(line: str) -> dict[str, object] | None:
    """Parse a single 80-column MPC optical astrometry observation record.

    Returns ``None`` for non-optical records (radar/satellite/roving/comment lines)
    or malformed lines. Preserves negative zero declination signs (e.g. ``-00 15 30.0``).
    """
    if len(line) < 80:
        return None
    note2 = line[14]
    # Keep optical CCD/CMOS/photographic records; skip satellite ('S'/'s'), radar ('R'/'r'), roving ('V'/'v')
    if note2 in {"S", "s", "R", "r", "V", "v"}:
        return None

    trk_id = line[5:12].strip()
    if not trk_id:
        return None

    stn = line[77:80].strip()
    if len(stn) != 3:
        return None

    # Date: YYYY MM DD.dddddd (UTC)
    date_str = line[15:32].strip()
    date_parts = date_str.split()
    if len(date_parts) != 3:
        return None
    try:
        year = int(date_parts[0])
        month = int(date_parts[1])
        day_float = float(date_parts[2])
    except ValueError:
        return None

    # RA: HH MM SS.sss
    ra_parts = line[32:44].strip().split()
    if len(ra_parts) != 3:
        return None
    try:
        ra_h, ra_m, ra_s = float(ra_parts[0]), float(ra_parts[1]), float(ra_parts[2])
        ra_deg = (ra_h + ra_m / 60.0 + ra_s / 3600.0) * 15.0
    except ValueError:
        return None

    # Dec: +/-DD MM SS.ss (explicit sign check preserves -00 deg!)
    dec_raw = line[44:56].strip()
    if not dec_raw:
        return None
    sign = -1.0 if dec_raw[0] == "-" else 1.0
    dec_unsigned = dec_raw[1:] if dec_raw[0] in "+-" else dec_raw
    dec_parts = dec_unsigned.split()
    if len(dec_parts) != 3:
        return None
    try:
        dec_d, dec_m, dec_s = float(dec_parts[0]), float(dec_parts[1]), float(dec_parts[2])
        dec_deg = sign * (dec_d + dec_m / 60.0 + dec_s / 3600.0)
    except ValueError:
        return None

    if not (0.0 <= ra_deg < 360.0 and -90.0 <= dec_deg <= 90.0):
        return None

    # Magnitude & band (optional)
    mag_str = line[65:70].strip()
    try:
        mag = float(mag_str) if mag_str else float("nan")
    except ValueError:
        mag = float("nan")
    band = line[70:71].strip() or ""

    # Exact UTC MJD via Astropy
    t0 = Time(f"{year:04d}-{month:02d}-01T00:00:00", format="isot", scale="utc")
    mjd_utc = float((t0 + (day_float - 1.0) * u.day).mjd)

    return {
        "trk_id": trk_id,
        "mjd_utc": mjd_utc,
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "mag": mag,
        "band": band,
        "stn": stn,
    }


def download_mpc_itf(
    dest_path: Path | str,
    url: str = MPC_ITF_URL,
    force: bool = False,
    timeout: int = 120,
) -> Path:
    """Download the compressed MPC Isolated Tracklet File (~125 MB) if not cached."""
    path = Path(dest_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size > 1_000_000 and not force:
        return path

    tmp_path = path.with_suffix(path.suffix + ".part")
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with tmp_path.open("wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
    tmp_path.replace(path)
    return path


def load_mpc_itf_cone(
    itf_gz_path: Path | str,
    ra_center_deg: float,
    dec_center_deg: float,
    radius_deg: float = 2.0,
    min_year: int = 2020,
    allowed_stations: Iterable[str] | None = None,
) -> pd.DataFrame:
    """Stream-parse a compressed MPC ITF file and extract detections inside a sky cone.

    Fast pre-filtering on year, station code, and declination box avoids expensive
    Astropy Time construction for out-of-field records.
    """
    allowed = set(allowed_stations) if allowed_stations is not None else set(MPC_OBSERVATORIES.keys())
    dec_min = max(-90.0, dec_center_deg - radius_deg - 0.1)
    dec_max = min(90.0, dec_center_deg + radius_deg + 0.1)
    cos_dec = max(np.cos(np.deg2rad(dec_center_deg)), 0.1)
    ra_half = min(180.0, (radius_deg + 0.1) / cos_dec)

    rows: list[dict[str, object]] = []
    det_counter = 0

    with gzip.open(itf_gz_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if len(line) < 80:
                continue
            stn = line[77:80].strip()
            if stn not in allowed:
                continue
            try:
                yr = int(line[15:19])
            except ValueError:
                continue
            if yr < min_year:
                continue

            # Quick declination degree pre-filter
            dec_raw = line[44:56].strip()
            if len(dec_raw) < 3:
                continue
            try:
                sign = -1.0 if dec_raw[0] == "-" else 1.0
                d_int = float(dec_raw[1:3] if dec_raw[0] in "+-" else dec_raw[0:2])
                dec_approx = sign * (d_int + 0.5)
            except ValueError:
                continue
            if not (dec_min - 1.0 <= dec_approx <= dec_max + 1.0):
                continue

            rec = parse_mpc80_line(line)
            if rec is None:
                continue

            # Quick RA wrap-aware pre-filter before exact Vincenty cone check
            dra = abs(((float(rec["ra_deg"]) - ra_center_deg + 180.0) % 360.0) - 180.0)
            if dra > ra_half:
                continue

            sep_deg = float(
                angular_separation_arcsec(
                    float(rec["ra_deg"]),
                    float(rec["dec_deg"]),
                    ra_center_deg,
                    dec_center_deg,
                )
            ) / 3600.0
            if sep_deg > radius_deg:
                continue

            det_counter += 1
            rows.append(
                {
                    "det_id": f"ITF_{rec['trk_id']}_{det_counter:06d}",
                    "source": "MPC_ITF",
                    "trk_orig": str(rec["trk_id"]),
                    "mjd_utc": float(rec["mjd_utc"]),
                    "ra_deg": float(rec["ra_deg"]),
                    "dec_deg": float(rec["dec_deg"]),
                    "rms_ra_arcsec": 0.15,
                    "rms_dec_arcsec": 0.15,
                    "mag": float(rec["mag"]),
                    "rms_mag": float("nan"),
                    "band": str(rec["band"]),
                    "stn": str(rec["stn"]),
                    "astCat": "Gaia3",
                    "photCat": "Gaia3",
                }
            )

    if not rows:
        return pd.DataFrame(
            columns=[
                "det_id",
                "source",
                "trk_orig",
                "mjd_utc",
                "ra_deg",
                "dec_deg",
                "rms_ra_arcsec",
                "rms_dec_arcsec",
                "mag",
                "rms_mag",
                "band",
                "stn",
                "astCat",
                "photCat",
            ]
        )
    return pd.DataFrame(rows)


def load_mpc_itf_multi_cone(
    itf_gz_path: Path | str,
    fields: list[tuple[str, float, float, float]],
    min_year: int = 2024,
    allowed_stations: Iterable[str] | None = None,
) -> dict[str, pd.DataFrame]:
    """Stream-parse compressed MPC ITF once and partition detections into multiple sky cones.

    Parameters
    ----------
    fields : list of (field_name, ra_center_deg, dec_center_deg, radius_deg)
    """
    allowed = set(allowed_stations) if allowed_stations is not None else set(MPC_OBSERVATORIES.keys())
    boxes = []
    for name, ra_c, dec_c, rad in fields:
        cos_d = max(np.cos(np.deg2rad(dec_c)), 0.1)
        boxes.append(
            (
                name,
                ra_c,
                dec_c,
                rad,
                max(-90.0, dec_c - rad - 1.1),
                min(90.0, dec_c + rad + 1.1),
                min(180.0, (rad + 0.1) / cos_d),
            )
        )
    global_dec_min = min(b[4] for b in boxes)
    global_dec_max = max(b[5] for b in boxes)

    rows_by_field: dict[str, list[dict[str, object]]] = {b[0]: [] for b in boxes}
    det_counter = 0

    with gzip.open(itf_gz_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if len(line) < 80:
                continue
            stn = line[77:80].strip()
            if stn not in allowed:
                continue
            try:
                yr = int(line[15:19])
            except ValueError:
                continue
            if yr < min_year:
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
            if not (global_dec_min <= dec_approx <= global_dec_max):
                continue

            rec = parse_mpc80_line(line)
            if rec is None:
                continue
            ra_val = float(rec["ra_deg"])
            dec_val = float(rec["dec_deg"])

            for name, ra_c, dec_c, rad, d_min, d_max, ra_half in boxes:
                if not (d_min <= dec_val <= d_max):
                    continue
                dra = abs(((ra_val - ra_c + 180.0) % 360.0) - 180.0)
                if dra > ra_half:
                    continue
                sep_deg = float(angular_separation_arcsec(ra_val, dec_val, ra_c, dec_c)) / 3600.0
                if sep_deg > rad:
                    continue
                det_counter += 1
                rows_by_field[name].append(
                    {
                        "det_id": f"ITF_{rec['trk_id']}_{det_counter:06d}",
                        "source": "MPC_ITF",
                        "trk_orig": str(rec["trk_id"]),
                        "mjd_utc": float(rec["mjd_utc"]),
                        "ra_deg": ra_val,
                        "dec_deg": dec_val,
                        "rms_ra_arcsec": 0.15,
                        "rms_dec_arcsec": 0.15,
                        "mag": float(rec["mag"]),
                        "rms_mag": float("nan"),
                        "band": str(rec["band"]),
                        "stn": str(rec["stn"]),
                        "astCat": "Gaia3",
                        "photCat": "Gaia3",
                    }
                )

    empty_cols = [
        "det_id", "source", "trk_orig", "mjd_utc", "ra_deg", "dec_deg",
        "rms_ra_arcsec", "rms_dec_arcsec", "mag", "rms_mag", "band",
        "stn", "astCat", "photCat",
    ]
    return {
        name: (pd.DataFrame(rlist) if rlist else pd.DataFrame(columns=empty_cols))
        for name, rlist in rows_by_field.items()
    }


def filter_slow_itf_tracklets(
    itf_df: pd.DataFrame,
    max_rate_arcsec_hr: float = 15.0,
) -> pd.DataFrame:
    """Retain slow-moving outer-Solar-System MPC ITF tracklets (plus singletons).

    Computes the intra-night sky rate for each multi-exposure ``trk_orig`` group and
    rejects fast Main Belt movers (typically 20-60 arcsec/hr) that cannot belong to
    Centaur or KBO orbits. Returns one representative detection (first exposure) per
    surviving tracklet with an ``intra_rate_arcsec_hr`` column (NaN for singletons).
    """
    if itf_df.empty:
        out = itf_df.copy()
        out["intra_rate_arcsec_hr"] = pd.Series(dtype=np.float64)
        return out

    kept_rows: list[dict[str, object]] = []
    for _, grp in itf_df.sort_values("mjd_utc").groupby("trk_orig", sort=False):
        if len(grp) >= 2:
            dt_hr = float(grp["mjd_utc"].iloc[-1] - grp["mjd_utc"].iloc[0]) * 24.0
            if dt_hr > 0.02:
                sep = float(
                    angular_separation_arcsec(
                        float(grp["ra_deg"].iloc[0]),
                        float(grp["dec_deg"].iloc[0]),
                        float(grp["ra_deg"].iloc[-1]),
                        float(grp["dec_deg"].iloc[-1]),
                    )
                )
                rate = sep / dt_hr
                if rate > max_rate_arcsec_hr:
                    continue
            else:
                rate = float("nan")
        else:
            rate = float("nan")

        row = grp.iloc[0].to_dict()
        row["intra_rate_arcsec_hr"] = rate
        kept_rows.append(row)

    if not kept_rows:
        out = itf_df.iloc[0:0].copy()
        out["intra_rate_arcsec_hr"] = pd.Series(dtype=np.float64)
        return out
    return pd.DataFrame(kept_rows).sort_values("mjd_utc").reset_index(drop=True)


def filter_fink_orphan_alerts(raw_df: pd.DataFrame, max_dia_object_count: int = 1) -> pd.DataFrame:
    """Filter raw Fink LSST alerts to unassociated Rubin X05 moving-object orphans.

    Keeps alerts where:
    - ``r:ssObjectId == 0`` (or NaN): unassociated with any known MPC Solar System object.
    - ``r:diaObjectId`` appears at most ``max_dia_object_count`` times (default 1),
      rejecting stationary variable stars, AGN, and supernovae.
    Converts ``r:midpointMjdTai`` (TAI) to exact UTC MJD and ``r:psfFlux`` (nJy) to AB mag.
    """
    if raw_df.empty:
        return pd.DataFrame(
            columns=[
                "det_id",
                "source",
                "trk_orig",
                "mjd_utc",
                "ra_deg",
                "dec_deg",
                "rms_ra_arcsec",
                "rms_dec_arcsec",
                "mag",
                "rms_mag",
                "band",
                "stn",
                "astCat",
                "photCat",
            ]
        )

    df = raw_df.copy()
    ss_id = pd.to_numeric(df.get("r:ssObjectId", 0), errors="coerce").fillna(0)
    df = df[ss_id == 0].copy()
    if df.empty:
        return filter_fink_orphan_alerts(pd.DataFrame())

    # Reject stationary multi-epoch DIAObjects (supernovae, variable stars, AGN)
    if "r:diaObjectId" in df.columns:
        obj_counts = df["r:diaObjectId"].value_counts(dropna=False)
        keep_mask = df["r:diaObjectId"].isna() | (df["r:diaObjectId"] == 0) | (
            df["r:diaObjectId"].map(obj_counts) <= max_dia_object_count
        )
        df = df[keep_mask].copy()

    if df.empty:
        return filter_fink_orphan_alerts(pd.DataFrame())

    mjd_tai = df["r:midpointMjdTai"].to_numpy(dtype=np.float64)
    mjd_utc = mjd_tai_to_mjd_utc(mjd_tai)

    flux = pd.to_numeric(df.get("r:psfFlux", np.nan), errors="coerce").to_numpy(dtype=np.float64)
    flux_err = pd.to_numeric(df.get("r:psfFluxErr", np.nan), errors="coerce").to_numpy(dtype=np.float64)

    mag = np.full(len(df), np.nan, dtype=np.float64)
    rms_mag = np.full(len(df), np.nan, dtype=np.float64)
    pos = np.isfinite(flux) & (flux > 0.0)
    mag[pos] = 31.4 - 2.5 * np.log10(flux[pos])
    pos_err = pos & np.isfinite(flux_err) & (flux_err > 0.0)
    rms_mag[pos_err] = (2.5 / np.log(10.0)) * (flux_err[pos_err] / flux[pos_err])

    src_ids = df["r:diaSourceId"].astype(str).to_numpy()
    bands = df.get("r:band", pd.Series([""] * len(df))).astype(str).to_numpy()

    return pd.DataFrame(
        {
            "det_id": [f"X05_{sid}" for sid in src_ids],
            "source": "FINK_RUBIN_X05",
            "trk_orig": src_ids,
            "mjd_utc": mjd_utc,
            "ra_deg": df["r:ra"].to_numpy(dtype=np.float64) % 360.0,
            "dec_deg": df["r:dec"].to_numpy(dtype=np.float64),
            "rms_ra_arcsec": 0.08,
            "rms_dec_arcsec": 0.08,
            "mag": mag,
            "rms_mag": rms_mag,
            "band": bands,
            "stn": "X05",
            "astCat": "Gaia3",
            "photCat": "Gaia3",
        }
    )


def fetch_fink_rubin_orphans(
    ra_center_deg: float,
    dec_center_deg: float,
    radius_arcsec: float = 3600.0,
    timeout: int = 90,
    max_retries: int = 3,
) -> tuple[pd.DataFrame, int]:
    """Query Fink LSST conesearch API with retry backoff and return (orphan_df, raw_alert_count)."""
    payload = {
        "ra": f"{ra_center_deg:.6f}",
        "dec": f"{dec_center_deg:.6f}",
        "radius": f"{radius_arcsec:.1f}",
        "columns": FINK_DEFAULT_COLUMNS,
        "output-format": "json",
    }
    last_err: Exception | None = None
    for attempt in range(max_retries):
        try:
            resp = requests.post(FINK_LSST_CONESEARCH_URL, json=payload, timeout=timeout)
            if resp.status_code in {502, 503, 504, 429} and attempt + 1 < max_retries:
                time.sleep(2.0 * (attempt + 1))
                continue
            resp.raise_for_status()
            records = resp.json()
            raw_count = len(records)
            if not records:
                return filter_fink_orphan_alerts(pd.DataFrame()), 0
            raw_df = pd.DataFrame(records)
            return filter_fink_orphan_alerts(raw_df), raw_count
        except (requests.RequestException, ValueError) as exc:
            last_err = exc
            if attempt + 1 < max_retries:
                time.sleep(2.0 * (attempt + 1))
                continue
            raise
    raise RuntimeError(f"Fink conesearch failed after {max_retries} attempts: {last_err}")


def pitt_google_bigquery_orphan_sql(
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    mjd_tai_min: float = 61000.0,
) -> str:
    """Return a parameterized Pitt-Google BigQuery SQL query for Rubin X05 orphan alerts."""
    return f"""
SELECT
  diaSource.diaSourceId AS diaSourceId,
  diaSource.diaObjectId AS diaObjectId,
  diaSource.ra AS ra_deg,
  diaSource.dec AS dec_deg,
  diaSource.midpointMjdTai AS midpointMjdTai,
  diaSource.band AS band,
  diaSource.psfFlux AS psfFlux,
  diaSource.psfFluxErr AS psfFluxErr
FROM `pitt-google-broker.lsst_alerts.alerts`
WHERE ssObject IS NULL
  AND diaSource.midpointMjdTai >= {mjd_tai_min:.2f}
  AND diaSource.ra BETWEEN {ra_min:.4f} AND {ra_max:.4f}
  AND diaSource.dec BETWEEN {dec_min:.4f} AND {dec_max:.4f}
  AND diaSource.psfFlux > 0
""".strip()


def check_known_objects_skybot(
    ra_deg: float,
    dec_deg: float,
    mjd_utc: float,
    radius_arcsec: float = 60.0,
) -> pd.DataFrame:
    """Cross-match a candidate position/epoch against known Solar System objects via astroquery SkyBot."""
    from astropy.coordinates import SkyCoord
    from astroquery.imcce import Skybot

    field = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    epoch = Time(float(mjd_utc), format="mjd", scale="utc")
    try:
        table = Skybot.cone_search(field, radius_arcsec * u.arcsec, epoch)
        return table.to_pandas()
    except RuntimeError:
        # SkyBot raises RuntimeError when no known Solar System body is found in the cone
        return pd.DataFrame()
