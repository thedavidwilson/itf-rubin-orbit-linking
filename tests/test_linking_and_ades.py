"""Integration tests for heliocentric orbit-plane linking, null controls, ADES, and vetting."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src.ades import export_ades_psv, validate_ades_dataframe
from src.linking import build_intra_night_tracklets
from src.null_controls import run_validation_benchmark
from src.vetting import vet_candidate_stamps


def test_synthetic_injection_recovery_and_shifted_sky_null() -> None:
    """Blind linker must recover all 3 synthetic outer-Solar-System objects with 0 null FPs."""
    summary, detections, recovered = run_validation_benchmark(n_null_trials=2, seed=42)

    assert summary.n_injected == 3
    assert summary.n_recovered == 3
    assert summary.completeness == 1.0
    assert summary.median_rms_arcsec < 0.25
    assert summary.n_null_false_positives == 0
    assert summary.empirical_fpr_per_trial == 0.0
    assert len(recovered) >= 3


def test_ades_psv_export_and_validation(tmp_path: Path) -> None:
    df = pd.DataFrame(
        [
            {
                "trkSub": "LNK0001",
                "stn": "X05",
                "mjd_utc": 61200.1,
                "ra_deg": 15.123456,
                "dec_deg": -20.654321,
                "rms_ra_arcsec": 0.07,
                "rms_dec_arcsec": 0.07,
                "mag": 23.4,
                "rms_mag": 0.05,
                "band": "r",
                "astCat": "Gaia3",
                "photCat": "Gaia3",
            }
        ]
    )
    assert validate_ades_dataframe(df) == []
    out_file = export_ades_psv(df, tmp_path / "test_out.psv")
    text = out_file.read_text(encoding="utf-8")
    assert "# version=2022" in text
    assert "! mpcCode X05" in text
    assert "LNK0001 | CCD | X05 |" in text


def test_offline_vetting_returns_nan_not_zero() -> None:
    """Disabled/offline vetting must report NaN rather than a silent 0.0 probability."""
    res = vet_candidate_stamps("LNK0001", stamp_payload=None, router=None)
    assert not res.vetting_executed
    assert np.isnan(res.prob_real_psf)
    assert np.isnan(res.prob_unblended)
    assert res.artifact_class == "unmeasured_offline"


def test_intra_night_tracklet_ra_wraparound() -> None:
    """Tracklets straddling RA=0/360 deg must compute a spherical centroid near 0 deg, not 180 deg."""
    df = pd.DataFrame(
        [
            {"det_id": "D1", "mjd_utc": 61200.00, "ra_deg": 359.9995, "dec_deg": 10.0, "stn": "X05"},
            {"det_id": "D2", "mjd_utc": 61200.05, "ra_deg": 0.0005, "dec_deg": 10.0, "stn": "X05"},
        ]
    )
    trks = build_intra_night_tracklets(df, min_rate_arcsec_hr=0.5, max_rate_arcsec_hr=10.0)
    assert len(trks) == 1
    ra_mid = float(trks.iloc[0]["ra_mid"])
    assert ra_mid < 0.01 or ra_mid > 359.99


def test_multi_station_ades_psv_emits_per_station_headers(tmp_path: Path) -> None:
    """Multi-survey ADES PSV must emit separate observatory blocks with accurate apertures."""
    df = pd.DataFrame(
        [
            {"trkSub": "LNK0001", "stn": "W84", "mjd_utc": 61200.1, "ra_deg": 15.0, "dec_deg": -5.0},
            {"trkSub": "LNK0001", "stn": "X05", "mjd_utc": 61210.1, "ra_deg": 15.1, "dec_deg": -5.0},
        ]
    )
    out_file = export_ades_psv(df, tmp_path / "multi_stn.psv")
    text = out_file.read_text(encoding="utf-8")
    assert "! mpcCode W84" in text
    assert "! aperture 4.0" in text
    assert "! mpcCode X05" in text
    assert "! aperture 8.4" in text
