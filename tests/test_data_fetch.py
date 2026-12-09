"""Unit tests for MPC 80-column ITF parsing, TAI-to-UTC conversion, and Fink orphan filtering."""

from __future__ import annotations

import numpy as np
import pandas as pd

from src.data_fetch import (
    filter_fink_orphan_alerts,
    mjd_tai_to_mjd_utc,
    parse_mpc80_line,
)


def test_tai_to_utc_offset_is_37_seconds() -> None:
    """In 2026, TAI leads UTC by exactly 37 leap seconds."""
    mjd_tai = 61383.3142466429
    mjd_utc = mjd_tai_to_mjd_utc(mjd_tai)[0]
    offset_sec = (mjd_tai - mjd_utc) * 86_400.0
    assert np.isclose(offset_sec, 37.0, atol=1e-4)


def test_parse_mpc80_preserves_negative_zero_declination() -> None:
    """Declination '-00 15 30.0' must parse to -0.258333 deg, never +0.258333 deg."""
    line = (
        "     K26A01A  C2026 11 15.25000 23 00 00.00 -00 15 30.0          23.1 r      X05"
    )
    assert len(line) == 80
    rec = parse_mpc80_line(line)
    assert rec is not None
    assert rec["stn"] == "X05"
    assert np.isclose(rec["ra_deg"], 345.0, atol=1e-6)
    assert np.isclose(rec["dec_deg"], -(15.0 / 60.0 + 30.0 / 3600.0), atol=1e-6)
    assert np.isclose(rec["mag"], 23.1, atol=1e-6)
    assert rec["band"] == "r"


def test_filter_fink_orphan_alerts_rejects_stationary_and_known_sso() -> None:
    raw = pd.DataFrame(
        [
            # True single-epoch orphan (keep)
            {
                "r:diaSourceId": 1001,
                "r:diaObjectId": 9001,
                "r:ra": 345.1,
                "r:dec": -6.2,
                "r:midpointMjdTai": 61380.1,
                "r:band": "r",
                "r:psfFlux": 1000.0,
                "r:psfFluxErr": 50.0,
                "r:ssObjectId": 0,
            },
            # Known SSO (reject)
            {
                "r:diaSourceId": 1002,
                "r:diaObjectId": 9002,
                "r:ra": 345.2,
                "r:dec": -6.1,
                "r:midpointMjdTai": 61380.2,
                "r:band": "r",
                "r:psfFlux": 2000.0,
                "r:psfFluxErr": 40.0,
                "r:ssObjectId": 55555,
            },
            # Stationary multi-epoch transient (2 detections of same diaObjectId -> reject both)
            {
                "r:diaSourceId": 1003,
                "r:diaObjectId": 9003,
                "r:ra": 345.3,
                "r:dec": -6.3,
                "r:midpointMjdTai": 61375.0,
                "r:band": "g",
                "r:psfFlux": 5000.0,
                "r:psfFluxErr": 100.0,
                "r:ssObjectId": 0,
            },
            {
                "r:diaSourceId": 1004,
                "r:diaObjectId": 9003,
                "r:ra": 345.30001,
                "r:dec": -6.30001,
                "r:midpointMjdTai": 61380.0,
                "r:band": "g",
                "r:psfFlux": 4800.0,
                "r:psfFluxErr": 100.0,
                "r:ssObjectId": 0,
            },
        ]
    )
    orphans = filter_fink_orphan_alerts(raw)
    assert len(orphans) == 1
    assert orphans.iloc[0]["det_id"] == "X05_1001"
    # AB mag for 1000 nJy = 31.4 - 2.5 * log10(1000) = 23.9
    assert np.isclose(orphans.iloc[0]["mag"], 23.9, atol=1e-6)
