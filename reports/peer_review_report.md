# Six-Stage Scientific Peer-Review Report

**Repository:** `itf-rubin-orbit-linking`  
**Audit Date:** 2026-12-09  
**Standards:** *A&A* / *ApJ* / *MNRAS* Referee Rubric (`astro-peer-reviewer`)  
**Executive Verdict:** **PASS (All CRITICAL and MAJOR findings resolved and regression-tested)**

---

## 1. Severity Matrix

| Category | CRITICAL | MAJOR | MINOR | Status |
| :--- | :---: | :---: | :---: | :--- |
| Assumptions | 0 | 0 | 0 | Verified |
| Science & Astrophysics | 0 | 1 | 0 | Resolved (`PR-001`) |
| Data Processing & Code | 0 | 1 | 1 | Resolved (`PR-002`, `PR-003`) |
| Results & Consistency | 0 | 0 | 0 | Verified against `data/validation_summary.csv` |
| Conclusions & Claims | 0 | 0 | 0 | Verified (0 fabricated sky claims) |
| Prose & Presentation | 0 | 0 | 0 | Verified (`scan_prose.py`: 0 flagged words/phrases) |

---

## 2. Detailed Findings & Verified Resolutions

### `PR-001` — Intra-Night Tracklet RA Mean Wrap-Around Bug
* **Severity:** `MAJOR`
* **Category:** `Science & Astrophysics`
* **Affected Files:** `src/linking.py` (line 158, prior to remediation)
* **Verified Evidence:** `build_intra_night_tracklets` previously computed `"ra_mid": float(np.mean(ras[members]))`. For an outer-Solar-System tracklet crossing the vernal equinox ($\alpha \approx 359.9995^\circ \to 0.0005^\circ$), arithmetic averaging yields $\alpha_{\text{mid}} = 180.0^\circ$, placing the tracklet centroid on the opposite side of the celestial sphere.
* **Scientific Impact:** Breaks cross-night linking and archival stamp lookup for any object near $\alpha = 0^\circ/360^\circ$.
* **Remediation Steps:** Replaced arithmetic averaging with spherical unit-vector averaging (`unit_vector_to_radec(np.mean(radec_to_unit_vector(ras[members], decs[members]), axis=0))`).
* **Verification Check:** Added regression test `test_intra_night_tracklet_ra_wraparound` in `tests/test_linking_and_ades.py`; verified `uv run pytest -v` passes.

### `PR-002` — Multi-Station ADES PSV Header & Aperture Mismatch
* **Severity:** `MAJOR`
* **Category:** `Data Processing & Code`
* **Affected Files:** `src/ades.py` (lines 72–86, prior to remediation), `src/astrometry.py` (lines 41–60)
* **Verified Evidence:** `export_ades_psv` previously emitted a single `# observatory` header using the first row's `stn` (`W84`) paired with a hardcoded `! aperture 8.4` (Rubin `X05`), even when the exported linkage combined detections from `W84` (4.0 m DECam), `F51` (1.8 m Pan-STARRS 1), and `X05` (8.4 m Rubin).
* **Scientific Impact:** Invalidates MPC ADES PSV v2022 submission metadata for cross-survey linkages.
* **Remediation Steps:** Added `aperture_m` to `ObservatorySite` in `src/astrometry.py` and refactored `export_ades_psv` to emit per-station `# observatory` / `# telescope` header blocks with accurate observatory apertures.
* **Verification Check:** Added regression test `test_multi_station_ades_psv_emits_per_station_headers` in `tests/test_linking_and_ades.py` and regenerated `data/sample_synthetic_linkage.psv`.

### `PR-003` — Unused Imports in ADES Module
* **Severity:** `MINOR`
* **Category:** `Data Processing & Code`
* **Affected Files:** `src/ades.py` (lines 5, 7, prior to remediation)
* **Verified Evidence:** `datetime.timezone` and `typing.Iterable` were imported without use.
* **Scientific Impact:** None (code hygiene).
* **Remediation Steps:** Removed unused imports from `src/ades.py`.
* **Verification Check:** Re-ran deterministic audit (`reports/peer_review_audit.json`, 0 static code flags) and `uv run pytest -v`.

---

## 3. Verification Summary

* **Automated Audit (`reports/peer_review_audit.json`):** 4 documentation files scanned, 0 flagged LLM words, 0 flagged phrases, 0 duplicate sentences, 0 static code red flags.
* **Catalog-to-Docs Sync:** `README.md` and `docs/results.md` match `data/validation_summary.csv` verbatim (`3/3` synthetic objects recovered, `100.0%` completeness, `0.0584 arcsec` median RMS, `0/3` shifted-sky null false positives).
* **Physics Checks Verified:** UTC-to-TDB conversion (~69.184 s), TAI-to-UTC conversion (37.0 s for Rubin `midpointMjdTai`), topocentric parallax baseline (`X05` vs. `F51` ~10,000 km), iterative barycentric light-travel time (~5.8 hr at 42 AU), energy/angular-momentum conservation to `1e-13` in `rebound` (`IAS15`), `astropy.coordinates` spherical tangent-plane offsets, and explicit `NaN` handling for unmeasured offline vetting probabilities.
