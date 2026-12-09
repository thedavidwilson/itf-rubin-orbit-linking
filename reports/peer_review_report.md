# Six-Stage Scientific Peer-Review Report (Final 22-TNO / RNAAS Release)

**Repository:** `itf-rubin-orbit-linking`  
**Audit Date:** 2026-12-09  
**Standards:** *A&A* / *ApJ* / *MNRAS* / *RNAAS* Referee Rubric (`astro-peer-reviewer`)  
**Executive Verdict:** **PASS — Ready for External Handoff (All CRITICAL and MAJOR findings resolved and verified)**

---

## 1. Severity Matrix (Full Lifecycle: Scaffold + Final 22-TNO Release)

| Category | CRITICAL | MAJOR | MINOR | Status |
| :--- | :---: | :---: | :---: | :--- |
| Assumptions | 0 | 0 | 0 | Verified (non-overlapping 37-tile geometry, bound-orbit physics) |
| Science & Astrophysics | 0 | 1 | 0 | Resolved (`PR-001`) |
| Data Processing & Code | 0 | 1 | 1 | Resolved (`PR-002`, `PR-003`) |
| Results & Consistency | 0 | 2 | 0 | Resolved (`PR-004`, `PR-005`) |
| Conclusions & Claims | 0 | 0 | 1 | Resolved (`PR-007`) |
| Prose & Presentation | 0 | 0 | 0 | Verified (`scan_prose.py`: 0 flagged words/phrases across 6 files) |

---

## 2. Final-Release Findings & Verified Resolutions (`PR-004` – `PR-007`)

### `PR-004` — MPC ITF Total Detection Count Mismatch in Docs
* **Severity:** `MAJOR`
* **Category:** `Results & Consistency`
* **Affected Files:** `README.md` (line 19), `docs/results.md` (lines 38, 54)
* **Verified Evidence:** Cross-checking `data/wide_sweep_summary.csv` (`16,430`), `data/discovery_hunt_summary.csv` (`32,077`), and `data/fresh_2026_summary.csv` (`26,093`) gave a true 37-tile MPC ITF total of **74,600** detections, whereas `README.md` quoted `73,853` and `docs/results.md` quoted `16,030` and `31,730`.
* **Scientific Impact:** Catalog-to-documentation numeric mismatch in headline survey counts.
* **Remediation Steps:** Updated `README.md` (`74,600`) and `docs/results.md` (`16,430` and `32,077`) to match the CSV tables verbatim.
* **Verification Check:** Re-ran deterministic CSV summation check; exact match confirmed.

### `PR-005` — Median N-Body RMS Rounding Mismatch (`41.7 mas` vs. `41.8 mas`)
* **Severity:** `MAJOR`
* **Category:** `Results & Consistency`
* **Affected Files:** `paper/rnaas_rubin_tno_recoveries.tex` (lines 17, 36, 43), `src/build_rnaas_pdf.py`, `README.md` (line 32), `docs/results.md` (line 88)
* **Verified Evidence:** The exact median of the 22 N-body RMS values in `data/mpc_22_tno_nbody_summary.csv` is `41.75 mas` (`(40.1 + 43.4) / 2`). Figure 1(c) printed `Median = 41.8 mas` while the Abstract, Section 3, Figure 1 caption, and README printed `41.7 mas`.
* **Scientific Impact:** Visible inconsistency between figure legend and adjacent caption/abstract.
* **Remediation Steps:** Standardized all prose, captions, and the rebuilt PDF to `41.8 mas`.
* **Verification Check:** Rebuilt `paper/rnaas_rubin_tno_recoveries.pdf` and verified exact agreement between Figure 1(c) and all text.

### `PR-007` — Pre-Guardrail 4-Night Null-Control Disclosure in *RNAAS* Manuscript
* **Severity:** `MINOR`
* **Category:** `Conclusions & Claims`
* **Affected Files:** `paper/rnaas_rubin_tno_recoveries.tex` (Section 2), `src/build_rnaas_pdf.py`
* **Verified Evidence:** Section 2 reported the `0/62` post-guardrail/5-night null trials without mentioning the `1/25` pre-guardrail 4-night null trial (`SWP0041`, unbound negative-flux dipole) that motivated the `v <= 1.05 v_esc` and finite-magnitude cuts.
* **Scientific Impact:** Reduced transparency regarding how selection cuts were calibrated.
* **Remediation Steps:** Added an explicit sentence in Section 2 documenting the `1/25` pre-guardrail null trial and how it motivated the bound-orbit and finite-magnitude guardrails.
* **Verification Check:** Re-ran `scan_prose.py` on `paper/rnaas_rubin_tno_recoveries.tex` (0 flagged words/phrases) and rebuilt the PDF.

---

## 3. Prior Scaffold-Stage Findings (`PR-001` – `PR-003`, Previously Resolved)

* **`PR-001` (`MAJOR`, `Science & Astrophysics`):** Fixed RA 0°/360° wrap-around in `build_intra_night_tracklets` (`src/linking.py`) via spherical unit-vector centroiding; regression-tested in `test_intra_night_tracklet_ra_wraparound`.
* **`PR-002` (`MAJOR`, `Data Processing & Code`):** Fixed multi-station ADES PSV headers (`src/ades.py`) to emit per-station `# observatory` / `! aperture` blocks; regression-tested in `test_multi_station_ades_psv_emits_per_station_headers`.
* **`PR-003` (`MINOR`, `Data Processing & Code`):** Removed unused imports in `src/ades.py`.

---

## 4. Final Verification Summary

* **37-Tile Footprint Geometry:** Deterministically checked all 666 tile pairs; **0** pairs have center separation `< 3.0°` (strictly non-overlapping, exact area `261.54 deg²`).
* **ADES PSV Integrity (`data/mpc_22_tno_recoveries.psv`):** **111** unique observations across **22** `provID`s, **0** duplicate `(provID, obsTime)` rows.
* **Joint 2025+2026 N-Body LOV Proofs (`data/joint_2025_2026_lov_verification.csv`):** `2025 OO737` (18 obs, 358.1 d, `0.1601"` RMS) and `2025 OU344` (19 obs, 482.7 d, `0.1703"` RMS).
* **Cutout Verification (`figures/all_22_tno_cutouts_gallery.png`):** Clean astronomical PSFs visually confirmed in Science and Difference images for all 22 TNOs.
* **Automated Audit (`reports/peer_review_audit.json`):** 6 prose files scanned (0 flagged words/phrases), 0 static code red flags, 0 reinvented-wheel flags, 19/19 `pytest` passing.
