# Results & Calibration Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Offline Synthetic Validation Benchmark

Before running on live MPC ITF and Rubin `X05` orphan alerts, we validate the orbit-linking pipeline using three synthetic outer-Solar-System objects (a Centaur at 18 AU, a classical KBO at 42 AU, and a scattered-disk object at 58 AU) observed across five multi-survey nights (`W84`, `F51`, `X05`) over an 83-day arc, embedded in 25 random background clutter detections.

*Metrics below are synchronized with [`../data/validation_summary.csv`](../data/validation_summary.csv).*

| Metric | Value | Notes |
| :--- | :--- | :--- |
| Synthetic objects injected | 3 | Centaur (18 AU), KBO (42 AU), SDO (58 AU) |
| Blindly recovered ($\ge 80\%$ purity) | 3 | Multi-survey (`W84` + `F51` + `X05`) |
| Recovery completeness | 100.0% (3/3) | Fraction of injected orbits linked |
| Median astrometric RMS | 0.0584 arcsec | Barycentric two-body fit with light-time |
| Shifted-sky null trials | 3 | Per-night sky shifts breaking true arcs |
| Empirical null false positives | 0 (0.0 / trial) | Total spurious linkages across all null trials |

---

## 2. Live 63.6 deg² Southern Ecliptic Wide Sweep (Intra-Rubin KD-Tree + MPC ITF)

Building on the initial 5-field ITF-seeded sweep ([`../data/sweep_summary.csv`](../data/sweep_summary.csv), 0 candidates, 0/15 null FPs), we expanded to **9 contiguous Southern ecliptic tiles** (`r = 1.5°` Rubin `X05` = **63.6 deg²**, `r = 2.5°` MPC ITF, `>= 2024`) and enabled direct **intra-Rubin `X05` slow-mover pair seeding** (`link_heliocentric_kdtree`) bounded by the physical barycentric escape-velocity rate $\omega_{\max}(r_0) = 1.15 \sqrt{2\,GM_{\text{SSB}}} / r_0^{3/2}$. Metrics below are synchronized with [`../data/wide_sweep_summary.csv`](../data/wide_sweep_summary.csv) and [`../data/wide_sweep_skybot_matches.csv`](../data/wide_sweep_skybot_matches.csv).

| Tile | Center (RA, Dec) | ITF Dets (Tracklets) | Slow ITF Seeds | Fink `X05` Alerts (`Nights`) | Surviving Linkages | Null FP / Trials |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ECL_309` | `309.0°, -18.6°` | 1,222 (357) | 11 | 22,913 (5) | 0 | 0 / 2 |
| `ECL_312` | `312.5°, -17.7°` | 1,439 (427) | 10 | 20,891 (4) | 0 | 0 / 2 |
| `ECL_316` | `316.0°, -16.8°` | 2,059 (614) | 15 | 15,417 (6) | 0 | 0 / 2 |
| `ECL_319` | `319.5°, -15.7°` | 1,891 (551) | 8 | 9,460 (7) | 0 | 0 / 2 |
| `ECL_323` | `323.0°, -14.6°` | 1,882 (552) | 13 | 9,209 (5) | 4 (1 unique KBO) | 0 / 2 |
| `ECL_326` | `326.5°, -13.4°` | 1,787 (510) | 11 | 10,685 (10) | 1 (1 unique KBO) | 0 / 2 |
| `ECL_330` | `330.0°, -12.2°` | 2,219 (655) | 8 | 12,434 (9) | 0 | 0 / 2 |
| `ECL_333` | `333.5°, -10.9°` | 1,819 (539) | 5 | 11,186 (9) | 0 | 0 / 2 |
| `ECL_337` | `337.0°, -9.6°` | 2,112 (623) | 5 | 11,296 (9) | 0 | 0 / 2 |
| **Total** | **63.6 deg²** | **16,030 (4,668)** | **86** | **123,491 (4–10)** | **5 (2 unique KBOs)** | **0 / 18** |

### Blind Real-Sky Recoveries Verified via IMCCE SkyBot

Both distinct real-sky linkages recovered from Rubin `X05` unassociated alerts (`r:ssObjectId == 0`) match genuine ~42 AU Classical Kuiper Belt Objects discovered in 2025 whose ephemerides had drifted by `2.4"` and `6.3"` by mid-2026 (explaining why Rubin's prompt matcher left them unassociated). All 12 recovery observations are exported in MPC ADES PSV v2022 format in [`../data/wide_sweep_candidates.psv`](../data/wide_sweep_candidates.psv).

| Object | SkyBot Match | Class | $r_{\text{helio}}$ (AU) | SkyBot Offset | Rubin Nights (Dets) | Arc (days) | Orbit RMS | Rubin Photometry |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `SWP0001`–`0004` | **`2025 LU2`** | Classical KBO | 41.76 | `2.39"` | 5 (7) | 139.68 | `0.1026"` | `i = 22.07–22.70`, `z = 22.31–22.34` |
| `SWP0005` | **`2025 LP3`** | Classical KBO | 41.58 | `6.33"` | 5 (5) | 15.88 | `0.0345"` | `i = 22.38–22.48`, `r = 22.79` |

---

## 3. Caveats & Next Steps

* **Empirical false-positive suppression verified:** Across 63.6 deg² and 123,491 Rubin alerts, the 5-night / `0.50"` RMS threshold achieved **0 / 18** shifted-sky null false positives while blindly recovering 2 genuine ~42 AU Classical KBOs (`2025 LU2` and `2025 LP3`).
* **Scaling to unclaimed discoveries:** Because both recovered objects were 2025 KBOs at `i ~ 22.4`, extending this exact KD-tree pipeline to fainter magnitudes (`i = 23.0–24.5`) over a wider `200–500 deg²` ecliptic strip via Pitt-Google BigQuery (`pitt_google_bigquery_orphan_sql`) is the direct path to genuinely unclaimed KBO and Centaur discoveries.
* **Two-body vs. full N-body planetary perturbations:** The current pipeline uses `rebound` (`IAS15`) in the barycentric `GM_SSB` two-body approximation, which is accurate to sub-arcsecond precision over multi-month arcs for objects beyond 15 AU. Multi-year linkages or Centaurs passing close to giant planets should include full planetary perturbations in `rebound` (or `assist` / `Find_Orb` on Linux/macOS) prior to official MPC ADES submission.
