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

## 2. Live Southern Ecliptic Sweep (5 Fields, `RA = 315.0°–345.0°`)

After the single-field pilot (`AQR_345` at 4 nights / `1.0"` RMS, [`../data/live_run_summary.csv`](../data/live_run_summary.csv), which yielded 0 candidates and 1/3 shifted-sky null false positives), we tightened the selection threshold to $\ge 5$ nights and $\text{RMS} \le 0.50''$ and ran a 5-field sweep across the denser Aquarius–Capricornus Southern ecliptic strip (`r = 1.0°` Rubin `X05`, `r = 2.0°` MPC ITF, `>= 2024`). Metrics below are synchronized with [`../data/sweep_summary.csv`](../data/sweep_summary.csv).

| Field | Center (RA, Dec) | ITF Dets (Tracklets) | Slow ITF Seeds ($\le 15''/\text{hr}$) | Fink `X05` Alerts (`Nights`) | Candidates ($\ge 5\text{n}, \le 0.50''$) | Null FP / Trials |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `AQR_345` | `345.0°, -6.0°` | 2,053 (600) | 14 | 2,621 (8) | 0 | 0 / 3 |
| `AQR_337` | `337.5°, -9.0°` | 1,309 (386) | 10 | 5,493 (9) | 0 | 0 / 3 |
| `CAP_330` | `330.0°, -12.0°` | 1,602 (478) | 4 | 5,297 (7) | 0 | 0 / 3 |
| `CAP_322` | `322.5°, -14.5°` | 1,231 (361) | 8 | 3,704 (5) | 0 | 0 / 3 |
| `CAP_315` | `315.0°, -17.0°` | 1,306 (393) | 10 | 9,615 (5) | 0 | 0 / 3 |
| **Total** | **5 fields** | **7,501 (2,218)** | **46** | **26,730 (5–9)** | **0** | **0 / 15** |

---

## 3. Caveats & Next Steps

* **Empirical false-positive suppression verified:** Tightening from 4 nights / `1.0"` RMS (`1 / 3` null FPs in `AQR_345`) to 5 nights / `0.50"` RMS drove the empirical shifted-sky false-positive rate to `0 / 15` trials across all 5 fields, including `CAP_315` (9,615 alerts).
* **Fink conesearch multiplicity:** Fink's `/api/v1/conesearch` endpoint returns one record per `diaObjectId` (its latest alert). While true moving orphans produce a distinct `diaObjectId` per detection, a full multi-epoch Rubin orphan sweep via Pitt-Google BigQuery (`pitt_google_bigquery_orphan_sql`) or wider ecliptic tiling (`200+ deg²`) will increase the yield of $\ge 5$-night outer-Solar-System arcs.
* **Two-body vs. full N-body planetary perturbations:** The current pipeline uses `rebound` (`IAS15`) in the barycentric `GM_SSB` two-body approximation, which is accurate to sub-arcsecond precision over multi-month arcs for objects beyond 15 AU. Multi-year linkages or Centaurs passing close to giant planets should include full planetary perturbations in `rebound` (or `assist` / `Find_Orb` on Linux/macOS) prior to official MPC ADES submission.
