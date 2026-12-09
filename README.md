# Linking Unclaimed Orbits in the MPC Isolated Tracklet File and Rubin Orphan Alerts

A laptop-scale Solar System astrometry project designed to link multi-night detections of slow-moving Centaurs and Kuiper Belt objects (KBOs) across the Minor Planet Center's **Isolated Tracklet File (ITF)** and public **Vera C. Rubin Observatory (`X05`)** orphan alerts.

---

## Why This Matters (Plain-English Summary)

Every clear night, wide-field telescopes detect thousands of faint points of light that move slowly against the background stars. When a survey sees an object on only one night, it cannot compute an orbit; those unlinked observations are deposited into the Minor Planet Center's **Isolated Tracklet File (ITF)**, which now holds millions of real detections from Pan-STARRS, DECam, ZTF, Catalina, ATLAS, and Rubin.

Meanwhile, the Rubin Observatory public alert stream (distributed via Fink and Pitt-Google BigQuery) emits thousands of unassociated "orphan" detections each night. Standard survey linkers focus on brighter, faster-moving Main Belt asteroids within a single lunation. Slow outer-Solar-System objects, such as Centaurs and KBOs drifting at 1 to 5 arcseconds per hour, often slip past intra-lunation linkers. Projecting detections into a heliocentric/barycentric frame removes Earth's parallactic loop. That projection allows a standard laptop to connect multi-month and multi-year tracklets across surveys using compact astrometric tables (< 200 MB), before inspecting 30x30 arcsecond archival cutouts.

---

## Current Status & Validation Results

> *Metrics below are synchronized with [`data/validation_summary.csv`](data/validation_summary.csv) (offline synthetic calibration), [`data/wide_sweep_summary.csv`](data/wide_sweep_summary.csv) (9-tile 63.6 deg² Southern ecliptic sweep), and [`data/wide_sweep_skybot_matches.csv`](data/wide_sweep_skybot_matches.csv) (IMCCE SkyBot vetting).*

* **63.6 deg² Southern ecliptic wide sweep (`RA = 309.0°–337.0°`, `Dec = -18.6° to -9.6°`, 9 tiles at `r = 1.5°` Rubin / `2.5°` ITF, `>= 2024`):** Screened 16,030 MPC ITF detections (4,668 tracklets; 86 slow outer-Solar-System seeds) and **123,491** live Fink Rubin `X05` orphan alerts (`r:ssObjectId == 0`) using our KD-tree intra-Rubin + ITF linker (`min_nights = 5`, `RMS <= 0.50 arcsec`).
* **Blind real-sky KBO recoveries:** Recovered **2 genuine ~42 AU Classical Kuiper Belt Objects** blindly from Rubin `X05` orphan alerts (0 unclaimed new discoveries):
  * **`2025 LU2`** (`ECL_323`): 7 detections across 5 nights, **139.7-day arc** (June–November 2026 including prograde turnaround), `RMS = 0.1026 arcsec`, `r_helio = 41.76 AU`, offset `2.39 arcsec` from SkyBot ephemeris (`i = 22.07–22.70`).
  * **`2025 LP3`** (`ECL_326`): 5 detections across 5 nights, **15.9-day arc**, `RMS = 0.0345 arcsec` (34.5 mas), `r_helio = 41.58 AU`, offset `6.33 arcsec` from SkyBot ephemeris (`i = 22.38–22.48`, `r = 22.79`).
* **Live shifted-sky null control (63.6 deg² sweep):** **0 false positives across 18 trials** (`empirical FPR = 0.0 / trial`).
* **Offline synthetic completeness:** 3 / 3 (100.0%), median astrometric RMS = 0.0584 arcsec across `W84`, `F51`, and `X05`, with 0 / 3 shifted-sky null false positives (see [Results](docs/results.md)).

---

## Explore the Project

* **[Detailed Results & Calibration Catalog](docs/results.md)**: Injection-recovery completeness, shifted-sky null-control false-positive rates, ADES verification, and future candidate tables.
* **[Process & Pipeline](docs/process.md)**: MPC ITF and Rubin broker data sources, heliocentric orbit-plane linking, `model_router` stamp vetting, and reproducibility commands.
* **[The Science](docs/science.md)**: Barycentric light-travel time, topocentric parallax across observatory baselines, gnomonic orbit-plane projection, and false-positive mitigation.
* **[Acronyms & Glossary](docs/acronyms.md)**: Alphabetical reference for all astronomy, survey, instrumentation, statistical, and software acronyms used in this project.
