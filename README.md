# Linking Unclaimed Orbits in the MPC Isolated Tracklet File and Rubin Orphan Alerts

A laptop-scale Solar System astrometry project designed to link multi-night detections of slow-moving Centaurs and Kuiper Belt objects (KBOs) across the Minor Planet Center's **Isolated Tracklet File (ITF)** and public **Vera C. Rubin Observatory (`X05`)** orphan alerts.

---

## Why This Matters (Plain-English Summary)

Every clear night, wide-field telescopes detect thousands of faint points of light that move slowly against the background stars. When a survey sees an object on only one night, it cannot compute an orbit; those unlinked observations are deposited into the Minor Planet Center's **Isolated Tracklet File (ITF)**, which now holds millions of real detections from Pan-STARRS, DECam, ZTF, Catalina, ATLAS, and Rubin.

Meanwhile, the Rubin Observatory public alert stream (distributed via Fink and Pitt-Google BigQuery) emits thousands of unassociated "orphan" detections each night. Standard survey linkers focus on brighter, faster-moving Main Belt asteroids within a single lunation. Slow outer-Solar-System objects, such as Centaurs and KBOs drifting at 1 to 5 arcseconds per hour, often slip past intra-lunation linkers. Projecting detections into a heliocentric/barycentric frame removes Earth's parallactic loop. That projection allows a standard laptop to connect multi-month and multi-year tracklets across surveys using compact astrometric tables (< 200 MB), before inspecting 30x30 arcsecond archival cutouts.

---

## Current Status & Validation Results

> *Metrics below are synchronized with [`data/validation_summary.csv`](data/validation_summary.csv) (offline synthetic calibration), [`data/wide_sweep_summary.csv`](data/wide_sweep_summary.csv) & [`data/wide_sweep_skybot_matches.csv`](data/wide_sweep_skybot_matches.csv) (9-tile ecliptic core, 63.6 deg²), and [`data/discovery_hunt_summary.csv`](data/discovery_hunt_summary.csv) & [`data/discovery_hunt_skybot_matches.csv`](data/discovery_hunt_skybot_matches.csv) (16-tile off-ecliptic hunt, 113.1 deg²).*

* **Total Southern ecliptic survey completed (`176.7 deg²`, 25 tiles at `r = 1.5°` Rubin / `2.5°` ITF, `>= 2024`):** Screened **298,449** live Fink Rubin `X05` orphan alerts (`r:ssObjectId == 0`) and **47,760** MPC ITF detections (279 slow outer-Solar-System seeds) using our KD-tree intra-Rubin + ITF linker (`min_nights = 5`, `RMS <= 0.50 arcsec`).
* **Empirical shifted-sky null controls (`176.7 deg²`):** **0 false positives across 50 trials** (`empirical FPR = 0.0 / trial`).
* **Blind recoveries of known 2025 KBOs (4 objects):** Recovered **`2025 LU2`** (41.76 AU Classical KBO, 139.7-day arc, `0.1026"` RMS), **`2025 LP3`** (41.58 AU Classical KBO, `0.0345"` RMS), **`2025 MA351`** (32.30 AU 3:2 Resonant KBO, `0.0434"` RMS), and **`2025 NY190`** (55.76 AU Detached KBO, 6 nights, `0.0279"` RMS)—all unassociated in Rubin `ssObjectId = 0`.
* **SkyBot-negative outer-Solar-System discovery candidates (3 objects, pending MPC MPChecker & 30x30 stamp vetting):**
  * **`SWP0002`** (`ECLN_330`): 5 nights, 14.94-day arc, **`0.0290"` RMS**, `1.79"/hr`, `i = 22.87–23.10`.
  * **`SWP0003`** (`ECLS_326`): 5 nights, 15.88-day arc, **`0.0229"` RMS**, `2.36"/hr`, `i = 22.63–23.03`, `r = 23.53` (0 TNOs/Centaurs within 300").
  * **`SWP0004` / `SWP0005`** (`ECLS_333`): 6 detections across 5 nights, 17.93-day arc, **`0.0393"` RMS**, `2.04"/hr`, `i = 22.76–23.07`, `r = 23.24` (0 TNOs/Centaurs within 300").
* **Offline synthetic completeness:** 3 / 3 (100.0%), median astrometric RMS = 0.0584 arcsec across `W84`, `F51`, and `X05`, with 0 / 3 shifted-sky null false positives (see [Results](docs/results.md)).

---

## Explore the Project

* **[Detailed Results & Calibration Catalog](docs/results.md)**: Injection-recovery completeness, shifted-sky null-control false-positive rates, ADES verification, and future candidate tables.
* **[Process & Pipeline](docs/process.md)**: MPC ITF and Rubin broker data sources, heliocentric orbit-plane linking, `model_router` stamp vetting, and reproducibility commands.
* **[The Science](docs/science.md)**: Barycentric light-travel time, topocentric parallax across observatory baselines, gnomonic orbit-plane projection, and false-positive mitigation.
* **[Acronyms & Glossary](docs/acronyms.md)**: Alphabetical reference for all astronomy, survey, instrumentation, statistical, and software acronyms used in this project.
