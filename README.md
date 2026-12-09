# Linking Unclaimed Orbits in the MPC Isolated Tracklet File and Rubin Orphan Alerts

A laptop-scale Solar System astrometry project designed to link multi-night detections of slow-moving Centaurs and Kuiper Belt objects (KBOs) across the Minor Planet Center's **Isolated Tracklet File (ITF)** and public **Vera C. Rubin Observatory (`X05`)** orphan alerts.

---

## Why This Matters (Plain-English Summary)

Every clear night, wide-field telescopes detect thousands of faint points of light that move slowly against the background stars. When a survey sees an object on only one night, it cannot compute an orbit; those unlinked observations are deposited into the Minor Planet Center's **Isolated Tracklet File (ITF)**, which now holds millions of real detections from Pan-STARRS, DECam, ZTF, Catalina, ATLAS, and Rubin.

Meanwhile, the Rubin Observatory public alert stream (distributed via Fink and Pitt-Google BigQuery) emits thousands of unassociated "orphan" detections each night. Standard survey linkers focus on brighter, faster-moving Main Belt asteroids within a single lunation. Slow outer-Solar-System objects, such as Centaurs and KBOs drifting at 1 to 5 arcseconds per hour, often slip past intra-lunation linkers. Projecting detections into a heliocentric/barycentric frame removes Earth's parallactic loop. That projection allows a standard laptop to connect multi-month and multi-year tracklets across surveys using compact astrometric tables (< 200 MB), before inspecting 30x30 arcsecond archival cutouts.

---

## Current Status & Validation Results

> *Metrics below are synchronized with [`data/validation_summary.csv`](data/validation_summary.csv) (offline synthetic calibration) and [`data/sweep_summary.csv`](data/sweep_summary.csv) (5-field Southern ecliptic sweep).*

* **5-field Southern ecliptic sweep (`RA = 315.0°–345.0°`, `Dec = -17.0° to -6.0°`, `r = 1.0°` Rubin / `2.0°` ITF, `>= 2024`):** Screened 7,501 MPC ITF detections (2,218 tracklets; 46 slow outer-Solar-System seeds at `<= 15 arcsec/hr`) and 26,730 Fink Rubin `X05` alerts across 5 to 9 nights per field.
* **Live sky candidates (5-field sweep):** 0 surviving 5-night cross-survey linkages (`arc >= 14 days`, `RMS <= 0.50 arcsec`; 0 claimed discoveries).
* **Live shifted-sky null control (5-field sweep):** 0 false positives across 15 trials (`empirical FPR = 0.0 / trial`), down from 1 / 3 trials at the looser 4-night / `1.0 arcsec` pilot threshold.
* **Offline synthetic completeness:** 3 / 3 (100.0%), median astrometric RMS = 0.0584 arcsec across `W84`, `F51`, and `X05`, with 0 / 3 shifted-sky null false positives (see [Results](docs/results.md)).

---

## Explore the Project

* **[Detailed Results & Calibration Catalog](docs/results.md)**: Injection-recovery completeness, shifted-sky null-control false-positive rates, ADES verification, and future candidate tables.
* **[Process & Pipeline](docs/process.md)**: MPC ITF and Rubin broker data sources, heliocentric orbit-plane linking, `model_router` stamp vetting, and reproducibility commands.
* **[The Science](docs/science.md)**: Barycentric light-travel time, topocentric parallax across observatory baselines, gnomonic orbit-plane projection, and false-positive mitigation.
* **[Acronyms & Glossary](docs/acronyms.md)**: Alphabetical reference for all astronomy, survey, instrumentation, statistical, and software acronyms used in this project.
