# Linking Unclaimed Orbits in the MPC Isolated Tracklet File and Rubin Orphan Alerts

A laptop-scale Solar System astrometry project designed to link multi-night detections of slow-moving Centaurs and Kuiper Belt objects (KBOs) across the Minor Planet Center's **Isolated Tracklet File (ITF)** and public **Vera C. Rubin Observatory (`X05`)** orphan alerts.

---

## Why This Matters (Plain-English Summary)

Every clear night, wide-field telescopes detect thousands of faint points of light that move slowly against the background stars. When a survey sees an object on only one night, it cannot compute an orbit; those unlinked observations are deposited into the Minor Planet Center's **Isolated Tracklet File (ITF)**, which now holds millions of real detections from Pan-STARRS, DECam, ZTF, Catalina, ATLAS, and Rubin.

Meanwhile, the Rubin Observatory public alert stream (distributed via Fink and Pitt-Google BigQuery) emits thousands of unassociated "orphan" detections each night. Standard survey linkers focus on brighter, faster-moving Main Belt asteroids within a single lunation. Slow outer-Solar-System objects, such as Centaurs and KBOs drifting at 1 to 5 arcseconds per hour, often slip past intra-lunation linkers. Projecting detections into a heliocentric/barycentric frame removes Earth's parallactic loop. That projection allows a standard laptop to connect multi-month and multi-year tracklets across surveys using compact astrometric tables (< 200 MB), before inspecting 30x30 arcsecond archival cutouts.

---

## Current Status & Validation Results

> *Live MPC ITF and Rubin `X05` archive pulls have not yet been executed in this scaffold. The numbers below report the offline synthetic injection-recovery and shifted-sky null-control calibration benchmark stored in [`data/validation_summary.csv`](data/validation_summary.csv).*

* **Live sky candidates:** Pending live data pull (0 claimed discoveries)
* **Offline synthetic completeness:** 3 / 3 (100.0%), median astrometric RMS = 0.0584 arcsec across `W84`, `F51`, and `X05` (see [Results](docs/results.md))
* **Shifted-sky null-control false positives:** 0 across 3 trials (empirical FPR = 0.0 per trial)

---

## Explore the Project

* **[Detailed Results & Calibration Catalog](docs/results.md)**: Injection-recovery completeness, shifted-sky null-control false-positive rates, ADES verification, and future candidate tables.
* **[Process & Pipeline](docs/process.md)**: MPC ITF and Rubin broker data sources, heliocentric orbit-plane linking, `model_router` stamp vetting, and reproducibility commands.
* **[The Science](docs/science.md)**: Barycentric light-travel time, topocentric parallax across observatory baselines, gnomonic orbit-plane projection, and false-positive mitigation.
