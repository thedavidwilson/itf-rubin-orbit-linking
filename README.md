# Linking Unclaimed Orbits in the MPC Isolated Tracklet File and Rubin Orphan Alerts

A Solar System astrometry pipeline designed to link multi-night detections of slow-moving Centaurs and Kuiper Belt objects (KBOs) across the Minor Planet Center's **Isolated Tracklet File (ITF)** and public **Vera C. Rubin Observatory (`X05`)** orphan alerts.

---

## Why This Matters (Plain-English Summary)

Every clear night, wide-field telescopes detect thousands of faint points of light that move slowly against the background stars. When a survey sees an object on only one night, it cannot compute an orbit; those unlinked observations are deposited into the Minor Planet Center's **Isolated Tracklet File (ITF)**, which now holds millions of real detections from Pan-STARRS, DECam, ZTF, Catalina, ATLAS, and Rubin.

Meanwhile, the Rubin Observatory public alert stream (distributed via Fink and Pitt-Google BigQuery) emits thousands of unassociated "orphan" detections each night. Standard survey linkers focus on brighter, faster-moving Main Belt asteroids within a single lunation. Slow outer-Solar-System objects, such as Centaurs and KBOs drifting at 1 to 5 arcseconds per hour, often slip past intra-lunation linkers. Projecting detections into a heliocentric/barycentric frame removes Earth's parallactic loop. That projection enables single-node CPU linking of multi-month and multi-year tracklets across surveys using compact astrometric tables (< 200 MB), before inspecting 30x30 arcsecond archival cutouts.

---

## Current Status & Validation Results

> *Metrics below are synchronized with [`data/validation_summary.csv`](data/validation_summary.csv) (offline synthetic calibration), [`data/wide_sweep_summary.csv`](data/wide_sweep_summary.csv) & [`data/wide_sweep_skybot_matches.csv`](data/wide_sweep_skybot_matches.csv) (9-tile ecliptic core, 63.6 deg²), and [`data/discovery_hunt_summary.csv`](data/discovery_hunt_summary.csv) & [`data/discovery_hunt_skybot_matches.csv`](data/discovery_hunt_skybot_matches.csv) (16-tile off-ecliptic hunt, 113.1 deg²).*

* **Total Southern ecliptic survey completed (`261.5 deg²`, 37 tiles across Aquarius, Capricornus, Pisces, and Scorpius at `r = 1.5°` Rubin / `2.5°` ITF, `>= 2024`):** Screened **504,567** live Fink Rubin `X05` orphan alerts (`r:ssObjectId == 0`) and **73,853** MPC ITF detections (430 slow outer-Solar-System seeds) using our KD-tree intra-Rubin + ITF linker.
* **Empirical shifted-sky null controls:** **0 / 50** null FPs in the 5-night sweep (`176.7 deg²`) and **0 / 12** null FPs in the 12-tile fresh-2026 Scorpius + Pisces sweep (`84.8 deg²`, `206,118` alerts) after adding the bound-orbit (`v <= 1.05 v_esc`) and finite-magnitude guardrails in `src/linking.py`.
* **22 / 22 (100% pure) Verified Blind TNO Recoveries:** Every bound, positive-flux linkage recovered across 504,567 Rubin `X05` orphan alerts is a confirmed 2025 TNO (`V = 22.1–23.6`, `RMS = 2.0–104.8 mas`, every one flagged `TNO : Very desirable` by MPC MPChecker), including **`2025 LU2`** (139.7-day turnaround arc), **`2025 OO737`** (`2.1'` LOV recovery), **`2025 OU344`** (`1.6'` LOV recovery in Oct–Nov 2026 Pisces), and **`2025 NY190`** (55.8 AU Detached). Complete 22-TNO catalog in [`data/deep_hunt_verified_tnos.csv`](data/deep_hunt_verified_tnos.csv) and [Results](docs/results.md).
* **Offline synthetic completeness:** 3 / 3 (100.0%), median astrometric RMS = 0.0584 arcsec across `W84`, `F51`, and `X05`, with 0 / 3 shifted-sky null false positives (see [Results](docs/results.md)).

---

## Explore the Project

* **[Detailed Results & Calibration Catalog](docs/results.md)**: Injection-recovery completeness, shifted-sky null-control false-positive rates, ADES verification, and future candidate tables.
* **[Process & Pipeline](docs/process.md)**: MPC ITF and Rubin broker data sources, heliocentric orbit-plane linking, `model_router` stamp vetting, and reproducibility commands.
* **[The Science](docs/science.md)**: Barycentric light-travel time, topocentric parallax across observatory baselines, gnomonic orbit-plane projection, and false-positive mitigation.
* **[Acronyms & Glossary](docs/acronyms.md)**: Alphabetical reference for all astronomy, survey, instrumentation, statistical, and software acronyms used in this project.
* **[MPC ADES Recovery Bundle](data/mpc_22_tno_recoveries.psv)** & **[RNAAS Manuscript (LaTeX)](paper/rnaas_rubin_tno_recoveries.tex)** / **[PDF](paper/rnaas_rubin_tno_recoveries.pdf)**: 111 deduplicated Rubin `X05` observations for all 22 verified TNOs (median 8-planet N-body RMS = 41.7 mas) packaged for MPC submission and publication.
