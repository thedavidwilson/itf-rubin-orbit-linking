# Results & Calibration Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md)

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

## 2. Live MPC ITF + Rubin `X05` Candidate Funnel

*No live archive query has been run yet. This table will be populated after executing `--mode live` and completing archival 30x30 stamp verification.*

| Stage | Filter / Check | Surviving Sources |
| :--- | :--- | :--- |
| 1. Initial Query | MPC ITF + Rubin `X05` orphans ($1\text{–}5''\,\text{hr}^{-1}$) | *Pending live pull* |
| 2. Heliocentric Linking | $\ge 4$ nights, arc $\ge 20\,\text{days}$, RMS $\le 1.0''$ | *Pending live pull* |
| 3. Stamp Vetting | `gemini-decision-1` PSF check on 30x30 cutouts | *Pending live pull* |
| 4. Known-Object Check | Unmatched in MPC MPChecker / SkyBot | *Pending live pull* |

---

## 3. Caveats & Next Steps

* **Two-body vs. full N-body propagation:** The current scaffold uses barycentric RK4 two-body propagation (`GM_SSB`), which is accurate to sub-arcsecond precision over multi-month arcs for objects beyond 15 AU. Multi-year linkages or Centaurs passing close to giant planets should be refined with a full N-body integrator (`assist` / `REBOUND` / `Find_Orb`) prior to official MPC ADES submission.
* **Live data pull:** Running `--mode live` requires network access to the MPC ITF archive and Fink/Pitt-Google BigQuery endpoints, plus `GEMINI_API_KEY` for `gemini-decision-1` cutout vetting.
