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

## 2. Live MPC ITF + Rubin `X05` Pilot Field (`RA = 345.0°`, `Dec = -6.0°`)

We executed the first live cross-survey pull on 2026-12-09 targeting a Southern ecliptic field in Aquarius (`RA = 345.0°`, `Dec = -6.0°`, Rubin `X05` cone `1.0°`, MPC ITF cone `2.0°`, `>= 2024`). Metrics below are synchronized with [`../data/live_run_summary.csv`](../data/live_run_summary.csv).

| Stage | Filter / Check | Surviving Sources |
| :--- | :--- | :--- |
| 1. Live Archive Pull | MPC ITF (`itf.txt.gz`, 129.7 MB) + Fink Rubin `X05` (`r:ssObjectId == 0`) | 2,053 ITF detections + 2,621 Rubin `X05` alerts |
| 2. Slow-Mover ITF Filter | Intra-night rate $\le 15''\,\text{hr}^{-1}$ (rejecting Main Belt tracklets) | 14 slow ITF tracklet seeds (from 600 tracklets) + 2,621 `X05` alerts |
| 3. Heliocentric Linking | $\ge 4$ nights, arc $\ge 14\,\text{days}$, sky motion $\ge 3''$, RMS $\le 1.0''$ | 0 candidates |
| 4. Shifted-Sky Null Control | 3 per-night sky-shifted trials on identical real-sky table | 1 false positive (`0.3333 / trial`) |

---

## 3. Caveats & Next Steps

* **Empirical false-positive floor at 4 nights:** The live shifted-sky null control produced 1 spurious 4-night linkage across 3 trials (`0.3333 / trial`) in a dense 2,621-point Rubin field. Scaling to wider ecliptic surveys (`50–200 deg²`) will require tightening the threshold to $\ge 5$ nights or $\text{RMS} \le 0.5''$ and enforcing intra-night ITF velocity-vector alignment.
* **Two-body vs. full N-body planetary perturbations:** The current pipeline uses `rebound` (`IAS15`) in the barycentric `GM_SSB` two-body approximation, which is accurate to sub-arcsecond precision over multi-month arcs for objects beyond 15 AU. Multi-year linkages or Centaurs passing close to giant planets should include full planetary perturbations in `rebound` (or `assist` / `Find_Orb` on Linux/macOS) prior to official MPC ADES submission.
* **Fink conesearch multiplicity:** Fink's `/api/v1/conesearch` endpoint returns one record per `diaObjectId` (its latest alert). For full multi-epoch orphan history across all Rubin nights, future multi-field sweeps should pair Fink `/api/v1/sources` or Pitt-Google BigQuery (`pitt_google_bigquery_orphan_sql`) with archival 30x30 cutout vetting via `gemini-decision-1`.
