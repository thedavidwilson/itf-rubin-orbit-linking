# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md)

---

## 1. Data Sources & Queries

* **MPC Isolated Tracklet File (ITF):** Compact astrometric tracklet tables (`itf.txt` / ADES PSV subsets) containing unlinked detections from Pan-STARRS (`F51`, `F52`), DECam (`W84`), ZTF (`I41`), Catalina (`G96`, `703`), ATLAS (`T05`, `T08`), and Rubin (`X05`).
* **Rubin Observatory Orphan Alerts:** Public nightly unassociated detections retrieved from the **Fink** REST API and **Pitt-Google BigQuery** (`sso_object_id IS NULL`), filtered for slow apparent motion ($1\text{–}5''\,\text{hr}^{-1}$) and clean PSF flags.
* **Archival Cutouts:** 30x30 arcsecond postage stamps from DECam, Pan-STARRS, and Rubin difference images are fetched only for linked multi-night orbit candidates, keeping local storage under 200 MB.

## 2. Linking, Orbit Fitting, and Validation Pipeline

1. **Topocentric Ephemeris & Time Conversion (`src/astrometry.py`):** Convert UTC MJD timestamps to TDB and compute ICRS barycentric topocentric observer positions for each MPC observatory code.
2. **Heliocentric Orbit-Plane Linking (`src/linking.py`):** Project detections onto a grid of assumed barycentric distances $r_0 \in [15, 60]\,\text{AU}$ and radial velocities $\dot{r}_0$, cluster linear tracks in the gnomonic tangent plane, and refine each candidate via Levenberg-Marquardt two-body least squares with iterative light-travel time.
3. **Calibration Controls (`src/null_controls.py`):** Run blind injection-recovery of synthetic Centaur, KBO, and scattered-disk orbits alongside shifted-sky null trials to measure completeness and empirical false-positive rates before inspecting live candidates.
4. **ADES Export (`src/ades.py`):** Validate coordinate bounds, 3-character station codes, and positive astrometric uncertainties, then export surviving candidates in MPC ADES PSV v2022 format.

## 3. Automated AI Model Routing (`src/model_router.py`)

Pipeline triage, stamp vetting, and dossier synthesis route through `ModelRouter`:

| Pipeline Task | Router Tier | Model Used | Purpose |
| :--- | :--- | :--- | :--- |
| Bulk metadata filtering | `batch_triage` | `gemini-3.5-flash-lite` | Fast filtering of alert metadata and broker flags |
| 30x30 stamp vetting | `vet_decision` | `gemini-decision-1` | Calibrated yes/no and morphology rubric on cutouts |
| Cutout anomaly search | `embed_multimodal` | `gemini-embedding-2` | Clustering recurring detector artifacts |
| Known-object dossiers | `research_synth` | `gemini-4-neon` | Cross-checking MPC / SkyBot matches and precovery notes |
| Math & systematics review | `deep_audit` | `gemini-4-carbon` | Auditing coordinate frames, residuals, and drafts |

When API vetting is disabled (offline benchmark mode), `src/vetting.py` returns `NaN` for unmeasured probabilities rather than a silent `0.0` fallback.

## 4. Final Scientific Peer Review

Before publishing results or submitting ADES linkages to the MPC, the repository undergoes a six-stage *A&A*/*ApJ*-grade peer review modeled on `astro-peer-reviewer` (deterministic code and catalog checks, statistical/astrophysical assumption review, `scientific-prose-audit`, and a prioritized remediation report in `reports/peer_review_report.md`).

## 5. Reproducibility

```bash
uv sync --extra dev
uv run python -m src.pipeline --mode benchmark
uv run python -m src.pipeline --mode live --ra 345.0 --dec -6.0 --radius-deg 1.0 --itf-radius-deg 2.0 --min-year 2024
uv run pytest -v
```
