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
| **Total** | **63.6 deg²** | **16,430 (4,668)** | **86** | **123,491 (4–10)** | **5 (2 unique KBOs)** | **0 / 18** |

### Blind Real-Sky Recoveries Verified via IMCCE SkyBot

Both distinct real-sky linkages recovered from Rubin `X05` unassociated alerts (`r:ssObjectId == 0`) match genuine ~42 AU Classical Kuiper Belt Objects discovered in 2025 whose ephemerides had drifted by `2.4"` and `6.3"` by mid-2026 (explaining why Rubin's prompt matcher left them unassociated). All 12 recovery observations are exported in MPC ADES PSV v2022 format in [`../data/wide_sweep_candidates.psv`](../data/wide_sweep_candidates.psv).

| Object | SkyBot Match | Class | $r_{\text{helio}}$ (AU) | SkyBot Offset | Rubin Nights (Dets) | Arc (days) | Orbit RMS | Rubin Photometry |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `SWP0001`–`0004` | **`2025 LU2`** | Classical KBO | 41.76 | `2.39"` | 5 (7) | 139.68 | `0.1026"` | `i = 22.07–22.70`, `z = 22.31–22.34` |
| `SWP0005` | **`2025 LP3`** | Classical KBO | 41.58 | `6.33"` | 5 (5) | 15.88 | `0.0345"` | `i = 22.38–22.48`, `r = 22.79` |

---

## 3. Off-Ecliptic Discovery Hunt (`113.1 deg²`, 16 Flanking Tiles at $\beta \approx \pm 3.5^\circ$)

To target less-mined high-inclination KBOs, resonant TNOs, SDOs, and Centaurs, we swept 16 flanking tiles (`ECLN_316`–`340` and `ECLS_316`–`340`, `113.1 deg²`, **174,958** live Rubin `X05` alerts + **32,077** MPC ITF detections, 193 slow seeds; full per-tile log in [`../data/discovery_hunt_summary.csv`](../data/discovery_hunt_summary.csv)). All **32 shifted-sky null trials produced 0 false positives** (bringing the combined 176.7 deg² null calibration to **0 / 50 trials**).

Five distinct outer-Solar-System objects survived (`RMS = 22.9–74.6 mas`), exported to MPC ADES PSV v2022 in [`../data/discovery_hunt_candidates.psv`](../data/discovery_hunt_candidates.psv) and cataloged in [`../data/discovery_hunt_skybot_matches.csv`](../data/discovery_hunt_skybot_matches.csv) and [`../data/vetted_orbits_summary.csv`](../data/vetted_orbits_summary.csv). Cross-checking against the daily **MPC MPChecker** database (1,601,078 objects, [`../data/mpchecker_results.txt`](../data/mpchecker_results.txt)) and matching fitted `rebound` velocity vectors (`mot`, `PA`) confirmed all five as **100% pure blind second-opposition recoveries of 2025 TNOs** flagged `TNO : Very desirable` by the MPC—including a **`2.1 arcmin` (`127"`) off-ephemeris line-of-variation recovery of the `40d`-arc 2:1 Resonant Twotino `2025 OO737`**!

| Candidate | Tile | Nights (Dets) | Arc (d) | Orbit RMS | Fitted $r$ (AU) | Motion & PA | Official MPC MPChecker Match | Cutout Vetting |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| `SWP0001` | `ECLN_326` | 5 (5) | 14.94 | `0.0434"` | 32.30 | `2.47"/hr` | **`2025 MA351`** (3:2 Resonant KBO, `2.5"` offset) | SkyBot verified |
| `SWP0002` | `ECLN_330` | 5 (5) | 14.94 | **`0.0290"`** | 46.54 | `1.423"/hr`, `256.3°` | **`2025 OO737`** (2:1 Twotino, **`127"` LOV offset**, `1.4"/hr`, `256.4°`) | **5/5 clean PSFs** |
| `SWP0003` | `ECLS_326` | 5 (5) | 15.88 | **`0.0229"`** | 36.76 | `1.961"/hr`, `243.0°` | **`2025 MY350`** (TNO, `6"` offset, `2.0"/hr`, `242.9°`) | **5/5 clean PSFs** |
| `SWP0004` / `0005` | `ECLS_333` | 5 (6) | 17.93 | `0.0746"` | 39.62 | `1.583"/hr`, `236.9°` | **`2025 NL190`** (TNO, `8.5"` offset, `1.6"/hr`, `236.8°`) | **6/6 clean PSFs** |
| `SWP0006` | `ECLS_340` | 6 (6) | 17.94 | **`0.0279"`** | 55.76 | `1.14"/hr` | **`2025 NY190`** (Detached KBO, `13.5"` offset) | SkyBot verified |

![Rubin X05 30x30 Science and Difference Cutout Vetting Sheet](../figures/unclaimed_candidates_vetting.png)

---

## 4. Deep 4-Night Hunt Across All 25 Tiles (`176.7 deg²`, `RMS <= 0.15"`, `mag_std <= 0.35`)

Lowering `min_nights` from 5 to 4 while tightening `max_rms = 0.15"`, `cluster_tol = 8.0"`, and `max_mag_std = 0.35` across all 25 cached tiles (`298,449` live Rubin `X05` alerts; [`../data/deep_hunt_summary.csv`](../data/deep_hunt_summary.csv)) yielded **18 distinct, confirmed 2025 TNO recoveries** (`V = 22.1–23.6`, `RMS = 2.0–104.8 mas`, every one flagged `TNO : Very desirable` by MPC MPChecker; full catalog in [`../data/deep_hunt_verified_tnos.csv`](../data/deep_hunt_verified_tnos.csv) and [`../data/deep_hunt_mpchecker.txt`](../data/deep_hunt_mpchecker.txt)) and `1 / 25` shifted-sky null FPs:

* **11 new 4-night TNO recoveries added to the 7 five-night recoveries:** `2025 OF345` (`2.0 mas`), `2025 LF3` (`2.8 mas`), `2025 OV342` (`5.0 mas`, `0.5'` LOV), `2025 OK344` (`11.1 mas`, `0.8'` LOV), `2025 MS350` (`15.0 mas`), `2025 MQ350` (`17.2 mas`), `2025 NL189` (`21.7 mas`), `2025 NM192` (`27.5 mas`), `2025 LM2` (`40.1 mas`), `2025 NL549` (`52.2 mas`), and `2025 NC193` (`104.8 mas`, `0.4'` LOV).
* **Rejection of the lone unmatched 4-night candidate (`SWP0041`):** Orbit fitting revealed `v = 0.0920 AU/d` (`23 × v_esc`, unbound) with two `NaN`-magnitude negative-flux detections—matching the expected `1 / 25` null FP rate. Both a bound-orbit check (`v <= 1.05 v_esc`) and strict finite-magnitude requirement are now enforced directly in `src/linking.py`.

---

## 5. Fresh-2026 Scorpius & Pisces Sweep (`84.8 deg²`, 12 New Tiles, `206,118` Alerts)

Expanding outside the 2025 Aquarius–Capricornus core into **Scorpius** (`SCO_238`–`SCO_255`) and **Pisces / Eastern Aquarius** (`PSC_344`–`PSC_358`, `PSC_350S`; [`../data/fresh_2026_summary.csv`](../data/fresh_2026_summary.csv)) with the bound-orbit (`v <= 1.05 v_esc`) and finite-magnitude guardrails enabled (`min_nights = 4`, `min_arc_days = 10.0`, `RMS <= 0.15"`, `mag_std <= 0.35`) achieved **0 / 12** shifted-sky null false positives (even in Galactic-plane Scorpius with 65,924 alerts in a single tile) and recovered **4 additional October–November 2026 TNOs** in `PSC_350S` ([`../data/fresh_2026_candidates.psv`](../data/fresh_2026_candidates.psv), [`../data/fresh_2026_mpchecker.txt`](../data/fresh_2026_mpchecker.txt)):

* **`2025 NE194`** (`PSC_350S`, 5 nights, `0.0762"` RMS, `V = 23.4`)
* **`2025 OU344`** (`PSC_350S`, 4 nights, **`0.0346"` RMS**, `V = 23.3`, **`1.6'` (`94"`) off-ephemeris LOV recovery**)
* **`2025 NE192`** (`PSC_350S`, 4 nights, `0.0606"` RMS, `V = 23.0`)
* **`2025 NB192`** (`PSC_350S`, 4 nights, `0.0739"` RMS, `V = 22.8`)

This brings the full 37-tile (**261.5 deg² / 504,567 Rubin `X05` alerts**) master catalog in [`../data/mpc_22_tno_nbody_summary.csv`](../data/mpc_22_tno_nbody_summary.csv) and [`../data/mpc_22_tno_recoveries.psv`](../data/mpc_22_tno_recoveries.psv) to **22 / 22 (100% pure) verified blind second-opposition TNO recoveries** (111 unique `X05` observations, median full Sun + 8-planet N-body RMS = **41.8 mas**), every one flagged `TNO : Very desirable` by the Minor Planet Center.

![22 Verified TNO Recoveries Summary](../figures/22_tno_recoveries_summary.png)

### Joint 2025+2026 N-Body Verification (All 22 TNOs) & 2015–2024 Archival ITF Precovery

We fetched official 2025 MPC `X05` observations for all **22 / 22** recovered TNOs via the MPC `get-obs` API and fitted joint 2025 + 2026 full Sun + 8-planet N-body `rebound` (`IAS15`) orbits ([`../data/joint_22_tno_orbits.csv`](../data/joint_22_tno_orbits.csv)). Every single object converged cleanly across its two-opposition arc (**358.1 to 526.7 days**, 18–74 observations) with **`0.0994"` to `0.2023"` RMS**, mathematically confirming all 22 recoveries—including the two largest-offset LOV recoveries:
* **`2025 OO737`** (`2.12'` offset): 13 (2025) + 5 (2026) = **18 observations over 358.1 days**, `r_bary = 46.13 AU`, **joint N-body RMS = `0.1601"`**.
* **`2025 OU344`** (`1.57'` offset): 15 (2025) + 4 (2026) = **19 observations over 482.7 days**, `r_bary = 41.45 AU`, **joint N-body RMS = `0.1703"`**.

Propagating all 22 joint N-body orbits backward across **2015–2024** and streaming **1,478,384** in-band archival detections in `itf.txt.gz` (`src/itf_precovery.py`, 180" search cone) yielded **0** verified multi-year archival precoveries (`RMS <= 0.50"`; 85 raw hits rejected by N-body fitting) and **0** false precoveries in the `+1.0°` RA-shifted null control (123 raw hits rejected)—consistent with these 22 TNOs (`V = 22.1–23.6`) sitting fainter than the typical pre-2025 Pan-STARRS/ZTF/Catalina ITF detection depth.

Visual inspection of first- and last-epoch 30x30 Rubin Science and Difference cutouts confirms clean, unblended astronomical PSFs for all 22 objects:

![All 22 Verified TNOs 30x30 Cutout Gallery](../figures/all_22_tno_cutouts_gallery.png)

---

## 6. Caveats & Next Steps

* **22 / 22 real-sky purity across 261.5 deg²:** Every bound, positive-flux linkage recovered across 504,567 Rubin `X05` orphan alerts is a confirmed 2025 TNO (`V = 22.1–23.6`) flagged `TNO : Very desirable` by the MPC—demonstrating both high completeness of Rubin's 2025–2026 TNO catalog to `V ~ 23.6` and a systematic gap in Rubin's prompt `ssObjectId` association for second-opposition TNOs whose ephemerides drifted up to `2.1'`.
* **Two-body vs. full N-body planetary perturbations:** The current pipeline uses `rebound` (`IAS15`) in the barycentric `GM_SSB` two-body approximation, which is accurate to sub-arcsecond precision over multi-month arcs for objects beyond 15 AU. Multi-year linkages or Centaurs passing close to giant planets should include full planetary perturbations in `rebound` (or `assist` / `Find_Orb` on Linux/macOS) prior to official MPC ADES submission.
