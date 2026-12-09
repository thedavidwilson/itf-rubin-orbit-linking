# Acronyms & Glossary

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [The Science](science.md)

---

This page lists the astronomy, survey, instrumentation, statistical, and software acronyms used across this repository and its documentation, sorted alphabetically.

| Acronym | Spelled Out | Brief Description |
| :--- | :--- | :--- |
| **A&A** | Astronomy & Astrophysics | Peer-reviewed European astronomy journal used alongside ApJ and MNRAS as the referee standard for our six-stage peer-review audit. |
| **AB** | AB Magnitude System | Flux-calibrated optical magnitude scale used to convert Rubin `psfFlux` measurements (in nanojanskys) into apparent magnitudes. |
| **ADES** | Astrometry Data Exchange Standard | Modern Minor Planet Center submission format (v2022) used to export validated multi-station astrometric linkages with explicit uncertainties. |
| **AGN** | Active Galactic Nucleus | Actively accreting supermassive black hole in a galaxy core that varies in brightness at a fixed sky position and must be rejected as a stationary false positive. |
| **API** | Application Programming Interface | Web interface used by this pipeline to query live Rubin Observatory alerts from the Fink broker and call Gemini vetting models. |
| **ApJ** | The Astrophysical Journal | Peer-reviewed astronomy journal whose referee standards guide our code, statistical, and prose verification checks. |
| **ATLAS** | Asteroid Terrestrial-impact Last Alert System | All-sky robotic survey (stations `T05` and `T08`) contributing unlinked detections to the MPC Isolated Tracklet File. |
| **AU** | Astronomical Unit | Mean Earth–Sun distance (149,597,870.7 km), used as the primary length unit for Solar System orbital distances and barycentric state vectors. |
| **CCD** | Charge-Coupled Device | Solid-state optical imaging sensor used on major survey telescopes and recorded in the `mode` and `detector` fields of ADES submissions. |
| **CLI** | Command-Line Interface | Terminal interface in `src/pipeline.py` used to run offline benchmarks (`--mode benchmark`), single-field pulls (`--mode live`), and multi-field sweeps (`--mode sweep`). |
| **CMOS** | Complementary Metal-Oxide-Semiconductor | Optical imaging sensor type supported alongside CCD records by the MPC 80-column ITF parser. |
| **Dec** | Declination | Equatorial celestial latitude coordinate (in degrees from -90° to +90°) paired with Right Ascension to specify sky positions. |
| **DECam** | Dark Energy Camera | Wide-field optical imager on the 4.0 m Blanco Telescope at Cerro Tololo (`W84`), contributing deep Southern-sky detections to the MPC ITF and archival cutouts. |
| **F51 / F52** | Pan-STARRS 1 & 2 (Haleakala) | Three-character MPC observatory codes for the two 1.8 m Pan-STARRS telescopes on Haleakala, Hawaii. |
| **FP / FPR** | False Positive / False-Positive Rate | Spurious multi-night linkage formed by chance alignments, measured empirically per field using shifted-sky null controls. |
| **G96** | Mt. Lemmon Survey | Three-character MPC observatory code for the 1.5 m Mt. Lemmon telescope in Arizona, contributing tracklets to the MPC ITF. |
| **GCRS** | Geocentric Celestial Reference System | Earth-centered celestial coordinate frame used by Astropy to compute topocentric observatory offsets relative to Earth's center. |
| **I41** | Palomar Mountain (ZTF) | Three-character MPC observatory code for the 1.2 m Samuel Oschin Telescope running the Zwicky Transient Facility. |
| **IAS15** | Integrator with Adaptive Step-size control, 15th order | High-accuracy Gauss-Radau adaptive orbital integrator in `rebound`, used here for barycentric orbit propagation with energy conservation to `1e-13`. |
| **IAU** | International Astronomical Union | International body setting astronomical standards, including the speed of light in AU/day, ICRS frame definitions, and MPC conventions. |
| **ICRS** | International Celestial Reference System | Standard inertial equatorial coordinate frame aligned with distant extragalactic radio sources, used for all astrometric positions and observer vectors. |
| **ITF** | Isolated Tracklet File | Minor Planet Center archive (`itf.txt.gz`) of millions of real single-night moving-object detections that have not yet been linked into multi-night orbits. |
| **J2000** | Julian Epoch 2000.0 | Standard reference epoch (2000 January 1, 12:00 TT) used for ecliptic coordinate orientations in orbit-plane projection. |
| **JAX** | Google JAX (`jax`) | Python library for accelerated array computation and automatic differentiation pinned in `pyproject.toml`. |
| **KBO** | Kuiper Belt Object | Icy outer-Solar-System body orbiting beyond Neptune (roughly 30–55 AU), moving slowly across the sky at ~1–5 arcsec/hr near opposition. |
| **LSST** | Legacy Survey of Space and Time | Ten-year wide-field Southern-sky survey conducted by the Vera C. Rubin Observatory, whose public alert stream is queried via Fink and Pitt-Google BigQuery. |
| **MJD** | Modified Julian Date | Continuous day count starting at midnight on 1858 November 17 (`JD - 2400000.5`), used for all observation timestamps. |
| **MNRAS** | Monthly Notices of the Royal Astronomical Society | Peer-reviewed astronomy journal referenced in the six-stage peer-review rubric. |
| **MPC** | Minor Planet Center | Official IAU clearinghouse for Solar System minor-body astrometry, observatory codes, orbital designations, and the Isolated Tracklet File. |
| **NaN** | Not a Number | Floating-point sentinel used explicitly for unmeasured quantities (such as offline stamp-vetting probabilities or missing magnitudes) instead of silent `0.0` fallbacks. |
| **nJy** | Nanojansky | Flux-density unit (`10^-35 W m^-2 Hz^-1`) used for Rubin `psfFlux` alert measurements prior to conversion to AB magnitudes. |
| **Pan-STARRS** | Panoramic Survey Telescope and Rapid Response System | Wide-field optical survey operating from Haleakala (`F51`, `F52`) that supplies deep archival tracklets in the MPC ITF and archival cutouts. |
| **PSF** | Point-Spread Function | Two-dimensional brightness profile of an unresolved point source on a detector, checked during 30x30 cutout vetting to separate real moving bodies from image artifacts. |
| **PSV** | Pipe-Separated Values | Plain-text tabular encoding (`|`-delimited) of MPC ADES astrometry files produced by `src/ades.py`. |
| **RA** | Right Ascension | Equatorial celestial longitude coordinate (in degrees from 0° to 360°) paired with Declination to specify sky positions. |
| **REST** | Representational State Transfer | HTTP web-API style used to query live Rubin `X05` conesearches from the Fink broker. |
| **RMS** | Root Mean Square | Quadratic mean of astrometric great-circle residuals (in arcseconds) between observed positions and the fitted barycentric orbit. |
| **SDO** | Scattered-Disk Object | Distant trans-Neptunian body on an eccentric orbit (e.g., 58 AU in our synthetic benchmark) perturbed by Neptune. |
| **SQL** | Structured Query Language | Database query language used in `pitt_google_bigquery_orphan_sql` to select unassociated Rubin alerts from Pitt-Google BigQuery. |
| **SSB** | Solar System Barycenter | Center of mass of the Solar System (Sun plus planets), used as the coordinate origin for outer-Solar-System orbital propagation to remove solar reflex wobble. |
| **T05 / T08** | ATLAS Haleakala & Mauna Loa | Three-character MPC observatory codes for the two 0.5 m ATLAS survey units in Hawaii. |
| **TAI** | International Atomic Time (*Temps Atomique International*) | Uniform atomic timescale without leap seconds used natively by Rubin `midpointMjdTai` timestamps (leading UTC by 37 seconds in 2026). |
| **TDB** | Barycentric Dynamical Time (*Temps Dynamique Barycentrique*) | Relativistic coordinate timescale at the Solar System Barycenter used for planetary ephemerides and light-travel-time orbital propagation. |
| **TNO** | Trans-Neptunian Object | Any Solar System minor body orbiting with a semi-major axis greater than Neptune's (~30 AU), encompassing KBOs and SDOs. |
| **UTC** | Coordinated Universal Time | Civil time standard (including leap seconds) used in MPC 80-column ITF records and ADES `obsTime` timestamps. |
| **W84** | Cerro Tololo Inter-American Observatory (DECam) | Three-character MPC observatory code for the 4.0 m Blanco Telescope in Chile. |
| **WGS84** | World Geodetic System 1984 | Reference Earth ellipsoid used with `astropy.coordinates.EarthLocation` to convert observatory longitude, latitude, and elevation into 3D topocentric positions. |
| **X05** | Vera C. Rubin Observatory (Cerro Pachón) | Three-character MPC observatory code for the 8.4 m Simonyi Survey Telescope in Chile. |
| **ZTF** | Zwicky Transient Facility | Wide-field Northern-sky optical time-domain survey at Palomar Mountain (`I41`) contributing unlinked detections to the MPC ITF. |
