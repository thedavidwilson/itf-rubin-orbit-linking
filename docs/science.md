# The Science

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [Acronyms](acronyms.md)

---

## 1. Heliocentric Orbit-Plane Projection

An outer-Solar-System body at barycentric distance $r \in [10, 100]\,\text{AU}$ moves slowly on the sky (typically $1\text{–}5''\,\text{hr}^{-1}$ near opposition), and its apparent path over weeks or months is dominated by Earth's orbital parallax rather than its own Keplerian velocity. Connecting tracklets separated by months or years therefore requires removing the observer's parallactic reflex motion.

Given an observation at UTC epoch $t_i$, we convert to Barycentric Dynamical Time ($t_{\text{TDB},i}$) and compute the topocentric observer position $\mathbf{r}_{\text{obs}}(t_i)$ in the International Celestial Reference System (ICRS) relative to the Solar System Barycenter (SSB), including the observatory's WGS84 geodetic offset (e.g., Cerro Pachón `X05`, Cerro Tololo `W84`, or Haleakala `F51`). For a trial barycentric distance $r(t_i) = r_0 + \dot{r}_0 (t_i - t_0)$, intersecting the line-of-sight unit vector $\hat{\mathbf{u}}_i$ with the sphere of radius $r(t_i)$ yields the topocentric range $\Delta_i > 0$:

$$\|\mathbf{r}_{\text{obs}}(t_i) + \Delta_i \hat{\mathbf{u}}_i\|^2 = r(t_i)^2$$

$$\Delta_i = -(\mathbf{r}_{\text{obs}} \cdot \hat{\mathbf{u}}_i) + \sqrt{(\mathbf{r}_{\text{obs}} \cdot \hat{\mathbf{u}}_i)^2 - (\|\mathbf{r}_{\text{obs}}\|^2 - r(t_i)^2)}$$

The inferred barycentric position $\mathbf{r}_i = \mathbf{r}_{\text{obs}}(t_i) + \Delta_i \hat{\mathbf{u}}_i$ removes Earth's parallactic loop. When rotated into J2000 ecliptic coordinates and projected onto a gnomonic tangent plane $(\theta_x, \theta_y)$, genuine multi-night linkages collapse to nearly linear tracks with small gravitational curvature.

## 2. Light-Travel Time and Barycentric Propagation

For objects beyond 20 AU, the Sun wobbles by $\sim 0.01\,\text{AU}$ around the Solar System Barycenter due to Jupiter and Saturn. Using the SSB frame with $GM_{\text{SSB}} = 2.963092748799319 \times 10^{-4}\,\text{AU}^3\,\text{day}^{-2}$ reduces two-body orbital residuals over multi-year arcs compared to a strictly heliocentric two-body approximation.

In addition, light-travel time $\tau = \Delta / c$ reaches $\sim 5.8\,\text{hours}$ at $42\,\text{AU}$. During that interval, a classical KBO moves several arcseconds relative to the barycenter. We therefore solve the emission-time equation iteratively:

$$t_{\text{emit}} = t_{\text{TDB}} - \frac{\|\mathbf{r}_{\text{target}}(t_{\text{emit}}) - \mathbf{r}_{\text{obs}}(t_{\text{TDB}})\|}{c}$$

with $c = 173.14463267424034\,\text{AU}\,\text{day}^{-1}$. Astrometric residuals are evaluated in the local spherical tangent plane as $\Delta\alpha^* = (\alpha_{\text{obs}} - \alpha_{\text{pred}})\cos\delta_{\text{pred}}$ and $\Delta\delta = \delta_{\text{obs}} - \delta_{\text{pred}}$, accounting for $0^\circ/360^\circ$ wrap-around.

## 3. Selection Biases and False-Positive Controls

Moving-object linking suffers from two primary failure modes:

* **Accidental multi-night alignments (false linkages):** Dense fields near the ecliptic or Galactic plane can produce random 3-night combinations that fit an unconstrained orbit. We quantify this rate empirically using **shifted-sky null controls**, applying random per-night sky offsets that preserve local detection density and observing cadence while breaking real orbital coherence.
* **Image artifacts and static blends:** Cosmic rays, difference-image dipoles, satellite trails, and blended background stars can masquerade as orphan detections. Every surviving orbit linkage must pass archival 30x30 arcsecond cutout verification before MPC ADES submission.
