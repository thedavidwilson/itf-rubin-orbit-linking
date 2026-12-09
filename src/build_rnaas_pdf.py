"""Build a publication-styled PDF of the RNAAS manuscript from verified repo data.

Renders the RNAAS manuscript (synchronized verbatim with ``paper/rnaas_rubin_tno_recoveries.tex``
and ``data/mpc_22_tno_nbody_summary.csv``) with AAS journal typography and prints to
``paper/rnaas_rubin_tno_recoveries.pdf`` via headless Chrome/Edge.
"""

from __future__ import annotations

import base64
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
FIG_DIR = PROJECT_ROOT / "figures"
PAPER_DIR = PROJECT_ROOT / "paper"


def _find_browser() -> Path:
    candidates = [
        Path(r"C:\Program Files\Google\Chrome\Application\chrome.exe"),
        Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Microsoft\Edge\Application\msedge.exe"),
    ]
    for p in candidates:
        if p.exists():
            return p
    for name in ("google-chrome", "chromium", "msedge", "chrome"):
        found = shutil.which(name)
        if found:
            return Path(found)
    raise FileNotFoundError("No Chrome/Edge browser found for headless PDF generation.")


def build_html() -> str:
    df = pd.read_csv(DATA_DIR / "mpc_22_tno_nbody_summary.csv")
    fig_bytes = (FIG_DIR / "22_tno_recoveries_summary.png").read_bytes()
    fig_b64 = base64.b64encode(fig_bytes).decode("ascii")

    rows_html: list[str] = []
    for _, r in df.iterrows():
        rows_html.append(
            "<tr>"
            f"<td class='left'>{r['mpc_designation']}</td>"
            f"<td class='left mono'>{r['field']}</td>"
            f"<td>{int(r['n_detections'])} ({int(r['n_nights'])})</td>"
            f"<td>{float(r['arc_days']):.2f}</td>"
            f"<td>{float(r['fitted_r_bary_au']):.2f}</td>"
            f"<td>{float(r['nbody_rms_arcsec']) * 1000.0:.1f}</td>"
            f"<td>{float(r['mpc_v_mag']):.1f}</td>"
            f"<td>{float(r['mpc_offset_arcmin']):.2f}</td>"
            "</tr>"
        )
    table_body = "\n".join(rows_html)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Blind Second-Opposition Recovery of 22 Trans-Neptunian Objects from Unassociated Rubin Observatory Alerts</title>
<style>
  @page {{
    size: letter;
    margin: 0.72in 0.75in 0.75in 0.75in;
  }}
  body {{
    font-family: "Georgia", "Times New Roman", serif;
    font-size: 9.6pt;
    line-height: 1.38;
    color: #111;
    margin: 0;
  }}
  .journal-header {{
    font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #444;
    border-bottom: 1.5px solid #1b365d;
    padding-bottom: 4px;
    margin-bottom: 12px;
    display: flex;
    justify-content: space-between;
  }}
  h1 {{
    font-size: 14.5pt;
    line-height: 1.22;
    text-align: center;
    margin: 8px 0 6px 0;
    color: #0b1f3a;
  }}
  .author {{
    text-align: center;
    font-size: 10.5pt;
    margin-bottom: 2px;
  }}
  .affil {{
    text-align: center;
    font-size: 8.8pt;
    font-style: italic;
    color: #444;
    margin-bottom: 12px;
  }}
  .abstract {{
    margin: 0 0.25in 10px 0.25in;
    padding: 8px 12px;
    background: #f7f9fc;
    border-left: 3px solid #1b365d;
    font-size: 8.9pt;
    line-height: 1.35;
  }}
  .abstract-title {{
    font-family: "Segoe UI", Arial, sans-serif;
    font-weight: 700;
    text-transform: uppercase;
    font-size: 8pt;
    letter-spacing: 0.06em;
    color: #1b365d;
    margin-bottom: 3px;
  }}
  .keywords {{
    font-size: 8.5pt;
    margin: 0 0.25in 12px 0.25in;
    color: #333;
  }}
  h2 {{
    font-family: "Segoe UI", Arial, sans-serif;
    font-size: 10.2pt;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: #1b365d;
    border-bottom: 0.6px solid #cfd8e3;
    padding-bottom: 2px;
    margin: 12px 0 6px 0;
  }}
  p {{
    margin: 0 0 7px 0;
    text-align: justify;
  }}
  code, .mono {{
    font-family: "Consolas", "Courier New", monospace;
    font-size: 8.4pt;
  }}
  .figure-box {{
    margin: 10px 0 12px 0;
    page-break-inside: avoid;
  }}
  .figure-box img {{
    width: 100%;
    height: auto;
    display: block;
    border: 0.5px solid #ddd;
  }}
  .caption {{
    font-size: 8.4pt;
    line-height: 1.32;
    color: #222;
    margin-top: 5px;
    text-align: justify;
  }}
  .table-box {{
    margin: 10px 0 12px 0;
    page-break-inside: avoid;
  }}
  .table-title {{
    font-size: 8.8pt;
    font-weight: bold;
    text-align: center;
    margin-bottom: 4px;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 8.2pt;
    line-height: 1.24;
  }}
  thead th {{
    border-top: 1.5px solid #111;
    border-bottom: 1px solid #111;
    padding: 3.5px 5px;
    text-align: center;
    font-family: "Segoe UI", Arial, sans-serif;
    font-weight: 600;
  }}
  tbody td {{
    padding: 2.2px 5px;
    text-align: center;
  }}
  tbody tr:last-child td {{
    border-bottom: 1.5px solid #111;
  }}
  tbody tr:nth-child(even) {{
    background: #f9fbfd;
  }}
  td.left, th.left {{
    text-align: left;
  }}
  .refs {{
    font-size: 8.4pt;
    line-height: 1.32;
  }}
  .refs p {{
    padding-left: 1.6em;
    text-indent: -1.6em;
    margin-bottom: 4px;
    text-align: left;
  }}
</style>
</head>
<body>

<div class="journal-header">
  <span><strong>Research Notes of the AAS</strong> (Draft Manuscript)</span>
  <span>2026 December 9</span>
</div>

<h1>Blind Second-Opposition Recovery of 22 Trans-Neptunian Objects from Unassociated Rubin Observatory Alerts</h1>
<div class="author">David Wilson</div>
<div class="affil">Independent Researcher</div>

<div class="abstract">
  <div class="abstract-title">Abstract</div>
  We report the blind recovery of 22 known 2025 Trans-Neptunian Objects (TNOs) from 504,567 unassociated (<code>ssObjectId == 0</code>) Vera C. Rubin Observatory (<code>X05</code>) alerts distributed by the Fink broker across 261.5 deg<sup>2</sup> of the Southern ecliptic. Using a barycentric gnomonic KD-tree linker paired with full Sun plus eight-planet <code>REBOUND</code> (<code>IAS15</code>) orbital refinement and iterative light-travel time, we extract 111 unique <code>X05</code> astrometric observations spanning 13.0 to 139.7 days with a median full N-body root-mean-square (RMS) residual of 41.8 mas. All 22 objects are flagged "TNO: Very desirable" by the Minor Planet Center, including five line-of-variation recoveries offset by 0.4' to 2.1' from their 2025 ephemerides (<code>2025 OO737</code> at 2.12' and <code>2025 OU344</code> at 1.57'). Shifted-sky null controls yield 0 false positives across 62 trials under our bound-orbit and five-night thresholds.
</div>

<div class="keywords">
  <strong>Keywords:</strong> Trans-Neptunian objects (1705) &mdash; Kuiper belt (893) &mdash; Astrometry (80) &mdash; Orbit determination (1175)
</div>

<h2>1. Introduction</h2>
<p>The Vera C. Rubin Observatory Legacy Survey of Space and Time (LSST; Ivezi&#263; et al. 2019) emits public nightly difference-image alerts through community brokers such as Fink (M&#246;ller et al. 2021). While Rubin's prompt pipeline associates detections of well-determined Solar System bodies (<code>ssObjectId != 0</code>), recently discovered 2025 Trans-Neptunian Objects (TNOs) with short single-opposition arcs (40&ndash;145 days) can drift by tens of arcseconds to several arcminutes along their orbital line of variation (LOV) by their 2026 second opposition. Those drifted detections enter the public stream as unassociated orphan alerts (<code>ssObjectId == 0</code>), risking the loss of valuable second-opposition recovery astrometry.</p>
<p>Heliocentric orbit-plane linking (e.g., THOR; Moeyens et al. 2021) removes Earth's parallactic reflex loop by projecting detections onto trial barycentric distances, collapsing multi-night outer-Solar-System trajectories into nearly linear tracks. Here we apply a lightweight KD-tree heliocentric linker and <code>REBOUND</code> (Rein &amp; Spiegel 2015) N-body refinement to 37 Southern ecliptic tiles (261.5 deg<sup>2</sup>) of live 2026 Rubin <code>X05</code> orphan alerts and Minor Planet Center (MPC) Isolated Tracklet File (ITF) detections.</p>

<h2>2. Data and Method</h2>
<p>We queried the Fink LSST REST API (<code>/api/v1/conesearch</code>) across 37 non-overlapping 1.5&deg;-radius tiles (7.07 deg<sup>2</sup> per tile, 261.5 deg<sup>2</sup> total) spanning Aquarius, Capricornus, Pisces, and Scorpius, retrieving 504,567 alerts with <code>ssObjectId == 0</code>. Rubin timestamps (<code>midpointMjdTai</code>) are converted from International Atomic Time (TAI) to Coordinated Universal Time (UTC) and Barycentric Dynamical Time (TDB) using <code>Astropy</code> (Astropy Collaboration et al. 2022), accounting for the 37 s TAI&ndash;UTC leap-second offset. Fluxes (<code>psfFlux</code>, in nJy) are converted to AB magnitudes, and negative-flux difference-image dipoles are excluded during photometric vetting.</p>
<p>For each tile, topocentric <code>X05</code> observer positions are computed in the International Celestial Reference System (ICRS) relative to the Solar System Barycenter. Detections are intersected with trial barycentric distance spheres <em>r</em><sub>0</sub> &isin; {18, 30, 42, 58} AU, rotated into <code>BarycentricMeanEcliptic</code>, and projected onto a gnomonic tangent plane. Per-night <code>scipy.spatial.cKDTree</code> indices seed slow-mover pairs separated by 2&ndash;18 days within the physical barycentric escape-velocity angular rate bound &omega;<sub>max</sub>(<em>r</em><sub>0</sub>) = 1.15 &radic;(2 <em>GM</em><sub>SSB</sub>) / <em>r</em><sub>0</sub><sup>3/2</sup>. Candidate tracks hitting &ge;4 distinct nights (&ge;10&ndash;14 day arc, total sky displacement &ge;3", magnitude scatter &sigma;<sub><em>m</em></sub> &le; 0.35) are refined with Levenberg&ndash;Marquardt least squares using <code>REBOUND</code>'s <code>IAS15</code> integrator with iterative light-travel time and an explicit bound-orbit cut (<em>v</em> &le; 1.05 <em>v</em><sub>esc</sub>). Surviving linkages are re-fitted with full Sun plus eight-planet N-body gravity initialized from <code>Astropy</code> barycentric ephemerides and cross-checked against the daily MPC MPChecker database (1,601,078 objects).</p>
<p>To measure the empirical false-positive rate directly on real alert density, we ran per-night shifted-sky null controls that break cross-night orbital coherence while preserving intra-night geometry and local alert density. An initial four-night pass prior to enforcing the bound-orbit and finite-magnitude cuts yielded 1/25 null false positives (an unbound negative-flux dipole alignment), directly motivating both guardrails. Across 50 five-night trials (176.7 deg<sup>2</sup>) and 12 bound-orbit four-night trials (84.8 deg<sup>2</sup>, including Galactic-plane Scorpius with up to 65,924 alerts per tile), the shifted-sky null controls produced 0 false positives (0/62 trials).</p>

<h2>3. Results</h2>
<p>Across the 261.5 deg<sup>2</sup> footprint, every bound, positive-flux linkage recovered blindly from the 504,567 Rubin <code>X05</code> orphan alerts matches a genuine 2025 TNO flagged "TNO: Very desirable" by the MPC (Table 1 and Figure 1). In total we recover 22 distinct TNOs (<em>V</em> = 22.1&ndash;23.6) comprising 111 unique <code>X05</code> observations with a median full eight-planet N-body astrometric RMS of 41.8 mas (range 11.1&ndash;125.7 mas).</p>

<div class="figure-box">
  <img src="data:image/png;base64,{fig_b64}" alt="22 Verified TNO Recoveries Summary" />
  <div class="caption"><strong>Figure 1.</strong> (a) Surveyed Rubin <code>X05</code> footprint in Aquarius, Capricornus, and Pisces (1.5&deg; tiles) with the 22 recovered TNOs; red stars mark the five large-offset LOV recoveries (&ge;0.4'). (b) June&ndash;November 2026 sky track of <code>2025 LU2</code> (7 detections over 139.7 days, capturing its prograde turnaround) overlaid with our full eight-planet <code>REBOUND</code> N-body fit (96.9 mas RMS). (c) Distribution of full N-body astrometric RMS residuals across all 22 TNOs (median 41.8 mas).</div>
</div>

<p>Highlights include a 139.7-day, 7-detection arc for <code>2025 LU2</code> (<em>r</em> = 41.73 AU, 96.9 mas RMS) capturing its retrograde-to-prograde turnaround, a 6-night recovery of the 56.6 AU detached TNO <code>2025 NY190</code> (27.9 mas RMS), and five large-offset LOV recoveries where Rubin's prompt matcher lost the object: <code>2025 OO737</code> (2.12' offset, 29.0 mas RMS, 46.54 AU), <code>2025 OU344</code> (1.57', 34.6 mas), <code>2025 OK344</code> (0.76', 11.1 mas), <code>2025 OV342</code> (0.54', 31.9 mas), and <code>2025 NC193</code> (0.45', 125.7 mas). Joint eight-planet N-body fits combining the official 2025 MPC <code>X05</code> observations with our 2026 recoveries confirm both largest-offset linkages unambiguously: <code>2025 OO737</code> fits 18 observations over 358.1 days with 0.160" RMS (<em>r</em> = 46.13 AU), and <code>2025 OU344</code> fits 19 observations over 482.7 days with 0.170" RMS (<em>r</em> = 41.45 AU). Visual inspection of 30"&times;30" Fink Science and Difference cutouts across all 22 objects confirms clean, unblended point-spread functions. All 111 deduplicated observations are exported in MPC ADES PSV v2022 format (<code>data/mpc_22_tno_recoveries.psv</code>) in the project repository.</p>

<div class="table-box">
  <div class="table-title">Table 1. Full Eight-Planet N-Body Summary of 22 Blind TNO Recoveries in Rubin <code>X05</code> Orphan Alerts</div>
  <table>
    <thead>
      <tr>
        <th class="left">MPC Designation</th>
        <th class="left">Tile</th>
        <th><em>N</em><sub>det</sub> (<em>N</em><sub>n</sub>)</th>
        <th>Arc (d)</th>
        <th><em>r</em><sub>bary</sub> (AU)</th>
        <th>N-Body RMS (mas)</th>
        <th>MPC <em>V</em></th>
        <th>MPC Offset (')</th>
      </tr>
    </thead>
    <tbody>
      {table_body}
    </tbody>
  </table>
</div>

<h2>References</h2>
<div class="refs">
  <p>Astropy Collaboration, Price-Whelan, A. M., Lim, P. L., et al. 2022, <em>ApJ</em>, 935, 167, doi:10.3847/1538-4357/ac7c74</p>
  <p>Ivezi&#263;, &#381;., Kahn, S. M., Tyson, J. A., et al. 2019, <em>ApJ</em>, 873, 111, doi:10.3847/1538-4357/ab042c</p>
  <p>Moeyens, J., Juri&#263;, M., Ford, J., et al. 2021, <em>AJ</em>, 162, 143, doi:10.3847/1538-3881/ac042b</p>
  <p>M&#246;ller, A., Peloton, J., Ishida, E. E. O., et al. 2021, <em>MNRAS</em>, 501, 3272, doi:10.1093/mnras/staa3602</p>
  <p>Rein, H., &amp; Spiegel, D. S. 2015, <em>MNRAS</em>, 446, 1424, doi:10.1093/mnras/stu2164</p>
</div>

</body>
</html>
"""


def main() -> int:
    PAPER_DIR.mkdir(parents=True, exist_ok=True)
    html_path = PAPER_DIR / "rnaas_rubin_tno_recoveries.html"
    pdf_path = PAPER_DIR / "rnaas_rubin_tno_recoveries.pdf"
    html_path.write_text(build_html(), encoding="utf-8")

    browser = _find_browser()
    cmd = [
        str(browser),
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_path.resolve().as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not pdf_path.exists():
        print(f"PDF generation failed (rc={res.returncode}): {res.stderr}", file=sys.stderr)
        return 1
    # Clean up intermediate HTML file
    html_path.unlink(missing_ok=True)
    print(f"[pdf] Built {pdf_path} ({pdf_path.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
