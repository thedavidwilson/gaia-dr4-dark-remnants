# Hunting Hidden Neutron Stars & Mass-Gap Black Holes in ESA *Gaia* DR4

> **54 dormant compact-object candidates** (**5 Gold**, **28 Silver**, **21 Uncertain**), **48** of them with no previously published orbit, selected from the **5,942,108** binary orbits in ESA *Gaia* Data Release 4. All 54 originate from the main `gaiadr4.nss_two_body_orbit` table. The repository contains the manuscripts, machine-readable catalogs, an interactive explorer, and the full pipeline, which can be re-run and tested offline.

---

## Quick Navigation

- **Finished Papers:** [Compiled PDF (`gaia_dr4_dark_remnants_note.pdf`)](paper/gaia_dr4_dark_remnants_note.pdf) | [Markdown Manuscript](paper/gaia_dr4_dark_remnants_note.md) | [OJAp LaTeX](paper/gaia_dr4_dark_remnants_note.tex) | [RNAAS Brief Note LaTeX](paper/rnaas_short_note.tex)
- **Deep-Dive Guides:** [Science & Astrophysics Theory](docs/SCIENCE-THEORY.md) | [Detailed Pipeline Methodology](docs/METHODOLOGY.md) | [Archival Public-Spectra Audit](docs/ARCHIVAL_SPECTRA_REPORT.md) | [**2027A/2027B Observing Follow-Up Package**](docs/OBSERVING_FOLLOWUP_PACKAGE.md) | [Dec 2026 Preprint Cross-Match](docs/PREPRINT_WAVE_CROSSMATCH.md) | [Catalog Column Schema](docs/CATALOG_SCHEMA.md) | [Acronyms & Glossary](docs/acronyms.md) | [Original Research Plan](docs/RESEARCH-PLAN.md)
- **Interactive & Machine-Readable Data:** [Standalone HTML Catalog Explorer](docs/gaia_dr4_catalog_explorer.html) | [CSV Catalog](results/gaia_dr4_dark_remnants_catalog.csv) | [FITS](results/gaia_dr4_dark_remnants_catalog.fits) | [VOTable](results/gaia_dr4_dark_remnants_catalog.vot) | [Parquet](results/gaia_dr4_dark_remnants_catalog.parquet)
- **Visual Evidence:** [All 64 Individual 6-Panel Vetting Sheets](figures/vetting_sheets/) | [Cohort Dossiers JSON](results/phase5_cohort_dossiers.json)
- **Skydex Submissions:** [`Gaia DR4 3529448096281322368` (Gold #1, Live on Skydex)](https://skydex.org/gaia-dr4-3529448096281322368) ([PR #53](https://github.com/macrogrants/skydex/pull/53))

---

## 1. What This Project Is

When massive stars die in supernova explosions, they leave behind dense remnants: **neutron stars** (roughly 1.4 to 2.5 times the mass of the Sun, packed into a sphere the size of a city) or **stellar-mass black holes** (above roughly 2.5–5 solar masses).

Nearly every neutron star and black hole found so far was noticed because it gives off a strong signal: radio pulses from pulsars, X-rays from gas pulled off a close companion, or gravitational waves from mergers in distant galaxies. Most dead stars in the Milky Way are thought to be quieter than this. Those in wide orbits around a companion star may emit almost no light at all; we call them **dormant**.

This project uses the European Space Agency's **Gaia Data Release 4 (DR4)**, which measured the sky positions of billions of stars over 5.5 years, to find such hidden companions by their **gravitational pull**. If a faint star moves in a small, regular ellipse on the sky every few months to few years, Kepler's laws give the mass of the unseen object it orbits.

From the **5,942,108** binary orbits in *Gaia* DR4, this study selects and vets **54 dark-companion candidates** orbiting three types of dim star:
- **36 Low-Mass M Dwarfs** (small, cool red stars). These include all **5 Gold** candidates, with median companion masses up to **2.71 solar masses** spanning the massive neutron-star / lower-mass-gap boundary.
- **11 White Dwarfs** (Earth-sized cooling stellar cores): **8 Silver** and **3 Uncertain**, several of them nearby (58–209 parsecs).
- **7 Hot Subdwarfs (`sdB`)** (stripped helium-burning stellar cores): **1 Silver** and **6 Uncertain**. Six have no earlier orbit; with the one system already known from *Gaia* DR3, the known sample of wide `sdB` + compact-remnant binaries grows from one to **seven**.

**48 of the 54 systems (88.9%) have no orbit published before DR4**, either in *Gaia* DR3 or in other binary catalogs.

---

## 2. Why We Did It: The "Astrophysical Darkroom" Idea

Two open questions motivated this search:

1. **Is the "lower mass gap" real?** X-ray observations have found neutron stars below about 2.2 solar masses and black holes above about 5 solar masses, but few objects between **2.5 and 5.0 solar masses**. Finding dormant objects in this range tests how massive stars collapse and explode.
2. **Why do searches around bright, Sun-like stars produce so many false alarms?** Suppose a 1.5-solar-mass companion is found orbiting a Sun-like star. It could be a dark neutron star, or it could be an ordinary pair of smaller stars (for example, two 0.75-solar-mass stars orbiting each other) lost in the primary's glare. Next to a bright Sun-like star, those extra stars barely change the color or total brightness, so these **"triple-star impostors"** are hard to rule out.

We therefore searched only around **intrinsically faint stars**: **White Dwarfs**, **Hot Subdwarfs**, and **Low-Mass M Dwarfs**. Around such a star, a pair of impostor stars would dominate the light, so each target acts as an **"astrophysical darkroom."**

![Why Faint Hosts Act as Astrophysical Darkrooms](figures/readme_darkroom_concept.png)

The graphic above (computed at 200 parsecs using empirical main-sequence colors and hot-star atmosphere models) shows that a pair of ordinary 0.75-solar-mass stars would outshine a cool M dwarf or white dwarf by **30x to 10,000x** in visible and infrared light, and would add an obvious infrared excess to a hot blue subdwarf. Across all 54 vetted systems, an equal-mass twin main-sequence companion would be brighter than observed by **`Δm = +1.39` to `+10.11` magnitudes** (excluded at **`6.4σ` to `7.8σ`** even after adding a 15% systematic model uncertainty in quadrature).

> **Want the full astrophysics?** Read [docs/SCIENCE-THEORY.md](docs/SCIENCE-THEORY.md) for a plain-language and mathematical explanation of the astrometric mass function, why orbital eccentricities differ between M dwarfs and white dwarfs/subdwarfs, and which physical alternatives remain (such as a dark inner pair of two faint white dwarfs).

---

## 3. How It Was Done

The project followed one rule throughout: **calibrate first.** Before looking at any new candidates, we built a **10-star Calibration Suite** from *Gaia* DR4 data: **6 positive controls** (the confirmed *Gaia* black holes `Gaia BH4`, `BH6`, `BH10`, `BH11`, and `BH21`, plus the faint M-dwarf candidate `Gaia-BHOI-099`) and **4 known false positives** (an orbit with two competing periods, a stripped star paired with a bright Be star, a face-on triple whose velocities do not match its astrometry, and an eclipsing binary). Each automated threshold had to pass all 6 positives and reject all 4 impostors before it was fixed and applied to the full DR4 catalog.

![Six-Phase Vetting Pipeline Architecture](figures/readme_pipeline_architecture.png)

### End-to-End Candidate Funnel

```mermaid
flowchart TD
    P0["Phase 0: Lock 10-Star Calibration Suite (6 Positive Controls + 4 Known Impostors)"]
    P1A["Phase 1a: ESA Gaia DR4 Binary Orbit Catalog (5,942,108 Orbits)"]
    P1B["Phase 1b: Server-Side High Mass-Function Filter (17,172 Stars)"]
    P1C["Phase 1c: Faint-Host Darkroom Selection (861 Binaries: 789 M, 51 WD, 21 sdB)"]
    P1D["Phase 1d: Track A Dark-Companion Mass Cut (119 Systems: 116 Novel + 3 Known BHs)"]
    P2["Phase 2: 500x Blind JAX Transit Bootstrap + 3D Zoom (65 Reliable Orbits; 51 Cut)"]
    P3["Phase 3: 15-Band UV-IR SED & Full-Covariance Mass Model (59 Dark Systems; 6 Cut)"]
    P4["Phase 4: RVS Spectra + Rubin/ZTF/TESS Light Curves + X-Ray Check (54 Clean Survivors; 5 Cut)"]
    P5["Phase 5: 6-Panel Visual Sheets + Novelty Sweep + 10/10 Calibrated AI Triage"]
    G["5 Gold Candidates (M Dwarfs; M2 = 1.99-2.71 Msun)"]
    S["28 Silver Candidates (19 M Dwarfs + 8 White Dwarfs + 1 Hot Subdwarf)"]
    U["21 Uncertain Candidates (12 M Dwarfs + 6 Hot Subdwarfs + 3 White Dwarfs)"]
    P6["Phase 6: IVOA Catalogs + Overleaf Papers + Full-Text Citation Audit + 33/33 Pytest"]

    P0 -. "Locks Thresholds" .-> P2
    P0 -. "Locks Thresholds" .-> P3
    P0 -. "Locks Thresholds" .-> P4
    P0 -. "Calibrates Rubric" .-> P5
    P1A --> P1B --> P1C --> P1D --> P2 --> P3 --> P4 --> P5
    P5 --> G
    P5 --> S
    P5 --> U
    G --> P6
    S --> P6
    U --> P6
```

### Plain-English Walkthrough of Each Phase

- **Phase 0 (Ground Truth and Schema Discovery):** Inspected the ESA *Gaia* DR4 archive tables and assembled the 10-star Calibration Suite (`6` positives, `4` impostors), so that no threshold could be adjusted to favor new candidates.
- **Phase 1 (Server-Side Archive Selection, `5,942,108 -> 116` new):** Used ADQL queries on the ESA *Gaia* server (subtracting DR4 `tentative_parallax_bias` and adding the `0.007 mas` DR4 systematic floor) to select stars on the White Dwarf, Hot Subdwarf, and Low-Mass M-Dwarf sequences whose orbits imply a dark companion of at least `1.20 M☉`. The query also recovered the 3 known faint-host *Gaia* black holes.
- **Phase 2 (Testing the Orbits Against the Raw Measurements, `116 -> 65`):** Downloaded **9,932 individual spacecraft transits** through ESA DataLink and refit each star's orbit **500 times** on resampled data with `JAX` on 22 CPU threads using a uniform 1,600-frequency periodogram followed by 3D `(f, e, M0)` eccentric zoom up to `e = 0.93`. This rejected **51 orbits** that were unstable under resampling, matched known scan-angle aliases, or (for spectroscopy-only orbits) showed no sign of the predicted wobble.
- **Phase 3 (Brightness Across 15 Bands and Mass Uncertainties, `65 -> 59`):** Collected ultraviolet-to-infrared photometry from *GALEX*, *Gaia* (including synthetic SDSS bands), *Pan-STARRS*, *SkyMapper*, *2MASS*, and *WISE*. Interpolated the published Montreal Bédard et al. (2020) WD cooling grid and empirical Pecaut & Mamajek (2013) M-dwarf colors, unpacked *Gaia* DR4's column-major `(plx, P, a0)` correlation matrix with distance-coupled `M1(plx)` draws and EDSD distance-prior sensitivity checks, and removed **6 systems** (3 infrared-excess composites including an M dwarf at `10.1σ`, and 3 systems whose revised `M2` fell below `1.20 M☉`).
- **Phase 4 (Cross-Checks Against Other Surveys, `59 -> 54`):** Checked **1,200 single-epoch *Gaia* RVS radial velocities**, *Gaia* epoch photometry, **Rubin Observatory** alerts (via Pitt-Google BigQuery and Fink), **ZTF**, **TESS**, **eROSITA/XMM/Chandra** X-ray catalogs, and the **ATNF Pulsar Catalogue**. Five remaining faint M dwarfs had spectroscopic orbits unsupported by their own velocity measurements, consistent with low-S/N cross-correlation noise. Removing them left **54 astrometric systems** (`36 M_dwarf`, `11 WD`, `7 sdB`), all from the main `nss_two_body_orbit` table.
- **Phase 5 (Visual Checks, Novelty Search, and Ranking, `54 -> 5 Gold / 28 Silver / 21 Uncertain`):** Rendered **64 six-panel diagnostic charts** (`10` calibration benchmarks + `54` candidates), searched *Gaia* DR3, SIMBAD, and VizieR (finding no earlier orbit for **48 / 54**, or 88.9%), and scored all 10/10 calibration benchmarks and all 54 candidates with a calibrated `gemini-decision-1` rubric (`2.05–2.96` for all 6 positive controls vs. `0.10–0.18`, `Reject`, for all 4 negative controls). Fixed physical rules take precedence over the rubric score.
- **Phase 6 (Catalogs, Papers, and Verification):** Exported synchronized 54-row × 56-column IVOA catalogs (`FITS`, `VOTable`, `CSV`, `Parquet`) with predicted host `K1` (`6.0–68.1 km/s`) and projected dark-companion Rømer delays (`a2 sin i / c = 5.5–741.1 s`), generated publication figures, checked citations against primary full-text PDFs, compiled the LaTeX manuscript in Overleaf (**0 errors, 0 warnings**), and ran all **33 automated `pytest` tests** offline.
- **Phase 7 (Archival Public-Spectra & RV Audit):** Cross-matched all 54 vetted candidates against SDSS DR19/MWM, ESO VLT/La Silla, Keck KOA, LAMOST DR7, APOGEE, GALAH, DESI EDR, and MAST (`HST`/`JWST`/`FUSE`). Nine of 54 targets have archival spectra (`45/54`, including all 5 Gold M dwarfs, have none), confirming the fixed *Gaia* DR4 orbits of `PG 0812+482` (`17` epochs over 21 yr, `Δχ² = +72.9`; SDSS-V `log g = 5.59` confirms a `~0.45 M☉` `sdB`) and `887357148346358656` (`4` LAMOST epochs catching periastron, `Δχ² = +22.4`), plus DA WD atmospheres for `4480561186576873856` (`log g = 8.57`) and `SDSS J103912.92+173913.4` (direct FITS inspection confirms clean Balmer absorption, zero emission, zero TiO bands). See [docs/ARCHIVAL_SPECTRA_REPORT.md](docs/ARCHIVAL_SPECTRA_REPORT.md).

> **Want every equation, ADQL filter, and threshold?** Read [docs/METHODOLOGY.md](docs/METHODOLOGY.md).

---

## 4. Key Discoveries & Leading Candidates

![Discovery Funnel and Period vs Companion Mass](figures/paper_fig1_discovery_funnel_and_orbits.png)

![Epoch Astrometry and SEDs of Representative New Candidates in Each Cohort](figures/paper_fig2_top_gold_silver_examples.png)

![Archival RV Confirmations for PG 0812+482 and Gaia DR4 887357148346358656](figures/phase7_archival_rv_confirmation.png)

### Highlighted Systems Across All Three Cohorts

Each candidate below links to its **6-panel diagnostic sheet** (sky-position fit, bootstrap stability, 15-band UV–IR brightness, companion-mass distribution, light curve, and sky neighborhood).

| Rank | Tier | Gaia DR4 Source ID (Diagnostic Sheet) | Cohort | Discovery Status | Dist. (pc) | Period (d) | Ecc. (`e`) | Dark Mass `M2` (`M☉`, 16–84%) | `P(M2 ≥ 1.38)` | Predicted RV `K1` (km/s) | Twin-MS Deficit (`Δm` / `σ`) |
|---:|:---:|---|:---:|:---|---:|---:|---:|:---:|---:|---:|---:|
| **1** | **Gold** | [`3529448096281322368`](figures/vetting_sheets/vetting_3529448096281322368.png) | `M_dwarf` | **New DR4** | 819 | 677.7 | 0.38 | **2.71** `[2.13, 3.52]` | **99.9%** | 23.8 | `+5.48 mag` (`6.8σ`) |
| **2** | **Gold** | [`5476577876477650944`](figures/vetting_sheets/vetting_5476577876477650944.png) | `M_dwarf` | `Gaia-BHOI-099` | 210 | 101.2 | 0.28 | **2.68** `[1.96, 3.60]` | **98.0%** | 36.0 | `+9.43 mag` (`6.7σ`) |
| **3** | **Gold** | [`900892175138865280`](figures/vetting_sheets/vetting_900892175138865280.png) | `M_dwarf` | **New DR4** | 885 | 1221.0 | 0.78 | **2.48** `[1.69, 3.78]` | **93.7%** | 34.1 | `+4.09 mag` (`6.9σ`) |
| **4** | **Gold** | [`2820326936759269760`](figures/vetting_sheets/vetting_2820326936759269760.png) | `M_dwarf` | **New DR4** | 457 | 1047.6 | 0.50 | **2.01** `[1.56, 2.61]` | **93.4%** | 15.3 | `+5.68 mag` (`6.9σ`) |
| **5** | **Gold** | [`3953192181044704896`](figures/vetting_sheets/vetting_3953192181044704896.png) | `M_dwarf` | **New DR4** | 867 | 1226.9 | 0.15 | **1.99** `[1.50, 2.76]` | **90.4%** | 18.0 | `+3.53 mag` (`7.0σ`) |
| **6** | **Silver** | [`6480059498710590208`](figures/vetting_sheets/vetting_6480059498710590208.png) | `WD` | **New DR4** | 209 | 1672.2 | 0.52 | **1.90** `[1.49, 2.49]` | **90.8%** | 17.4 | `+9.20 mag` (`6.7σ`) |
| **7** | **Silver** | [`3985781052856829440`](figures/vetting_sheets/vetting_3985781052856829440.png) (`SDSS J1039+1739`) | `WD` | **New DR4** | 151 | 719.5 | 0.10 | **1.73** `[1.54, 1.94]` | **97.8%** | 24.2 | `+9.13 mag` (`6.7σ`) |
| **9** | **Silver** | [`2909342818326298112`](figures/vetting_sheets/vetting_2909342818326298112.png) (`GALEX J0600-2930`) | `WD` | DR3 NSS | 83.4 | 920.8 | 0.06 | **1.57** `[1.52, 1.62]` | **100.0%** | 17.1 | `+10.11 mag` (`6.7σ`) |
| **10** | **Silver** | [`4480561186576873856`](figures/vetting_sheets/vetting_4480561186576873856.png) | `WD` | **New DR4** | 120 | 245.7 | 0.38 | **1.57** `[1.44, 1.71]` | **93.0%** | 28.6 | `+8.97 mag` (`6.7σ`) |
| **28** | **Silver** | [`931348922106072704`](figures/vetting_sheets/vetting_931348922106072704.png) (`PG 0812+482`) | `sdB` | **New DR4** | 1300 | 1003.9 | 0.04 | **1.43** `[1.28, 1.59]` | **61.9%** | 17.1 | `+2.23 mag` (`6.8σ`) |

### Caveats and Next Steps

Astrometry measures the **total dark mass**. It cannot tell whether that mass is one compact object or two faint white dwarfs in a tight inner orbit:
- **White Dwarf Cap:** No White Dwarf candidate is ranked above **Silver** until spectroscopy and ultraviolet/optical follow-up rule out an inner pair of cool white dwarfs (for example `~0.8 + 0.8 M☉`, total `1.6 M☉`).
- **Lower-Mass-Gap Boundary:** Both Gold #1 (`3529448096281322368`, `M2 = 2.71 [2.13, 3.52] M☉`) and Gold #2 (`Gaia-BHOI-099`, `M2 = 2.68 [1.96, 3.60] M☉`) are lower-mass-gap / massive-neutron-star boundary candidates whose 68% credible intervals still overlap the `2.0–2.5 M☉` heavy neutron-star regime (`37.2%` and `41.1%` below `2.50 M☉`).
- **Long-Period Baseline Sensitivity:** Twenty-two of the 54 candidates (`40.7%`) have `P > 1,000 d` and eight (`14.8%`) have `P > 1,500 d` (up to `2,080.1 d` against DR4's `~2,009 d` span), making radial-velocity follow-up especially important for orbits covering fewer than two full cycles.
- **Hot Subdwarf Mass Assumption:** For the six `sdB` stars without a spectroscopic gravity, `M2` assumes the standard core-helium-burning mass (`0.45 ± 0.10 M☉`); under a stripped proto-WD prior (`0.25 ± 0.05 M☉`), `M2` drops by `~0.2 M☉`. For the most massive `sdB` system (`PG 0812+482`), 13 SDSS-V MWM BOSS spectra already measure `Teff = 26,423 K` and `log g = 5.59`, confirming a canonical core-helium-burning `sdB` host alongside a 17-epoch RV confirmation of its *Gaia* DR4 orbit (`Δχ² = +72.9`).
- **Follow-Up:** Across all 54 targets, `45/54` (including all 5 Gold M dwarfs and the top two massive WDs `6480059498710590208` and `GALEX J0600-2930`) have zero archival optical/NIR spectra across SDSS, ESO, Keck, LAMOST, and MAST. Predicted radial-velocity semi-amplitudes span `K1 = 6.0–68.1 km/s` (`6.0–66.4 km/s` for the 33 Gold and Silver targets). A few medium-resolution spectra on 8–10 m telescopes (Keck, VLT, Gemini, Magellan) can test the orbits and look for hidden stellar lines. Radio searches (MeerKAT, FAST, GBT) targeting projected pulsar Rømer delays (`a2 sin i / c = 5.5–741.1 s`) could detect a pulsar directly if one is beamed toward Earth.

---

## 5. Complete Guide to Repository Artifacts

### Finished Publication Papers & Overleaf Submission Bundles

| Artifact | Description |
|---|---|
| [`paper/gaia_dr4_dark_remnants_note.pdf`](paper/gaia_dr4_dark_remnants_note.pdf) | **Final compiled PDF manuscript** (compiled cleanly in Overleaf with `0 Errors, 0 Warnings`) |
| [`paper/gaia_dr4_dark_remnants_note.md`](paper/gaia_dr4_dark_remnants_note.md) | Full Markdown version of the Research Note (easiest to read directly on GitHub) |
| [`paper/gaia_dr4_dark_remnants_note.tex`](paper/gaia_dr4_dark_remnants_note.tex) | Full LaTeX manuscript formatted for *The Open Journal of Astrophysics* (OJAp) |
| [`paper/rnaas_short_note.tex`](paper/rnaas_short_note.tex) | Concise brief-communication version formatted for *Research Notes of the AAS* (RNAAS; abstract under 150 words, under 1,500 words in total, 1 figure) |
| [`paper/references.bib`](paper/references.bib) | Verified BibTeX bibliography (`12` peer-reviewed & arXiv references with DOIs/arXiv IDs) |
| [`paper/overleaf_ojap_bundle.zip`](paper/overleaf_ojap_bundle.zip) | Ready-to-upload Overleaf archive for OJAp (`tex` + `bib` + figures) |
| [`paper/overleaf_rnaas_bundle.zip`](paper/overleaf_rnaas_bundle.zip) | Ready-to-upload Overleaf archive for RNAAS (`tex` + `bib` + figure) |

### Science Theory, Methodology & Planning Documentation

| Artifact | Description |
|---|---|
| [`docs/SCIENCE-THEORY.md`](docs/SCIENCE-THEORY.md) | **Plain-language + mathematical astrophysics guide:** neutron stars, mass gap, astrometric mass function, faint-host darkroom, binary evolution, and degeneracies |
| [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md) | **End-to-end engineering & statistics guide:** 10-star Calibration Suite table, Phase 0–7 implementation details, JAX bootstrap, SED covariance, multi-survey vetting, archival spectra audit, and AI governance |
| [`docs/ARCHIVAL_SPECTRA_REPORT.md`](docs/ARCHIVAL_SPECTRA_REPORT.md) | **Phase 7 archival public-spectra & RV audit:** SDSS DR19, ESO, Keck, LAMOST, and MAST sweep across all 54 candidates, orbit confirmations, and FITS inspection |
| [`docs/OBSERVING_FOLLOWUP_PACKAGE.md`](docs/OBSERVING_FOLLOWUP_PACKAGE.md) | **2027A/2027B collaborator observing packet:** `J2027.5` coordinates, RV extrema/periastron ephemerides, Maunakea/Paranal/LCO visibility windows, radio/HST pitch tables, and `2' × 2'` optical finder charts |
| [`docs/PREPRINT_WAVE_CROSSMATCH.md`](docs/PREPRINT_WAVE_CROSSMATCH.md) | **Dec 2026 preprint-wave prior-art audit:** Cross-match of all 54 targets against 39 arXiv, Zenodo, and Skydex DR4 listings (`42/54` completely unclaimed) |
| [`docs/CATALOG_SCHEMA.md`](docs/CATALOG_SCHEMA.md) | Column-by-column IVOA UCD, unit, and physical definition dictionary for all 56 catalog columns |
| [`docs/acronyms.md`](docs/acronyms.md) | Alphabetical plain-English glossary of every astronomy, survey, instrument, statistical, and software acronym used in the repo and papers |
| [`docs/RESEARCH-PLAN.md`](docs/RESEARCH-PLAN.md) | Original multi-phase architectural blueprint and calibration strategy |
| [`docs/gaia_dr4_schema_summary.json`](docs/gaia_dr4_schema_summary.json) | Live ESA *Gaia* DR4 TAP table/column inventory captured in Phase 0 |
| [`AGENTS.md`](AGENTS.md) | Project rules, scientific integrity standards, and reproducibility guardrails |
| [`docs/audits/prose_audit_report.md`](docs/audits/prose_audit_report.md) | Prose, citation, and peer-review remediation audit log |
| [`docs/audits/citation_audit/`](docs/audits/citation_audit/) | Raw citation-checker outputs (`extraction.json`, `verification.json`, `fact_check.json`) |

### Interactive Explorer, Machine-Readable Catalogs & Visual Evidence

| Artifact | Description |
|---|---|
| [`docs/gaia_dr4_catalog_explorer.html`](docs/gaia_dr4_catalog_explorer.html) | **Self-contained interactive catalog explorer** (download and open locally in any browser to filter, sort, search, and export CSV/JSON) |
| [`results/gaia_dr4_dark_remnants_catalog.csv`](results/gaia_dr4_dark_remnants_catalog.csv) | Master 54-system × 56-column catalog (UTF-8 CSV) |
| [`results/gaia_dr4_dark_remnants_catalog.fits`](results/gaia_dr4_dark_remnants_catalog.fits) | Astronomical FITS Binary Table (ready for TOPCAT / Astropy) |
| [`results/gaia_dr4_dark_remnants_catalog.vot`](results/gaia_dr4_dark_remnants_catalog.vot) | IVOA VOTable 1.4 XML with standard UCDs and units |
| [`results/gaia_dr4_dark_remnants_catalog.parquet`](results/gaia_dr4_dark_remnants_catalog.parquet) | Fast columnar Apache Parquet catalog |
| [`results/phase5_cohort_dossiers.json`](results/phase5_cohort_dossiers.json) | Structured multi-agent literature and astrophysical dossiers for the `M_dwarf`, `WD`, and `sdB` cohorts |
| [`results/phase5_triage_summary.csv`](results/phase5_triage_summary.csv) | Full triage breakdown across all 54 vetted candidates |
| [`results/phase7_archival_spectra_summary.csv`](results/phase7_archival_spectra_summary.csv) | Per-target summary of archival public-spectra hits and phase-folded RV confirmations across all 54 candidates |
| [`results/followup_2027_ephemerides_all54.csv`](results/followup_2027_ephemerides_all54.csv) | 2027–2028 RV ephemerides, `J2027.5` coordinates, observatory visibility, and exposure guides for all 54 targets (plus [Northern](results/followup_2027_northern_targets.csv) and [Southern](results/followup_2027_southern_targets.csv) target lists) |
| [`figures/finder_charts/`](figures/finder_charts/) | **12 individual `2' × 2'` optical finder charts** (`J2027.5`, with *Gaia* bright blind-offset stars `S1`/`S2`) and [12-panel mosaic](figures/followup_top12_finder_mosaic.png) |
| [`figures/vetting_sheets/`](figures/vetting_sheets/) | **64 individual 6-panel diagnostic PNG sheets** (`10` Calibration Suite benchmarks + `54` candidates) |

### Phase Diagnostic & Benchmark Validation Figures

| Figure | What It Shows |
|---|---|
| [`figures/readme_darkroom_concept.png`](figures/readme_darkroom_concept.png) | Quantitative 200 pc UV–IR comparison showing why faint hosts expose twin-star impostors |
| [`figures/readme_pipeline_architecture.png`](figures/readme_pipeline_architecture.png) | Complete six-phase pipeline architecture and candidate retention funnel |
| [`figures/paper_fig1_discovery_funnel_and_orbits.png`](figures/paper_fig1_discovery_funnel_and_orbits.png) | Publication Figure 1: vetting funnel + orbital period vs. dark companion mass (`M2`) |
| [`figures/paper_fig2_top_gold_silver_examples.png`](figures/paper_fig2_top_gold_silver_examples.png) | Publication Figure 2: epoch astrometry and SEDs of representative new `M_dwarf`, `WD`, and `sdB` candidates |
| [`figures/phase7_archival_rv_confirmation.png`](figures/phase7_archival_rv_confirmation.png) | Publication Figure 3: archival SDSS/LAMOST RV orbit confirmations for `PG 0812+482` and `Gaia DR4 887357148346358656` |
| [`figures/followup_2027_ephemeris_and_visibility.png`](figures/followup_2027_ephemeris_and_visibility.png) | 2027–2028 RV ephemerides and observatory dark-sky visibility windows for the top 9 priority targets |
| [`figures/followup_top12_finder_mosaic.png`](figures/followup_top12_finder_mosaic.png) | `2' × 2'` deep optical finder chart mosaic (`J2027.5`) for the top 12 priority targets |
| [`figures/phase1_cmd_and_mass_overview.png`](figures/phase1_cmd_and_mass_overview.png) | Phase 1 *Gaia* color-magnitude diagram and initial mass-function distribution |
| [`figures/phase2_appendix_a_benchmark_validation.png`](figures/phase2_appendix_a_benchmark_validation.png) | Phase 2 Calibration Suite separation (positive controls vs. impostors under the 500x JAX bootstrap) |
| [`figures/phase2_cohort_survivors_summary.png`](figures/phase2_cohort_survivors_summary.png) | Phase 2 survivor summary across `M_dwarf`, `WD`, and `sdB` cohorts |
| [`figures/phase3_benchmark_sed_validation.png`](figures/phase3_benchmark_sed_validation.png) | Phase 3 multi-wavelength SED benchmark verification |
| [`figures/phase3_m1_m2_posteriors_and_regimes.png`](figures/phase3_m1_m2_posteriors_and_regimes.png) | Phase 3 full-covariance `M1` vs. `M2` posteriors across NS and mass-gap regimes |
| [`figures/phase4_rvs_and_eclipse_benchmarks.png`](figures/phase4_rvs_and_eclipse_benchmarks.png) | Phase 4 single-epoch RVS and eclipsing-binary calibration diagnostics |
| [`figures/phase4_survivors_multidomain_summary.png`](figures/phase4_survivors_multidomain_summary.png) | Phase 4 time-domain (`Rubin`/`ZTF`/`TESS`/X-ray) vetting summary |
| [`figures/phase5_gemini_decision_triage.png`](figures/phase5_gemini_decision_triage.png) | Phase 5 calibrated `gemini-decision-1` rubric score distribution (`Gold` / `Silver` / `Uncertain` / all 10 controls) |

### Source Code, Pipeline Scripts & Offline Data Cache

- **Core Library ([`src/dark_remnants/`](src/dark_remnants/)):** `Astropy`-constant orbital physics (`physics.py`), cohort selection (`cohorts.py`), calibration (`calibration.py`), ESA TAP/DataLink + `Astropy`/`Astroquery`/`PyVO` archive clients (`archive/gaia_tap.py`, `archive/astro_clients.py`), 22-thread `JAX` nonlinear bootstrap (`astrometry/`), 15-band SED & covariance engine (`sed/`), and multi-survey time-domain/RVS vetting (`timedomain/`).
- **Executable Pipeline Scripts ([`scripts/`](scripts/)):** Numbered Phase 0 through Phase 8 scripts plus [`scripts/generate_readme_graphics.py`](scripts/generate_readme_graphics.py).
- **Offline Data Cache ([`data/`](data/)):** Apache Parquet caches with every intermediate dataset from Phase 0 to Phase 8 plus the Montreal Bédard et al. (2020) cooling table (`data/bedard2020_wd_cooling_grid.csv`), so all calculations can be checked and the full test suite run **offline**.
- **Automated Test Suite ([`tests/`](tests/)):** 9 test modules (**33 deterministic `pytest` checks**) validating orbital physics, `Astropy` constants and spherical space motion, cohort boundaries, calibration separation, JAX bootstrap stability, synthetic `e = 0.85` recovery, DR4 correlation unpacking, Bédard cooling interpolation, Galactic-$b$ dust geometry, pulsar Rømer scaling, triage guardrails, VO catalog schema compliance, 2027 observing ephemerides/finder charts, and manuscript–catalog numerical consistency.

---

## 6. Reproducing the Work

### Offline Verification

The Parquet cache and cooling tables in [`data/`](data/) are included in the repository, so you can install the locked Python 3.12 environment (`uv`) and run all **33 automated physics, calibration, observing, and catalog tests** without network access or API keys (the tests take about 12 seconds):

```powershell
uv sync
uv run pytest -v
```

### Full End-to-End Pipeline Execution

To re-query ESA *Gaia* DR4, VizieR, ZTF, TESS, and Rubin (Pitt-Google BigQuery / Fink) and regenerate every table, vetting sheet, and figure on Windows PowerShell:

```powershell
.\reproduce_all.ps1
```

Individual stages can also be run one at a time; the script list is in [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md) and [`reproduce_all.ps1`](reproduce_all.ps1). Optional API keys for live `gemini-decision-1` re-runs (Phase 5) or OpenAlex literature lookups (Phase 6) are listed in [`.env.example`](.env.example).

> **Hardware Reference:** Developed and run on one Windows workstation (`22` logical CPU threads, `68 GB` RAM) using chunked, vectorized CPU `JAX` (`< 2 GB` peak RAM) and `uv` (`Python 3.12`).

---

## 7. AI Transparency, Validation & Citation

This repository follows the generative-AI disclosure policies of **The Open Journal of Astrophysics (OJAp)** and **AAS Journals (including RNAAS)**:

- **No LLM Physics:** Every astrometric mass function, `JAX` bootstrap refit, covariance propagation, UV–IR SED fit, and time-domain metric is computed by deterministic, version-controlled Python code (`src/dark_remnants/`).
- **Triage Only:** A non-generative rubric model (`gemini-decision-1`) was used only as a secondary visual triage aid in Phase 5. It was evaluated on all 10/10 Calibration Suite controls (`2.05–2.96` for all 6 positive controls vs. `0.10–0.18` for all 4 impostors), and fixed physical rules (such as the White Dwarf `Silver` cap) override its scores.
- **Verification:** All **33 automated `pytest` tests** pass, and references in [`paper/references.bib`](paper/references.bib) were checked against CrossRef, OpenAlex, and primary full texts to prevent citation errors and fabricated references.
- **Writing Assistance:** AI tools helped write the code, documentation, and manuscript drafts; the author reviewed and edited all of it.

### How to Cite

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for structured citation metadata (GitHub also displays a **"Cite this repository"** button automatically from `CITATION.cff`).

### License

- **Pipeline Code (`src/`, `scripts/`, `tests/`):** MIT License ([`LICENSE`](LICENSE))
- **Catalog Tables (`results/`), Figures (`figures/`), Manuscripts (`paper/`), and Documentation (`docs/`):** CC-BY-4.0
