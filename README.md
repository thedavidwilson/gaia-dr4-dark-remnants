# Hunting Hidden Neutron Stars & Mass-Gap Black Holes in ESA *Gaia* DR4

> **45 dormant compact-object candidates** (**5 Gold**, **23 Silver**, **17 Uncertain**), **39** of them with no previously published orbit, selected from the **5,942,108** binary orbits in ESA *Gaia* Data Release 4. The repository contains the manuscripts, machine-readable catalogs, an interactive explorer, and the full pipeline, which can be re-run and tested offline.

---

## Quick Navigation

- **Finished Papers:** [Compiled PDF (`gaia_dr4_dark_remnants_note.pdf`)](paper/gaia_dr4_dark_remnants_note.pdf) | [Markdown Manuscript](paper/gaia_dr4_dark_remnants_note.md) | [OJAp LaTeX](paper/gaia_dr4_dark_remnants_note.tex) | [RNAAS Brief Note LaTeX](paper/rnaas_short_note.tex)
- **Deep-Dive Guides:** [Science & Astrophysics Theory](docs/SCIENCE-THEORY.md) | [Detailed Pipeline Methodology](docs/METHODOLOGY.md) | [Catalog Column Schema](docs/CATALOG_SCHEMA.md) | [Original Research Plan](docs/RESEARCH-PLAN.md)
- **Interactive & Machine-Readable Data:** [Standalone HTML Catalog Explorer](docs/gaia_dr4_catalog_explorer.html) | [CSV Catalog](results/gaia_dr4_dark_remnants_catalog.csv) | [FITS](results/gaia_dr4_dark_remnants_catalog.fits) | [VOTable](results/gaia_dr4_dark_remnants_catalog.vot) | [Parquet](results/gaia_dr4_dark_remnants_catalog.parquet)
- **Visual Evidence:** [All 51 Individual 6-Panel Vetting Sheets](figures/vetting_sheets/) | [Cohort Dossiers JSON](results/phase5_cohort_dossiers.json)

---

## 1. What This Project Is

When massive stars die in supernova explosions, they leave behind extremely dense remnants: **neutron stars** (roughly 1.4 to 2.5 times the mass of the Sun, packed into a ball the size of a city) or **stellar-mass black holes** (above roughly 2.5–5 solar masses).

Nearly every neutron star and black hole found so far was noticed because it gives off a strong signal: radio pulses from pulsars, X-rays from gas being pulled off a close companion, or gravitational waves from mergers in distant galaxies. Most dead stars in the Milky Way are thought to be quieter than this. Those in wide orbits around a companion star may emit almost no light at all; we call them **dormant**.

This project uses the European Space Agency's **Gaia Data Release 4 (DR4)**, which measured the sky positions of billions of stars over 5.5 years, to find such hidden companions by their **gravitational pull**. If a faint star moves in a small, regular ellipse on the sky every few months to few years, Kepler's laws give the mass of the unseen object it orbits.

From the **5,942,108** binary orbits in *Gaia* DR4, this study selects and vets **45 dark-companion candidates** orbiting three types of dim star:
- **30 Low-Mass M Dwarfs** (small, cool red stars). These include all **5 Gold** candidates, with companion masses up to **2.71 solar masses**, inside the "lower mass gap" between neutron stars and black holes.
- **9 White Dwarfs** (Earth-sized cooling stellar cores): **7 Silver** and **2 Uncertain**, several of them nearby (83–151 parsecs).
- **6 Hot Subdwarfs (`sdB`)** (stripped helium-burning stellar cores): **1 Silver** and **5 Uncertain**. Five have no earlier orbit; with the one system already known from *Gaia* DR3, the known sample of wide `sdB` + compact-remnant binaries grows from one to **six**.

**39 of the 45 systems (86.7%) have no orbit published before DR4**, either in *Gaia* DR3 or in other binary catalogs.

---

## 2. Why We Did It: The "Astrophysical Darkroom" Idea

Two open questions motivated this search:

1. **Is the "lower mass gap" real?** X-ray observations have found neutron stars below about 2.2 solar masses and black holes above about 5 solar masses, but few objects between **2.5 and 5.0 solar masses**. Finding dormant objects in this range tests how massive stars collapse and explode.
2. **Why do searches around bright, Sun-like stars produce so many false alarms?** Suppose a 1.5-solar-mass companion is found orbiting a Sun-like star. It could be a dark neutron star, or it could be an ordinary pair of smaller stars (for example, two 0.75-solar-mass stars orbiting each other) lost in the primary's glare. Next to a bright Sun-like star, those extra stars barely change the color or total brightness, so these **"triple-star impostors"** are hard to rule out.

We therefore searched only around **intrinsically faint stars**: **White Dwarfs**, **Hot Subdwarfs**, and **Low-Mass M Dwarfs**. Around such a star, a pair of impostor stars would dominate the light, so each target acts as an **"astrophysical darkroom."**

![Why Faint Hosts Act as Astrophysical Darkrooms](figures/readme_darkroom_concept.png)

The graphic above (computed from blackbody spectra at 200 parsecs) shows that a pair of ordinary 0.75-solar-mass stars would outshine a cool M dwarf or white dwarf by **30x to 10,000x** in visible and infrared light, and would add an obvious infrared excess to a hot blue subdwarf. When a companion of 1.4–3.0 solar masses adds **no detectable light** in up to 15 ultraviolet, optical, and infrared survey bands, ordinary main-sequence companions are excluded at `42σ` to `>60,000σ`.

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
    P2["Phase 2: 500x Blind JAX Raw Transit Bootstrap (56 Reliable Orbits; 60 Artifacts Cut)"]
    P3["Phase 3: 15-Band UV-IR SED & Full-Covariance Mass Model (51 Dark Systems; 5 Cut)"]
    P4["Phase 4: RVS Spectra + Rubin/ZTF/TESS Light Curves + X-Ray Check (45 Clean Survivors; 6 Cut)"]
    P5["Phase 5: 6-Panel Visual Sheets + Novelty Sweep + Calibrated AI Triage"]
    G["5 Gold Candidates (M Dwarfs; M2 up to 2.71 Msun)"]
    S["23 Silver Candidates (15 M Dwarfs + 7 White Dwarfs + 1 Hot Subdwarf)"]
    U["17 Uncertain Candidates (10 M Dwarfs + 5 Hot Subdwarfs + 2 White Dwarfs)"]
    P6["Phase 6: IVOA Catalogs + Overleaf Papers + Full-Text Citation Audit + 24/24 Pytest"]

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
- **Phase 1 (Server-Side Archive Selection, `5,942,108 -> 116` new):** Used ADQL queries on the ESA *Gaia* server to select stars on the White Dwarf, Hot Subdwarf, and Low-Mass M-Dwarf sequences whose orbits imply a dark companion of at least `1.20 M☉`. The query also recovered the 3 known faint-host *Gaia* black holes.
- **Phase 2 (Testing the Orbits Against the Raw Measurements, `116 -> 56`):** Downloaded **9,932 individual spacecraft transits** through ESA DataLink and refit each star's orbit **500 times** on resampled data with `JAX` on 22 CPU threads. This rejected **60 orbits** that were unstable under resampling, matched known scan-angle aliases, or (for spectroscopy-only orbits) showed no sign of the predicted wobble.
- **Phase 3 (Brightness Across 15 Bands and Mass Uncertainties, `56 -> 51`):** Collected ultraviolet-to-infrared photometry from *GALEX*, *Gaia* (including synthetic SDSS bands), *Pan-STARRS*, *SkyMapper*, *2MASS*, and *WISE*. Propagated the full astrometric covariance through Monte Carlo draws to get companion-mass distributions (`M2`), and removed **5 systems** that showed extra infrared light or fell below the mass threshold.
- **Phase 4 (Cross-Checks Against Other Surveys, `51 -> 45`):** Checked **1,200 single-epoch *Gaia* RVS radial velocities**, *Gaia* epoch photometry, **Rubin Observatory** alerts (via Pitt-Google BigQuery and Fink), **ZTF**, **TESS**, **eROSITA/XMM/Chandra** X-ray catalogs, and the **ATNF Pulsar Catalogue**. Six faint M dwarfs had spectroscopic orbits that their own velocity measurements did not support, consistent with noise in low signal-to-noise spectra. Removing them left **45 astrometric systems** (`30 M_dwarf`, `9 WD`, `6 sdB`).
- **Phase 5 (Visual Checks, Novelty Search, and Ranking, `45 -> 5 Gold / 23 Silver / 17 Uncertain`):** Made a 6-panel diagnostic chart for each candidate, searched *Gaia* DR3, SIMBAD, and VizieR (finding no earlier orbit for **39 / 45**, or 86.7%), compiled literature summaries for each host class, and scored candidates with a calibrated `gemini-decision-1` rubric (`2.01–2.93` for positive controls vs. `0.06–0.21` for negative controls). Fixed physical rules take precedence over the rubric score.
- **Phase 6 (Catalogs, Papers, and Verification):** Exported IVOA catalogs (`FITS`, `VOTable`, `CSV`, `Parquet`), made the publication figures, checked every citation against the full text of the cited paper (`10/10` papers), compiled the LaTeX manuscript in Overleaf (**0 errors, 0 warnings**), and ran all **24 automated `pytest` tests** offline.

> **Want every equation, ADQL filter, and threshold?** Read [docs/METHODOLOGY.md](docs/METHODOLOGY.md).

---

## 4. Key Discoveries & Flagship Candidates

![Discovery Funnel and Period vs Companion Mass](figures/paper_fig1_discovery_funnel_and_orbits.png)

![Epoch Astrometry and SEDs of the Top New Candidate in Each Cohort](figures/paper_fig2_top_gold_silver_showcase.png)

### Highlighted Flagship Systems Across All Three Cohorts

Each candidate below links to its **6-panel diagnostic sheet** (sky-position fit, bootstrap stability, 15-band UV–IR brightness, companion-mass distribution, light curve, and sky neighborhood).

| Rank | Tier | Gaia DR4 Source ID (Diagnostic Sheet) | Cohort | Discovery Status | Dist. (pc) | Period (d) | Ecc. (`e`) | Dark Mass `M2` (`M☉`, 16–84%) | `P(M2 ≥ 1.38)` | Predicted RV `K1` (km/s) | Twin-Star Rejection |
|---:|:---:|---|:---:|:---|---:|---:|---:|:---:|---:|---:|---:|
| **1** | **Gold** | [`3529448096281322368`](figures/vetting_sheets/vetting_3529448096281322368.png) | `M_dwarf` | **New DR4** | 819 | 677.7 | 0.38 | **2.71** `[2.08, 3.62]` | **99.7%** | 23.8 | 1,382σ |
| **2** | **Gold** | [`5476577876477650944`](figures/vetting_sheets/vetting_5476577876477650944.png) | `M_dwarf` | `Gaia-BHOI-099` | 210 | 101.2 | 0.28 | **2.68** `[1.99, 3.56]` | **98.4%** | 36.1 | 42,895σ |
| **3** | **Gold** | [`900892175138865280`](figures/vetting_sheets/vetting_900892175138865280.png) | `M_dwarf` | **New DR4** | 885 | 1221.0 | 0.78 | **2.47** `[1.76, 3.62]` | **95.8%** | 34.0 | 549σ |
| **4** | **Gold** | [`2820326936759269760`](figures/vetting_sheets/vetting_2820326936759269760.png) | `M_dwarf` | **New DR4** | 457 | 1047.6 | 0.50 | **2.00** `[1.62, 2.52]` | **96.0%** | 15.3 | 2,157σ |
| **5** | **Gold** | [`3953192181044704896`](figures/vetting_sheets/vetting_3953192181044704896.png) | `M_dwarf` | **New DR4** | 867 | 1226.9 | 0.15 | **2.00** `[1.54, 2.68]` | **92.8%** | 18.0 | 284σ |
| **6** | **Silver** | [`3985781052856829440`](figures/vetting_sheets/vetting_3985781052856829440.png) (`SDSS J1039+1739`) | `WD` | **New DR4** | 151 | 719.5 | 0.10 | **1.74** `[1.53, 1.99]` | **96.5%** | 24.2 | 30,590σ |
| **8** | **Silver** | [`2909342818326298112`](figures/vetting_sheets/vetting_2909342818326298112.png) (`GALEX J0600-2930`) | `WD` | DR3 NSS | 83.4 | 920.8 | 0.06 | **1.57** `[1.52, 1.62]` | **100.0%** | 17.1 | 63,856σ |
| **9** | **Silver** | [`4480561186576873856`](figures/vetting_sheets/vetting_4480561186576873856.png) | `WD` | **New DR4** | 120 | 245.7 | 0.38 | **1.57** `[1.43, 1.72]` | **91.6%** | 28.6 | 35,610σ |
| **24** | **Silver** | [`931348922106072704`](figures/vetting_sheets/vetting_931348922106072704.png) (`PG 0812+482`) | `sdB` | **New DR4** | 1300 | 1003.9 | 0.04 | **1.43** `[1.27, 1.60]` | **62.4%** | 17.1 | 42σ |

### Caveats and Next Steps

Astrometry measures the **total dark mass**. It cannot tell whether that mass is one compact object or two faint white dwarfs in a tight inner orbit:
- **White Dwarf Cap:** No White Dwarf candidate is ranked above **Silver** until spectroscopy and ultraviolet/optical follow-up rule out an inner pair of cool white dwarfs (for example `~0.8 + 0.8 M☉`, total `1.6 M☉`).
- **Hot Subdwarf Mass Assumption:** For `sdB` stars without a spectroscopic gravity, `M2` assumes the standard core-helium-burning mass (`0.45 ± 0.10 M☉`). If a star is instead a lower-mass stripped proto-WD (`~0.25 M☉`), `M2` drops by `~0.2 M☉`.
- **Follow-Up:** The highlighted targets predict radial-velocity amplitudes of `K1 = 15–36 km/s`. A few medium-resolution spectra on 8–10 m telescopes (Keck, VLT, Gemini, Magellan) can test whether the velocities change as predicted and look for absorption lines from hidden stars; a full orbit then gives an independent mass. Radio searches (MeerKAT, FAST, GBT) of the low-eccentricity WD and `sdB` systems could detect a pulsar if one is present and beamed toward Earth.

---

## 5. Complete Guide to Repository Artifacts

### Finished Publication Papers & Overleaf Submission Bundles

| Artifact | Description |
|---|---|
| [`paper/gaia_dr4_dark_remnants_note.pdf`](paper/gaia_dr4_dark_remnants_note.pdf) | **Final compiled 5-page PDF manuscript** (compiled cleanly in Overleaf with `0 Errors, 0 Warnings`) |
| [`paper/gaia_dr4_dark_remnants_note.md`](paper/gaia_dr4_dark_remnants_note.md) | Full Markdown version of the Research Note (easiest to read directly on GitHub) |
| [`paper/gaia_dr4_dark_remnants_note.tex`](paper/gaia_dr4_dark_remnants_note.tex) | Full LaTeX manuscript formatted for *The Open Journal of Astrophysics* (OJAp) |
| [`paper/rnaas_short_note.tex`](paper/rnaas_short_note.tex) | Concise brief-communication version formatted for *Research Notes of the AAS* (RNAAS; abstract under 150 words, under 1,000 words in total, 1 figure) |
| [`paper/references.bib`](paper/references.bib) | Verified BibTeX bibliography (`10/10` references checked against full-text PDFs) |
| [`paper/overleaf_ojap_bundle.zip`](paper/overleaf_ojap_bundle.zip) | Ready-to-upload Overleaf archive for OJAp (`tex` + `bib` + figures) |
| [`paper/overleaf_rnaas_bundle.zip`](paper/overleaf_rnaas_bundle.zip) | Ready-to-upload Overleaf archive for RNAAS (`tex` + `bib` + figure) |

### Science Theory, Methodology & Planning Documentation

| Artifact | Description |
|---|---|
| [`docs/SCIENCE-THEORY.md`](docs/SCIENCE-THEORY.md) | **Plain-language + mathematical astrophysics guide:** neutron stars, mass gap, astrometric mass function, faint-host darkroom, binary evolution, and degeneracies |
| [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md) | **End-to-end engineering & statistics guide:** 10-star Calibration Suite table, Phase 0–6 implementation details, JAX bootstrap, SED covariance, multi-survey vetting, and AI governance |
| [`docs/CATALOG_SCHEMA.md`](docs/CATALOG_SCHEMA.md) | Column-by-column IVOA UCD, unit, and physical definition dictionary for all 50 catalog columns |
| [`docs/RESEARCH-PLAN.md`](docs/RESEARCH-PLAN.md) | Original multi-phase architectural blueprint and calibration strategy |
| [`docs/gaia_dr4_schema_summary.json`](docs/gaia_dr4_schema_summary.json) | Live ESA *Gaia* DR4 TAP table/column inventory captured in Phase 0 |
| [`AGENTS.md`](AGENTS.md) | Project rules, scientific integrity standards, and reproducibility guardrails |
| [`docs/audits/prose_audit_report.md`](docs/audits/prose_audit_report.md) | Prose and citation audit log: every factual correction and wording change made to the manuscripts, with verification results |
| [`docs/audits/citation_audit/`](docs/audits/citation_audit/) | Raw citation-checker outputs (`extraction.json`, `verification.json`, `fact_check.json`) for the final manuscript |

### Interactive Explorer, Machine-Readable Catalogs & Visual Evidence

| Artifact | Description |
|---|---|
| [`docs/gaia_dr4_catalog_explorer.html`](docs/gaia_dr4_catalog_explorer.html) | **Self-contained interactive catalog explorer** (download and open locally in any browser to filter, sort, search, and export CSV/JSON) |
| [`results/gaia_dr4_dark_remnants_catalog.csv`](results/gaia_dr4_dark_remnants_catalog.csv) | Master 45-system × 50-column catalog (UTF-8 CSV) |
| [`results/gaia_dr4_dark_remnants_catalog.fits`](results/gaia_dr4_dark_remnants_catalog.fits) | Astronomical FITS Binary Table (ready for TOPCAT / Astropy) |
| [`results/gaia_dr4_dark_remnants_catalog.vot`](results/gaia_dr4_dark_remnants_catalog.vot) | IVOA VOTable 1.4 XML with standard UCDs and units |
| [`results/gaia_dr4_dark_remnants_catalog.parquet`](results/gaia_dr4_dark_remnants_catalog.parquet) | Fast columnar Apache Parquet catalog |
| [`results/phase5_cohort_dossiers.json`](results/phase5_cohort_dossiers.json) | Structured multi-agent literature and astrophysical dossiers for the `M_dwarf`, `WD`, and `sdB` cohorts |
| [`results/phase5_triage_summary.csv`](results/phase5_triage_summary.csv) | Full triage breakdown across all 51 Phase 3–5 candidates (including the 6 Phase 4 RVS rejections) |
| [`figures/vetting_sheets/`](figures/vetting_sheets/) | **51 individual 6-panel diagnostic PNG sheets** (`vetting_<source_id>.png`) |

### Phase Diagnostic & Benchmark Validation Figures

| Figure | What It Shows |
|---|---|
| [`figures/readme_darkroom_concept.png`](figures/readme_darkroom_concept.png) | Quantitative 200 pc UV–IR comparison showing why faint hosts expose twin-star impostors |
| [`figures/readme_pipeline_architecture.png`](figures/readme_pipeline_architecture.png) | Complete six-phase pipeline architecture and candidate retention funnel |
| [`figures/paper_fig1_discovery_funnel_and_orbits.png`](figures/paper_fig1_discovery_funnel_and_orbits.png) | Publication Figure 1: vetting funnel + orbital period vs. dark companion mass (`M2`) |
| [`figures/paper_fig2_top_gold_silver_showcase.png`](figures/paper_fig2_top_gold_silver_showcase.png) | Publication Figure 2: epoch astrometry and SEDs of the top new `M_dwarf`, `WD`, and `sdB` candidates |
| [`figures/phase1_cmd_and_mass_overview.png`](figures/phase1_cmd_and_mass_overview.png) | Phase 1 *Gaia* color-magnitude diagram and initial mass-function distribution |
| [`figures/phase2_appendix_a_benchmark_validation.png`](figures/phase2_appendix_a_benchmark_validation.png) | Phase 2 Calibration Suite separation (6 positive controls vs. 4 impostors under the 500x JAX bootstrap) |
| [`figures/phase2_cohort_survivors_summary.png`](figures/phase2_cohort_survivors_summary.png) | Phase 2 survivor summary across `M_dwarf`, `WD`, and `sdB` cohorts |
| [`figures/phase3_benchmark_sed_validation.png`](figures/phase3_benchmark_sed_validation.png) | Phase 3 multi-wavelength SED benchmark verification |
| [`figures/phase3_m1_m2_posteriors_and_regimes.png`](figures/phase3_m1_m2_posteriors_and_regimes.png) | Phase 3 full-covariance `M1` vs. `M2` posteriors across NS and mass-gap regimes |
| [`figures/phase4_rvs_and_eclipse_benchmarks.png`](figures/phase4_rvs_and_eclipse_benchmarks.png) | Phase 4 single-epoch RVS and eclipsing-binary calibration diagnostics |
| [`figures/phase4_survivors_multidomain_summary.png`](figures/phase4_survivors_multidomain_summary.png) | Phase 4 time-domain (`Rubin`/`ZTF`/`TESS`/X-ray) vetting summary |
| [`figures/phase5_gemini_decision_triage.png`](figures/phase5_gemini_decision_triage.png) | Phase 5 calibrated `gemini-decision-1` rubric score distribution (`Gold` / `Silver` / `Uncertain` / controls) |

### Source Code, Pipeline Scripts & Offline Data Cache

- **Core Library ([`src/dark_remnants/`](src/dark_remnants/)):** Physics (`physics.py`), cohort selection (`cohorts.py`), calibration (`calibration.py`), ESA TAP/DataLink client (`archive/`), 22-thread `JAX` nonlinear bootstrap (`astrometry/`), 15-band SED & covariance engine (`sed/`), and multi-survey time-domain/RVS vetting (`timedomain/`).
- **Executable Pipeline Scripts ([`scripts/`](scripts/)):** Numbered Phase 0 through Phase 6 scripts plus [`scripts/generate_readme_graphics.py`](scripts/generate_readme_graphics.py).
- **Offline Data Cache ([`data/`](data/)):** A `3.8 MB` Apache Parquet cache with every intermediate dataset from Phase 0 to Phase 5, so the calculations can be checked and the full test suite run **offline**.
- **Automated Test Suite ([`tests/`](tests/)):** 8 test modules (**24 deterministic `pytest` checks**) validating orbital physics, cohort boundaries, calibration separation, JAX bootstrap stability, SED posteriors, time-domain vetting, triage guardrails, and VO catalog schema compliance.

---

## 6. Reproducing the Work

### Offline Verification

The `3.8 MB` Parquet cache in [`data/`](data/) is included in the repository, so you can install the locked Python 3.12 environment (`uv`) and run all **24 automated physics, calibration, and catalog tests** without network access or API keys (the tests take about 6 seconds):

```powershell
uv sync
uv run pytest -v
```

### Full End-to-End Pipeline Execution

To re-query ESA *Gaia* DR4, VizieR, ZTF, TESS, and Rubin (Pitt-Google BigQuery / Fink) and regenerate every table, vetting sheet, and figure on Windows PowerShell:

```powershell
.\reproduce_all.ps1
```

Individual stages can also be run one at a time; the script list is in [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md) and [`reproduce_all.ps1`](reproduce_all.ps1). Optional API keys for live `gemini-decision-1` re-runs (Phase 5) or OpenAlex literature lookups (Phase 6) are listed in [`.env.example`](.env.example). Optional API keys for Phase 5–6 live `gemini-decision-1` re-runs or OpenAlex literature lookups are documented in [`.env.example`](.env.example).

> **Hardware Reference:** Developed and run on one Windows workstation (`22` logical CPU threads, `68 GB` RAM) using chunked, vectorized CPU `JAX` (`< 2 GB` peak RAM) and `uv` (`Python 3.12`).

---

## 7. AI Transparency, Validation & Citation

This repository follows the generative-AI disclosure policies of **The Open Journal of Astrophysics (OJAp)** and **AAS Journals (including RNAAS)**:

- **No LLM Physics:** Every astrometric mass function, `JAX` bootstrap refit, covariance propagation, UV–IR SED fit, and time-domain metric is computed by deterministic, version-controlled Python code (`src/dark_remnants/`).
- **Triage Only:** A non-generative rubric model (`gemini-decision-1`) was used only as a secondary visual triage aid in Phase 5. It was checked against the 10-star Calibration Suite (`2.01–2.93` for positive controls vs. `0.06–0.21` for impostors), and fixed physical rules (such as the White Dwarf `Silver` cap) override its scores.
- **Verification:** All **24 automated `pytest` tests** pass, and all **10/10 references** in [`paper/references.bib`](paper/references.bib) were downloaded in full text and checked against the claims attributed to them, to catch citation errors and fabricated references.
- **Writing Assistance:** AI tools helped write the code, documentation, and manuscript drafts; the author reviewed and edited all of it.

### How to Cite

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for structured citation metadata (GitHub also displays a **"Cite this repository"** button automatically from `CITATION.cff`).

### License

- **Pipeline Code (`src/`, `scripts/`, `tests/`):** MIT License ([`LICENSE`](LICENSE))
- **Catalog Tables (`results/`), Figures (`figures/`), Manuscripts (`paper/`), and Documentation (`docs/`):** CC-BY-4.0
