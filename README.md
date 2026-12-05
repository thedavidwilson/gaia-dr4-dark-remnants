# Hunting Hidden Neutron Stars & Mass-Gap Black Holes in ESA *Gaia* DR4

> **45 vetted dormant compact-object candidates** — including **39 brand-new orbital discoveries** (**5 Gold**, **23 Silver**, **17 Uncertain**) — uncovered from **5,942,108** binary orbits in ESA *Gaia* Data Release 4, complete with finished manuscripts, machine-readable astronomical catalogs, interactive explorer, and a 100% reproducible, calibration-locked software pipeline.

---

## Quick Navigation

- **Finished Papers:** [Compiled PDF (`gaia_dr4_dark_remnants_note.pdf`)](paper/gaia_dr4_dark_remnants_note.pdf) | [Markdown Manuscript](paper/gaia_dr4_dark_remnants_note.md) | [OJAp LaTeX](paper/gaia_dr4_dark_remnants_note.tex) | [RNAAS Brief Note LaTeX](paper/rnaas_short_note.tex)
- **Deep-Dive Guides:** [Science & Astrophysics Theory](docs/SCIENCE-THEORY.md) | [Detailed Pipeline Methodology](docs/METHODOLOGY.md) | [Catalog Column Schema](docs/CATALOG_SCHEMA.md) | [Original Research Plan](docs/RESEARCH-PLAN.md)
- **Interactive & Machine-Readable Data:** [Standalone HTML Catalog Explorer](docs/gaia_dr4_catalog_explorer.html) | [CSV Catalog](results/gaia_dr4_dark_remnants_catalog.csv) | [FITS](results/gaia_dr4_dark_remnants_catalog.fits) | [VOTable](results/gaia_dr4_dark_remnants_catalog.vot) | [Parquet](results/gaia_dr4_dark_remnants_catalog.parquet)
- **Visual Evidence:** [All 51 Individual 6-Panel Vetting Sheets](figures/vetting_sheets/) | [Cohort Dossiers JSON](results/phase5_cohort_dossiers.json)

---

## 1. What This Project Is

When massive stars die in supernova explosions, they leave behind ultra-dense corpses: **neutron stars** (roughly 1.4 to 2.5 times the mass of the Sun, crushed into a city-sized sphere) or **stellar-mass black holes** (above roughly 2.5–5 solar masses).

Almost all neutron stars and black holes discovered over the past 60 years were spotted only because they were **loud** — either blasting radio pulses toward Earth as pulsars, glowing fiercely in X-rays while tearing gas off a nearby companion star, or colliding in distant galaxies to produce gravitational waves. Yet the vast majority of dead stars in our Milky Way sit quietly in wide orbits, completely **dark and dormant**, emitting no detectable light of their own.

This project uses the European Space Agency's **Gaia Data Release 4 (DR4)** — which tracked the pinpoint sky positions of billions of stars for 5.5 years — to catch those invisible companions through their **gravitational tug**. If a faint visible star traces out a huge, steady wobble across the sky every few months to a few years, Newton's and Kepler's laws let us weigh the unseen partner pulling on it.

Out of **5,942,108** binary orbits in *Gaia* DR4, this study isolates and rigorously vets **45 clean dark-remnant binary candidates** orbiting three types of dim stars:
- **30 Low-Mass M Dwarfs** (tiny, cool red stars — includes all **5 Gold** candidates, reaching up to **2.71 solar masses** inside the mysterious "lower mass gap" between neutron stars and black holes)
- **9 White Dwarfs** (compact, Earth-sized cooling embers — **7 Silver** and **2 Uncertain**, including remarkably tight, nearby orbits at 83–151 parsecs)
- **6 Hot Subdwarfs (`sdB`)** (stripped helium-burning stellar cores — **1 Silver** and **5 Uncertain**, expanding the known population of wide `sdB` + compact-remnant binaries by **6x** over *Gaia* DR3)

**39 of the 45 systems (86.7%) are brand-new orbital discoveries** never published in *Gaia* DR3 or prior binary catalogs.

---

## 2. Why We Did It: The "Astrophysical Darkroom" Idea

Two big open questions in modern astrophysics motivated this search:

1. **Is the "lower mass gap" real?** For decades, X-ray observations found neutron stars below ~2.2 solar masses and black holes above ~5 solar masses, with an eerie scarcity of objects between **2.5 and 5.0 solar masses**. Finding dormant objects in this gap tests how massive stars collapse and explode.
2. **Why do searches around bright, Sun-like stars suffer so many false alarms?** Imagine trying to tell whether a heavy 1.5-solar-mass companion orbiting a bright Sun-like star is a truly dark neutron star — or just an ordinary pair of smaller stars (for example, two 0.75-solar-mass stars orbiting each other) hiding in the primary star's glare. Because a Sun-like star is so bright, those extra stars barely change its color or total brightness, creating convincing **"triple-star impostors."**

Our solution is to flip the target list and hunt exclusively around **intrinsically faint stars** — **White Dwarfs**, **Hot Subdwarfs**, and **Low-Mass M Dwarfs** — turning every target into a natural **"astrophysical darkroom."**

![Why Faint Hosts Act as Astrophysical Darkrooms](figures/readme_darkroom_concept.png)

As the graphic above illustrates (computed from blackbody physics at 200 parsecs), a pair of ordinary 0.75-solar-mass impostor stars would outshine a cool M dwarf or white dwarf by **30x to 10,000x** in visible and infrared light, and would stand out blatantly in infrared bands beside a hot blue subdwarf. If an invisible 1.4–3.0 solar-mass partner leaves **zero extra light** across 15 ultraviolet, optical, and infrared survey bands, ordinary main-sequence stars are ruled out at tens to tens of thousands of standard deviations (`42σ` to `>60,000σ`).

> **Want the full astrophysics?** Read [docs/SCIENCE-THEORY.md](docs/SCIENCE-THEORY.md) for the plain-language and mathematical explanation of the astrometric mass function, why orbital eccentricities differ dramatically between M dwarfs and white dwarfs/subdwarfs, and the physical degeneracies that remain (such as a dark inner pair of two faint white dwarfs).

---

## 3. How It Was Done

Every filtering gate in this project followed one strict rule: **Calibration First.** Before touching a single new discovery, we built a **10-star Ground-Truth Calibration Suite** directly from live *Gaia* DR4 data — **6 real, confirmed black-hole systems** (`Gaia BH4`, `BH6`, `BH10`, `BH11`, `BH21`, plus faint M-dwarf candidate `Gaia-BHOI-099`) and **4 notorious false positives** (an astrometric scan-angle artifact, a stripped-star impostor, a crowded-field blend, and an eclipsing binary). Every automated threshold had to pass all 6 true positives and catch all 4 impostors **before** being locked and applied blindly to the full DR4 catalog.

![Six-Phase Vetting Pipeline Architecture](figures/readme_pipeline_architecture.png)

### End-to-End Candidate Funnel

```mermaid
flowchart TD
    P0["Phase 0: Lock 10-Star Calibration Suite (6 Confirmed BHs + 4 Known Impostors)"]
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

- **Phase 0 — Ground Truth & Schema Discovery:** Inspected live ESA *Gaia* DR4 archive tables and assembled the 10-star Calibration Suite (`6` true positives, `4` known impostors) so no parameter could be hand-tuned to flatter new candidates.
- **Phase 1 — Server-Side Archive Mining (`5,942,108 -> 116` novel):** Queried the ESA *Gaia* TAP server with ADQL to isolate stars lying cleanly on the White Dwarf, Hot Subdwarf, and Low-Mass M-Dwarf loci whose wobble implies a dark companion mass of at least `1.20 M☉` (automatically recovering 3 known faint-host *Gaia* black holes alongside 116 novel candidates).
- **Phase 2 — Raw Space-Telescope Stress Testing (`116 -> 56`):** Downloaded **9,932 raw field-of-view spacecraft transits** via ESA DataLink and ran a **500x blind nonlinear orbit refit** on every single star using vectorized CPU `JAX` (across 22 CPU threads). This immediately eliminated **60 fake or unstable orbits** caused by scan-angle aliases, crowded background stars, or outlier points.
- **Phase 3 — 15-Band Color Check & Full-Uncertainty Weighing (`56 -> 51`):** Assembled ultraviolet-to-infrared brightness profiles from *GALEX*, *Gaia*, *Pan-STARRS*, *SDSS*, *SkyMapper*, *2MASS*, and *WISE*. Propagated the full 10x10 astrometric covariance matrix through Monte Carlo draws to derive honest companion mass distributions (`M2`) and cut **5 systems** showing hidden infrared starlight or dropping below our mass floor.
- **Phase 4 — Multi-Survey Cross-Check (`51 -> 45`):** Checked **1,200 single-epoch *Gaia* RVS radial-velocity measurements**, *Gaia* epoch photometry, **Rubin Observatory** alerts (via Pitt-Google BigQuery & Fink), **ZTF**, **TESS**, **eROSITA/XMM/Chandra** X-ray catalogs, and the **ATNF Pulsar Catalogue**. This caught and rejected **6 faint M-dwarf `SB1` radial-velocity noise artifacts** where low signal-to-noise spectra had produced spurious combined orbits, leaving **45 completely clean astrometric systems** (`30 M_dwarf`, `9 WD`, `6 sdB`).
- **Phase 5 — Visual Forensics, Novelty Sweep & Calibrated Triage (`45 -> 5 Gold / 23 Silver / 17 Uncertain`):** Rendered a 6-panel forensic chart for every candidate, swept *Gaia* DR3 NSS, SIMBAD, and VizieR to confirm **39 / 45 (86.7%)** are brand-new orbits, compiled cohort literature dossiers, and ran a calibrated `gemini-decision-1` multimodal rubric (scoring `2.01–2.93` on positive controls vs. `0.06–0.21` on negative controls) strictly bounded by physical guardrails.
- **Phase 6 — Open Science Packaging, Papers & Verification:** Exported standardized IVOA catalogs (`FITS`, `VOTable`, `CSV`, `Parquet`), generated publication figures, ran an automated full-text PDF citation audit (`10/10` cited papers downloaded and verified), compiled the final LaTeX manuscript in Overleaf with **0 errors and 0 warnings**, and verified all **24 automated `pytest` tests** offline.

> **Want every equation, ADQL filter, and threshold?** Read [docs/METHODOLOGY.md](docs/METHODOLOGY.md).

---

## 4. Key Discoveries & Flagship Candidates

![Discovery Funnel and Period vs Companion Mass](figures/paper_fig1_discovery_funnel_and_orbits.png)

![Top Flagship Gold and Silver Candidate Showcase](figures/paper_fig2_top_gold_silver_showcase.png)

### Highlighted Flagship Systems Across All Three Cohorts

Every candidate below links directly to its full **6-panel diagnostic vetting sheet** (showing its sky wobble fit, 500x bootstrap stability histogram, 15-band UV–IR color curve, companion mass probability distribution, light curve, and sky neighborhood).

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

### Honest Caveats & What Comes Next

Astrometry alone measures **total dark mass**, not whether that dark mass sits in one compact object or two ultra-faint white dwarfs orbiting tightly inside it:
- **White Dwarf Silver Cap:** Every single White Dwarf candidate is intentionally capped at **Silver** (never Gold) until spectroscopy and deep UV/optical follow-up rule out a compact inner pair of cool white dwarfs (`~0.8 + 0.8 M☉`, total `1.6 M☉`) hiding at the dark barycenter.
- **Hot Subdwarf Mass Prior:** For `sdB` stars without spectroscopic gravity measurements, `M2` is computed under the standard canonical core-helium-burning mass (`0.45 ± 0.10 M☉`); if a star is instead a lower-mass stripped proto-WD (`~0.25 M☉`), `M2` shifts downward by `~0.2 M☉`.
- **Fast, Decisive Ground-Based Follow-Up:** Because all flagship targets predict large radial-velocity swings (`K1 = 15–36 km/s`), just **2 to 3 medium-resolution spectra** on 8–10 m telescopes (Keck, VLT, Gemini, Magellan) will confirm every orbit's mass and test for hidden stellar absorption lines. Deep radio pulsar timing (MeerKAT, FAST, GBT) on low-eccentricity WD/`sdB` systems can immediately identify recycled millisecond pulsars.

---

## 5. Complete Guide to Repository Artifacts

### Finished Publication Papers & Overleaf Submission Bundles

| Artifact | Description |
|---|---|
| [`paper/gaia_dr4_dark_remnants_note.pdf`](paper/gaia_dr4_dark_remnants_note.pdf) | **Final compiled 5-page PDF manuscript** (compiled cleanly in Overleaf with `0 Errors, 0 Warnings`) |
| [`paper/gaia_dr4_dark_remnants_note.md`](paper/gaia_dr4_dark_remnants_note.md) | Full Markdown version of the Research Note (easiest to read directly on GitHub) |
| [`paper/gaia_dr4_dark_remnants_note.tex`](paper/gaia_dr4_dark_remnants_note.tex) | Full LaTeX manuscript formatted for *The Open Journal of Astrophysics* (OJAp) |
| [`paper/rnaas_short_note.tex`](paper/rnaas_short_note.tex) | Concise brief-communication version formatted for *Research Notes of the AAS* (RNAAS; `133`-word abstract, `~807` words, 1 figure) |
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
| [`figures/vetting_sheets/`](figures/vetting_sheets/) | **51 individual 6-panel forensic PNG sheets** (`vetting_<source_id>.png`) |

### Phase Diagnostic & Benchmark Validation Figures

| Figure | What It Shows |
|---|---|
| [`figures/readme_darkroom_concept.png`](figures/readme_darkroom_concept.png) | Quantitative 200 pc UV–IR comparison showing why faint hosts unmask twin-star impostors |
| [`figures/readme_pipeline_architecture.png`](figures/readme_pipeline_architecture.png) | Complete six-phase pipeline architecture and candidate retention funnel |
| [`figures/paper_fig1_discovery_funnel_and_orbits.png`](figures/paper_fig1_discovery_funnel_and_orbits.png) | Publication Figure 1: vetting funnel + orbital period vs. dark companion mass (`M2`) |
| [`figures/paper_fig2_top_gold_silver_showcase.png`](figures/paper_fig2_top_gold_silver_showcase.png) | Publication Figure 2: 2x2 showcase of flagship `M_dwarf`, `WD`, and `sdB` discoveries |
| [`figures/phase1_cmd_and_mass_overview.png`](figures/phase1_cmd_and_mass_overview.png) | Phase 1 *Gaia* color-magnitude diagram and initial mass-function distribution |
| [`figures/phase2_appendix_a_benchmark_validation.png`](figures/phase2_appendix_a_benchmark_validation.png) | Phase 2 Calibration Suite separation (6 positive BHs vs. 4 impostors under 500x JAX bootstrap) |
| [`figures/phase2_cohort_survivors_summary.png`](figures/phase2_cohort_survivors_summary.png) | Phase 2 survivor summary across `M_dwarf`, `WD`, and `sdB` cohorts |
| [`figures/phase3_benchmark_sed_validation.png`](figures/phase3_benchmark_sed_validation.png) | Phase 3 multi-wavelength SED benchmark verification |
| [`figures/phase3_m1_m2_posteriors_and_regimes.png`](figures/phase3_m1_m2_posteriors_and_regimes.png) | Phase 3 full-covariance `M1` vs. `M2` posteriors across NS and mass-gap regimes |
| [`figures/phase4_rvs_and_eclipse_benchmarks.png`](figures/phase4_rvs_and_eclipse_benchmarks.png) | Phase 4 single-epoch RVS and eclipsing-binary calibration diagnostics |
| [`figures/phase4_survivors_multidomain_summary.png`](figures/phase4_survivors_multidomain_summary.png) | Phase 4 time-domain (`Rubin`/`ZTF`/`TESS`/X-ray) vetting summary |
| [`figures/phase5_gemini_decision_triage.png`](figures/phase5_gemini_decision_triage.png) | Phase 5 calibrated `gemini-decision-1` rubric score distribution (`Gold` / `Silver` / `Uncertain` / controls) |

### Source Code, Pipeline Scripts & Offline Data Cache

- **Core Library ([`src/dark_remnants/`](src/dark_remnants/)):** Physics (`physics.py`), cohort selection (`cohorts.py`), calibration (`calibration.py`), ESA TAP/DataLink client (`archive/`), 22-thread `JAX` nonlinear bootstrap (`astrometry/`), 15-band SED & covariance engine (`sed/`), and multi-survey time-domain/RVS vetting (`timedomain/`).
- **Executable Pipeline Scripts ([`scripts/`](scripts/)):** Numbered Phase 0 through Phase 6 scripts plus [`scripts/generate_readme_graphics.py`](scripts/generate_readme_graphics.py).
- **Offline Data Cache ([`data/`](data/)):** Compact `3.8 MB` Apache Parquet cache containing every intermediate dataset from Phase 0 to Phase 5 so anyone can verify the math and run the entire test suite **completely offline**.
- **Automated Test Suite ([`tests/`](tests/)):** 8 test modules (**24 deterministic `pytest` checks**) validating orbital physics, cohort boundaries, calibration separation, JAX bootstrap stability, SED posteriors, time-domain vetting, triage guardrails, and VO catalog schema compliance.

---

## 6. Reproducing the Work

### Instant Offline Verification (Under 10 Seconds)

Because the compact `3.8 MB` Parquet cache in [`data/`](data/) is bundled in this repository, you can install the locked Python 3.12 environment (`uv`) and run all **24 automated physics, calibration, and catalog verification tests** with zero network access or API keys:

```powershell
uv sync
uv run pytest -v
```

### Full End-to-End Pipeline Execution

To re-query live ESA *Gaia* DR4, VizieR, ZTF, TESS, Rubin (Pitt-Google BigQuery / Fink), and regenerate every table, vetting sheet, and figure from scratch on Windows PowerShell:

```powershell
.\reproduce_all.ps1
```

Or run individual stages step by step — see the exact phase-by-phase script list in [`docs/METHODOLOGY.md`](docs/METHODOLOGY.md) and [`reproduce_all.ps1`](reproduce_all.ps1). Optional API keys for Phase 5–6 live `gemini-decision-1` re-runs or OpenAlex literature lookups are documented in [`.env.example`](.env.example).

> **Hardware Reference:** Developed and run on a single Windows workstation (`22` logical CPU threads, `68 GB` RAM) using chunked vectorized CPU `JAX` (`< 2 GB` peak RAM) and `uv` (`Python 3.12`).

---

## 7. AI Transparency, Validation & Citation

This repository follows the published generative-AI transparency policies of **The Open Journal of Astrophysics (OJAp)** and **AAS Journals (including RNAAS)**:

- **No LLM Physics:** Every astrometric mass function, 500x nonlinear `JAX` bootstrap, 10x10 covariance propagation, UV–IR SED fit, and time-domain metric is computed strictly by deterministic, version-controlled scientific Python code (`src/dark_remnants/`).
- **Calibrated Triage Only:** A generative rubric model (`gemini-decision-1`) was used strictly as an auxiliary visual triage co-pilot in Phase 5, calibrated against the 10-star ground-truth suite (`2.01–2.93` on positive BHs vs. `0.06–0.21` on impostors) and subordinated to hard physical rules (such as the White Dwarf `Silver` cap).
- **Full Verification:** All **24 automated `pytest` tests** pass deterministically, and all **10/10 literature references** in [`paper/references.bib`](paper/references.bib) were downloaded in full-text PDF and audited against attributed manuscript claims to eliminate citation errors or hallucinations.

### How to Cite

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for structured citation metadata (GitHub also displays a **"Cite this repository"** button automatically from `CITATION.cff`).

### License

- **Pipeline Code (`src/`, `scripts/`, `tests/`):** MIT License ([`LICENSE`](LICENSE))
- **Catalog Tables (`results/`), Figures (`figures/`), Manuscripts (`paper/`), and Documentation (`docs/`):** CC-BY-4.0
