# Detailed Pipeline Methodology, Calibration & Validation

This document describes each engineering, statistical, and astrophysical step in the six-phase **Gaia DR4 Dark Remnants (Track A)** vetting pipeline, with links to the corresponding modules, scripts, and automated tests.

---

## 1. Core Principle: Calibration First (No Post-Hoc Threshold Tuning)

Every selection cut, statistical threshold, and AI rubric was fixed in advance on a **10-star Ground-Truth Calibration Suite** documented in *Gaia Collaboration, Mazeh et al.* (2026, *A&A*, `arXiv:2612.04279`) and defined in [`src/dark_remnants/calibration.py`](../src/dark_remnants/calibration.py) / [`results/phase0_calibration_suite.csv`](../results/phase0_calibration_suite.csv):

| Benchmark System (`source_id`) | Role | Expected | Verified Pipeline Result |
|:---|:---|:---|:---|
| **Gaia BH21** (`4967649197068254080`) | Bloated He-WD ($0.37\,M_\odot$) + $10.24\,M_\odot$ BH at $200\,\mathrm{pc}$ | **PASS** | Recovered `100%` boot unimodality; SED recovered $M_1 = 0.39 \pm 0.08\,M_\odot$, $M_2 = 10.28\,M_\odot$; `GD1 = 2.01` |
| **Gaia BH6** (`482419939396318208`) | Hot subdwarf `sdB` + $9.80\,M_\odot$ BH (omitted by `nss_masses`) | **PASS** | Recovered via raw ADQL; `100%` boot unimodality; clean UV–IR SED; `GD1 = 2.92` (`Gold`) |
| **Gaia BH10** (`2047645660063606144`) | Hot subdwarf `sdB` + $8.88\,M_\odot$ BH + `Swift 2SXPS` X-ray source | **PASS** | Recovered orbit, SED, and `Swift 2SXPS` X-ray counterpart (`Phase 4`) |
| **Gaia BH11** (`2078568806098099840`) | Appendix A reference case for a unimodal 500× bootstrap ($P = 164.1\,\mathrm{d}$) | **PASS** | `99.6%` bootstrap unimodality; passes all physical gates |
| **Gaia BH4** (`6081751760764752640`) | Short-period ($1.88\,\mathrm{d}$) `SB1` + ellipsoidal tidal modulation | **PASS** | Single-epoch RVS Keplerian $R^2 = 0.984$, `IQR/K1 = 1.02`, ellipsoidal `4.9σ` (`skew = +0.01`) |
| **Gaia DR4 5476577876477650944** | Low-mass M-dwarf NS/mass-gap benchmark (`Gaia-BHOI-099`) | **PASS** | `92%` boot unimodality; `42,895σ` twin-MS rejection; $M_2 = 2.68\,M_\odot$; `GD1 = 2.93` (`Gold`) |
| **Gaia DR4 2143673707068703744** | Appendix A multimodal astrometric impostor | **REJECT** | Caught in Phase 2 (`75.6%` unimodality, bimodal `107 d` / `900 d`); `GD1 = 0.21` (`Reject`, `P_orb = 0.04`) |
| **HIP 15429** (`442992311418593664`) | Stripped star + luminous Be star impostor | **REJECT** | Caught in Phase 3 (`-5.2σ` SED violation); `GD1 = 0.06` (`Reject`, `P_sed = 0.13`) |
| **Gaia DR4 4254464831022874240** | Appendix B face-on RVS amplitude mismatch impostor | **REJECT** | Caught in Phase 4 ($K_{1,\mathrm{obs}} = 7.1$ vs. $K_{1,\mathrm{pred}} = 49.7\,\mathrm{km\,s^{-1}}$); `GD1 = 0.15` (`Reject`) |
| **Gaia DR4 5606657871648966016** | Eclipsing luminous binary impostor | **REJECT** | Caught in Phase 4 (`52.5σ` *Gaia* photometric variability, `skew = +1.28` eclipse dips) |

---

## 2. Phase-by-Phase Pipeline Architecture

### Phase 0 — Environment, Schema Discovery & Calibration Suite
- **Code:** [`src/dark_remnants/archive/gaia_tap.py`](../src/dark_remnants/archive/gaia_tap.py), [`src/dark_remnants/physics.py`](../src/dark_remnants/physics.py), [`scripts/phase0_fetch_schema_and_bh.py`](../scripts/phase0_fetch_schema_and_bh.py), [`scripts/phase0_build_calibration_suite.py`](../scripts/phase0_build_calibration_suite.py).
- **Method:** Queries live ESA *Gaia* DR4 TAP column metadata (`docs/gaia_dr4_schema_summary.json`), caches the official 126-row `gaiadr4.bh_two_body_orbit` reference catalog, verifies analytic astrometric and spectroscopic mass-function solvers, and fetches live DR4 astrometry for all 10 calibration benchmarks.

### Phase 1 — Server-Side ESA *Gaia* DR4 ADQL Archive Mining (`5,942,108 → 116` Novel)
- **Code:** [`src/dark_remnants/cohorts.py`](../src/dark_remnants/cohorts.py), [`scripts/phase1_mine_candidates.py`](../scripts/phase1_mine_candidates.py), [`scripts/phase1_plot_overview.py`](../scripts/phase1_plot_overview.py).
- **Method:** To keep local storage small (`< 4 MB`), all heavy filtering runs **server-side** in ADQL on `gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_two_body_orbit_supp` joined to `gaiadr4.gaia_source`:
  1. Apply magnitude/color/position zero-point parallax offsets (Lindegren et al. 2021) with a $0.015\,\mathrm{mas}$ systematic uncertainty floor.
  2. Require $\varpi_{\mathrm{corr}} / \sigma_\varpi \ge 5$, orbital `significance >= 5`, `TUWE < 2.5`, and elevated mass function (`17,172` sky-wide stars).
  3. Select dereddened Color-Magnitude Diagram (CMD) loci for **White Dwarfs** (`51` binaries), **Hot Subdwarfs** (`21` binaries), and **Low-Mass M Dwarfs** (`789` binaries) → `861` faint-host binaries (`figures/phase1_cmd_and_mass_overview.png`).
  4. Require zero-light dark companion mass $M_2 \ge 1.20\,M_\odot$ and reject known scan-angle beat aliases → `119` Track A binaries (`3` published faint-host *Gaia* BHs + `116` novel candidates).

### Phase 2 — Raw FOV Transit Astrometry & 500× Blind `JAX` Bootstrap (`116 → 56` Survivors)
- **Code:** [`src/dark_remnants/astrometry/transit_binner.py`](../src/dark_remnants/astrometry/transit_binner.py), [`src/dark_remnants/astrometry/jax_bootstrap.py`](../src/dark_remnants/astrometry/jax_bootstrap.py), [`scripts/phase2_fetch_epoch_astrometry.py`](../scripts/phase2_fetch_epoch_astrometry.py), [`scripts/phase2_run_bootstrap_vetting.py`](../scripts/phase2_run_bootstrap_vetting.py).
- **Method:**
  1. Downloads raw along-scan CCD observations via ESA *Gaia* DR4 DataLink and bins them into **`9,932` clean field-of-view (FOV) transits** across 125 stars.
  2. Runs a **blind 500-iteration multinomial bootstrap** vectorized across all 22 CPU threads in 64-bit `JAX` (in fixed 64-draw XLA batches, so peak RAM stays `< 2 GB` with a single JIT compilation):
     - *Stage 1:* Evaluates exact 9-parameter linear variable projection (`5` single-star astrometric parameters + `4` circular orbital harmonics) across a uniform **1,600-frequency** blind periodogram ($12.5 \le P \le 4{,}800\,\mathrm{d}$).
     - *Stage 2:* Refines the top 4 independent peaks of *each* bootstrap draw across an eccentric grid of `(P, e, M0)` using 5-step Newton Kepler solving (`< 10^-13` accuracy) and Thiele-Innes inversion.
  3. Computes circular **Phase-Distance Correlation (PDC)** scan-angle permutation tests (adapted from Binnenfeld et al. 2024) and queries `gaiadr4.gaia_source` within $2.5^{\prime\prime}$ to reject blended window neighbors.
  4. Checks whether wide `SB1` (spectroscopic-only) solutions show their implied astrometric wobble $a_{0,\mathrm{imp}}$ in the *Gaia* epoch astrometry (`a0_imp >= 1.2 mas`, `boot_a0_p84 < 0.35 * a0_imp`).
- **Outcome:** Rejected **`60 / 116`** candidates (`51` failed bootstrap unimodality/stability, `9` scan-angle beat aliases, `8` wide `SB1` orbits missing implied astrometry, `4` BHOI-refuted, `1` crowded blend; a star can carry more than one flag), leaving **`56` astrometric survivors** (`figures/phase2_appendix_a_benchmark_validation.png`, `figures/phase2_cohort_survivors_summary.png`).

### Phase 3 — 15-Band UV–IR SED Modeling & Full-Covariance $M_1/M_2$ (`56 → 51` Survivors)
- **Code:** [`src/dark_remnants/sed/stellar_models.py`](../src/dark_remnants/sed/stellar_models.py), [`scripts/phase3_fetch_sed_photometry.py`](../scripts/phase3_fetch_sed_photometry.py), [`scripts/phase3_run_sed_vetting.py`](../scripts/phase3_run_sed_vetting.py).
- **Method:**
  1. Gathers proper-motion-propagated 15-band photometry (`GALEX` FUV/NUV, *Gaia* DR4 + `synthetic_photometry_gspc` `ugriz`, `Pan-STARRS1`, `SkyMapper` DR4, `2MASS` $JHK_s$, and `AllWISE`/`CatWISE2020` $W1/W2$, plus $5\sigma$ non-detection upper limits) via ESA TAP, MAST, Caltech IRSA TAP, and Harvard CfA VizieR.
  2. Infers cohort-specific host masses $M_1$:
     - **M dwarfs:** Empirical 2MASS $M_{K_S}$–mass polynomial of Mann et al. (2019) ($0.075\text{--}0.70\,M_\odot$).
     - **White dwarfs:** Finite-temperature C/O cooling sequences (Bédard et al. 2020) extended to He-core WDs and cross-checked with Gentile Fusillo et al. (2021).
     - **Hot subdwarfs:** Canonical $0.45 \pm 0.10\,M_\odot$ prior alongside a $0.25 \pm 0.06\,M_\odot$ stripped-star sensitivity calculation.
  3. Rebuilds the $(\varpi, P, a_0)$ correlation matrix from *Gaia* DR4's packed `bit_index` and `correlations` arrays and draws **25,000 joint Monte Carlo samples** per system to compute $M_2$ medians, 68% credible intervals, $P(M_2 \ge 1.38\,M_\odot)$, and $P(M_2 \ge 2.50\,M_\odot)$.
  4. Tests every observed SED against both a single luminous main-sequence companion of mass $M_{2,\mathrm{p16}}$ and an equal-mass **twin main-sequence inner binary** ($M_{2,\mathrm{p16}}/2 + M_{2,\mathrm{p16}}/2$).
- **Outcome:** Rejected 2 composite infrared-excess binaries (`3214320405835578240` at `18.8σ` and `639171814606295424` at `5.2σ`) and 3 systems whose median $M_2$ fell below $1.20\,M_\odot$, leaving **`51` survivors** (`figures/phase3_benchmark_sed_validation.png`, `figures/phase3_m1_m2_posteriors_and_regimes.png`).

### Phase 4 — Single-Epoch RVS, Multi-Survey Light Curves & X-Ray Vetting (`51 → 45` Survivors)
- **Code:** [`src/dark_remnants/timedomain/vetting.py`](../src/dark_remnants/timedomain/vetting.py), [`scripts/phase4_fetch_multidomain.py`](../scripts/phase4_fetch_multidomain.py), [`scripts/phase4_run_timedomain_vetting.py`](../scripts/phase4_run_timedomain_vetting.py).
- **Method:**
  1. Downloads **`1,200` single-epoch RVS radial velocities** (`EPOCH_PARAMETERS_RVS_SINGLE` via DataLink) across 35 stars and computes Keplerian explained variance $R^2$ and interquartile spread `IQR(RV) / K1`.
  2. Queries Southern-sky ***Vera C. Rubin* LSST alerts** via **Pitt-Google BigQuery** (`pitt-alert-broker.lsst.alerts_v10_0..v11_2` using `nside=512` `NESTED` `HEALPix9` clustering across `17.5M` alerts) and **Fink LSST**, Northern **ZTF** via ALeRCE (`12` light curves), **MAST TESS** (`15` stars across `1–40` sectors), *Gaia* DR4 variability tables, and **X-ray/Radio archives** (`Swift 2SXPS`, `eROSITA`, `4XMM-DR14`, `Chandra CSC 2.1`, `ATNF` Pulsar Catalogue, `LAMOST`, `APOGEE`).
- **Outcome:** Rejected **all `6` remaining faint-RVS (`G_RVS = 12.9–13.9`, `SNR ~ 1–2`) M-dwarf `SB1` solutions as cross-correlation noise**. A published `SB1` orbit fails if more than 25% of its epochs are double-lined, or (for $K_1 > 15\,\mathrm{km\,s^{-1}}$) if the epoch RVs give Keplerian $R^2 < 0.65$, a fitted amplitude below $0.65\,K_1$, or (for $e < 0.75$) an interquartile RV range below $0.45\,K_1$. Five of the six have $R^2 = 0.15\text{--}0.41$; the sixth ($R^2 = 0.71$) fails the interquartile-range test. `Gaia BH4` passes with $R^2 = 0.984$ and `IQR/K1 = 1.02`. This leaves **`45` astrometric survivors** (`30` M dwarfs, `9` WDs, `6` `sdB` stars), none with eclipses or X-ray/radio counterparts (`figures/phase4_rvs_and_eclipse_benchmarks.png`, `figures/phase4_survivors_multidomain_summary.png`).

### Phase 5 — Visual Diagnostic Sheets, Novelty Sweep & Calibrated `gemini-decision-1` Triage
- **Code:** [`scripts/phase5_generate_vetting_sheets.py`](../scripts/phase5_generate_vetting_sheets.py), [`scripts/phase5_literature_novelty_sweep.py`](../scripts/phase5_literature_novelty_sweep.py), [`scripts/phase5_cohort_dossiers_workflow.py`](../scripts/phase5_cohort_dossiers_workflow.py), [`scripts/phase5_run_gemini_decisions.py`](../scripts/phase5_run_gemini_decisions.py).
- **Method:**
  1. Renders **51 standardized 6-panel PNG vetting sheets** (`figures/vetting_sheets/`) showing CMD locus, raw FOV transit wobble, 500× JAX bootstrap `(P, a0)`, 15-band UV–IR SED, full-covariance `(M1, M2)` posterior cloud, and multi-survey scorecard.
  2. Cross-matches all 45 survivors against `gaiadr3.nss_two_body_orbit`, `gaiadr4.bh_two_body_orbit`, `SIMBAD`, Shahaf et al. (2023), and the hot-subdwarf catalog of Culpan et al. (2022) → **`39 / 45` (`86.7%`) have no previously published orbit**.
  3. Scores every benchmark and candidate's 6-panel PNG + quantitative JSON summary using Google's non-generative calibrated **`gemini-decision-1`** Decisions API (`noul`, `score`, `choice`; zero output tokens), separating positive controls (`2.01–2.93`) from negative controls (`0.06–0.21`, `Reject`) by **`1.80` rubric points** (`figures/phase5_gemini_decision_triage.png`).
  4. Combines the rubric scores with fixed physical tier rules:
     - **Gold (`n = 5`):** Passes all P2/P3/P4 gates, `boot_unimodal_frac >= 0.90`, `P(M2 >= 1.38 M☉) >= 0.90`, non-WD host, and `gd1_quality_score >= 2.1`.
     - **Silver (`n = 23`):** Passes all gates with median $M_2 \ge 1.38\,M_\odot$ (includes all `7` super-Chandrasekhar WD-host binaries capped here due to the double-WD inner-binary degeneracy, `15` M dwarfs, and `1` `sdB` star `PG 0812+482`).
     - **Uncertain (`n = 17`):** Passes all gates with median $M_2 \in [1.20,\,1.38)\,M_\odot$ (massive ONeMg WD / low-mass NS boundary).

### Phase 6 — IVOA Catalog Export, Research Note & Full-Text Citation Audit
- **Code:** [`scripts/phase6_export_catalog.py`](../scripts/phase6_export_catalog.py), [`scripts/phase6_make_paper_figures.py`](../scripts/phase6_make_paper_figures.py).
- **Method:** Computes inclination-corrected predicted RV semi-amplitudes $K_{1,\mathrm{pred}}$, edge-on $K_{1,\max}$, Rømer light-travel-time delays $\tau_{\mathrm{Romer}}$, and sky-projected separations; exports synchronized `FITS`, `VOTable`, `CSV`, and `Parquet` catalogs (`docs/CATALOG_SCHEMA.md`); compiles the LaTeX manuscript to `0` errors / `0` warnings in Overleaf; and verifies all 10 references and 37 attributed claims against CrossRef, OpenAlex, and primary full-text PDFs.

---

## 3. Automated Testing & AI Governance Summary

To follow the *Open Journal of Astrophysics* (OJAp) and *AAS Journals* AI-use policies:
- **No LLM Physics:** No generative language model computes any orbital fit, mass posterior, or statistical cut.
- **24 Automated `pytest` Checks (`tests/test_phase0`–`test_phase6`):** Verify analytic Kepler/Thiele-Innes identities, Mann+2019 & Bédard+2020 stellar calibrations, Calibration Suite recovery/rejection, WD double-degenerate tier capping, and 4-format VO catalog synchronization in `< 5` seconds offline.
- **Auditability:** Every rejected source and its rejection flags are kept in `data/*.parquet` and `results/phase*_funnel_counts.json`.
