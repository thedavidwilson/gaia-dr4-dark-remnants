# Detailed Pipeline Methodology, Calibration & Validation

[← Back to Project Overview](../README.md) · [Science & Theory](SCIENCE-THEORY.md) · [Archival Spectra](ARCHIVAL_SPECTRA_REPORT.md) · [2027 Observing Package](OBSERVING_FOLLOWUP_PACKAGE.md) · [Acronyms](acronyms.md)

This document describes each engineering, statistical, and astrophysical step in the six-phase **Gaia DR4 Dark Remnants (Track A)** vetting pipeline, with links to the corresponding modules, scripts, and automated tests.

---

## 1. Core Principle: Calibration First (No Post-Hoc Threshold Tuning)

Every selection cut, statistical threshold, and AI rubric was fixed in advance on a **10-star Ground-Truth Calibration Suite** documented in *Gaia Collaboration, Mazeh et al.* (2026, *A&A*, `arXiv:2612.04279`) and defined in [`src/dark_remnants/calibration.py`](../src/dark_remnants/calibration.py) / [`results/phase0_calibration_suite.csv`](../results/phase0_calibration_suite.csv):

| Benchmark System (`source_id`) | Role | Expected | Verified Pipeline Result |
|:---|:---|:---|:---|
| **Gaia BH21** (`4967649197068254080`) | Bloated He-WD ($0.37\,M_\odot$) + $10.24\,M_\odot$ BH at $200\,\mathrm{pc}$ | **PASS** | `100%` boot unimodality; SED recovered $M_1 = 0.34 \pm 0.06\,M_\odot$, $M_2 = 10.18\,M_\odot$; `GD1 = 2.05` (`Silver`) |
| **Gaia BH6** (`482419939396318208`) | Hot subdwarf `sdB` + $9.80\,M_\odot$ BH (omitted by `nss_masses`) | **PASS** | Recovered via raw ADQL; `97%` boot unimodality; clean UV–IR SED; `GD1 = 2.96` (`Gold`) |
| **Gaia BH10** (`2047645660063606144`) | Hot subdwarf `sdB` + $8.88\,M_\odot$ BH + `Swift 2SXPS` X-ray source | **PASS** | `99%` boot unimodality; clean SED; `Swift 2SXPS` X-ray counterpart (`Phase 4`); `GD1 = 2.92` (`Gold`) |
| **Gaia BH11** (`2078568806098099840`) | Appendix A reference case for a unimodal 500× bootstrap ($P = 164.1\,\mathrm{d}$) | **PASS** | `100%` bootstrap unimodality; passes all physical gates; `GD1 = 2.94` (`Gold`) |
| **Gaia BH4** (`6081751760764752640`) | Short-period ($1.88\,\mathrm{d}$) `SB1` + ellipsoidal tidal modulation | **PASS** | Single-epoch RVS Keplerian $R^2 = 0.984$, `IQR/K1 = 1.02`, ellipsoidal `4.9σ` (`skew = +0.01`); `GD1 = 2.09` (`Gold`) |
| **Gaia DR4 5476577876477650944** | Low-mass M-dwarf NS/mass-gap benchmark (`Gaia-BHOI-099`) | **PASS** | `92%` boot unimodality; `Δm_twin = +9.46 mag` (`6.7σ`); $M_2 = 2.68\,M_\odot$; `GD1 = 2.93` (`Gold`) |
| **Gaia DR4 2143673707068703744** | Appendix A multimodal astrometric impostor | **REJECT** | Caught in Phase 2 (`78.8%` unimodality, period 16th–84th spread outside `3.5σ`); `GD1 = 0.18` (`Reject`) |
| **HIP 15429** (`442992311418593664`) | Stripped star + luminous Be star impostor | **REJECT** | Caught in Phase 3 (`-5.2σ` SED violation); `GD1 = 0.10` (`Reject`) |
| **Gaia DR4 4254464831022874240** | Appendix B face-on RVS amplitude mismatch impostor | **REJECT** | Caught in Phase 4 ($K_{1,\mathrm{obs}} = 7.1$ vs. $K_{1,\mathrm{pred}} = 49.7\,\mathrm{km\,s^{-1}}$); `GD1 = 0.13` (`Reject`) |
| **Gaia DR4 5606657871648966016** | Eclipsing luminous binary impostor | **REJECT** | Caught in Phase 4 (`52.5σ` *Gaia* photometric variability, `skew = +1.28` eclipse dips); `GD1 = 0.13` (`Reject`) |

---

## 2. Phase-by-Phase Pipeline Architecture

### Phase 0: Environment, Schema Discovery & Calibration Suite
- **Code:** [`src/dark_remnants/archive/gaia_tap.py`](../src/dark_remnants/archive/gaia_tap.py), [`src/dark_remnants/physics.py`](../src/dark_remnants/physics.py), [`scripts/phase0_fetch_schema_and_bh.py`](../scripts/phase0_fetch_schema_and_bh.py), [`scripts/phase0_build_calibration_suite.py`](../scripts/phase0_build_calibration_suite.py).
- **Method:** Queries live ESA *Gaia* DR4 TAP column metadata (`docs/gaia_dr4_schema_summary.json`), caches the official 126-row `gaiadr4.bh_two_body_orbit` reference catalog, verifies analytic astrometric and spectroscopic mass-function solvers, and fetches live DR4 astrometry for all 10 calibration benchmarks.

### Phase 1: Server-Side ESA *Gaia* DR4 ADQL Archive Mining (`5,942,108 → 116` Novel)
- **Code:** [`src/dark_remnants/cohorts.py`](../src/dark_remnants/cohorts.py), [`scripts/phase1_mine_candidates.py`](../scripts/phase1_mine_candidates.py), [`scripts/phase1_plot_overview.py`](../scripts/phase1_plot_overview.py).
- **Method:** To keep local storage compact, all heavy filtering runs **server-side** in ADQL on `gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_two_body_orbit_supp` joined to `gaiadr4.gaia_source`:
  1. Subtract *Gaia* DR4's built-in `tentative_parallax_bias` zero-point offset (following the magnitude/color/position framework of Lindegren et al. 2021) and add the `0.007 mas` (`7 μas`) DR4 systematic parallax noise floor of Gaia Collaboration, Mazeh et al. (2026, Sect. 2.1) in quadrature.
  2. Require $\varpi_{\mathrm{corr}} / \sigma_\varpi \ge 5$, orbital `significance >= 5`, `TUWE < 2.5`, and elevated mass function (`17,172` sky-wide stars).
  3. Select dereddened Color-Magnitude Diagram (CMD) loci for **White Dwarfs** (`51` binaries), **Hot Subdwarfs** (`21` binaries), and **Low-Mass M Dwarfs** (`789` binaries) → `861` faint-host binaries (`figures/phase1_cmd_and_mass_overview.png`).
  4. Require zero-light dark companion mass $M_2 \ge 1.20\,M_\odot$ and reject known scan-angle beat aliases → `119` Track A binaries (`3` published faint-host *Gaia* BHs + `116` novel candidates).

### Phase 2: Raw FOV Transit Astrometry & 500× Blind `JAX` Bootstrap (`116 → 65` Survivors)
- **Code:** [`src/dark_remnants/astrometry/transit_binner.py`](../src/dark_remnants/astrometry/transit_binner.py), [`src/dark_remnants/astrometry/jax_bootstrap.py`](../src/dark_remnants/astrometry/jax_bootstrap.py), [`scripts/phase2_fetch_epoch_astrometry.py`](../scripts/phase2_fetch_epoch_astrometry.py), [`scripts/phase2_run_bootstrap_vetting.py`](../scripts/phase2_run_bootstrap_vetting.py).
- **Method:**
  1. Downloads raw along-scan CCD observations via ESA *Gaia* DR4 DataLink and bins them into **`9,932` clean field-of-view (FOV) transits** across 125 stars.
  2. Runs a **blind 500-iteration multinomial bootstrap** vectorized across 22 CPU threads in 64-bit `JAX` (in fixed 64-draw XLA batches so peak RAM stays `< 2 GB` with a single JIT compilation):
     - *Stage 1:* Evaluates exact 9-parameter linear variable projection (`5` single-star astrometric parameters + `4` circular orbital harmonics) across a uniform **1,600-frequency** blind periodogram ($12.5 \le P \le 4{,}800\,\mathrm{d}$). For short-period catalog orbits ($P < 15\,\mathrm{d}$), the upper frequency bound extends dynamically to cover the high-frequency window while retaining long-period alias coverage.
     - *Stage 2:* Refines the top 4 independent peaks of each bootstrap draw plus the $0.5\,f_{\mathrm{top1}}$ subharmonic (which captures highly eccentric orbits whose circular periodogram peaks at $P/2$) across a coarse $(e, M_0)$ grid ($e \in [0, 0.88]$), followed by a 3-round $3\times 3\times 3$ local zoom in $(f, e, M_0)$ up to $e = 0.93$ using 5-step Newton Kepler solving (`< 5e-14` error at $e = 0.90$) and Thiele-Innes inversion.
  3. Computes a circular **window-function Phase-Distance Correlation (PDC)** permutation test adapted from Binnenfeld et al. (2024) on orbital phase vs. spacecraft scan orientation ($2\psi$) to detect sampling-law aliasing (note: this tests window-function sampling correlation rather than full astrometric residuals), and queries `gaiadr4.gaia_source` within $2.5^{\prime\prime}$ to reject blended window neighbors.
  4. Checks whether wide `SB1` (spectroscopic-only) solutions show their implied astrometric wobble $a_{0,\mathrm{imp}}$ in the *Gaia* epoch astrometry (`a0_imp >= 1.2 mas`, `boot_a0_p84 < 0.35 * a0_imp`).
- **Outcome:** Rejected **`51 / 116`** candidates (`43` failed bootstrap stability, `9` scan-angle beat aliases, `8` wide `SB1` orbits missing implied astrometry, `4` BHOI-refuted, `1` crowded blend; a star can carry more than one flag), leaving **`65` reliable orbits** (`figures/phase2_appendix_a_benchmark_validation.png`, `figures/phase2_cohort_survivors_summary.png`).

### Phase 3: 15-Band UV–IR SED Modeling & Full-Covariance $M_1/M_2$ (`65 → 59` Survivors)
- **Code:** [`src/dark_remnants/sed/stellar_models.py`](../src/dark_remnants/sed/stellar_models.py), [`scripts/phase3_fetch_sed_photometry.py`](../scripts/phase3_fetch_sed_photometry.py), [`scripts/phase3_run_sed_vetting.py`](../scripts/phase3_run_sed_vetting.py).
- **Method:**
  1. Gathers proper-motion-propagated 15-band photometry (`GALEX` FUV/NUV, *Gaia* DR4 + `synthetic_photometry_gspc` `ugriz`, `Pan-STARRS1`, `SkyMapper` DR4, `2MASS` $JHK_s$, and `AllWISE`/`CatWISE2020` $W1/W2$, plus $5\sigma$ non-detection upper limits) via ESA TAP, MAST, Caltech IRSA TAP, and Harvard CfA VizieR. Line-of-sight extinction fallbacks use true Galactic latitude $|b|$ (computed via `astropy.coordinates.SkyCoord`), and $E(B-V)$ uncertainty is propagated into host $(T_{\mathrm{eff}}, R)$.
  2. Infers cohort-specific host masses $M_1$:
     - **M dwarfs:** Empirical 2MASS $M_{K_S}$–mass polynomial of Mann et al. (2019) ($0.075\text{--}0.70\,M_\odot$) combined with empirical optical-to-infrared colors from Pecaut & Mamajek (2013).
     - **White dwarfs:** Direct 2D bilinear interpolation of the published Montreal Bédard et al. (2020) cooling grid (`data/bedard2020_wd_cooling_grid.csv`, $0.20\text{--}1.30\,M_\odot$, matching table radii to $< 2\%$), cross-checked with Gentile Fusillo et al. (2021).
     - **Hot subdwarfs:** Canonical $0.45 \pm 0.10\,M_\odot$ prior alongside a $0.25 \pm 0.05\,M_\odot$ stripped-star sensitivity calculation.
  3. Unpacks *Gaia* DR4's column-major upper-triangle `correlations` array (using verified parameter layouts for `bit_index` $= 8191$, $262143$, and $127$, raising `ValueError` on mismatched lengths) to propagate the exact $3\times 3$ $(\varpi, P, a_0)$ covariance across **25,000 joint Monte Carlo draws**, re-evaluating distance-coupled $M_1(\varpi)$ on every draw and computing a Galactic-disk exponentially decreasing space-density (EDSD) distance-prior sensitivity median (`m2_edsd_med_msun`; median shift $+0.022\,M_\odot$).
  4. Tests every observed SED against both a single luminous main-sequence companion of mass $M_{2,\mathrm{p16}}$ and an equal-mass **twin main-sequence inner binary** ($M_{2,\mathrm{p16}}/2 + M_{2,\mathrm{p16}}/2$), including a 15% systematic companion-model uncertainty in quadrature with photometric errors alongside the magnitude deficit $\Delta m_{\mathrm{twin}} = 2.5\log_{10}(F_{\mathrm{twin}}/F_{\mathrm{obs}})$. Infrared excess above the host SED is evaluated across all three cohorts (including M dwarfs, returning `NaN` rather than `0.0` when no IR bands are detected).
- **Outcome:** Rejected 3 composite infrared-excess binaries (`3214320405835578240` at `18.8σ`, M dwarf `553311260832133632` at `10.1σ`, and `639171814606295424` at `5.2σ`) and 3 systems whose median $M_2$ fell below $1.20\,M_\odot$, leaving **`59` survivors** (`figures/phase3_benchmark_sed_validation.png`, `figures/phase3_m1_m2_posteriors_and_regimes.png`).

### Phase 4: Single-Epoch RVS, Multi-Survey Light Curves & X-Ray Vetting (`59 → 54` Survivors)
- **Code:** [`src/dark_remnants/timedomain/vetting.py`](../src/dark_remnants/timedomain/vetting.py), [`scripts/phase4_fetch_multidomain.py`](../scripts/phase4_fetch_multidomain.py), [`scripts/phase4_run_timedomain_vetting.py`](../scripts/phase4_run_timedomain_vetting.py).
- **Method:**
  1. Downloads **`1,200` single-epoch RVS radial velocities** (`EPOCH_PARAMETERS_RVS_SINGLE` via DataLink) across 35 stars and computes Keplerian explained variance $R^2$ and interquartile spread `IQR(RV) / K1`.
  2. Queries Southern-sky ***Vera C. Rubin* LSST alerts** via **Pitt-Google BigQuery** (`pitt-alert-broker.lsst.alerts_v10_0..v11_2` using `nside=512` `NESTED` `HEALPix9` clustering across `17.5M` alerts) and **Fink LSST**, Northern **ZTF** via ALeRCE (`13` light curves), **MAST TESS** (`15` stars), *Gaia* DR4 variability tables, and **X-ray/Radio archives** (`Swift 2SXPS`, `eROSITA`, `4XMM-DR14`, `Chandra CSC 2.1`, `ATNF` Pulsar Catalogue, `LAMOST`, `APOGEE`).
- **Outcome:** Rejected **all `5` remaining faint-RVS (`G_RVS = 12.9–13.9`, `SNR ~ 1–2`) M-dwarf `SB1` solutions as cross-correlation noise** (four have Keplerian $R^2 = 0.15\text{--}0.29$; the fifth has $R^2 = 0.71$ but fails the `IQR/K1 >= 0.45` spread test; `Gaia BH4` passes with $R^2 = 0.984$ and `IQR/K1 = 1.02`). This leaves **`54` purely astrometric survivors** (`36` M dwarfs, `11` WDs, `7` `sdB` stars), 100% from the main `gaiadr4.nss_two_body_orbit` table (`53 Orbital`, `1 OrbitalAlternative`, `0` from `_supp`), none with eclipses or X-ray/radio counterparts (`figures/phase4_rvs_and_eclipse_benchmarks.png`, `figures/phase4_survivors_multidomain_summary.png`).

### Phase 5: Visual Diagnostic Sheets, Novelty Sweep & Calibrated `gemini-decision-1` Triage
- **Code:** [`scripts/phase5_generate_vetting_sheets.py`](../scripts/phase5_generate_vetting_sheets.py), [`scripts/phase5_literature_novelty_sweep.py`](../scripts/phase5_literature_novelty_sweep.py), [`scripts/phase5_cohort_dossiers_workflow.py`](../scripts/phase5_cohort_dossiers_workflow.py), [`scripts/phase5_run_gemini_decisions.py`](../scripts/phase5_run_gemini_decisions.py).
- **Method:**
  1. Renders **64 standardized 6-panel PNG vetting sheets** (`figures/vetting_sheets/`: `10` Calibration Suite benchmarks + `54` candidates) showing CMD locus, raw FOV transit wobble, 500× JAX bootstrap `(P, a0)`, 15-band UV–IR SED, full-covariance `(M1, M2)` posterior cloud, and multi-survey scorecard.
  2. Cross-matches all 54 survivors against `gaiadr3.nss_two_body_orbit`, `gaiadr4.bh_two_body_orbit`, `SIMBAD`, Shahaf et al. (2023), and Culpan et al. (2022) → **`48 / 54` (`88.9%`) have no previously published orbit**.
  3. Scores all 10/10 Calibration Suite controls and all 54 candidates (6-panel PNG + JSON summary) using Google's non-generative calibrated **`gemini-decision-1`** Decisions API (`score`, `choice`, `noul`; zero output tokens), separating all 6 positive controls (`2.05–2.96`) from all 4 negative controls (`0.10–0.18`, `Reject`) by **`1.87` rubric points** (`figures/phase5_gemini_decision_triage.png`).
  4. Combines the rubric scores with fixed physical tier rules:
     - **Gold (`n = 5`):** Passes all P2/P3/P4 gates, `boot_unimodal_frac >= 0.90`, `P(M2 >= 1.38 M☉) >= 0.90`, non-WD host, and `gd1_quality_score >= 2.1`.
     - **Silver (`n = 28`):** Passes all gates with median $M_2 \ge 1.38\,M_\odot$ (includes all `8` super-Chandrasekhar WD-host binaries capped here due to the double-WD inner-binary degeneracy, `19` M dwarfs, and `1` `sdB` star `PG 0812+482`).
     - **Uncertain (`n = 21`):** Passes all gates with median $M_2 \in [1.20,\,1.38)\,M_\odot$ (massive ONeMg WD / low-mass NS boundary).

### Phase 6: IVOA Catalog Export, Research Note & Full-Text Verification
- **Code:** [`scripts/phase6_export_catalog.py`](../scripts/phase6_export_catalog.py), [`scripts/phase6_make_paper_figures.py`](../scripts/phase6_make_paper_figures.py).
- **Method:** Computes inclination-corrected host RV semi-amplitudes $K_{1,\mathrm{pred}}$ (`6.0–68.1 km/s`), edge-on $K_{1,\max}$, projected and edge-on dark-companion (pulsar) Rømer delays (`romer_pulsar_proj_sec = a2 sin i / c = 5.5–741.1 s`, `romer_pulsar_edgeon_sec = a2 / c = 15.9–791.4 s`), projected host Rømer delays (`romer_host_proj_sec = a1 sin i / c = 14.7–1,314.5 s`), and sky-projected separations; exports synchronized 54-row × 56-column `FITS`, `VOTable`, `CSV`, and `Parquet` catalogs (`docs/CATALOG_SCHEMA.md`); and compiles the LaTeX manuscript to `0` errors / `0` warnings in Overleaf.

### Phase 7: Archival Public-Spectra & Radial-Velocity Audit
- **Code:** [`scripts/phase7_archival_spectra_check.py`](../scripts/phase7_archival_spectra_check.py), [`scripts/phase7_plot_archival_confirmations.py`](../scripts/phase7_plot_archival_confirmations.py).
- **Method:** Queries public spectroscopic archives (`SDSS DR19/MWM` including `boss_net_boss_visit` and `corv_boss_visit`, `ESO ObsCore`, `Keck KOA`, `LAMOST DR7`, `APOGEE DR17`, `GALAH DR3`, `DESI EDR`, and `MAST HST/JWST/FUSE`) across all 54 vetted candidates and phase-folds archival radial velocities against each star's fixed *Gaia* DR4 astrometric orbit (fitting only systemic velocity $\gamma$ and the $180^\circ$ node sign).
- **Outcome:** `9/54` candidates have archival spectra (`45/54`, including all 5 Gold M dwarfs, have none), independently confirming the *Gaia* DR4 orbits of `PG 0812+482` (`17` epochs, `Δχ² = +72.9`, SDSS-V `log g = 5.59`) and `887357148346358656` (`4` LAMOST epochs, `Δχ² = +22.4`), confirming massive/cool DA WD atmospheres for `4480561186576873856` (`log g = 8.57`) and `SDSS J103912.92+173913.4` (direct FITS inspection of `spec-2593-54175-0120.fits` showing pure Balmer absorption with zero emission or TiO bands), and finding a phase-aligned `-36.5 ± 14.2 km/s` shift on `GALEX J161239.1+091548` (`Δχ² = +4.8`). Full details are in [`docs/ARCHIVAL_SPECTRA_REPORT.md`](ARCHIVAL_SPECTRA_REPORT.md).

### Phase 8: 2027A/2027B Collaborator Observing Follow-Up Package
- **Code:** [`src/dark_remnants/archive/astro_clients.py`](../src/dark_remnants/archive/astro_clients.py), [`scripts/phase8_build_followup_package.py`](../scripts/phase8_build_followup_package.py), [`scripts/phase8_make_finder_charts.py`](../scripts/phase8_make_finder_charts.py).
- **Method:** Uses `Astropy`/`ERFA` spherical space motion (`SkyCoord.apply_space_motion`, `SkyCoord.spherical_offsets_to`) to propagate all 54 targets from *Gaia* DR4 `J2017.5` to `J2027.5` and `J2000.0`, computes 2027–2028 RV extrema (`Ext A` / `Ext B`) and periastron UT dates with propagated timing uncertainties, evaluates vectorized `Astropy` night-sky visibility (`Sun alt < -18°`, `AM <= 1.8`) across Maunakea, Paranal, and Las Campanas (plus MeerKAT/FAST/GBT radio sky access), and generates `2' × 2'` deep optical finder charts (`astroquery.hips2fits`, `astroquery.vizier.Vizier`, `pyvo`) with bright blind-offset stars for the top 12 targets. Full packet: [`docs/OBSERVING_FOLLOWUP_PACKAGE.md`](OBSERVING_FOLLOWUP_PACKAGE.md).

---

## 3. Automated Testing & AI Governance Summary

To follow the *Open Journal of Astrophysics* (OJAp) and *AAS Journals* AI-use policies:
- **No LLM Physics:** No generative language model computes any orbital fit, mass posterior, or statistical cut. Core physical constants, spherical coordinate transforms, and archive clients reuse maintained `Astropy`, `Astroquery`, and `PyVO` routines (`src/dark_remnants/physics.py`, `src/dark_remnants/archive/astro_clients.py`).
- **33 Automated `pytest` Checks (`tests/test_phase0`–`test_phase8`):** Verify analytic Kepler/Thiele-Innes identities, `Astropy` constants and spherical proper-motion propagation, synthetic `e = 0.85` eccentric orbit recovery, real DR4 `bit_index`/`correlations` unpacking, Mann+2019 & Bédard+2020 stellar calibrations (`< 2%` against published tables), genuine M-dwarf IR-excess evaluation, Galactic-$b$ dust geometry, `0.007 mas` parallax floor propagation, `a2/a1 == M1/M2` pulsar Rømer scaling, 10/10 Calibration Suite separation, WD double-degenerate tier capping, 4-format VO catalog synchronization, 2027 observing ephemerides/finder charts, and automated manuscript–catalog numerical consistency in `< 15` seconds offline.
- **Auditability:** Every rejected source and its rejection flags are kept in `data/*.parquet` and `results/phase*_funnel_counts.json`.
