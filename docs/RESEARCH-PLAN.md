# Research Plan: Hunting Dormant Neutron Stars & Mass-Gap Black Holes in Gaia DR4 (Track A)

*(This file mirrors the approved project plan so every Antigravity session in this workspace has full scientific and architectural context.)*

## 1. Scientific Goal
Search **ESA Gaia Data Release 4** (`gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_two_body_orbit_supp`, released December 2, 2026) for **dormant neutron stars (`1.35–2.5 M☉`)** and **lower-mass-gap black holes (`2.5–5.0 M☉`)** orbiting intrinsically faint primaries:
1. **White Dwarfs (WDs)** — cooling track + low-mass helium-WD mass-transfer envelope
2. **Hot Subdwarfs (`sdB/sdO`)** — `M1 ≈ 0.45 ± 0.10 M☉` (plus stripped-star sensitivity tests down to `0.25 M☉`)
3. **Low-Mass M Dwarfs** — `M_G,0 > 8.0` (`M1 ≲ 0.55 M☉`)

### Verified Blind Spots in `arXiv:2612.04279v1`
1. Official Gaia DR4 BH catalog cut at `f_M,a > 2.0 M☉` (astrometric/combined) and `M2,min > 5.0 M☉` + `G_RVS < 13.5` (`SB1`), skipping all neutron stars and lower-mass-gap BHs with `0.40 M☉ ≤ f_M,a ≤ 2.0 M☉`.
2. `gaiadr4.nss_masses` lacks isochrones for WDs and `sdB`s, automatically dropping all WD/sdB `SB1`s and moderate-`f_M,a` astrometric orbits.
3. Faint hosts allow rigorous luminous-secondary and hierarchical-triple (`Host + [MS + MS]`) rejection purely from archival UV–optical–IR photometry and Gaia XP spectra without requiring new telescope time.

## 2. Seven-Phase Execution Roadmap
- **Phase 0:** `uv` Python 3.12 environment + 10-star Positive/Negative Calibration Suite (`Gaia BH21`, `BH6`, `BH10`, `5476577876477650944`, published NS binaries vs. Appendix A/B impostors, `HIP 15429`, eclipsing binary).
- **Phase 1:** Server-side ESA Gaia DR4 TAP ADQL selection (`ϖ_corr = parallax - tentative_parallax_bias` with `7 μas` systematic uncertainty floor; `WD`, `sdB`, and `M-dwarf` CMD cohorts; `M2,min ≥ 1.20 M☉`).
- **Phase 2:** Spurious-signal filter (`astro_scanangle_ampl35_over_error`), raw transit astrometry retrieval, and 22-thread CPU `JAX` 500x bootstrap orbit stability + Phase-Distance Correlation (PDC) gate.
- **Phase 3:** Host mass (`M1`) inference (WD cooling/envelope grids, sdB priors, M-dwarf `M_Ks` relations), Monte Carlo Halbwachs et al. (2023) Eq. 15 `M2` solver, and broadband UV–IR SED (`GALEX + Gaia XP + Optical + 2MASS + WISE`) single/triple-star rejection.
- **Phase 4:** Orbital phase-folded light curves (`Gaia DR4`, `TESS`, `ZTF`, and Southern-sky `Rubin` public alert brokers `Fink`/`ALeRCE`/`Pitt-Google`), Gaia DR4 epoch RVS consistency check, archival RVs (`LAMOST`, `SDSS-V`, `APOGEE`, `GALAH`, `DESI`), and X-ray/radio cross-match (`eROSITA`, `Swift 2SXPS`, `XMM`, `Chandra`, `ATNF`).
- **Phase 5:** 6-panel diagnostic vetting sheets, calibrated rubric scoring via `gemini-decision-1`, parallel per-candidate dossier generation via `run_workflow` (`SIMBAD`, `VizieR`, `arXiv`, `OpenAlex`), and live table inspection in Antigravity's `curated-dataset-viewer`.
- **Phase 6:** Machine-readable candidate catalog (`Gold`, `Silver`, `Uncertain`), reproducible code bundle, Research Note draft, and `citation-checker` + `citation-check-viewer` audit.

## 3. Approved Scope Decisions (2026-12-04)
1. **Host-Star Cohorts:** Query all three faint-host cohorts together in Phase 1 (`White Dwarfs`, `Hot Subdwarfs sdB/sdO`, and `M Dwarfs`), tagged by cohort.
2. **Southern-Sky Rubin Alerts:** Connect a Google Cloud project for **Pitt-Google BigQuery** SQL queries alongside public broker APIs (`Fink`, `ALeRCE`), `TESS`, and `Gaia DR4` epoch photometry.
3. **Target Deliverable:** Aim for a **publishable Research Note + public machine-readable catalog** (and reproducible code/methodology release).

