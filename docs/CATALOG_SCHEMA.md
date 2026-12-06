# Machine-Readable Catalog Schema (`gaia_dr4_dark_remnants_catalog`)

Available in four synchronized formats under `results/`:
- `gaia_dr4_dark_remnants_catalog.fits` (FITS Binary Table with units & descriptions)
- `gaia_dr4_dark_remnants_catalog.vot` (IVOA VOTable 1.4 XML with UCDs for TOPCAT / Aladin)
- `gaia_dr4_dark_remnants_catalog.csv` (UTF-8 CSV)
- `gaia_dr4_dark_remnants_catalog.parquet` (Apache Parquet)

| # | Column | Unit | IVOA UCD | Description |
|---:|:---|:---|:---|:---|
| 1 | `catalog_rank` | `-` | `meta.id;meta.number` | Catalog priority rank sorted by Tier then median M2 |
| 2 | `source_id` | `-` | `meta.id;meta.main` | ESA Gaia DR4 unique 64-bit source identifier |
| 3 | `final_catalog_tier` | `-` | `meta.code.qual` | Final Track A catalog tier (Gold, Silver, Uncertain) |
| 4 | `discovery_status` | `-` | `meta.note` | Novelty status vs. Gaia DR3 NSS and Gaia DR4 BHOI tables |
| 5 | `catalog_origin` | `-` | `meta.dataset` | Gaia DR4 source table (nss_two_body_orbit vs. nss_two_body_orbit_supp) |
| 6 | `solution_type` | `-` | `meta.code.class` | Gaia DR4 NSS orbital solution type (Orbital or OrbitalAlternative) |
| 7 | `cohort` | `-` | `src.class` | Faint luminous host cohort (M_dwarf, WD, sdB) |
| 8 | `remnant_regime` | `-` | `src.class` | Inferred dark companion mass regime |
| 9 | `ra_deg` | `deg` | `pos.eq.ra;meta.main` | Gaia DR4 barycentric right ascension (ICRS, J2017.5) |
| 10 | `dec_deg` | `deg` | `pos.eq.dec;meta.main` | Gaia DR4 barycentric declination (ICRS, J2017.5) |
| 11 | `ra_hms` | `-` | `pos.eq.ra` | ICRS right ascension sexagesimal string (HH:MM:SS.ss) |
| 12 | `dec_dms` | `-` | `pos.eq.dec` | ICRS declination sexagesimal string (+DD:MM:SS.s) |
| 13 | `parallax_corr_mas` | `mas` | `pos.parallax.trig` | Zero-point-corrected astrometric binary parallax (DR4 tentative_parallax_bias subtracted) |
| 14 | `parallax_err_mas` | `mas` | `stat.error;pos.parallax.trig` | Total parallax uncertainty including 0.007 mas (7 uas) DR4 systematic floor in quadrature |
| 15 | `distance_pc` | `pc` | `pos.distance` | Inferred heliocentric distance (1000 / parallax_corr_mas) |
| 16 | `phot_g_mag` | `mag` | `phot.mag;em.opt` | Gaia DR4 mean G-band apparent magnitude |
| 17 | `bp_rp_0_mag` | `mag` | `phot.color;em.opt` | Dereddened Gaia DR4 (BP - RP)_0 intrinsic color |
| 18 | `abs_g_0_mag` | `mag` | `phys.magAbs;em.opt` | Dereddened absolute G-band magnitude M_{G,0} |
| 19 | `period_d` | `d` | `time.period` | Astrometric orbital period P |
| 20 | `period_err_d` | `d` | `stat.error;time.period` | Formal 1-sigma uncertainty on orbital period |
| 21 | `semi_major_axis_mas` | `mas` | `phys.angSize.smajAxis` | Photocenter angular semi-major axis a0 |
| 22 | `semi_major_axis_err_mas` | `mas` | `stat.error;phys.angSize.smajAxis` | Formal 1-sigma uncertainty on a0 |
| 23 | `eccentricity` | `-` | `src.orbital.eccentricity` | Orbital eccentricity e |
| 24 | `eccentricity_err` | `-` | `stat.error;src.orbital.eccentricity` | Formal 1-sigma uncertainty on eccentricity |
| 25 | `inclination_deg` | `deg` | `src.orbital.inclination` | Orbital inclination i derived from Thiele-Innes elements |
| 26 | `significance` | `-` | `stat.snr` | Gaia DR4 NSS astrometric orbital significance (a0 / sigma_a0) |
| 27 | `tuwe` | `-` | `stat.fit.goodness` | Two-body Unit Weight Error goodness-of-fit metric |
| 28 | `n_fov_transits` | `-` | `meta.number` | Number of clean Gaia DR4 FOV along-scan transits analyzed |
| 29 | `boot_unimodal_frac` | `-` | `stat.probability` | Fraction of 500 blind JAX bootstrap resamples within 15% of P |
| 30 | `boot_p_med_d` | `d` | `time.period;stat.median` | Median period across 500 blind JAX bootstrap resamples |
| 31 | `boot_a0_med_mas` | `mas` | `phys.angSize.smajAxis;stat.median` | Median semi-major axis across 500 blind JAX bootstrap resamples |
| 32 | `pdc_pvalue` | `-` | `stat.fit.goodness` | Circular phase vs. scan-angle (2*psi) window-function PDC permutation p-value |
| 33 | `m1_sed_msun` | `solMass` | `phys.mass` | Adopted host star mass M1 from UV-IR SED / empirical relations |
| 34 | `m1_sed_err_msun` | `solMass` | `stat.error;phys.mass` | 1-sigma uncertainty on host star mass M1 |
| 35 | `m1_method` | `-` | `meta.note` | Physical calibration method used for host mass M1 |
| 36 | `fm_cov_med_msun` | `solMass` | `phys.mass` | Full-covariance astrometric mass function median f(M) |
| 37 | `m2_med_msun` | `solMass` | `phys.mass` | Full-covariance dark companion mass median M2 (zero-light) |
| 38 | `m2_p16_msun` | `solMass` | `phys.mass;stat.min` | 16th percentile of dark companion mass posterior M2 |
| 39 | `m2_p84_msun` | `solMass` | `phys.mass;stat.max` | 84th percentile of dark companion mass posterior M2 |
| 40 | `prob_m2_gt_1p38` | `-` | `stat.probability` | Posterior probability P(M2 >= 1.38 Msun) above Chandrasekhar limit |
| 41 | `prob_m2_gt_2p50` | `-` | `stat.probability` | Posterior probability P(M2 >= 2.50 Msun) in BH mass-gap regime |
| 42 | `m2_edsd_med_msun` | `solMass` | `phys.mass` | EDSD Galactic-disk distance-prior sensitivity median M2 |
| 43 | `n_sed_bands` | `-` | `meta.number` | Number of detected UV-optical-IR SED bands (out of 15) |
| 44 | `delta_mag_twin_max` | `mag` | `phot.mag;arith.diff` | Maximum magnitude deficit 2.5 log10(F_twin / F_obs) ruling out twin-MS companion |
| 45 | `twin_ms_excess_sigma` | `-` | `stat.snr` | Model-variance-bounded rejection significance against a luminous twin-MS (M2/2 + M2/2) model |
| 46 | `ir_excess_sigma` | `-` | `stat.snr` | Maximum infrared excess significance above single-host photosphere (NaN if no IR bands) |
| 47 | `k1_pred_kms` | `km / s` | `spect.dopplerVeloc` | Predicted host RV semi-amplitude K1 using Gaia orbital inclination |
| 48 | `k1_edgeon_max_kms` | `km / s` | `spect.dopplerVeloc;stat.max` | Maximum edge-on (sin i = 1) host RV semi-amplitude K1_max |
| 49 | `romer_pulsar_proj_sec` | `s` | `time.interval` | Projected dark-companion (pulsar) Rømer delay a2 * sin(i) / c |
| 50 | `romer_pulsar_edgeon_sec` | `s` | `time.interval;stat.max` | Edge-on dark-companion (pulsar) Rømer delay a2 / c |
| 51 | `romer_host_proj_sec` | `s` | `time.interval` | Projected luminous-host Rømer delay a1 * sin(i) / c (for pulsating WD/sdB timing) |
| 52 | `rel_sep_mas` | `mas` | `pos.angDistance` | Estimated total sky-projected binary semi-major axis a_rel |
| 53 | `gd1_quality_score` | `-` | `stat.fit.param` | Calibrated multimodal gemini-decision-1 rubric score [0-3] |
| 54 | `gd1_score_confidence` | `-` | `stat.probability` | Calibrated confidence of gemini-decision-1 rubric score |
| 55 | `simbad_main_id` | `-` | `meta.id.cross` | Cross-matched SIMBAD primary identifier (if known) |
| 56 | `recommended_spectrograph` | `-` | `meta.note` | Recommended optical/NIR spectroscopic follow-up facility |
