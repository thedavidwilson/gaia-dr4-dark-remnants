# Archival Public-Spectra & Radial-Velocity Audit (All 54 Vetted Gaia DR4 Candidates)

[← Back to Project Overview](../README.md) · [Science & Theory](SCIENCE-THEORY.md) · [Methodology](METHODOLOGY.md) · [2027 Observing Package](OBSERVING_FOLLOWUP_PACKAGE.md) · [Acronyms](acronyms.md)

**Date:** December 6, 2026  
**Script:** [`scripts/phase7_archival_spectra_check.py`](../scripts/phase7_archival_spectra_check.py)  
**Outputs:** [`results/phase7_archival_spectra_summary.csv`](../results/phase7_archival_spectra_summary.csv), [`data/phase7_archival_spectra_hits.parquet`](../data/phase7_archival_spectra_hits.parquet), [`figures/phase7_archival_rv_confirmation.png`](../figures/phase7_archival_rv_confirmation.png)

---

## 1. Archives Queried Across All 54 Vetted Candidates

| Archive / Survey | Endpoint / Scope | Total Hits |
|---|---|---:|
| **SDSS DR19 (SDSS-I through SDSS-V MWM)** | `allspec`, `SpecObjAll`, `boss_net_boss_visit`, `corv_boss_visit` (WD Balmer RVs), `m_dwarf_type_boss_visit` | 65 |
| **ESO Science Archive (VLT / La Silla)** | `ivoa.ObsCore` (`X-shooter`, `UVES`, `ESPRESSO`, `FORS2`, `MUSE`, `FEROS`, `HARPS`) | 40 |
| **Keck Observatory Archive (KOA)** | `HIRES`, `DEIMOS`, `LRIS`, `ESI`, `NIRES`, `KCWI`, `MOSFIRE`, `NIRSPEC` | 2 |
| **VizieR Surveys & MAST Space Archives** | `LAMOST DR7` (LRS + MRS), `APOGEE DR17`, `GALAH DR3`, `DESI EDR`, `SDSS WD` catalogs, `HST` / `JWST` / `FUSE` | 32 |
| **Gemini Observatory Archive & NOIRLab DESI TAP** | *Unavailable anonymously on 2026-12-06:* `archive.gemini.edu` returned HTTP 403 (login required); `datalab.noirlab.edu` and `ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca` timed out. | — |

**Overall Yield:** **9 of 54** candidates have archival spectra (`45 of 54`, including **all 5 Gold M-dwarf candidates** and the top two massive WDs `6480059498710590208` and `GALEX J0600-2930`, have **zero** archival spectra across the queried public archives).

---

## 2. Independent Spectroscopic Confirmations & Atmospheric Checks

Phase-folding archival radial velocities on each star's **fixed** *Gaia* DR4 astrometric orbit (fitting only systemic velocity $\gamma$ and resolving the $180^\circ$ astrometric node sign ambiguity) yields immediate independent validation on four new *Gaia* DR4 systems:

![Archival RV Confirmations for PG 0812+482 and Gaia DR4 887357148346358656](../figures/phase7_archival_rv_confirmation.png)

### 1. `PG 0812+482` (`Gaia DR4 931348922106072704` — Rank #28 Silver `sdB`, NEW DR4)
- **Orbit Confirmed (`Δχ² = +72.9`, `> 8.5σ`):** Across **17 archival RV epochs** spanning 21 years (`MJD 51868–59653`, 7.8 orbital cycles across SDSS-I, LAMOST DR7, and SDSS-V MWM BOSS), the measured RV semi-amplitude is **`K1_RV = 18.3 ± 2.1 km/s`**, matching the fixed *Gaia* DR4 astrometric prediction **`K1_pred = 17.1 km/s`** within `0.6σ` (`χ²` drops from `96.05` for constant RV to `23.16` for the fixed *Gaia* orbit).
- **Host Mass Ambiguity Broken (`log g = 5.59`):** Thirteen SDSS-V MWM BOSS visits measure median **`Teff = 26,423 K`** and **`log g = 5.59`**, spectroscopically confirming `PG 0812+482` as a canonical **core-helium-burning `sdB` star** (`M1 ≈ 0.45–0.47 M☉`) rather than a low-mass (`0.25 M☉`) stripped proto-WD. This supports the super-Chandrasekhar companion mass **`M2 = 1.43 [1.28, 1.59] M☉`**.

### 2. `Gaia DR4 887357148346358656` (Rank #27 Silver M Dwarf, NEW DR4 — Rescued by `F10`)
- **Orbit Confirmed (`Δχ² = +22.4`, `4.7σ`):** Four LAMOST DR7 LRS epochs (`MJD 55930–57755`) catch the sharp `e = 0.756` periastron peak (`+81.1 ± 11.0 km/s` at phase `0.023` vs. `+23.8 ± 2.8 km/s` at phase `0.367`). The archival RV amplitude **`K1_RV = 38.5 ± 8.0 km/s`** matches the fixed *Gaia* DR4 prediction **`K1_pred = 32.7 km/s`** within `0.7σ` (`χ²` drops from `26.21` to `3.77`).

### 3. `GALEX J161239.1+091548` (`Gaia DR4 4453059858143432960` — Rank #22 Silver WD, NEW DR4 — Rescued by `F10`)
- **Spectroscopic WD Confirmed + Supportive RV Shift (`Δχ² = +4.8`):** Two high-SNR (`22.4` and `26.6`) archival SDSS + BOSS spectra taken 4.0 years apart confirm a pure white dwarf (`STAR:WD` / `STAR:WDhotter`) and show a `-36.5 ± 14.2 km/s` RV shift (`-41.3 ± 11.3` at phase `0.352` to `-77.8 ± 8.6 km/s` at phase `0.068`), aligned in phase and consistent within `1.1σ` with *Gaia* DR4's `K1_pred = 14.2 km/s` (`K1_RV = 26.2 ± 10.7 km/s`).

### 4. `Gaia DR4 4480561186576873856` (Rank #10 Silver WD, NEW DR4, `120 pc`, `M2 = 1.57 M☉`)
- **Massive DA White Dwarf Confirmed (`log g = 8.57`):** Observed by SDSS-V MWM (`mwm_wd`, `MJD 60109`) and fit with the dedicated Balmer-line WD pipeline `corv_boss_visit`, yielding **`Teff = 9,011 K`** and **`log g = 8.57`** (`~0.97 M☉` DA WD), independently corroborating our photometric massive-WD primary (`M1 = 1.06 ± 0.06 M☉`) and providing a first-epoch RV anchor.

### 5. `SDSS J103912.92+173913.4` (`Gaia DR4 3985781052856829440` — Rank #7 Silver WD, NEW DR4, `151 pc`, `M2 = 1.73 M☉`)
- **Direct FITS Inspection Confirms Cool DA White Dwarf (Pipeline `STAR:CV` Label Resolved):** Direct inspection of the archival SDSS Legacy FITS spectrum (`spec-2593-54175-0120.fits`, `MJD 54175`, `SNR = 7.6`) shows clean Balmer absorption (`Hα` `EW = +5.25 ± 0.74 Å`, `Hγ` `EW = +3.59 ± 1.46 Å`), no Balmer or `He I 5876` emission, and a smooth blue-to-red continuum (`4600 Å = 8.12`, `7100 Å = 5.62`, `7500 Å = 5.13 × 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹`) with no red M-dwarf TiO bands. The automated SDSS `STAR:CV` tag reflects a continuum-plus-absorption template match rather than accretion emission, confirming a clean cool DA white dwarf host.

---

## 3. All 9 Archival Matches at a Glance

| Rank | `source_id` | Tier | Cohort | SIMBAD | Archives | Key Finding |
|---:|---|:---|:---|:---|:---|:---|
| 7 | `3985781052856829440` | Silver | `WD` | `SDSS J103912.92+173913.4` | SDSS Legacy, LAMOST | Direct FITS inspection (`spec-2593-54175-0120.fits`, `SNR=7.6`) shows pure Balmer absorption (`Hα EW = +5.25 ± 0.74 Å`), no emission, and no TiO bands — confirming a cool DA WD (`STAR:CV` tag is a continuum-absorption template match; WISE IR excess `+0.69σ`). |
| 10 | `4480561186576873856` | Silver | `WD` | `Gaia DR3 4480561186576873856` | SDSS-V (`mwm_wd` `corv`) | **`Teff = 9,011 K`, `log g = 8.57`** confirms massive DA WD primary + 1st-epoch RV (`-3 ± 23 km/s`). |
| 14 | `4431057530958213504` | Silver | `M_dwarf` | — | LAMOST DR7 LRS | 1 high-SNR (`27.6`) epoch (`MJD 57103`, `RV = -71.9 ± 1.6 km/s`) gives a precise 1st-epoch anchor for this bright `G = 15.19`, `P = 18.0 d` binary. |
| 22 | `4453059858143432960` | Silver | `WD` | `GALEX J161239.1+091548` | SDSS + BOSS | 2 high-SNR WD spectra (`SNR 22–27`), **`ΔRV = -36.5 ± 14.2 km/s`** in phase with *Gaia* DR4 (`Δχ² = +4.8`). |
| 27 | `887357148346358656` | Silver | `M_dwarf` | — | LAMOST DR7 LRS | 4 epochs catch `e = 0.756` periastron spike; **`K1_RV = 38.5 ± 8.0` vs. `32.7 km/s` (`Δχ² = +22.4`)**. |
| 28 | `931348922106072704` | Silver | `sdB` | `PG 0812+482` | SDSS-I, LAMOST, SDSS-V | **17 RV epochs over 21 yr confirm orbit (`K1_RV = 18.3 ± 2.1` vs. `17.1 km/s`, `Δχ² = +72.9`) + `Teff = 26,423 K, log g = 5.59` confirms `0.45 M☉` `sdB`!** |
| 48 | `252329740960393984` | Uncertain | `sdB` | `RL 105` | LAMOST LRS + MRS | 1 high-SNR LRS epoch (`SNR=111.5`, `RV = -33.1 ± 0.3 km/s`); single-night MRS cross-correlation RVs scatter wildly (typical failure mode on hot `sdB` stars). |
| 52 | `3649963989549165440` | Uncertain | `sdB` | `BPS BS 16981-0016` | ESO VLT, Keck ESI, HST STIS | Known Geier+2023 prototype; recovered 45 archival VLT/Keck/HST spectra (validating observatory queries). |
| 54 | `3418150890754354304` | Uncertain | `WD` | `GALEX J052702.5+263818` | LAMOST DR7 LRS | 1 archival LRS spectrum (`58 pc` WD). |
