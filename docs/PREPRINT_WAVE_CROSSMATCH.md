# December 2026 *Gaia* DR4 Preprint-Wave Cross-Match & Prior-Art Audit

[← Back to Project Overview](../README.md) · [Science & Theory](SCIENCE-THEORY.md) · [Methodology](METHODOLOGY.md) · [Archival Spectra](ARCHIVAL_SPECTRA_REPORT.md) · [2027 Observing Package](OBSERVING_FOLLOWUP_PACKAGE.md) · [Acronyms](acronyms.md)

**Audit Date:** December 11, 2026  
**Script:** [`scripts/phase9_preprint_wave_crossmatch.py`](../scripts/phase9_preprint_wave_crossmatch.py)  
**Machine-Readable Table:** [`results/phase9_preprint_crossmatch.csv`](../results/phase9_preprint_crossmatch.csv)  
**Our Public GitHub Baseline Timestamp:** Commit `88ce901` (**2026-12-05 02:24 UTC**) for the initial Phase 6 catalog; commit `e2d6fe4` (**2026-12-06**) for the expanded 54-candidate catalog.

---

## 1. Sources Scanned (`39` External arXiv, Zenodo, and Skydex Records)

We cross-matched all **54 vetted `source_id`s** (plus their SIMBAD names) against full texts, decompressed PDFs, `.zip` bundles, and CSV/Parquet tables across:
- **arXiv (`30` Nov–Dec 2026 *Gaia* DR4 papers):** Including **Nelemans et al. (`arXiv:2611.36976`, 2026-11-27)**, **Gaia Collaboration, Mazeh et al. (`arXiv:2612.04279`, 2026-12-02)**, **Zhao et al. (`arXiv:2612.09075`, 2026-12-05)**, **Qi et al. (`arXiv:2612.09854`, 2026-12-06)**, **Shui et al. (`arXiv:2612.15148`, 2026-12-09)**, **Shahaf et al. (`arXiv:2612.15890`, 2026-12-09)**, and **Rowan et al. (`arXiv:2612.16140`, 2026-12-10)**.
- **Zenodo (`6` Dec 2026 *Gaia* DR4 compact-object records):** **Srivastava (`zenodo:24886963`, 2026-12-06 06:51 UTC)**, **Stahl (`zenodo:24910217`, 2026-12-07)**, **Pinho (`zenodo:24962371`, 2026-12-08)**, **Kumar (`zenodo:24969918`, 2026-12-08)**, **Russell (`zenodo:25017468`, 2026-12-09, 7,441-row all-sky census)**, and **Mathur (`zenodo:25082242`, 2026-12-11)**.
- **Skydex (`71` compact-object listings on `skydex.org/t/compact`):** Including our own published Gold #1 listing [`skydex.org/gaia-dr4-3529448096281322368`](https://skydex.org/gaia-dr4-3529448096281322368) (`David Wilson`, 2026-12-09).

---

## 2. High-Level Breakdown Across All 54 Candidates

| Category | Count | Key Targets & Scientific Takeaway |
|---|---:|---|
| **Completely Unclaimed Everywhere** | **42 / 54 (77.8%)** | Zero matches in any arXiv paper, Zenodo PDF/table, or external Skydex page. Includes **Gold #3, #4, #5**, **WD #1 `6480059498710590208` ($1.90\,M_\odot$)**, **DA WD `4480561186576873856` ($\log g = 8.57$)**, **all 6 new wide `sdB` binaries**, **both rapid-sprint M dwarfs (`4431057530958213504`, `5056681090271987840`)**, and **both archivally RV-confirmed binaries (`PG 0812+482` and `887357148346358656`)**. |
| **Prior arXiv Discoveries (Pre-Dec 4)** | **3 / 54** | `5476577876477650944` (`Gaia-BHOI-099`, Mazeh et al. `arXiv:2612.04279`); plus **both** of Nelemans et al.'s (`arXiv:2611.36976`, Nov 27) WD–NS candidates: **`2909342818326298112`** (`GALEX J0600-2930`, `83.4 pc`, already flagged `DR3 NSS`) and **`332248057157474176`** (`87.3 pc`, Rank #38 Uncertain WD). |
| **Independent Dec 6–11 Zenodo / Skydex Posts (After Our Dec 5 UTC Commit)** | **6 / 54** | `3985781052856829440` (`SDSS J1039+1739`, Srivastava Dec 6 & Pinho Dec 8); `45715567475322496` & `16762089125252736` (Nikhil Vinay Sharma on Skydex Dec 11); plus three Uncertain-tier stars noted in Srivastava/Pinho archive files (`3431656505612377856`, `4744087975990080896`, and known DR3 prototype `3649963989549165440`). |
| **Unfeatured Bulk-Table Rows Only (Not Discussed in Paper Text)** | **3 / 54** | **`3529448096281322368`** (our Gold #1, $2.71\,M_\odot$ — present only in Srivastava's unvetted raw `candidates_v1.csv`, omitted from Srivastava's Gold list and PDF; first vetted and published on Skydex by David Wilson); `4453059858143432960` (raw Srivastava table only); `3418150890754354304` (`58 pc` Uncertain WD in Srivastava/Russell tables and Mathur Table 6). |

**Zero overlap (`0 / 54`)** with Shahaf et al. (`arXiv:2612.15890`), Zhao et al. (`arXiv:2612.09075`), Qi et al. (`arXiv:2612.09854`), Shui et al. (`arXiv:2612.15148`), Rowan et al. (`arXiv:2612.16140`), Stahl (`zenodo:24910217`), and Kumar (`zenodo:24969918`).

---

## 3. Complete Table of All 12 Overlapping Targets

| Rank | *Gaia* DR4 `source_id` | Tier / Cohort | $d$ [pc] | $M_2$ [$M_\odot$] | External Match(es) & Date | Notes / Prior-Art Status |
|---:|:---|:---|---:|---:|:---|:---|
| **1** | `3529448096281322368` | **Gold** `M_dwarf` | 819 | 2.71 | `zenodo:24886963` raw CSV only (Dec 6) | **Unclaimed in any paper text.** Dropped before Srivastava's Gold table/PDF; first vetted here (Dec 5 UTC) and published on Skydex (`David Wilson`, Dec 9). |
| **2** | `5476577876477650944` | **Gold** `M_dwarf` | 210 | 2.68 | `arXiv:2612.04279` (Dec 2) | Known Level-2 `Gaia-BHOI-099` (already credited in our paper). |
| **7** | `3985781052856829440` | Silver `WD` | 151 | 1.73 | `zenodo:24886963` (Dec 6); `zenodo:24962371` (Dec 8) | `SDSS J103912.92+173913.4`: independently featured by Srivastava (using generic `M1=0.65`) and Pinho; our repo committed it Dec 5 UTC and adds direct SDSS FITS DA confirmation. |
| **9** | `2909342818326298112` | Silver `WD` | 83.4 | 1.57 | `arXiv:2611.36976` (Nov 27); Srivastava/Pinho/Russell | `GALEX J060042.6-293040` (already flagged `DR3 NSS`): **1st of Nelemans et al. (2026)'s two WD–NS candidates** — cite Nelemans et al. (2026). |
| **12** | `45715567475322496` | Silver `M_dwarf` | 166 | 1.54 | `skydex:gaia-dr4-45715567475322496` (Dec 11) | Posted independently on Skydex by Nikhil Vinay Sharma on Dec 11 (in our GitHub catalog since Dec 6). |
| **20** | `16762089125252736` | Silver `M_dwarf` | 293 | 1.47 | `skydex:gaia-dr4-16762089125252736` (Dec 11) | Posted independently on Skydex by Nikhil Vinay Sharma on Dec 11 (in our GitHub catalog since Dec 6). |
| **22** | `4453059858143432960` | Silver `WD` | 332 | 1.45 | `zenodo:24886963` raw table only (Dec 6) | `GALEX J161239.1+091548`: not in Srivastava PDF; our repo adds 2-epoch SDSS/BOSS RV shift ($\Delta\chi^2 = +4.8$). |
| **38** | `332248057157474176` | Uncertain `WD` | 87.3 | 1.34 | `arXiv:2611.36976` (Nov 27) | **2nd of Nelemans et al. (2026)'s two WD–NS candidates** — cite Nelemans et al. (2026) and update its novelty tag before submission. |
| **41** | `3431656505612377856` | Uncertain `WD` | 96.7 | 1.33 | `zenodo:24962371` archive text (Dec 8) | Listed in Pinho Wave 6 bundle. |
| **45** | `4744087975990080896` | Uncertain `M_dwarf` | 468 | 1.28 | `zenodo:24886963` archive text (Dec 6) | Listed in Srivastava bundle text. |
| **52** | `3649963989549165440` | Uncertain `sdB` | 729 | 1.24 | `zenodo:24886963` archive text (Dec 6) | Known DR3 prototype `BPS BS 16981-0016` (Geier et al. 2023; already credited). |
| **54** | `3418150890754354304` | Uncertain `WD` | 58.0 | 1.24 | Srivastava/Russell tables; Mathur (`25082242`) Table 6 | `GALEX J052702.5+263818` (`58 pc` WD boundary candidate). |

---

## 4. Recommended Actions Before Zenodo `v1.1.0` & Journal Submission

1. **Add citation to Nelemans et al. (2026, `arXiv:2611.36976`)** in `paper/references.bib` and manuscripts, noting independent recovery of both of their nearby WD–NS candidates (`2909342818326298112` at `83.4 pc` and `332248057157474176` at `87.3 pc`).
2. **Mint the Zenodo DOI (`v1.1.0` GitHub Release) right away** so all **42 completely unclaimed systems**—especially **`PG 0812+482`**, **`887357148346358656`**, **Gold #3–#5**, **`6480059498710590208`**, and **`4480561186576873856`**—carry a permanent, indexed DOI alongside your Dec 5–6 GitHub commit history.
3. **Optionally submit top unclaimed systems to Skydex** (`PG 0812+482`, `887357148346358656`, `900892175138865280`, `6480059498710590208`, `4480561186576873856`) to lock visibility alongside `3529448096281322368`.
