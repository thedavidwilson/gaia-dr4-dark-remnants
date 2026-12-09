# 2027A/2027B Collaborator Observing Follow-Up Package

[← Back to Project Overview](../README.md) · [Science & Theory](SCIENCE-THEORY.md) · [Methodology](METHODOLOGY.md) · [Archival Spectra](ARCHIVAL_SPECTRA_REPORT.md) · [Acronyms](acronyms.md)

**Project:** Hunting Dormant Neutron Stars and Lower-Mass-Gap Black Hole Candidates Around Faint Hosts in ESA *Gaia* DR4  
**Date:** December 6, 2026  
**Scripts:** [`scripts/phase8_build_followup_package.py`](../scripts/phase8_build_followup_package.py), [`scripts/phase8_make_finder_charts.py`](../scripts/phase8_make_finder_charts.py)  
**Machine-Readable Target Lists:**
- **All 54 Vetted Targets (60 columns):** [`results/followup_2027_ephemerides_all54.csv`](../results/followup_2027_ephemerides_all54.csv)
- **Northern / Equatorial Target List (Maunakea `AM < 1.8`, $n = 39$):** [`results/followup_2027_northern_targets.csv`](../results/followup_2027_northern_targets.csv)
- **Southern / Equatorial Target List (Paranal/LCO `AM < 1.8`, $n = 43$):** [`results/followup_2027_southern_targets.csv`](../results/followup_2027_southern_targets.csv)
- **Top 12 Blind-Offset Reference Stars (`J2027.5`):** [`results/followup_top12_offset_stars.csv`](../results/followup_top12_offset_stars.csv)

---

## 1. Executive Summary for Observers

An archival spectroscopic sweep across SDSS DR19/MWM, ESO VLT/La Silla, Keck KOA, LAMOST DR7, APOGEE, GALAH, DESI EDR, and MAST (`HST`/`JWST`/`FUSE`) showed that **45 of our 54 vetted candidates**—including **all 5 Gold M-dwarf candidates** and the top two massive white dwarfs (`6480059498710590208` and `GALEX J060042.6-293040`)—have **zero public archival spectra** ([`docs/ARCHIVAL_SPECTRA_REPORT.md`](ARCHIVAL_SPECTRA_REPORT.md)). At the same time, archival spectra independently confirmed the fixed *Gaia* DR4 astrometric orbits of `PG 0812+482` ($17$ epochs over 21 yr, $\Delta\chi^2 = +72.9$, $\log g = 5.59$) and `887357148346358656` ($4$ LAMOST epochs catching periastron, $\Delta\chi^2 = +22.4$).

This package provides everything needed to schedule **2027A (Feb–Jul)** and **2027B (Aug–Jan)** follow-up immediately:
- **Proper-motion-propagated `J2027.5` coordinates** (propagated `+10.0 yr` from *Gaia* DR4 `J2017.5`; several nearby WDs and M dwarfs move `0.9"–2.6"` relative to `J2000.0`).
- **Exact 2027–2028 radial-velocity extrema (`Ext A` / `Ext B`) and periastron dates** computed from each star's *Gaia* DR4 orbital solution (`period`, `eccentricity`, `t_periastron`, `arg_periastron`). Because astrometry alone leaves a $180^\circ$ ascending-node ambiguity ($\omega$ vs. $\omega + 180^\circ$), observing near **both** `Ext A` and `Ext B` captures the full peak-to-peak swing ($2\,K_{1,\mathrm{pred}}$) regardless of sign.
- **Vectorized `Astropy` night-sky visibility** (astronomical night, Sun altitude $< -18^\circ$, airmass $\le 1.8$ for $\ge 2\,\mathrm{hr/night}$) for **Maunakea** (Keck, Gemini-N, Subaru), **Paranal** (VLT), and **Las Campanas** (Magellan), plus sky access for **MeerKAT**, **FAST**, and **GBT**.
- **`2' × 2'` optical finder charts** with `J2027.5` crosshairs and *Gaia* DR4 bright blind-offset stars (`S1`, `S2`).

![2027-2028 RV Ephemerides and Observatory Visibility Windows for Top 9 Priority Targets](../figures/followup_2027_ephemeris_and_visibility.png)

---

## 2. Program 1: Rapid Proof-of-Concept RV Sprint (3–4 Weeks, Bright Targets)

Two bright, short-period, super-Chandrasekhar Silver M-dwarf binaries can be fully confirmed across a complete orbital cycle in **3–4 weeks** with `5–10 min` exposures on 6–10 m telescopes:

| Rank | Target (`Gaia DR4`) | `J2027.5` RA / Dec | $G$ | $P$ [d] | $e$ | $M_2$ [$M_\odot$] | $K_{1,\mathrm{pred}}$ ($2K_1$) [km/s] | Ephem. $\sigma$ [d] | Best 2027 Window | Recommended Instrument |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|:---|:---|
| **14** | [`4431057530958213504`](../figures/finder_charts/finder_4431057530958213504.png) | `15:43:20.48 +07:43:22.4` | 15.19 | 18.002 | 0.055 | $1.50^{+0.18}_{-0.16}$ | 17.9 (35.8) | ±0.7 | **2027A:** Jan–Aug (N & S) | Keck/HIRES, MAROON-X, or VLT/ESPRESSO (~10 min) |
| **23** | `5056681090271987840` | `03:30:32.40 -29:44:46.7` | 16.28 | 26.313 | 0.428 | $1.45^{+0.17}_{-0.14}$ | **66.4 (132.7)** | ±2.4 | **2027B:** Jul–Feb (S) / Sep–Jan (N) | VLT/X-shooter or Magellan/MagE (~5 min) |

- **`4431057530958213504` (2027A):** Already has one high-S/N (`27.6`) LAMOST first-epoch anchor (`RV = -71.9 ± 1.6 km/s`); four `10 min` spectra spaced every `4–5 d` in spring 2027 cover the full cycle and rule out SB2 lines.
- **`5056681090271987840` (2027B):** Unobserved; predicted peak-to-peak swing is **`132.7 km/s`** in just `26.3 d`, making confirmation trivial in 3–4 `5 min` epochs.

---

## 3. Program 2: Northern & Equatorial Optical/NIR RV Targets (Keck / Gemini-N / Subaru)

Full Northern list (`39` targets with $\ge 2\,\mathrm{hr/night}$ at `AM <= 1.8` from Maunakea): [`results/followup_2027_northern_targets.csv`](../results/followup_2027_northern_targets.csv). Highlighted Priority-1 targets:

| Rank | Target | Tier / Cohort | `J2027.5` RA / Dec | $G$ | $M_2$ [$M_\odot$] | $P$ [d] / $e$ | $2K_1$ [km/s] | Next `Ext A` / `Ext B` UT ($\pm\sigma$) | Maunakea Window | Instrument (~Exp) |
|---:|:---|:---|:---|---:|---:|:---|---:|:---|:---|:---|
| **1** | [`3529448096281322368`](../figures/finder_charts/finder_3529448096281322368.png) | **Gold** `M_dwarf` | `12:47:43.54 -12:07:29.9` | 18.11 | **2.71** | 677.7 / 0.38 | 47.5 | `2028-06-26` / `2027-07-20` (±39 d) | Dec–Jun (N & S) | Keck/DEIMOS or VLT/X-shooter (18 m) |
| **3** | [`900892175138865280`](../figures/finder_charts/finder_900892175138865280.png) | **Gold** `M_dwarf` | `08:17:46.50 +31:12:32.3` | 18.21 | **2.48** | 1221.0 / 0.78 | 68.1 | `2028-11-27` / `2029-09-13` (±57 d) | Oct–May (**N only**) | Keck/DEIMOS 1200G or ESI (19 m) |
| **4** | [`2820326936759269760`](../figures/finder_charts/finder_2820326936759269760.png) | **Gold** `M_dwarf` | `23:41:02.98 +17:29:20.3` | 18.76 | **2.01** | 1047.6 / 0.50 | 30.7 | `2028-03-07` / `2028-09-27` (±41 d) | Jun–Jan (N & S) | Keck/DEIMOS 1200G or LRIS (38 m) |
| **5** | [`3953192181044704896`](../figures/finder_charts/finder_3953192181044704896.png) | **Gold** `M_dwarf` | `12:20:07.97 +21:47:44.2` | 18.41 | **1.99** | 1226.9 / 0.15 | 36.0 | `2029-09-03` / `2028-04-21` (±182 d) | Dec–Jun (N & S) | Keck/DEIMOS 1200G or ESI (23 m) |
| **7** | [`SDSS J1039+1739`](../figures/finder_charts/finder_3985781052856829440.png) | Silver `WD` (DA) | `10:39:13.01 +17:39:13.8` | 19.12 | **1.73** | 719.5 / 0.10 | 48.5 | `2027-11-05` / `2028-10-24` (±33 d) | Nov–Jun (N & S) | Keck/LRIS 1200/7500 (35 m) |
| **10** | [`4480561186576873856`](../figures/finder_charts/finder_4480561186576873856.png) | Silver `WD` (DA) | `18:35:27.60 +10:07:17.5` | 19.10 | **1.57** | 245.7 / 0.38 | 57.1 | **`2027-04-25` / `2027-06-30`** (±16 d) | Mar–Oct (N & S) | Keck/LRIS or VLT/X-shooter (34 m) |
| **12** | `45715567475322496` | Silver `M_dwarf` | `04:14:07.54 +16:35:13.7` | 17.84 | 1.54 | 819.2 / 0.78 | 69.2 | `2028-10-19` / `2029-01-04` (±15 d) | Aug–Mar (N & S) | Keck/DEIMOS 1200G (14 m) |
| **13** | `2882030708973014016` | Silver `WD` | `23:57:18.06 +39:47:38.1` | 19.85 | 1.54 | 272.3 / 0.38 | 58.5 | **`2027-07-29` / `2027-04-10`** (±29 d) | Jun–Jan (**N only**) | Keck/LRIS 1200/7500 (69 m) |

**Scheduling Notes (North):**
- **`4480561186576873856` (`120 pc` massive DA WD, SDSS-V $\log g = 8.57$):** Both RV extrema (`2027-04-25` and `2027-06-30`, separated by 66 days) fall right in peak 2027A visibility—two Keck/LRIS or VLT/X-shooter spectra capture the full **`57.1 km/s`** swing in one semester.
- **Gold #3 (`900892175138865280`, $e = 0.78$):** Take a **2027A baseline spectrum** (`Oct–May` window) to anchor systemic velocity $\gamma$ before the steep **`68.1 km/s`** periastron spike hits in **Nov–Dec 2028**.
- **Uncorroborated `sdB` targets (for $\log g$ + RV):** Six wide `sdB` systems (`G = 13.5–16.6`; see `followup_2027_ephemerides_all54.csv`) still lack a spectroscopic $\log g$ to distinguish a $0.45\,M_\odot$ core-He-burning host from a $0.25\,M_\odot$ stripped pre-WD—each needs only `5–15 min` on a 4–8 m blue spectrograph.

---

## 4. Program 3: Southern Optical/NIR RV Targets (VLT / Magellan / Gemini-S)

Full Southern list (`43` targets with $\ge 2\,\mathrm{hr/night}$ at `AM <= 1.8` from Paranal/LCO): [`results/followup_2027_southern_targets.csv`](../results/followup_2027_southern_targets.csv). Highlighted Priority-1 targets:

| Rank | Target | Tier / Cohort | `J2027.5` RA / Dec | $G$ | $M_2$ [$M_\odot$] | $P$ [d] / $e$ | $2K_1$ [km/s] | Next `Ext A` / `Ext B` UT ($\pm\sigma$) | Paranal Window | Instrument (~Exp) |
|---:|:---|:---|:---|---:|---:|:---|---:|:---|:---|:---|
| **1** | [`3529448096281322368`](../figures/finder_charts/finder_3529448096281322368.png) | **Gold** `M_dwarf` | `12:47:43.54 -12:07:29.9` | 18.11 | **2.71** | 677.7 / 0.38 | 47.5 | `2028-06-26` / **`2027-07-20`** (±39 d) | Jan–Jul (N & S) | VLT/X-shooter or Magellan/MagE (18 m) |
| **2** | [`5476577876477650944`](../figures/finder_charts/finder_5476577876477650944.png) | **Gold** `M_dwarf` (`BHOI-099`) | `06:17:56.04 -64:52:24.6` | 19.08 | **2.68** | 101.2 / 0.28 | **72.1** | **`2027-04-03` / `2027-01-24`** (±16 d) | Sep–Apr (**S only**) | VLT/X-shooter or Gemini-S/GMOS (52 m) |
| **6** | [`6480059498710590208`](../figures/finder_charts/finder_6480059498710590208.png) | Silver `WD` | `21:05:52.36 -47:18:24.0` | 20.42 | **1.90** | 1672.2 / 0.52 | 34.8 | `2029-07-02` / `2030-05-10` (±384 d) | Apr–Nov (**S only**) | VLT/X-shooter or FORS2 1200R (90 m) |
| **8** | [`4653340226178841600`](../figures/finder_charts/finder_4653340226178841600.png) | Silver `M_dwarf` | `04:37:03.85 -71:08:24.9` | 17.84 | **1.61** | 109.0 / 0.50 | **101.2** | **`2027-04-01` / `2027-01-08`** (±14 d) | Aug–Mar (**S only**) | VLT/X-shooter or Magellan/MagE (14 m) |
| **9** | [`GALEX J0600-2930`](../figures/finder_charts/finder_2909342818326298112.png) | Silver `WD` (`83.4 pc`) | `06:00:42.69 -29:30:42.5` | 18.38 | **1.57** | 920.8 / 0.06 | 34.2 | **`2027-12-05`** / `2029-03-12` (**±5.4 d**) | Aug–Apr (N & S) | VLT/X-shooter or FORS2 1200R (18 m) |
| **11** | `4048287567348219776` | Silver `M_dwarf` | `18:34:28.28 -29:06:19.7` | 18.26 | 1.56 | 1309.4 / 0.67 | 24.7 | `2028-07-13` / `2030-01-30` (±42 d) | Mar–Oct (N & S) | VLT/X-shooter or Magellan/MagE (20 m) |
| **15** | `4726258776470152576` | Silver `M_dwarf` | `02:39:27.78 -59:17:41.7` | 18.56 | 1.50 | 825.9 / 0.58 | 51.0 | `2028-03-06` / **`2027-07-06`** (±74 d) | Jun–Feb (**S only**) | VLT/X-shooter or Gemini-S/GMOS (32 m) |
| **29** | `6417299379296056064` | Silver `M_dwarf` | `19:39:35.33 -70:51:48.4` | 18.39 | 1.42 | 1227.1 / **0.88** | 45.3 | `2028-05-08` / `2027-12-30` (±58 d) | Apr–Oct (**S only**) | VLT/X-shooter or Magellan/MagE (23 m) |

**Scheduling Notes (South):**
- **Immediate Q1 2027 Southern Pair (`5476577876477650944` & `4653340226178841600`):** Both are far-South (`Dec = -65°`, `-71°`), both have `P ≈ 101–109 d`, and **both** hit opposite RV extrema in **January and early April 2027** (`72.1 km/s` and `101.2 km/s` swings!). Three VLT/X-shooter epochs between Jan and Apr 2027 confirm both systems simultaneously.
- **`GALEX J060042.6-293040` (`83.4 pc`, $a_0 = 18.99\,\mathrm{mas}$):** Because it was already tracked in *Gaia* DR3 + DR4, its ephemeris is locked to **$\pm 5.4\,\mathrm{d}$**—an epoch in **Nov–Dec 2027** catches exact quadrature (`2027-12-05`).
- **`6480059498710590208` (`209 pc`, $M_1 = 1.23\,M_\odot$, $M_2 = 1.90\,M_\odot$, $G = 20.42$):** First-epoch VLT/FORS2 or X-shooter spectroscopy in **Apr–Nov 2027** confirms the DA/DB/DC WD atmospheric type (essential to verify whether Balmer lines are present for multi-year RV monitoring).

---

## 5. Program 4 & 5: Radio Pulsar Searches & *HST* Far-UV Double-WD Tests

Because astrometry constrains total dark mass $M_2$, two complementary non-RV tests directly break the remaining **close double-WD inner-binary** degeneracy:

1. **Targeted Radio Pulsar Searches (`MeerKAT`, `FAST`, `GBT`):**
   - Detached faint-host binaries lack dense O/B/red-giant stellar winds that scatter or eclipse radio pulses, and our 54 targets lie at $58\text{--}1{,}874\,\mathrm{pc}$ (11 WD systems within `58–454 pc`, giving low dispersion measures).
   - Predicted projected dark-companion (pulsar) Rømer delays span $a_2 \sin i / c = 5.5\text{--}741.1\,\mathrm{s}$ (edge-on $15.9\text{--}791.4\,\mathrm{s}$), computed exactly via $a_2 = a_1 (M_1 / M_2)$ in [`results/followup_2027_ephemerides_all54.csv`](../results/followup_2027_ephemerides_all54.csv).
   - **Top Radio Targets:**
     - **FAST / GBT / MeerKAT (Equatorial & North):** `3529448096281322368` ($a_2 \sin i / c = 138.4\,\mathrm{s}$), `SDSS J1039+1739` (`151 pc`, $226.5\,\mathrm{s}$), `4480561186576873856` (`120 pc`, $201.5\,\mathrm{s}$), `4431057530958213504` (`194 pc`, $5.5\,\mathrm{s}$), `PG 0812+482` ($247.5\,\mathrm{s}$, **RV-confirmed**), `887357148346358656` (`294 pc`, $218.2\,\mathrm{s}$, **RV-confirmed**).
     - **MeerKAT (Deep South):** `GALEX J0600-2930` (`83.4 pc`, $422.3\,\mathrm{s}$), `6480059498710590208` (`209 pc`, $741.1\,\mathrm{s}$), `5476577876477650944` (`210 pc`, $10.8\,\mathrm{s}$), `4653340226178841600` (`427 pc`, $63.2\,\mathrm{s}$).
2. ***HST* Far-UV Imaging / Spectroscopy (`WFC3/UVIS` F225W or `COS`):**
   - For the **5 Gold M dwarfs** (`210–885 pc`) and nearby **super-Chandrasekhar WDs** (`GALEX J0600-2930` at `83.4 pc`, `4480561186576873856` at `120 pc`, `SDSS J1039+1739` at `151 pc`, `6480059498710590208` at `209 pc`), a single-orbit *HST* FUV exposure detects or excludes any warm ($T_{\mathrm{eff}} \gtrsim 9{,}000\text{--}12{,}000\,\mathrm{K}$) inner white dwarf pair hiding inside the astrometric companion mass.

---

## 6. Top 12 Priority Optical Finder Charts (`2' × 2'`, `J2027.5`)

Each chart below shows a calibrated `2' × 2'` deep optical cutout (`Pan-STARRS1 i`, `Legacy Survey DR10 i`, or `DSS2 Red`, North up / East left), an open red crosshair at the exact proper-motion-propagated **`J2027.5`** position, and blue circles marking up to two bright *Gaia* DR4 blind-offset stars (`S1`, `S2`) with arcsecond `(ΔRA_E, ΔDec_N)` offsets (`Offset Star -> Target`) listed on every individual chart and in [`results/followup_top12_offset_stars.csv`](../results/followup_top12_offset_stars.csv).

![Top 12 Priority Target Optical Finder Chart Mosaic](../figures/followup_top12_finder_mosaic.png)

**Direct Links to High-Resolution Individual Finder Charts:**
1. [#1 Gold M Dwarf `3529448096281322368`](../figures/finder_charts/finder_3529448096281322368.png)
2. [#2 Gold M Dwarf `5476577876477650944` (`Gaia-BHOI-099`)](../figures/finder_charts/finder_5476577876477650944.png)
3. [#3 Gold M Dwarf `900892175138865280`](../figures/finder_charts/finder_900892175138865280.png)
4. [#4 Gold M Dwarf `2820326936759269760`](../figures/finder_charts/finder_2820326936759269760.png)
5. [#5 Gold M Dwarf `3953192181044704896`](../figures/finder_charts/finder_3953192181044704896.png)
6. [#6 Silver WD `6480059498710590208`](../figures/finder_charts/finder_6480059498710590208.png)
7. [#7 Silver DA WD `SDSS J103912.92+173913.4` (`3985781052856829440`)](../figures/finder_charts/finder_3985781052856829440.png)
8. [#8 Silver M Dwarf `4653340226178841600`](../figures/finder_charts/finder_4653340226178841600.png)
9. [#9 Silver WD `GALEX J060042.6-293040` (`2909342818326298112`)](../figures/finder_charts/finder_2909342818326298112.png)
10. [#10 Silver DA WD `4480561186576873856`](../figures/finder_charts/finder_4480561186576873856.png)
11. [#14 Silver M Dwarf `4431057530958213504` (18-d Sprint)](../figures/finder_charts/finder_4431057530958213504.png)
12. [#28 Silver `sdB` `PG 0812+482` (`931348922106072704`)](../figures/finder_charts/finder_931348922106072704.png)
