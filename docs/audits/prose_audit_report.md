# Scientific Prose Audit: Gaia DR4 Dark Remnants

**Scope:** `paper/gaia_dr4_dark_remnants_note.tex`, `paper/gaia_dr4_dark_remnants_note.md`, `paper/rnaas_short_note.tex`, `README.md`, `docs/SCIENCE-THEORY.md`, `docs/METHODOLOGY.md`
**Venue / voice:** OJAp and RNAAS (AAS style), US spelling, first-person plural "we" kept (standard in astronomy, including single-author papers).
**Originals backed up to:** `scratch/prose_audit_originals/`

> [!IMPORTANT]
> The audit turned up **factual errors**, not only style problems. They are corrected in every file where they appeared. Please review them before submission.

## 1. Factual corrections

| # | Issue | Where | Correction |
|---|---|---|---|
| 1 | The papers gave the 6 rejected M-dwarf SB1 orbits as **R² = 0.06–0.29**. The data (`results/phase4_vetted_summary.csv`) give **0.15, 0.25, 0.26, 0.29, 0.41, 0.71**. The value 0.06 came from a different metric (IQR/K1). | tex L48, md L49, METHODOLOGY L68 | Now: five have R² = 0.15–0.41, below the 0.65 cut, and the sixth (R² = 0.71) fails the interquartile-spread test (IQR < 0.45 K1), as the logic in `vetting.py` specifies. |
| 2 | The md paper said M-dwarf eccentricities reach **e = 0.78**. The catalog maximum is **0.88** (`6417299379296056064`). | md L80 | Fixed. |
| 3 | The md paper said that *faintness* maximizes a₀. It is the **low host mass** that does that. | md L24 | Fixed (the tex already had it right). |
| 4 | SCIENCE-THEORY claimed faint hosts boost the wobble by **25–50%**. Using a₀ ∝ M₂(M₁+M₂)^(-2/3) with M₂ = 1.5 M☉, the gain is about **18% (0.45 M☉ sdB), 24% (0.30 M☉ M dwarf), and 32% (0.15 M☉)**. | theory L57 | Now "about 20–25% (about 30% for a 0.15 M☉ M dwarf)". |
| 5 | SCIENCE-THEORY said all remnants, including white dwarfs, come from 8–25 M☉ stars. | theory L9–12 | WDs now come from stars below ~8 M☉; neutron stars from stars above ~8 M☉. |
| 6 | README listed the 4 negative controls as including a "crowded-field blend". The real set is a multimodal orbit, a stripped star with a Be companion, a face-on RVS-mismatch triple, and an eclipsing binary. It also called all 6 positives "confirmed BHs", but Gaia-BHOI-099 is an unconfirmed candidate. | README L52, Mermaid P0 | Fixed. |
| 7 | README called `gemini-decision-1` a "**generative** rubric model", which contradicts the papers ("non-generative"). | README L226 | Fixed. |
| 8 | The md paper still said the repo is "currently private". | md L102 | Updated to public. |
| 9 | The md paper and METHODOLOGY called 5476577876477650944 a "neutron-star benchmark", but its M₂ = 2.68 M☉ places it in the mass gap. | tex L36, md | Now "the Level-2 candidate". |
| 10 | README described the WD systems as "remarkably tight" orbits. They are wide (P = 246–921 d). | README L26 | Now "several of them nearby (83–151 pc)". |
| 11 | A broken Markdown span (`` `9{,}932$ ``) was garbling Stage 2 of the md paper. | md Stage 2 | Fixed. |

## 2. Overclaims softened (no numbers changed)

- **"Brand-new orbital discoveries" became "no previously published orbit."** The DR4 orbits are DPAC products. The accurate claim is that 39 systems have no orbit in DR3 or the literature. (tex L18, L58; md; RNAAS; README; METHODOLOGY)
- **"Closely mirroring the natal supernova kick signature" became "similar to the eccentric orbits of the El-Badry et al. (2024) candidates."** The paper does not test a kick. (md L80; theory §4)
- **Speculative formation stories are now framed as possibilities:** WD-first/NS-second, sdB stable RLOF, and tidal circularization. (md L83; theory §4)
- **"Decisive verification is immediately achievable", "easily resolved", "can decisively distinguish", and "will confirm every orbit's mass with 2–3 spectra"** became "can test" or "can confirm the orbits". (tex L104; md §4; README caveats)
- **"To guarantee full scientific reproducibility and eliminate generative artifacts"** became "We validated the analysis in four ways." The unclear "(0 generative output tokens)" was dropped. (tex L61; md disclosure)
- **"The sole remaining twin-WD alternative" became "the main remaining alternative".** (RNAAS)
- **"Emit zero X-rays and zero visible light" became "little or no X-ray emission".** "Exact dynamical mass" became "dynamical mass, with uncertainty set by…". (theory)

## 3. Style patterns fixed

- **Long chained sentences broken up.** The OJAp abstract went from 7 sentences to 11. The Stage 2–4 paragraphs were each one long sentence chained with "–ing" clauses and are now 3–5 sentences.
- **Jargon verbs replaced:** *unmasked → identified / are inconsistent with*, *mining → selection*, *composing … assigns → combining … we assign*, *locked beforehand → fixed in advance*, *advancing N survivors → leaving N*.
- **Filler removed:** *Crucially, severe bottleneck, flagship, showcase, highlights include, rigorously, completely clean, 100% reproducible, blatantly, eerie, glowing fiercely*, and exclamation marks in the theory guide.
- **Em-dashes cut** in prose (tex 4 → 2; RNAAS 2 → 0). The remaining scanner hits in the Markdown files are table separators (`|---|`).

## 4. Scanner results (before → after)

| File | Flagged words | Mean sentence length | Notes |
|---|---|---|---|
| OJAp `.tex` | 2 → 2* | 56.4 → 37.7 | *Both hits are the `fig:showcase` label and the figure filename |
| OJAp `.md` | 2 → 0 | 30.3 → 25.5 | |
| RNAAS `.tex` | 0 → 0 | 41.9 → 34.1 | em-dashes 2 → 0 |
| README | 2 → 0 | 56.5 → 42.0 | means are inflated by tables |
| SCIENCE-THEORY | 1 → 0 | 30.9 → 25.9 | |
| METHODOLOGY | 0 → 0 | 29.0 → 29.0 | edits were for accuracy |

## 5. Verification

- **Numbers:** Every number removed or added was checked against the originals with a token diff. The only changes are the deliberate corrections in §1, plus small numbers written out as words at the start of sentences.
- **LaTeX:** Braces, `$` delimiters, and environments balance in both `.tex` files. All 10 `\cite` keys resolve in `references.bib`, and every `\ref` has a matching label.
- **RNAAS limits:** The abstract is ~100 words (≤ 150) and the body ~610 words (≤ 1,500).
- **Overleaf bundles:** Both `.zip` files were rebuilt and their `.tex` matches the source byte for byte.
- **Links and tests:** 109/109 local Markdown links resolve, and **24/24 `pytest`** pass.

## 6. Open items

1. **`paper/gaia_dr4_dark_remnants_note.pdf` is now out of date.** It needs recompiling in Overleaf from the updated bundle (no LaTeX is installed locally).
2. The figures were not changed.
3. Re-running the `citation-checker` on the revised wording is recommended, since several claims attributed to El-Badry et al. (2024) and Geier et al. (2023) were reworded.


## 7. Addendum (2026-12-05): citation re-check and PDF recompile

The `citation-checker` was run again on the revised Markdown manuscript (CrossRef/OpenAlex metadata, then claim checks against the full text of all 10 cited papers). The first pass passed 34 of 42 claims; the six claims needing changes were fixed in all manuscripts:

- **Shahaf et al. 2023:** they *applied* astrometric mass-ratio triage (it was introduced by Shahaf et al. 2019); the text no longer says they "introduced" it.
- **Culpan et al. 2022:** no longer cited for the 0.45 M☉ sdB mass, which that catalog does not give. It is now cited only as the hot-subdwarf catalog.
- **Gaia BH21 in `nss_masses`:** the generic 0.65 M☉ mass is now attributed to our own ADQL queries. Gaia Collaboration, Mazeh et al. (2026) are cited only for the missing BH6/BH10 masses.
- **Mann et al. 2019:** intrinsic scatter is ~2%, with total uncertainty ~2–3% that rises above 3% near the edges of the range (the text previously said ~3%).
- **Geier et al. 2023:** they reported one system, not a sample. "Sixfold expansion of the sample" is now "from one confirmed system to six candidates".
- **2143673707068703744:** described as a multimodal orbit, not a scan-angle artifact.

**Final pass:** all 10 references are correct, and 40 of 42 claims are supported. The 2 inconclusive verdicts concern the checker's own paraphrase of Shahaf et al. (2023); the Markdown wording was tightened in response.

**No scientific results changed.** The catalog, data, code, figures, and tests are untouched.

**PDF:** `paper/gaia_dr4_dark_remnants_note.pdf` was recompiled in Overleaf from the final `.tex` (5 pages, 0 errors, 0 warnings) and replaced at the same path. The raw audit outputs are in `docs/audits/citation_audit/`.


---

## Peer-Review Remediation & Prose Verification Pass (2026-12-06)

Following the 14-finding independent peer review (`F01`–`F14`), all code, catalogs, figures, manuscripts, and documentation were updated and re-verified:

- **Scientific & Pipeline Fixes (`F01`–`F12`):**
  - `F01`: Fixed *Gaia* DR4 column-major `correlations` matrix unpacking (`bit_index = 8191, 262143, 127`) with `ValueError` on length mismatch; verified nonzero off-diagonal correlations across 100% of astrometric rows.
  - `F02`: Enabled genuine M-dwarf IR-excess vetting using empirical Pecaut & Mamajek (2013) colors (returning `NaN` when no IR bands exist); caught M-dwarf composite `553311260832133632` at `10.1σ`.
  - `F03`: Replaced host Rømer delay with projected/edge-on dark-companion (pulsar) Rømer delays (`romer_pulsar_proj_sec = a2 sin i / c = 5.5–741.1 s`, `romer_pulsar_edgeon_sec = a2 / c = 15.9–791.4 s`) plus `romer_host_proj_sec = a1 sin i / c = 14.7–1,314.5 s`.
  - `F04`: Added 15% systematic companion-model variance in quadrature and exported model-independent `delta_mag_twin_max` (`+1.39` to `+10.11 mag`, `6.4–7.8σ`).
  - `F05`: Switched dust fallback to true Galactic latitude `|b|` via `astropy.coordinates.SkyCoord` and propagated `ebv_err` into SED `(Teff, R)`.
  - `F06`: Standardized on the `0.007 mas` (`7 μas`) DR4 parallax noise floor (Gaia Collaboration, Mazeh et al. 2026, Sect. 2.1) applied in quadrature to exported `parallax_err_mas`, accurately stating DR4 `tentative_parallax_bias` subtraction.
  - `F07`: Coupled `M1(parallax)` per Monte Carlo draw and added Galactic-disk EDSD distance-prior sensitivity column `m2_edsd_med_msun` (median shift `+0.022 M☉`).
  - `F08`: Scored all 10/10 Calibration Suite controls with `gemini-decision-1` (`2.05–2.96` positive vs. `0.10–0.18` negative `Reject`).
  - `F09`: Replaced analytic WD radius approximation (`12.8%` residual) with 2D bilinear interpolation of the published Montreal Bédard et al. (2020) cooling grid (`data/bedard2020_wd_cooling_grid.csv`, `< 2%` accuracy) and empirical Pecaut & Mamajek (2013) M-dwarf colors.
  - `F10`: Upgraded Phase 2 `JAX` bootstrap to a 2-stage coarse + 3-round `3×3×3` `(f, e, M0)` local zoom up to `e = 0.93` with `0.5 f_top1` subharmonic check, rescuing 9 eccentric/long-period binaries (`45 -> 54` catalog survivors; `48` new in DR4), clarified window-function PDC, and documented the `< 15 d` high-frequency branch.
  - `F11–F12`: Synchronized all inline summary ranges (`K1_pred = 6.0–68.1 km/s`, `a2 sin i / c = 5.5–741.1 s`, `0.25 ± 0.05 M☉` stripped prior), framed Gold #1/#2 as lower-mass-gap / massive-NS boundary candidates, added `catalog_origin` (`100%` main `nss_two_body_orbit`) and `solution_type` columns, and documented near-baseline periods (`22/54` with `P > 1,000 d`, `8/54` with `P > 1,500 d`).
- **Prose & Verification (`F13`–`F14`):**
  - Removed duplicate `.env.example` sentence in `README.md`, renamed `\label{fig:showcase}` -> `\label{fig:cohort_examples}` and `paper_fig2_top_gold_silver_examples.png`.
  - `scan_prose.py` verified **0 flagged words, 0 flagged phrases** across all 6 manuscripts and documentation files (`paper/gaia_dr4_dark_remnants_note.tex`, `paper/gaia_dr4_dark_remnants_note.md`, `paper/rnaas_short_note.tex`, `README.md`, `docs/METHODOLOGY.md`, `docs/SCIENCE-THEORY.md`).
  - Added 6 new physics/data/manuscript regression tests: **30/30 `pytest` pass** offline.
