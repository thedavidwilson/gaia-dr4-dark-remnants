# Gaia DR4 Dark Remnants (Track A)

Hunting dormant neutron stars (`1.35–2.5 M☉`) and lower-mass-gap black holes (`2.5–5.0 M☉`) orbiting white dwarfs (WDs), hot subdwarfs (`sdB/sdO`), and low-mass M dwarfs in **ESA Gaia Data Release 4**.

## Quick Links
- **Research Plan:** `docs/RESEARCH-PLAN.md`
- **Project Rules & Scientific Standards:** `AGENTS.md`
- **Gaia DR4 Schema Summary:** `docs/gaia_dr4_schema_summary.json`

## Laptop Hardware Target
- **CPU:** 22 logical threads (`x86_64` Windows) — vectorized CPU `JAX` execution
- **RAM:** 68 GB physical memory
- **Storage:** `3.8 MB` offline-ready Apache Parquet cache in `data/` (included in repo for instant offline reproduction & `pytest` execution)
- **Python Manager:** `uv` (`Python 3.12`)

## Reproducing Phase 0

```powershell
# 1. Install locked Python 3.12 environment
uv sync

# 2. Fetch live Gaia DR4 table schemas + 126-row official BH reference table
uv run python scripts/phase0_fetch_schema_and_bh.py

# 3. Build 10-star Ground-Truth Calibration Suite from live Gaia DR4 tables
uv run python scripts/phase0_build_calibration_suite.py

# 4. Run Phase 1 server-side ADQL candidate mining + overview plot
uv run python scripts/phase1_mine_candidates.py
uv run python scripts/phase1_plot_overview.py

# 5. Run Phase 2 DataLink epoch-astrometry fetch + 22-thread JAX 500x bootstrap vetting
uv run python scripts/phase2_fetch_epoch_astrometry.py
uv run python scripts/phase2_run_bootstrap_vetting.py

# 6. Run Phase 3 multi-wavelength UV-IR SED fetch + M1/M2 covariance & SED vetting
uv run python scripts/phase3_fetch_sed_photometry.py
uv run python scripts/phase3_run_sed_vetting.py

# 7. Run Phase 4 multi-domain time-series/RVS/Rubin/X-ray fetch + vetting
uv run python scripts/phase4_fetch_multidomain.py
uv run python scripts/phase4_run_timedomain_vetting.py

# 8. Run Phase 5 6-panel vetting sheets, literature novelty sweep & gemini-decision-1 triage
uv run python scripts/phase5_generate_vetting_sheets.py
uv run python scripts/phase5_literature_novelty_sweep.py
uv run python scripts/phase5_run_gemini_decisions.py

# 9. Export Phase 6 VO-compliant catalog (FITS, VOTable, CSV, Parquet) & publication figures
uv run python scripts/phase6_export_catalog.py
uv run python scripts/phase6_make_paper_figures.py

# 10. Run automated physics, cohort, archive, JAX bootstrap, SED, time-domain, triage & VO catalog tests
uv run pytest -v
```

Or run the entire end-to-end pipeline in one click on Windows PowerShell:
```powershell
.\reproduce_all.ps1
```

## Key Outputs
- **Machine-Readable Catalog (`45` vetted systems, `50` columns):**
  - `results/gaia_dr4_dark_remnants_catalog.fits` (FITS Binary Table)
  - `results/gaia_dr4_dark_remnants_catalog.vot` (IVOA VOTable 1.4 XML)
  - `results/gaia_dr4_dark_remnants_catalog.csv` (UTF-8 CSV)
  - `results/gaia_dr4_dark_remnants_catalog.parquet` (Apache Parquet)
  - `docs/CATALOG_SCHEMA.md` (Column-by-column IVOA UCD & unit dictionary)
- **Research Note Manuscript:**
  - `paper/gaia_dr4_dark_remnants_note.md` (Markdown Research Note)
  - `paper/gaia_dr4_dark_remnants_note.tex` & `paper/references.bib` (LaTeX + BibTeX)
- **6-Panel Diagnostic Vetting Sheets:** `figures/vetting_sheets/` (`51` PNG sheets)

## Pipeline Status
- [x] **Phase 0:** Environment & 10-Star Ground-Truth Calibration Suite (`BH21`, `BH6`, `BH10`, `BH11`, `BH4`, `5476577876477650944`, and Appendix A/B + stripped-star + eclipsing impostors)
- [x] **Phase 1:** Server-Side ESA Gaia DR4 ADQL Archive Mining (`WD`, `sdB`, and `M-dwarf` cohorts)
- [x] **Phase 2:** Raw Transit Astrometry & 500x `JAX` Bootstrap Reliability Gate
- [x] **Phase 3:** Host Mass (`M1`), Dark-Companion Mass (`M2`) & Multi-Wavelength SED Vetting
- [x] **Phase 4:** Time-Domain Light Curves (`Gaia`, `TESS`, `ZTF`, `Rubin` brokers), RVS & X-Ray Vetting
- [x] **Phase 5:** `gemini-decision-1` Rubric Triage, Parallel Literature Dossiers & Curated Dataset Viewer
- [x] **Phase 6:** Machine-Readable Catalog, Research Note & `citation-checker` Audit

## License
- **Pipeline Code (`src/`, `scripts/`, `tests/`):** MIT License
- **Catalog Tables (`results/`), Figures (`figures/`), and Documentation (`docs/`):** CC-BY-4.0
