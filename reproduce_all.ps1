<#
.SYNOPSIS
End-to-end 1-click reproducibility runner for the ESA Gaia DR4 Faint-Host Dark Remnants (Track A) pipeline.
#>
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

Write-Host "=== 0. Syncing locked Python 3.12 environment ==="
uv sync

Write-Host "=== Phase 0: Ground-Truth Calibration Suite ==="
uv run python scripts/phase0_fetch_schema_and_bh.py
uv run python scripts/phase0_build_calibration_suite.py

Write-Host "=== Phase 1: Server-Side ESA Gaia DR4 ADQL Mining ==="
uv run python scripts/phase1_mine_candidates.py
uv run python scripts/phase1_plot_overview.py

Write-Host "=== Phase 2: Raw FOV Transit Astrometry & 500x JAX Bootstrap ==="
uv run python scripts/phase2_fetch_epoch_astrometry.py
uv run python scripts/phase2_run_bootstrap_vetting.py

Write-Host "=== Phase 3: 15-Band UV-IR SED & Full-Covariance M1/M2 Vetting ==="
uv run python scripts/phase3_fetch_sed_photometry.py
uv run python scripts/phase3_run_sed_vetting.py

Write-Host "=== Phase 4: Single-Epoch RVS, Rubin/ZTF/TESS Light Curves & X-Ray ==="
uv run python scripts/phase4_fetch_multidomain.py
uv run python scripts/phase4_run_timedomain_vetting.py

Write-Host "=== Phase 5: 6-Panel Vetting Sheets, Novelty Sweep & gemini-decision-1 Triage ==="
uv run python scripts/phase5_generate_vetting_sheets.py
uv run python scripts/phase5_literature_novelty_sweep.py
uv run python scripts/phase5_run_gemini_decisions.py

Write-Host "=== Phase 6: VO-Compliant Catalog (FITS/VOTable/CSV/Parquet) & Publication Figures ==="
uv run python scripts/phase6_export_catalog.py
uv run python scripts/phase6_make_paper_figures.py

Write-Host "=== Phase 7: Archival Public-Spectra & Radial-Velocity Audit ==="
uv run python scripts/phase7_archival_spectra_check.py
uv run python scripts/phase7_plot_archival_confirmations.py

Write-Host "=== Phase 8: 2027A/2027B Collaborator Observing Follow-Up Package & Finder Charts ==="
uv run python scripts/phase8_build_followup_package.py
uv run python scripts/phase8_make_finder_charts.py

Write-Host "=== Running Full Automated Test Suite (33 pytest checks) ==="
uv run pytest -v
