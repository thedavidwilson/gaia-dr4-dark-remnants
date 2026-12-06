"""Automated tests for Phase 6 VO-compliant catalog exports (FITS, VOTable, CSV, Parquet),
follow-up spectroscopy/timing predictions, Zenodo/CITATION metadata, and Research Note files.
"""

from __future__ import annotations

import json
from pathlib import Path
from astropy.io.votable import parse_single_table
from astropy.table import Table
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
DOCS_DIR = ROOT / "docs"
PAPER_DIR = ROOT / "paper"
FIG_DIR = ROOT / "figures"


def test_vo_catalog_formats_synchronized_and_valid() -> None:
    csv_df = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    pq_df = pd.read_parquet(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.parquet")
    fits_tab = Table.read(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.fits", format="fits")
    vot_tab = parse_single_table(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.vot").to_table()

    assert len(csv_df) == 54
    assert len(pq_df) == 54
    assert len(fits_tab) == 54
    assert len(vot_tab) == 54
    assert len(csv_df.columns) == 56

    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), pq_df["source_id"].to_numpy(dtype=np.int64))
    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), np.asarray(fits_tab["source_id"], dtype=np.int64))
    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), np.asarray(vot_tab["source_id"], dtype=np.int64))

    # Physical sanity checks on follow-up predictions (F03, F04, F06, F12)
    assert (csv_df["k1_pred_kms"] > 0.0).all()
    assert (csv_df["k1_pred_kms"] <= csv_df["k1_edgeon_max_kms"] + 1e-6).all()
    assert (csv_df["romer_pulsar_proj_sec"] > 0.0).all()
    assert (csv_df["romer_pulsar_proj_sec"] <= csv_df["romer_pulsar_edgeon_sec"] + 0.15).all()
    assert (csv_df["rel_sep_mas"] >= csv_df["semi_major_axis_mas"] - 1e-6).all()
    assert set(csv_df["catalog_origin"].unique()) <= {"nss_two_body_orbit", "nss_two_body_orbit_supp"}
    assert set(csv_df["solution_type"].unique()) <= {"Orbital", "OrbitalAlternative"}

    # F03 regression: pulsar Romer delay / host Romer delay == M1 / M2
    ratio_obs = csv_df["romer_pulsar_proj_sec"] / csv_df["romer_host_proj_sec"]
    ratio_exp = csv_df["m1_sed_msun"] / csv_df["m2_med_msun"]
    np.testing.assert_allclose(ratio_obs, ratio_exp, rtol=0.02, atol=0.01)

    # F06 regression: exported parallax_err_mas includes 0.007 mas systematic floor in quadrature
    from dark_remnants.physics import PARALLAX_BIAS_NOISE_MAS
    p5_df = pd.read_parquet(ROOT / "data" / "phase5_triage_catalog.parquet").set_index("source_id")
    raw_err = p5_df.loc[csv_df["source_id"].to_numpy(dtype=np.int64), "parallax_err_mas"].to_numpy(dtype=float)
    exp_err = np.round(np.hypot(raw_err, PARALLAX_BIAS_NOISE_MAS), 4)
    np.testing.assert_allclose(csv_df["parallax_err_mas"].to_numpy(dtype=float), exp_err, atol=1e-4)

    # F02 regression: M dwarfs must carry genuine (non-hardcoded-zero) IR excess evaluations
    md_ir = csv_df[csv_df["cohort"] == "M_dwarf"]["ir_excess_sigma"]
    assert md_ir.notna().all()
    assert (md_ir != 0.0).all()


def test_publication_assets_and_metadata_exist() -> None:
    assert (DOCS_DIR / "CATALOG_SCHEMA.md").exists()
    assert (ROOT / "CITATION.cff").exists()
    assert (ROOT / ".zenodo.json").exists()
    assert (ROOT / "reproduce_all.ps1").exists()

    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert zenodo["license"] == "CC-BY-4.0"

    assert (FIG_DIR / "paper_fig1_discovery_funnel_and_orbits.png").stat().st_size > 80_000
    assert (FIG_DIR / "paper_fig2_top_gold_silver_examples.png").stat().st_size > 100_000
    assert (PAPER_DIR / "gaia_dr4_dark_remnants_note.md").stat().st_size > 8_000
    assert (PAPER_DIR / "gaia_dr4_dark_remnants_note.tex").stat().st_size > 4_000
    assert (PAPER_DIR / "references.bib").stat().st_size > 1_500


def test_f11_manuscript_matches_exported_catalog() -> None:
    """F11 regression: verify key summary counts and physical ranges in manuscripts match the exported CSV."""
    cat = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    gs = cat[cat["final_catalog_tier"].isin(["Gold", "Silver"])]

    k1_all_lo = f"{cat['k1_pred_kms'].min():.1f}"
    k1_all_hi = f"{cat['k1_pred_kms'].max():.1f}"
    k1_gs_hi = f"{gs['k1_pred_kms'].max():.1f}"
    rom_lo = f"{cat['romer_pulsar_proj_sec'].min():.1f}"
    rom_hi = f"{cat['romer_pulsar_proj_sec'].max():.1f}"
    n_tot = str(len(cat))
    n_new = str(int((cat["discovery_status"] == "NEW_GaiaDR4_Discovery").sum()))
    n_gs = str(len(gs))
    n_md = str(int((cat["cohort"] == "M_dwarf").sum()))
    n_wd = str(int((cat["cohort"] == "WD").sum()))
    n_sdb = str(int((cat["cohort"] == "sdB").sum()))

    for path in (
        PAPER_DIR / "gaia_dr4_dark_remnants_note.tex",
        PAPER_DIR / "gaia_dr4_dark_remnants_note.md",
        PAPER_DIR / "rnaas_short_note.tex",
    ):
        text = path.read_text(encoding="utf-8")
        assert n_tot in text, f"Total count {n_tot} missing from {path.name}"
        assert n_new in text, f"New DR4 count {n_new} missing from {path.name}"
        assert n_gs in text, f"Gold+Silver count {n_gs} missing from {path.name}"
        assert n_md in text and n_wd in text and n_sdb in text, f"Cohort counts missing from {path.name}"
        assert f"{k1_all_lo}\\text{{--}}{k1_all_hi}" in text, f"K1 range {k1_all_lo}--{k1_all_hi} missing from {path.name}"
        assert f"{rom_lo}\\text{{--}}{rom_hi}" in text, f"Pulsar Romer range {rom_lo}--{rom_hi} missing from {path.name}"
        assert "0.25 \\pm 0.05" in text, f"Stripped sdB prior 0.25 +/- 0.05 missing from {path.name}"
        assert "0.25 \\pm 0.06" not in text, f"Stale stripped sdB prior 0.25 +/- 0.06 still in {path.name}"
        assert "fig:showcase" not in text and "top_gold_silver_showcase" not in text

    for path in (PAPER_DIR / "gaia_dr4_dark_remnants_note.tex", PAPER_DIR / "gaia_dr4_dark_remnants_note.md"):
        text = path.read_text(encoding="utf-8")
        assert f"{k1_all_lo}\\text{{--}}{k1_gs_hi}" in text, f"Gold+Silver K1 range missing from {path.name}"

    readme_text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert readme_text.count("Optional API keys for") <= 1, "Duplicate .env.example sentence in README.md!"
