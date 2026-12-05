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

    assert len(csv_df) == 45
    assert len(pq_df) == 45
    assert len(fits_tab) == 45
    assert len(vot_tab) == 45
    assert len(csv_df.columns) == 50

    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), pq_df["source_id"].to_numpy(dtype=np.int64))
    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), np.asarray(fits_tab["source_id"], dtype=np.int64))
    assert np.array_equal(csv_df["source_id"].to_numpy(dtype=np.int64), np.asarray(vot_tab["source_id"], dtype=np.int64))

    # Physical sanity checks on follow-up predictions
    assert (csv_df["k1_pred_kms"] > 0.0).all()
    assert (csv_df["k1_pred_kms"] <= csv_df["k1_edgeon_max_kms"] + 1e-6).all()
    assert (csv_df["romer_delay_sec"] > 10.0).all()
    assert (csv_df["rel_sep_mas"] >= csv_df["semi_major_axis_mas"] - 1e-6).all()


def test_publication_assets_and_metadata_exist() -> None:
    assert (DOCS_DIR / "CATALOG_SCHEMA.md").exists()
    assert (ROOT / "CITATION.cff").exists()
    assert (ROOT / ".zenodo.json").exists()
    assert (ROOT / "reproduce_all.ps1").exists()

    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert zenodo["license"] == "CC-BY-4.0"

    assert (FIG_DIR / "paper_fig1_discovery_funnel_and_orbits.png").stat().st_size > 80_000
    assert (FIG_DIR / "paper_fig2_top_gold_silver_showcase.png").stat().st_size > 100_000
    assert (PAPER_DIR / "gaia_dr4_dark_remnants_note.md").stat().st_size > 8_000
    assert (PAPER_DIR / "gaia_dr4_dark_remnants_note.tex").stat().st_size > 4_000
    assert (PAPER_DIR / "references.bib").stat().st_size > 1_500
