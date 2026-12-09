"""Automated tests for Phase 8 (2027A/2027B Collaborator Observing Follow-Up Package)."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
DOCS_DIR = ROOT / "docs"
FIG_DIR = ROOT / "figures"


def test_phase8_ephemeris_tables_complete_and_consistent() -> None:
    cat = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    eph = pd.read_csv(RESULTS_DIR / "followup_2027_ephemerides_all54.csv")
    north = pd.read_csv(RESULTS_DIR / "followup_2027_northern_targets.csv")
    south = pd.read_csv(RESULTS_DIR / "followup_2027_southern_targets.csv")

    assert len(eph) == 54
    assert np.array_equal(cat["source_id"].to_numpy(dtype=np.int64), eph["source_id"].to_numpy(dtype=np.int64))
    assert len(north) > 30 and len(south) > 30

    # Verify proper-motion propagation to J2027.5 is finite and physically bounded
    assert eph["ra_j2027_5_deg"].between(0.0, 360.0).all()
    assert eph["dec_j2027_5_deg"].between(-90.0, 90.0).all()

    # Verify all RV extrema dates are in 2027 or later and peak-to-peak == 2 * K1_pred
    assert (eph["next_rv_ext_a_ut"] >= "2027-01-01").all()
    assert (eph["next_rv_ext_b_ut"] >= "2027-01-01").all()
    assert (eph["next_periastron_ut"] >= "2027-01-01").all()
    np.testing.assert_allclose(eph["rv_peak_to_peak_kms"], 2.0 * eph["k1_pred_kms"], atol=0.05)

    # Verify hemisphere filtering matches Maunakea / Paranal dark-night visibility
    assert (north["max_hrs_am18_maunakea"] >= 2.0).all()
    assert (south["max_hrs_am18_paranal"] >= 2.0).all()
    # Far-south Gold #2 (Dec=-64.9) must be in South list only; far-north PG 0812+482 (Dec=+48.1) in North only
    assert 5476577876477650944 in set(south["source_id"]) and 5476577876477650944 not in set(north["source_id"])
    assert 931348922106072704 in set(north["source_id"]) and 931348922106072704 not in set(south["source_id"])


def test_phase8_observing_figures_and_finder_charts_exist() -> None:
    assert (DOCS_DIR / "OBSERVING_FOLLOWUP_PACKAGE.md").stat().st_size > 4_000
    assert (FIG_DIR / "followup_2027_ephemeris_and_visibility.png").stat().st_size > 80_000
    assert (FIG_DIR / "followup_top12_finder_mosaic.png").stat().st_size > 100_000

    finder_pngs = list((FIG_DIR / "finder_charts").glob("finder_*.png"))
    assert len(finder_pngs) == 12
    assert all(p.stat().st_size > 30_000 for p in finder_pngs)

    offsets = pd.read_csv(RESULTS_DIR / "followup_top12_offset_stars.csv")
    assert len(offsets) >= 12
    assert offsets["sep_arcsec"].between(8.0, 52.0).all()


def test_rule1_astropy_and_astroquery_library_reuse() -> None:
    """Verify coordinate transforms, spherical offsets, and physical constants come from Astropy."""
    from dark_remnants.archive.astro_clients import (
        angular_separation_arcsec,
        propagate_skycoord,
        spherical_offset_arcsec,
    )
    from dark_remnants.physics import JULIAN_YEAR_DAYS, SB1_MASS_FUNC_COEFF

    assert np.isclose(JULIAN_YEAR_DAYS, 365.25, atol=1e-9)
    assert np.isclose(SB1_MASS_FUNC_COEFF, 1.0361490666e-7, rtol=1e-6)

    # Exact spherical proper-motion propagation on far-South Gold #2 (Dec = -64.87 deg)
    ra27, dec27 = propagate_skycoord(94.483277, -64.873597, 36.820069, 38.816089, 2017.5, 2027.5)
    dra_e, ddec_n, sep = spherical_offset_arcsec(94.483277, -64.873597, ra27, dec27)
    assert np.isclose(dra_e, 0.3682, atol=0.002)
    assert np.isclose(ddec_n, 0.3882, atol=0.002)
    assert np.isclose(sep, angular_separation_arcsec(94.483277, -64.873597, ra27, dec27), atol=1e-4)
