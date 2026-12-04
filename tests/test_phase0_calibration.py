"""Automated verification tests for Phase 0 physics and Ground-Truth Calibration Suite."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from dark_remnants.physics import (
    astrometric_mass_function,
    corrected_parallax_mas,
    monte_carlo_dark_mass,
    solve_dark_companion_mass,
    spectroscopic_mass_function,
)

ROOT = Path(__file__).resolve().parents[1]
CALIB_PARQUET = ROOT / "data" / "phase0_calibration_suite.parquet"
BH_REF_PARQUET = ROOT / "data" / "reference_bh_two_body_orbit.parquet"


def test_neutron_star_around_white_dwarf_mass_function() -> None:
    """Verify canonical 1.40 Msun NS + 0.40 Msun WD gives f_{M,a} = 0.847 Msun (< 2.0 Msun BH cut)."""
    # 1 AU separation at 100 pc (parallax = 10 mas -> a_rel = 10 mas), M_tot = 1.8 Msun -> P_yr = sqrt(1 / 1.8)
    m1, m2 = 0.40, 1.40
    expected_fma = (m2**3) / ((m1 + m2) ** 2)
    assert expected_fma == pytest.approx(0.84691358, rel=1e-6)
    assert expected_fma < 2.0  # Demonstrates why 2612.04279v1 missed all WD+NS systems!

    recovered_m2 = solve_dark_companion_mass(expected_fma, m1)
    assert recovered_m2 == pytest.approx(m2, rel=1e-10)


def test_gaia_bh21_published_orbit_reproduction() -> None:
    """Reproduce Gaia BH21 (0.37 Msun WD + BH at ~200 pc) mass from Table 1 of 2612.04279v1."""
    # Table 1 values for Gaia BH21: plx_corr = 5.019 +/- 0.114 mas, P = 172.78 +/- 0.13 d, a0 = 6.461 +/- 0.092 mas
    fma = float(astrometric_mass_function(a0_mas=6.461, parallax_corr_mas=5.019, period_days=172.78))
    m2 = float(solve_dark_companion_mass(fma, m1_msun=0.37))
    # Published M2 = 10.24 (+0.79 / -0.73) Msun
    assert abs(m2 - 10.24) < 0.25

    mc = monte_carlo_dark_mass(
        a0_mas=6.461,
        a0_err_mas=0.092,
        parallax_corr_mas=5.019,
        parallax_err_mas=0.114,
        period_days=172.78,
        period_err_days=0.13,
        m1_msun=0.37,
        m1_err_msun=0.03,
        n_samples=10_000,
    )
    assert 9.4 < mc["m2_p16"] < mc["m2_median"] < mc["m2_p84"] < 11.2


def test_spectroscopic_mass_function_gaia_bh4() -> None:
    """Verify spectroscopic mass function solver produces physical lower mass limits."""
    plx = corrected_parallax_mas(1.30, -0.027)
    assert float(plx) == pytest.approx(1.327, rel=1e-6)
    fms = float(spectroscopic_mass_function(k1_kms=300.0, period_days=1.877802, eccentricity=0.031))
    assert 5.0 < fms < 6.0
    m2_min = float(solve_dark_companion_mass(fms, m1_msun=1.12))
    assert 6.5 < m2_min < 8.0


@pytest.mark.skipif(not BH_REF_PARQUET.exists(), reason="Requires fetched gaiadr4.bh_two_body_orbit cache")
def test_official_bh_reference_catalog_integrity() -> None:
    """Confirm all 126 entries (including 26 solid BHs) are cached cleanly from ESA Gaia DR4."""
    df = pd.read_parquet(BH_REF_PARQUET)
    assert len(df) == 126
    solid = df[df["confidence_level"] == 1]
    assert len(solid) == 26
    # Verify BH21, BH6, and BH10 are present in the solid set
    solid_ids = set(solid["source_id"].astype("int64").tolist())
    assert {4967649197068254080, 482419939396318208, 2047645660063606144}.issubset(solid_ids)


@pytest.mark.skipif(not CALIB_PARQUET.exists(), reason="Requires fetched Phase 0 Calibration Suite cache")
def test_calibration_suite_live_gaia_dr4_properties() -> None:
    """Verify live Gaia DR4 archive properties of all 10 positive and negative benchmark stars."""
    df = pd.read_parquet(CALIB_PARQUET).set_index("source_id")
    assert len(df) == 10
    assert df["ra"].notna().all(), "All 10 benchmark stars must resolve in gaiadr4.gaia_source"
    assert df["period"].notna().all(), "All 10 benchmark stars must resolve in gaiadr4.nss_two_body_orbit"

    # 1. Confirm sdBs (BH6, BH10) lack nss_masses entries completely, while WD (BH21)
    #    receives only a generic 0.65 Msun placeholder (nearly 2x its true 0.37 Msun mass) and null nss_m2!
    for sid in (482419939396318208, 2047645660063606144):
        assert not bool(df.loc[sid, "has_nss_masses_entry"]), f"Expected sdB {sid} to lack nss_masses isochrone entry"
    assert float(df.loc[4967649197068254080, "nss_m1"]) == pytest.approx(0.65, abs=0.01)
    assert pd.isna(df.loc[4967649197068254080, "nss_m2"])

    # 2. Confirm exact (<1e-5 relative) agreement with ESA's published bhoi_fma and Table 1 dark masses
    for sid in (4967649197068254080, 482419939396318208, 2047645660063606144, 2078568806098099840):
        assert float(df.loc[sid, "computed_fma_msun"]) == pytest.approx(float(df.loc[sid, "bhoi_fma"]), rel=1e-5)
        comp_m2 = float(df.loc[sid, "computed_m2_dark_msun"])
        pub_m2 = float(df.loc[sid, "published_m2_msun"])
        assert np.isfinite(comp_m2)
        assert abs(comp_m2 - pub_m2) / pub_m2 < 0.005

    # 3. Confirm low-mass NS candidate 5476577876477650944 lies in the < 3.0 Msun dark-remnant regime
    ns_cand_m2 = float(df.loc[5476577876477650944, "computed_m2_dark_msun"])
    assert 1.2 < ns_cand_m2 < 3.0

    # 4. Confirm all 4 documented negative controls carry confidence_level=3 and distinct refute reasons
    expected_refute = {
        2143673707068703744: "bad bootstrap",
        4254464831022874240: "inconsistent with RV",
        442992311418593664: "refuted in literature",
        5606657871648966016: "eclipsing",
    }
    for neg_sid, expected_reason in expected_refute.items():
        assert int(df.loc[neg_sid, "bhoi_confidence_level"]) == 3
        assert expected_reason in str(df.loc[neg_sid, "bhoi_refute_reason"])
