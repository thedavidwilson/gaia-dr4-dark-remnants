"""Automated verification tests for Phase 4 Light-Curve, Single-Epoch RVS, and X-Ray Vetting."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import pytest
from dark_remnants.timedomain.vetting import predicted_astrometric_k1_kms

ROOT = Path(__file__).resolve().parents[1]
CAL_P4_PARQUET = ROOT / "data" / "phase4_calibration_timedomain.parquet"
P4_VETTED_PARQUET = ROOT / "data" / "phase4_vetted_candidates.parquet"


def test_predicted_astrometric_k1_physics() -> None:
    """1 AU primary orbit in 1 yr edge-on circular orbit has K1 = 2*pi AU/yr = 29.785 km/s."""
    k1 = predicted_astrometric_k1_kms(
        a0_mas=10.0,
        parallax_corr_mas=10.0,
        period_days=365.25,
        inclination_deg=90.0,
        eccentricity=0.0,
    )
    assert k1 == pytest.approx(29.7846918, rel=1e-6)


@pytest.mark.skipif(not CAL_P4_PARQUET.exists(), reason="Requires Phase 4 Calibration cache")
def test_phase4_calibration_benchmarks() -> None:
    """Confirm Phase 4 rejects Appendix B RVS mismatch & Eclipsing impostors and recovers BH4/BH10/BH21/BH6."""
    df = pd.read_parquet(CAL_P4_PARQUET).set_index("source_id")

    # Appendix B RVS amplitude mismatch impostor (4254464831022874240) MUST be rejected!
    assert bool(df.loc[4254464831022874240, "flag_rvs_astrom_mismatch"])
    assert not bool(df.loc[4254464831022874240, "phase4_clean"])

    # Eclipsing binary impostor (5606657871648966016) MUST be rejected by photometric eclipse gate!
    assert bool(df.loc[5606657871648966016, "flag_photometric_eclipse"])
    assert not bool(df.loc[5606657871648966016, "phase4_clean"])

    # Gaia BH10 (2047645660063606144) MUST pass AND recover its Swift 2SXPS X-ray counterpart!
    assert bool(df.loc[2047645660063606144, "phase4_clean"])
    assert bool(df.loc[2047645660063606144, "xray_detected"])
    assert "Swift_2SXPS" in str(df.loc[2047645660063606144, "xray_catalogs"])

    # Gaia BH4 (6081751760764752640) MUST pass AND be flagged as short-period ellipsoidal candidate!
    assert bool(df.loc[6081751760764752640, "phase4_clean"])
    assert bool(df.loc[6081751760764752640, "ellipsoidal_candidate"])

    # Remaining positive controls (BH21, BH6, BH11, 5476577876477650944) MUST pass Phase 4!
    for pos_sid in (4967649197068254080, 482419939396318208, 2078568806098099840, 5476577876477650944):
        assert bool(df.loc[pos_sid, "phase4_clean"]), f"Expected {pos_sid} to pass Phase 4 ({df.loc[pos_sid, 'phase4_reject_reasons']})"


@pytest.mark.skipif(not P4_VETTED_PARQUET.exists(), reason="Requires Phase 4 vetted candidates cache")
def test_phase4_survivors_clean() -> None:
    """Confirm all Phase 4 novel survivors are free of RVS mismatches, spurious SB1 RVs, and eclipses."""
    df = pd.read_parquet(P4_VETTED_PARQUET)
    surv = df[df["phase4_survivor"]]
    assert len(surv) > 0
    assert (~surv["flag_rvs_astrom_mismatch"]).all()
    assert (~surv["flag_sb1_rvs_spurious"]).all()
    assert (~surv["flag_photometric_eclipse"]).all()
