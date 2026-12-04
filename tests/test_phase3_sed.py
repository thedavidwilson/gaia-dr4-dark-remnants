"""Automated verification tests for Phase 3 host masses (M1), covariance M2, and UV-IR SED vetting."""

from __future__ import annotations

from pathlib import Path
import pytest
import pandas as pd
from dark_remnants.sed.stellar_models import (
    mann2019_mass_from_mks,
    wd_mass_from_radius_teff,
    wd_radius_rsun_from_mass_teff,
)

ROOT = Path(__file__).resolve().parents[1]
CAL_P3_PARQUET = ROOT / "data" / "phase3_calibration_sed.parquet"
P3_VETTED_PARQUET = ROOT / "data" / "phase3_vetted_candidates.parquet"


def test_mann2019_empirical_mdwarf_relation() -> None:
    """Verify Mann et al. (2019, ApJ, 871, 63) M_Ks -> M1 benchmark points."""
    m_zp, _ = mann2019_mass_from_mks(7.50, 0.03)
    assert m_zp == pytest.approx(10.0 ** (-0.642), rel=1e-6)

    m_early, _ = mann2019_mass_from_mks(5.50, 0.03)
    assert 0.49 <= m_early <= 0.56

    m_late, _ = mann2019_mass_from_mks(9.00, 0.03)
    assert 0.10 <= m_late <= 0.14


def test_wd_finite_temp_mass_radius_inversion() -> None:
    """Verify WD mass-radius relation recovers both canonical 0.60 Msun C/O and 0.37 Msun He WDs."""
    r_060 = float(wd_radius_rsun_from_mass_teff(0.60, 10000.0))
    assert 0.0120 <= r_060 <= 0.0138
    m_rec, _ = wd_mass_from_radius_teff(r_060, 0.0005, 10000.0, 400.0)
    assert m_rec == pytest.approx(0.60, abs=0.01)

    r_he = float(wd_radius_rsun_from_mass_teff(0.37, 7800.0))
    assert r_he > 0.0185  # bloated relative to 0.60 Msun WD
    m_he_rec, _ = wd_mass_from_radius_teff(r_he, 0.001, 7800.0, 400.0)
    assert m_he_rec == pytest.approx(0.37, abs=0.015)


@pytest.mark.skipif(not CAL_P3_PARQUET.exists(), reason="Requires Phase 3 Calibration SED cache")
def test_phase3_calibration_benchmarks() -> None:
    """Confirm Phase 3 recovers low-mass He-WD Gaia BH21 (~0.37 Msun), passes BH6/BH10/NS-bench, and rejects HIP 15429."""
    df = pd.read_parquet(CAL_P3_PARQUET).set_index("source_id")

    # Gaia BH21: must recover bloated low-mass He-WD M1 in [0.28, 0.46] Msun (NOT generic 0.65 Msun!) and pass SED
    bh21_m1 = float(df.loc[4967649197068254080, "m1_sed_msun"])
    assert 0.28 <= bh21_m1 <= 0.46, f"Expected low-mass He-WD for Gaia BH21, got {bh21_m1:.3f}"
    assert bool(df.loc[4967649197068254080, "phase3_sed_clean"])

    # Faint-host benchmarks Gaia BH6, Gaia BH10, and M-dwarf 5476577876477650944 must pass UV-IR SED vetting
    for pos_sid in (482419939396318208, 2047645660063606144, 5476577876477650944):
        assert bool(df.loc[pos_sid, "phase3_sed_clean"]), f"Expected {pos_sid} to pass Phase 3 SED ({df.loc[pos_sid, 'phase3_reject_reasons']})"

    # Negative control HIP 15429 (Stripped Star + Luminous Be Impostor) MUST be rejected by Phase 3 SED!
    assert not bool(df.loc[442992311418593664, "phase3_sed_clean"]), "HIP 15429 must be rejected by Phase 3 SED vetting!"


@pytest.mark.skipif(not P3_VETTED_PARQUET.exists(), reason="Requires Phase 3 vetted candidates cache")
def test_phase3_survivors_rule_out_luminous_twins() -> None:
    """Every Phase 3 survivor must rule out both single-MS and twin-MS luminous companions at >=3 sigma."""
    df = pd.read_parquet(P3_VETTED_PARQUET)
    surv = df[df["phase3_survivor"]]
    assert len(surv) > 0
    assert (surv["m2_sed_med_msun"] >= 1.20).all()
    assert surv["sed_single_ms_ruled_out"].all()
    assert surv["sed_twin_ms_ruled_out"].all()
    assert (~surv["flag_ir_or_composite_excess"]).all()
