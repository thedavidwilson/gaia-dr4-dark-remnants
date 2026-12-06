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
    assert r_he > 0.0160  # bloated relative to 0.60 Msun WD (~0.0128 Rsun) in Bedard+2020 cooling tables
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
    # F04 regression: model-variance propagation bounds twin-MS significance (< 100 sigma) and exports delta_mag > 0
    assert (surv["max_excess_sigma_twin_ms"] < 20.0).all()
    assert (surv["delta_mag_twin_max"] > 1.0).all()


@pytest.mark.skipif(not (ROOT / "data" / "phase3_sed_photometry.parquet").exists(), reason="Requires Phase 3 photometry cache")
def test_f01_dr4_correlation_matrix_unpacking() -> None:
    """F01 regression: >95% of real DR4 astrometric rows yield nonzero off-diagonal correlations; mismatches raise ValueError."""
    from dark_remnants.sed.stellar_models import extract_pairwise_correlation

    phot = pd.read_parquet(ROOT / "data" / "phase3_sed_photometry.parquet")
    astro = phot[phot["bit_index"].isin([8191, 262143])].copy()
    assert len(astro) >= 50
    nonzero = 0
    for _, row in astro.iterrows():
        rho = extract_pairwise_correlation(
            int(row["bit_index"]),
            row["correlations"],
            "period",
            "semi_major_axis",
        )
        assert -1.0 <= rho <= 1.0
        if abs(rho) > 1e-6:
            nonzero += 1
    assert nonzero / len(astro) > 0.95, f"Only {nonzero}/{len(astro)} astrometric rows had nonzero rho(P, a0)!"

    with pytest.raises(ValueError):
        extract_pairwise_correlation(8191, [0.1, 0.2, 0.3], "period", "semi_major_axis")
    with pytest.raises(ValueError):
        extract_pairwise_correlation(999999, [0.0] * 15, "period", "semi_major_axis")


def test_f02_mdwarf_genuine_ir_excess_evaluation() -> None:
    """F02 regression: M dwarfs must get genuine non-hardcoded IR-excess checks and flag synthetic WISE excess."""
    import numpy as np
    from dark_remnants.sed.stellar_models import evaluate_sed_luminous_rejection, main_sequence_apparent_flambda

    bands = ["BP", "G", "RP", "J", "H", "Ks", "W1", "W2"]
    f_clean = main_sequence_apparent_flambda(0.40, 200.0, 0.02, bands)
    obs_clean = {b: (float(f), float(0.03 * f)) for b, f in zip(bands, f_clean)}

    res_clean = evaluate_sed_luminous_rejection(
        obs_flambda=obs_clean,
        host_teff_k=3500.0,
        host_radius_rsun=0.40,
        cohort="M_dwarf",
        distance_pc=200.0,
        ebv=0.02,
        m2_test_msun=1.50,
        allsky_upper_limits_mag={},
        host_m1_msun=0.40,
    )
    assert np.isfinite(float(res_clean["max_ir_excess_sigma_over_host"]))
    assert not bool(res_clean["flag_ir_or_composite_excess"])

    # Inject a 3x WISE W1/W2 excess (e.g., background red blend or disk)
    obs_excess = dict(obs_clean)
    obs_excess["W1"] = (obs_clean["W1"][0] * 3.0, obs_clean["W1"][1] * 3.0)
    obs_excess["W2"] = (obs_clean["W2"][0] * 3.5, obs_clean["W2"][1] * 3.5)
    res_excess = evaluate_sed_luminous_rejection(
        obs_flambda=obs_excess,
        host_teff_k=3500.0,
        host_radius_rsun=0.40,
        cohort="M_dwarf",
        distance_pc=200.0,
        ebv=0.02,
        m2_test_msun=1.50,
        allsky_upper_limits_mag={},
        host_m1_msun=0.40,
    )
    assert bool(res_excess["flag_ir_or_composite_excess"])
    assert float(res_excess["max_ir_excess_sigma_over_host"]) > 3.5


def test_f05_galactic_latitude_dust_fallback() -> None:
    """F05 regression: infer_ebv must use Galactic latitude b rather than equatorial declination dec."""
    import sys
    import numpy as np
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts.phase3_run_sed_vetting import infer_ebv

    # Point on the Galactic plane (l=120 deg, b=0 deg) has high northern declination (dec ~ +62.7 deg!)
    icrs_plane = SkyCoord(l=120.0 * u.deg, b=0.0 * u.deg, frame="galactic").icrs
    assert icrs_plane.dec.deg > 60.0
    row_plane = pd.Series(
        {
            "ra": float(icrs_plane.ra.deg),
            "dec": float(icrs_plane.dec.deg),
            "ebv_sfd_galex": 1.0,
            "ag_gspphot": np.nan,
            "ebminv_gspphot": np.nan,
            "ag": np.nan,
            "ebpminrp": np.nan,
        }
    )
    ebv_plane = infer_ebv(row_plane, distance_pc=300.0)
    # Using true |b|=0 (floor sin|b|=0.12): z = 300 * 0.12 = 36 pc -> frac = 1 - exp(-36/140) = 0.2267
    # (Buggy sin(dec=+62.7 deg)=0.89 would have given frac = 0.851!)
    assert ebv_plane == pytest.approx(1.0 - np.exp(-300.0 * 0.12 / 140.0), rel=1e-4)


def test_f09_bedard2020_wd_radius_accuracy() -> None:
    """F09 regression: wd_radius_rsun_from_mass_teff matches published Bédard et al. (2020) grid within <2%."""
    anchors = [
        (0.40, 10000.0, 0.016446),
        (0.60, 10000.0, 0.012827),
        (0.60, 20000.0, 0.013478),
        (0.80, 12000.0, 0.010353),
        (1.00, 15000.0, 0.008129),
        (1.20, 25000.0, 0.005796),
    ]
    for mass, teff, r_pub in anchors:
        r_pred = float(wd_radius_rsun_from_mass_teff(mass, teff))
        assert abs(r_pred - r_pub) / r_pub < 0.02, f"WD radius mismatch at M={mass}, T={teff}: {r_pred} vs {r_pub}"
