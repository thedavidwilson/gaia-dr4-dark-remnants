"""Automated verification tests for Phase 2 JAX 500x bootstrap & Appendix A calibration."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from dark_remnants.astrometry.jax_bootstrap import (
    solve_kepler_jax,
    thiele_innes_to_a0_jax,
)

ROOT = Path(__file__).resolve().parents[1]
CAL_BOOT_PARQUET = ROOT / "data" / "phase2_calibration_bootstrap.parquet"
P2_VETTED_PARQUET = ROOT / "data" / "phase2_vetted_candidates.parquet"


def test_kepler_and_thiele_innes_identities() -> None:
    """Verify exact Kepler anomaly inversion and Thiele-Innes semi-major axis recovery."""
    import jax.numpy as jnp

    ecc = jnp.array([0.0, 0.35, 0.78], dtype=jnp.float64)
    e_true = jnp.array([0.4, 1.2, 2.3], dtype=jnp.float64)
    m_anom = e_true - ecc * jnp.sin(e_true)
    e_rec = np.asarray(solve_kepler_jax(m_anom, ecc))
    np.testing.assert_allclose(e_rec, np.asarray(e_true), atol=1e-12)

    # Known orbital orientation: a0 = 3.5 mas, i = 60 deg, omega = 25 deg, Omega = 110 deg
    a0_true = 3.5
    inc, om, big_om = np.deg2rad(60.0), np.deg2rad(25.0), np.deg2rad(110.0)
    a_ti = a0_true * (np.cos(om) * np.cos(big_om) - np.sin(om) * np.sin(big_om) * np.cos(inc))
    b_ti = a0_true * (np.cos(om) * np.sin(big_om) + np.sin(om) * np.cos(big_om) * np.cos(inc))
    f_ti = a0_true * (-np.sin(om) * np.cos(big_om) - np.cos(om) * np.sin(big_om) * np.cos(inc))
    g_ti = a0_true * (-np.sin(om) * np.sin(big_om) + np.cos(om) * np.cos(big_om) * np.cos(inc))
    a0_rec = float(thiele_innes_to_a0_jax(jnp.array(a_ti), jnp.array(b_ti), jnp.array(f_ti), jnp.array(g_ti)))
    assert a0_rec == pytest.approx(a0_true, rel=1e-12)


@pytest.mark.skipif(not CAL_BOOT_PARQUET.exists(), reason="Requires Phase 2 Calibration bootstrap cache")
def test_appendix_a_benchmark_pass_and_reject() -> None:
    """Confirm JAX 500x bootstrap rejects Appendix A multimodal impostor and passes solid orbits."""
    df = pd.read_parquet(CAL_BOOT_PARQUET).set_index("source_id")

    # Appendix A multimodal impostor MUST be flagged unreliable (>16% jump pushes p84 outside 3.5 sigma)!
    assert not bool(df.loc[2143673707068703744, "bootstrap_reliable"])
    assert float(df.loc[2143673707068703744, "boot_frac_near_pub_p"]) < 0.84

    # Gold-standard unimodal orbit Gaia BH11 (Appendix A Fig. A.4) + faint-host BHs (BH21, BH6, BH10) MUST pass!
    for pos_sid in (2078568806098099840, 4967649197068254080, 482419939396318208, 2047645660063606144):
        assert bool(df.loc[pos_sid, "bootstrap_reliable"]), f"Expected {pos_sid} to pass 500x bootstrap! ({df.loc[pos_sid, 'bootstrap_fail_reason']})"


@pytest.mark.skipif(not P2_VETTED_PARQUET.exists(), reason="Requires Phase 2 vetted candidate cache")
def test_phase2_vetted_catalog_integrity() -> None:
    """Confirm Phase 2 retains BH21/BH6/BH10 as clean orbits and rejects all BHOI=3 impostors."""
    df = pd.read_parquet(P2_VETTED_PARQUET).set_index("source_id")
    for bh_sid in (4967649197068254080, 482419939396318208, 2047645660063606144):
        assert bool(df.loc[bh_sid, "phase2_orbit_clean"])

    bhoi3 = df[df["bhoi_confidence_level"] == 3]
    assert not bhoi3["phase2_orbit_clean"].any(), "No BHOI refuted candidate may survive Phase 2!"

    # Any 12.5-2800 d SB1 with >=1.2 mas implied dark wobble missing from raw transit astrometry must be rejected
    sb1_refuted = df[
        (df["solution_type"] == "SB1")
        & (df["a0_implied_mas"] >= 1.2)
        & (df["period"] >= 12.5)
        & (df["period"] <= 2800.0)
        & (df["boot_a0_p84_mas"] < 0.35 * df["a0_implied_mas"])
    ]
    assert len(sb1_refuted) >= 2
    assert not sb1_refuted["phase2_orbit_clean"].any()


def test_synthetic_high_eccentricity_orbit_recovery() -> None:
    """F10 regression: verify 2-stage zoom bootstrap accurately recovers e=0.85, P=1200 d orbits."""
    import jax.numpy as jnp
    from dark_remnants.astrometry.jax_bootstrap import (
        JULIAN_YEAR_DAYS,
        run_bootstrap_astrometry_vetting,
    )

    rng = np.random.default_rng(7)
    n_s = 72
    tau = np.sort(rng.uniform(-2.7, 2.7, n_s))
    t_days = tau * JULIAN_YEAR_DAYS
    psi = rng.uniform(0.0, 2.0 * np.pi, n_s)
    plx_f = np.sin(2.0 * np.pi * tau + 0.3)

    p_true, e_true, m0_true = 1200.0, 0.85, 1.2
    e_anom = np.asarray(solve_kepler_jax(jnp.asarray(2.0 * np.pi * t_days / p_true + m0_true), jnp.asarray(e_true)))
    x_orb = np.cos(e_anom) - e_true
    y_orb = np.sqrt(1.0 - e_true**2) * np.sin(e_anom)
    a_ti, b_ti, f_ti, g_ti = 1.8, -0.7, 0.9, 1.5
    a0_true = float(thiele_innes_to_a0_jax(jnp.array(a_ti), jnp.array(b_ti), jnp.array(f_ti), jnp.array(g_ti)))

    w_true = (
        0.2 * np.sin(psi)
        - 0.1 * np.cos(psi)
        + 1.5 * plx_f
        + 3.0 * tau * np.sin(psi)
        - 2.0 * tau * np.cos(psi)
        + (a_ti * x_orb + f_ti * y_orb) * np.cos(psi)
        + (b_ti * x_orb + g_ti * y_orb) * np.sin(psi)
    )
    tr_syn = pd.DataFrame(
        {
            "t_yr_rel_2017_5": tau,
            "scan_angle_rad": psi,
            "parallax_factor_al": plx_f,
            "w_al_mas": w_true + rng.normal(0.0, 0.08, n_s),
            "w_err_mas": np.full(n_s, 0.08),
        }
    )
    res = run_bootstrap_astrometry_vetting(
        tr_syn,
        published_period_d=p_true,
        published_period_err_d=15.0,
        published_a0_mas=a0_true,
        published_a0_err_mas=0.12,
        published_ecc=e_true,
        n_boot=64,
        seed=42,
    )
    assert bool(res["bootstrap_reliable"]), f"Synthetic e=0.85 orbit failed: {res['bootstrap_fail_reason']}"
    assert float(res["boot_p_med_d"]) == pytest.approx(p_true, rel=0.03)
    assert float(res["boot_a0_med_mas"]) == pytest.approx(a0_true, rel=0.10)
    assert float(res["boot_e_med"]) >= 0.78
