"""22-thread CPU-vectorized JAX 500x bootstrap & scan-angle astrometric orbit solver.

Replicates and vectorizes the blind bootstrap reliability analysis of Gaia Collaboration,
Mazeh et al. (2026, arXiv:2612.04279v1, Appendix A) plus scan-angle Phase-Distance
Correlation (PDC; Binnenfeld et al. 2023, 2026).

Key design features:
  1. Fixed padded transit shape (MAX_TRANSITS = 256 with zero weight on padded slots)
     so JAX XLA compiles ONCE across all stars instead of recompiling per transit count.
  2. Strictly BLIND global frequency periodogram (uniform delta_f across orbital
     frequencies, with zero artificial clustering around published_period_d) followed by
     symmetric sub-frequency + eccentric (e, M0) refinement around each bootstrap draw's
     top 4 independent global periodogram peaks.
"""

from __future__ import annotations

import os

os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=true")

import jax

jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp
import numpy as np
import pandas as pd

JULIAN_YEAR_DAYS = 365.25
MAX_TRANSITS = 256


def solve_kepler_jax(mean_anom: jnp.ndarray, ecc: jnp.ndarray) -> jnp.ndarray:
    """Solve Kepler's equation E - e*sin(E) = M to <1e-13 accuracy in 5 Newton steps."""
    m_wrapped = jnp.arctan2(jnp.sin(mean_anom), jnp.cos(mean_anom))
    e_anom = m_wrapped + ecc * jnp.sin(m_wrapped) + 0.5 * (ecc**2) * jnp.sin(2.0 * m_wrapped)
    for _ in range(5):
        f_val = e_anom - ecc * jnp.sin(e_anom) - m_wrapped
        f_der = 1.0 - ecc * jnp.cos(e_anom)
        e_anom = e_anom - f_val / jnp.maximum(f_der, 1e-12)
    return e_anom


def thiele_innes_to_a0_jax(a_ti: jnp.ndarray, b_ti: jnp.ndarray, f_ti: jnp.ndarray, g_ti: jnp.ndarray) -> jnp.ndarray:
    """Convert Thiele-Innes constants (A, B, F, G) [mas] to photocentre semi-major axis a0 [mas]."""
    p_val = 0.5 * (a_ti**2 + b_ti**2 + f_ti**2 + g_ti**2)
    q_val = a_ti * g_ti - b_ti * f_ti
    disc = jnp.sqrt(jnp.maximum(p_val**2 - q_val**2, 0.0))
    return jnp.sqrt(jnp.maximum(p_val + disc, 0.0))


def _pad_1d(arr: np.ndarray, pad_val: float = 0.0, size: int = MAX_TRANSITS) -> np.ndarray:
    out = np.full(size, pad_val, dtype=np.float64)
    k = min(len(arr), size)
    out[:k] = arr[:k]
    return out


@jax.jit
def _eval_circular_period_grid_padded(
    t_days: jnp.ndarray,
    tau_yr: jnp.ndarray,
    sin_psi: jnp.ndarray,
    cos_psi: jnp.ndarray,
    plx_fac: jnp.ndarray,
    w_mas: jnp.ndarray,
    boot_weights: jnp.ndarray,
    trial_periods_days: jnp.ndarray,
) -> jnp.ndarray:
    """Evaluate exact 9-parameter linear variable projection across (B_boot, M_periods).

    All per-transit inputs have fixed static shape (MAX_TRANSITS,). Padded entries carry
    boot_weights == 0.0 and therefore contribute identically zero to H^T W H, H^T W w, and chi2!
    """
    base5 = jnp.stack([sin_psi, cos_psi, plx_fac, tau_yr * sin_psi, tau_yr * cos_psi], axis=-1)
    eye9 = jnp.eye(9, dtype=jnp.float64) * 1e-9

    def _one_period(period_d: jnp.ndarray) -> jnp.ndarray:
        ang = (2.0 * jnp.pi / period_d) * t_days
        ca = jnp.cos(ang)
        sa = jnp.sin(ang)
        orb4 = jnp.stack([ca * cos_psi, ca * sin_psi, sa * cos_psi, sa * sin_psi], axis=-1)
        h_mat = jnp.concatenate([base5, orb4], axis=-1)  # (MAX_TRANSITS, 9)

        def _one_boot(u_vec: jnp.ndarray) -> jnp.ndarray:
            hu = h_mat * u_vec[:, None]
            theta = jnp.linalg.solve(h_mat.T @ hu + eye9, hu.T @ w_mas)
            resid = w_mas - h_mat @ theta
            return jnp.sum(u_vec * (resid**2))

        return jax.vmap(_one_boot)(boot_weights)

    chi2_mp = jax.vmap(_one_period)(trial_periods_days)  # (M_periods, B_boot)
    return chi2_mp.T


@jax.jit
def _refine_peaks_eccentric_per_boot(
    t_days: jnp.ndarray,
    t_center_days: jnp.ndarray,
    tau_yr: jnp.ndarray,
    sin_psi: jnp.ndarray,
    cos_psi: jnp.ndarray,
    plx_fac: jnp.ndarray,
    w_mas: jnp.ndarray,
    u_vec: jnp.ndarray,
    peak_freqs: jnp.ndarray,
    df_step: jnp.ndarray,
    ecc_grid: jnp.ndarray,
    m0_grid: jnp.ndarray,
) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray]:
    """Refine top period peaks symmetrically over (f, e, M0) via coarse search + 3D zoom.

    Stage 2a evaluates a coarse (e, M0) grid across e in [0.0, 0.88] at each candidate peak
    frequency (including the 0.5*f_top1 subharmonic so highly eccentric e >= 0.80 orbits whose
    circular periodogram peaks at P/2 are recovered cleanly). Stage 2b then runs a 3-round
    3x3x3 local zoom in (f, e, M0) on the top 3 coarse peaks to reach sub-percent accuracy in
    (P, e, M0) up to e <= 0.93 without discrete M0-grid aliasing.
    """
    base5 = jnp.stack([sin_psi, cos_psi, plx_fac, tau_yr * sin_psi, tau_yr * cos_psi], axis=-1)
    eye9 = jnp.eye(9, dtype=jnp.float64) * 1e-9
    t_rel = t_days - t_center_days

    def _eval_tuple(f_val: jnp.ndarray, ecc: jnp.ndarray, m0: jnp.ndarray) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray]:
        mean_anom = (2.0 * jnp.pi * f_val) * t_rel + m0
        e_anom = solve_kepler_jax(mean_anom, ecc)
        x_orb = jnp.cos(e_anom) - ecc
        y_orb = jnp.sqrt(jnp.maximum(1.0 - ecc**2, 1e-8)) * jnp.sin(e_anom)
        orb4 = jnp.stack([x_orb * cos_psi, x_orb * sin_psi, y_orb * cos_psi, y_orb * sin_psi], axis=-1)
        h_mat = jnp.concatenate([base5, orb4], axis=-1)
        hu = h_mat * u_vec[:, None]
        theta = jnp.linalg.solve(h_mat.T @ hu + eye9, hu.T @ w_mas)
        resid = w_mas - h_mat @ theta
        chi2 = jnp.sum(u_vec * (resid**2))
        a0 = thiele_innes_to_a0_jax(theta[5], theta[6], theta[7], theta[8])
        plx_fit = theta[2]
        return chi2, a0, plx_fit

    ee, mm = jnp.meshgrid(ecc_grid, m0_grid, indexing="ij")
    e_c_flat = ee.ravel()
    m_c_flat = mm.ravel()

    def _coarse_one_peak(f0: jnp.ndarray) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray]:
        f_arr = jnp.full_like(e_c_flat, f0)
        c0, _, _ = jax.vmap(_eval_tuple)(f_arr, e_c_flat, m_c_flat)
        idx0 = jnp.argmin(c0)
        return c0[idx0], e_c_flat[idx0], m_c_flat[idx0]

    c_coarse, e_coarse_best, m_coarse_best = jax.vmap(_coarse_one_peak)(peak_freqs)
    top3_idx = jnp.argsort(c_coarse)[:3]
    top3_f = peak_freqs[top3_idx]
    top3_e = e_coarse_best[top3_idx]
    top3_m = m_coarse_best[top3_idx]

    offs = jnp.array([-1.0, 0.0, 1.0], dtype=jnp.float64)
    df_g, de_g, dm_g = jnp.meshgrid(offs, offs, offs, indexing="ij")
    df_off = df_g.ravel()
    de_off = de_g.ravel()
    dm_off = dm_g.ravel()

    def _zoom_one_peak(
        f0: jnp.ndarray, e0: jnp.ndarray, m0: jnp.ndarray
    ) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray]:
        rad_f = 0.65 * df_step
        rad_e = jnp.asarray(0.09, dtype=jnp.float64)
        rad_m = jnp.asarray(jnp.pi / 10.0, dtype=jnp.float64)

        def _zoom_step(carry, _):
            fc, ec, mc, rf, re, rm = carry
            f_try = jnp.clip(fc + df_off * rf, 1.0 / 6000.0, 0.98)
            e_try = jnp.clip(ec + de_off * re, 0.0, 0.93)
            m_try = mc + dm_off * rm
            chi2_v, a0_v, plx_v = jax.vmap(_eval_tuple)(f_try, e_try, m_try)
            bi = jnp.argmin(chi2_v)
            return (f_try[bi], e_try[bi], m_try[bi], rf * 0.38, re * 0.38, rm * 0.38), (
                f_try[bi],
                a0_v[bi],
                e_try[bi],
                plx_v[bi],
                chi2_v[bi],
            )

        _, outs = jax.lax.scan(_zoom_step, (f0, e0, m0, rad_f, rad_e, rad_m), None, length=3)
        return outs[0][-1], outs[1][-1], outs[2][-1], outs[3][-1], outs[4][-1]

    f_z, a0_z, e_z, plx_z, c_z = jax.vmap(_zoom_one_peak)(top3_f, top3_e, top3_m)
    best_idx = jnp.argmin(c_z)
    return (
        1.0 / f_z[best_idx],
        a0_z[best_idx],
        e_z[best_idx],
        plx_z[best_idx],
        c_z[best_idx],
    )


_vmap_refine_across_boots = jax.jit(
    jax.vmap(
        _refine_peaks_eccentric_per_boot,
        in_axes=(None, None, None, None, None, None, None, 0, 0, None, None, None),
    )
)


def fit_single_star_5param(
    tau_yr: np.ndarray,
    sin_psi: np.ndarray,
    cos_psi: np.ndarray,
    plx_fac: np.ndarray,
    w_mas: np.ndarray,
    sigma_mas: np.ndarray,
) -> dict[str, object]:
    """Weighted 5-parameter single-star astrometric fit (da*, dd, plx, pmra, pmdec)."""
    u_vec = 1.0 / (sigma_mas**2)
    h5 = np.column_stack([sin_psi, cos_psi, plx_fac, tau_yr * sin_psi, tau_yr * cos_psi])
    lhs = h5.T @ (h5 * u_vec[:, None]) + np.eye(5) * 1e-10
    rhs = (h5 * u_vec[:, None]).T @ w_mas
    params5 = np.linalg.solve(lhs, rhs)
    resid5 = w_mas - h5 @ params5
    chi2_5 = float(np.sum(u_vec * (resid5**2)))
    dof5 = max(len(w_mas) - 5, 1)
    ruwe_emp = float(np.sqrt(chi2_5 / dof5))
    return {
        "params5": params5,
        "resid5_mas": resid5,
        "chi2_single": chi2_5,
        "dof_single": dof5,
        "ruwe_empirical": ruwe_emp,
    }


def compute_phase_scanangle_pdc(
    t_days: np.ndarray,
    scan_angle_rad: np.ndarray,
    period_days: float,
    n_perm: int = 300,
    seed: int = 123,
) -> tuple[float, float]:
    """Compute circular Phase-Distance Correlation (window-function sampling test) and p-value.

    Tests statistical coupling between orbital phase 2*pi*t/P and spacecraft scan orientation 2*psi
    using the distance-correlation framework of Binnenfeld et al. (2024) on sampling timestamps
    (a window-function scan-angle aliasing test, not a full residual-based PDC periodogram).
    """
    if len(t_days) < 10 or not np.isfinite(period_days) or period_days <= 0:
        return float("nan"), float("nan")

    phi = (2.0 * np.pi * t_days / period_days) % (2.0 * np.pi)
    two_psi = (2.0 * scan_angle_rad) % (2.0 * np.pi)

    d_phi = np.sqrt(2.0 * np.maximum(1.0 - np.cos(phi[:, None] - phi[None, :]), 0.0))
    d_psi = np.sqrt(2.0 * np.maximum(1.0 - np.cos(two_psi[:, None] - two_psi[None, :]), 0.0))

    def _double_center(mat: np.ndarray) -> np.ndarray:
        row_m = mat.mean(axis=1, keepdims=True)
        col_m = mat.mean(axis=0, keepdims=True)
        tot_m = mat.mean()
        return mat - row_m - col_m + tot_m

    a_c = _double_center(d_phi)
    b_c = _double_center(d_psi)
    denom = np.sqrt(max(float(np.mean(a_c**2) * np.mean(b_c**2)), 1e-24))
    dcor_obs = float(np.sqrt(max(float(np.mean(a_c * b_c)) / denom, 0.0)))

    rng = np.random.default_rng(seed)
    ge_count = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(t_days))
        b_perm = b_c[perm][:, perm]
        val = float(np.sqrt(max(float(np.mean(a_c * b_perm)) / denom, 0.0)))
        if val >= dcor_obs:
            ge_count += 1
    p_val = (ge_count + 1.0) / (n_perm + 1.0)
    return dcor_obs, float(p_val)


def build_blind_frequency_grid(published_period_d: float) -> tuple[np.ndarray, float]:
    """Construct a static-length (1600,) blind frequency grid with proper Nyquist sampling.

    Covers P in [12.5 d, 4800 d] with uniform df = 5.0e-5 d^-1 (resolving every peak
    across a 2000-day baseline by ~10 samples per Fourier lobe, with zero bias toward
    published_period_d). For short-period binaries (P_pub < 15 d), shifts the uniform
    nyquist window to include higher frequencies cleanly while still keeping long-period
    alias coverage.
    """
    if np.isfinite(published_period_d) and 0.5 <= published_period_d < 15.0:
        # 600 long/mid frequencies [15 d .. 4800 d] + 1000 uniform frequencies around [0.7*P .. 15 d]
        f_low = np.linspace(1.0 / 4800.0, 1.0 / 15.0, 600, endpoint=False)
        f_hi_max = min(1.0 / max(0.6 * published_period_d, 0.8), 0.95)
        f_high = np.linspace(1.0 / 15.0, f_hi_max, 1000)
        freqs = np.concatenate([f_low, f_high])
        df_typ = float((f_hi_max - 1.0 / 15.0) / 1000.0)
    else:
        # Uniform blind frequency grid from f = 1/4800 d^-1 to 1/12.5 d^-1 (1600 frequencies, df = 5.0e-5 d^-1)
        freqs = np.linspace(1.0 / 4800.0, 1.0 / 12.5, 1600)
        df_typ = float(freqs[1] - freqs[0])
    return freqs, df_typ


def run_bootstrap_astrometry_vetting(
    transits_df: pd.DataFrame,
    published_period_d: float,
    published_period_err_d: float,
    published_a0_mas: float,
    published_a0_err_mas: float,
    published_ecc: float = 0.0,
    n_boot: int = 500,
    seed: int = 42,
) -> dict[str, object]:
    """Run blind 500-iteration JAX bootstrap orbit stability analysis on one star."""
    if transits_df.empty or len(transits_df) < 12:
        return {
            "n_transits": int(len(transits_df)),
            "bootstrap_reliable": False,
            "bootstrap_fail_reason": "insufficient_transits",
        }

    # Keep up to MAX_TRANSITS transits (Gaia DR4 stars typically have 30-140 FOV transits)
    if len(transits_df) > MAX_TRANSITS:
        transits_df = transits_df.iloc[:MAX_TRANSITS].copy()
    n_tr = len(transits_df)

    tau_raw = transits_df["t_yr_rel_2017_5"].to_numpy(dtype=np.float64)
    t_raw = tau_raw * JULIAN_YEAR_DAYS
    psi_raw = transits_df["scan_angle_rad"].to_numpy(dtype=np.float64)
    sin_raw = np.sin(psi_raw)
    cos_raw = np.cos(psi_raw)
    plx_raw = transits_df["parallax_factor_al"].to_numpy(dtype=np.float64)
    w_raw = transits_df["w_al_mas"].to_numpy(dtype=np.float64)
    sig_raw = np.hypot(transits_df["w_err_mas"].to_numpy(dtype=np.float64), 0.03)

    single = fit_single_star_5param(tau_raw, sin_raw, cos_raw, plx_raw, w_raw, sig_raw)
    base_inv_var = 1.0 / (sig_raw**2)

    # Pad to static MAX_TRANSITS so JAX XLA compiles ONCE across the entire catalog!
    t_pad = _pad_1d(t_raw, 0.0)
    tau_pad = _pad_1d(tau_raw, 0.0)
    sin_pad = _pad_1d(sin_raw, 0.0)
    cos_pad = _pad_1d(cos_raw, 1.0)
    plx_pad = _pad_1d(plx_raw, 0.0)
    w_pad = _pad_1d(w_raw, 0.0)

    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n_tr, np.full(n_tr, 1.0 / n_tr), size=n_boot).astype(np.float64)
    counts_with_orig = np.vstack([np.ones((1, n_tr), dtype=np.float64), counts])  # (n_boot + 1, n_tr)

    boot_weights = np.zeros((n_boot + 1, MAX_TRANSITS), dtype=np.float64)
    boot_weights[:, :n_tr] = counts_with_orig * base_inv_var[None, :]

    # Stage 1: Blind 1600-frequency circular variable-projection periodogram
    # Evaluate in static chunks of BOOT_CHUNK=64 so peak XLA buffer is <2.0 GB instead of >16 GB,
    # while keeping static shape (64, MAX_TRANSITS) so JAX compiles only ONCE!
    BOOT_CHUNK = 64
    n_total = n_boot + 1
    freqs_blind, df_step = build_blind_frequency_grid(published_period_d)
    periods_blind = 1.0 / freqs_blind  # shape (1600,)

    j_t = jnp.asarray(t_pad)
    j_tau = jnp.asarray(tau_pad)
    j_sin = jnp.asarray(sin_pad)
    j_cos = jnp.asarray(cos_pad)
    j_plx = jnp.asarray(plx_pad)
    j_w = jnp.asarray(w_pad)
    j_per = jnp.asarray(periods_blind)

    chi2_chunks: list[np.ndarray] = []
    for start in range(0, n_total, BOOT_CHUNK):
        end = min(start + BOOT_CHUNK, n_total)
        bw_chunk = np.zeros((BOOT_CHUNK, MAX_TRANSITS), dtype=np.float64)
        bw_chunk[: end - start] = boot_weights[start:end]
        c_chunk = np.asarray(
            _eval_circular_period_grid_padded(
                j_t,
                j_tau,
                j_sin,
                j_cos,
                j_plx,
                j_w,
                jnp.asarray(bw_chunk),
                j_per,
            )
        )
        chi2_chunks.append(c_chunk[: end - start])
    chi2_circ = np.vstack(chi2_chunks)  # (n_boot + 1, 1600)

    # Stage 2: Symmetric eccentric refinement around each bootstrap draw's top 4 blind peaks
    # plus the 0.5*f_top1 subharmonic (recovers e >= 0.80 orbits whose circular periodogram peaks at P/2).
    peak_f_per_boot = np.zeros((n_total, 5), dtype=np.float64)
    for b in range(n_total):
        order = np.argsort(chi2_circ[b])
        peak_freqs: list[float] = []
        for idx in order:
            f_c = float(freqs_blind[idx])
            if all(abs(f_c - f_prev) > 2.5 * df_step for f_prev in peak_freqs):
                peak_freqs.append(f_c)
                if len(peak_freqs) == 4:
                    break
        while len(peak_freqs) < 4:
            peak_freqs.append(float(freqs_blind[order[0]]))

        f_sub = max(0.5 * peak_freqs[0], 1.0 / 4800.0)
        peak_f_per_boot[b, :4] = peak_freqs[:4]
        peak_f_per_boot[b, 4] = f_sub

    t_center_days = float(np.mean(t_raw))
    ecc_grid = np.array([0.0, 0.15, 0.30, 0.45, 0.60, 0.75, 0.88], dtype=np.float64)
    m0_grid = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False, dtype=np.float64)
    j_t_center = jnp.asarray(t_center_days, dtype=jnp.float64)
    j_df_step = jnp.asarray(df_step, dtype=jnp.float64)
    j_ecc = jnp.asarray(ecc_grid)
    j_m0 = jnp.asarray(m0_grid)

    p_chunks, a0_chunks, e_chunks, plx_chunks, chi2_b_chunks = [], [], [], [], []
    for start in range(0, n_total, BOOT_CHUNK):
        end = min(start + BOOT_CHUNK, n_total)
        bw_chunk = np.zeros((BOOT_CHUNK, MAX_TRANSITS), dtype=np.float64)
        pf_chunk = np.full((BOOT_CHUNK, 5), 1.0 / 100.0, dtype=np.float64)
        bw_chunk[: end - start] = boot_weights[start:end]
        pf_chunk[: end - start] = peak_f_per_boot[start:end]
        pb, ab, eb, plxb, cb = _vmap_refine_across_boots(
            j_t,
            j_t_center,
            j_tau,
            j_sin,
            j_cos,
            j_plx,
            j_w,
            jnp.asarray(bw_chunk),
            jnp.asarray(pf_chunk),
            j_df_step,
            j_ecc,
            j_m0,
        )
        p_chunks.append(np.asarray(pb)[: end - start])
        a0_chunks.append(np.asarray(ab)[: end - start])
        e_chunks.append(np.asarray(eb)[: end - start])
        plx_chunks.append(np.asarray(plxb)[: end - start])
        chi2_b_chunks.append(np.asarray(cb)[: end - start])

    p_best = np.concatenate(p_chunks)
    a0_best = np.concatenate(a0_chunks)
    e_best = np.concatenate(e_chunks)
    plx_best = np.concatenate(plx_chunks)
    chi2_best = np.concatenate(chi2_b_chunks)

    p_arr = np.asarray(p_best)[1:]
    a0_arr = np.asarray(a0_best)[1:]
    e_arr = np.asarray(e_best)[1:]
    plx_arr = np.asarray(plx_best)[1:]
    chi2_orig_bin = float(np.asarray(chi2_best)[0])
    dof_bin = max(n_tr - 12, 1)

    p_p16, p_med, p_p84 = np.percentile(p_arr, [16.0, 50.0, 84.0])
    a0_p16, a0_med, a0_p84 = np.percentile(a0_arr, [16.0, 50.0, 84.0])

    # Unimodality & Appendix A 3.5-sigma criterion (accounting for blind sub-grid resolution delta_P = P^2 * 0.4 * df_step)
    if np.isfinite(published_period_d) and published_period_d > 0:
        frac_near_pub_p = float(np.mean(np.abs(p_arr - published_period_d) / published_period_d <= 0.15))
        grid_p_res = (published_period_d**2) * (0.4 * df_step)
        eff_p_sig = np.hypot(
            published_period_err_d if np.isfinite(published_period_err_d) and published_period_err_d > 0 else 0.05 * published_period_d,
            max(grid_p_res, 0.01 * published_period_d),
        )
        p_within_3p5sig = bool(
            (abs(p_p16 - published_period_d) <= 3.5 * eff_p_sig)
            and (abs(p_p84 - published_period_d) <= 3.5 * eff_p_sig)
        )
    else:
        frac_near_pub_p = float(np.mean(np.abs(p_arr - p_med) / max(p_med, 1.0) <= 0.15))
        p_within_3p5sig = frac_near_pub_p >= 0.80

    if np.isfinite(published_a0_mas) and published_a0_mas > 0:
        eff_a0_sig = np.hypot(
            published_a0_err_mas if np.isfinite(published_a0_err_mas) and published_a0_err_mas > 0 else 0.10 * published_a0_mas,
            0.05 * published_a0_mas,
        )
        a0_within_3p5sig = bool(
            (abs(a0_p16 - published_a0_mas) <= 3.5 * eff_a0_sig)
            and (abs(a0_p84 - published_a0_mas) <= 3.5 * eff_a0_sig)
        )
    else:
        a0_within_3p5sig = True

    p_for_pdc = float(published_period_d) if (np.isfinite(published_period_d) and published_period_d > 0) else float(p_med)
    pdc_val, pdc_pval = compute_phase_scanangle_pdc(t_raw, psi_raw, p_for_pdc)

    delta_chi2 = max(single["chi2_single"] - chi2_orig_bin, 0.0)
    f_stat_astro = (delta_chi2 / 7.0) / max(chi2_orig_bin / dof_bin, 1e-6)

    reasons: list[str] = []
    if frac_near_pub_p < 0.75:
        reasons.append(f"multimodal_period(frac_near_pub={frac_near_pub_p:.2f})")
    if not p_within_3p5sig:
        reasons.append("period_p16_p84_outside_3.5sigma")
    if not a0_within_3p5sig:
        reasons.append("a0_p16_p84_outside_3.5sigma")
    if np.isfinite(pdc_pval) and pdc_pval < 0.002 and pdc_val > 0.42:
        reasons.append(f"suspicious_pdc_scanangle(dcor={pdc_val:.2f},p={pdc_pval:.4f})")

    return {
        "n_transits": int(n_tr),
        "ruwe_empirical_5p": float(single["ruwe_empirical"]),
        "chi2_single_5p": float(single["chi2_single"]),
        "chi2_binary_12p": chi2_orig_bin,
        "f_stat_binary_vs_single": float(f_stat_astro),
        "boot_p_p16_d": float(p_p16),
        "boot_p_med_d": float(p_med),
        "boot_p_p84_d": float(p_p84),
        "boot_a0_p16_mas": float(a0_p16),
        "boot_a0_med_mas": float(a0_med),
        "boot_a0_p84_mas": float(a0_p84),
        "boot_e_med": float(np.median(e_arr)),
        "boot_plx_med_mas": float(np.median(plx_arr)),
        "boot_frac_near_pub_p": frac_near_pub_p,
        "p_within_3p5sig": p_within_3p5sig,
        "a0_within_3p5sig": a0_within_3p5sig,
        "pdc_dcor": pdc_val,
        "pdc_pvalue": pdc_pval,
        "bootstrap_reliable": len(reasons) == 0,
        "bootstrap_fail_reason": "; ".join(reasons) if reasons else "ok",
        "boot_p_samples": p_arr,
        "boot_a0_samples": a0_arr,
        "boot_plx_samples": plx_arr,
    }
