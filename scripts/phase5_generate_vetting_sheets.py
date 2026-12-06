"""Phase 5 Step A: Render standardized 6-panel visual diagnostic vetting sheets
for all 45 Phase 4 novel survivors + 6 Calibration Suite positive/negative benchmarks.
"""

from __future__ import annotations

import os
from pathlib import Path
import sys
import time

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
import pandas as pd
from dark_remnants.astrometry.jax_bootstrap import run_bootstrap_astrometry_vetting
from dark_remnants.physics import PARALLAX_BIAS_NOISE_MAS, astrometric_mass_function, solve_dark_companion_mass
from dark_remnants.sed.stellar_models import (
    BAND_MAP,
    BAND_SPECS,
    PC_CM,
    RSUN_CM,
    extract_pairwise_correlation,
    mag_to_flambda,
    main_sequence_apparent_flambda,
    stellar_surface_flambda,
)
from scripts.phase3_run_sed_vetting import extract_star_sed_dict

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
SHEETS_DIR = ROOT / "figures" / "vetting_sheets"


def _sf(val: object, default: float = float("nan")) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else default
    except Exception:
        return default


def _solve_kepler_np(mean_anom: np.ndarray, ecc: float) -> np.ndarray:
    m_w = np.arctan2(np.sin(mean_anom), np.cos(mean_anom))
    e_a = m_w + ecc * np.sin(m_w) + 0.5 * (ecc**2) * np.sin(2.0 * m_w)
    for _ in range(5):
        f_v = e_a - ecc * np.sin(e_a) - m_w
        f_d = np.maximum(1.0 - ecc * np.cos(e_a), 1e-12)
        e_a = e_a - f_v / f_d
    return e_a


def compute_transit_orbital_residuals(tr_df: pd.DataFrame, period_d: float, ecc: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit 5p background + 4p Thiele-Innes at published (P, e) and return orbital-only 1D AL wobble vs phase."""
    if tr_df.empty or not (np.isfinite(period_d) and period_d > 0.0):
        return np.array([]), np.array([]), np.array([]), np.array([]), np.array([])

    t_yr = tr_df["t_yr_rel_2017_5"].to_numpy(dtype=float)
    t_d = t_yr * 365.25
    psi = tr_df["scan_angle_rad"].to_numpy(dtype=float)
    pf = tr_df["parallax_factor_al"].to_numpy(dtype=float)
    y = tr_df["w_al_mas"].to_numpy(dtype=float)
    ye = np.hypot(tr_df["w_err_mas"].to_numpy(dtype=float), 0.03)
    w = 1.0 / (ye**2)

    ecc_c = float(np.clip(ecc if np.isfinite(ecc) else 0.0, 0.0, 0.92))
    best_chi2 = np.inf
    best_orb_obs = y
    best_phase = np.mod(t_d - t_d[0], period_d) / period_d
    best_curve_ph = np.linspace(0.0, 1.0, 200)
    best_curve_y = np.zeros(200)
    s_psi, c_psi = np.sin(psi), np.cos(psi)

    for phi0 in np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False):
        ph = np.mod((t_d - t_d[0]) / period_d - phi0 / (2.0 * np.pi), 1.0)
        m_anom = 2.0 * np.pi * ph
        e_anom = _solve_kepler_np(m_anom, ecc_c)
        xc = np.cos(e_anom) - ecc_c
        ys = np.sqrt(max(1.0 - ecc_c**2, 1e-6)) * np.sin(e_anom)

        X = np.column_stack(
            [
                s_psi,
                c_psi,
                pf,
                t_yr * s_psi,
                t_yr * c_psi,
                xc * c_psi,
                xc * s_psi,
                ys * c_psi,
                ys * s_psi,
            ]
        )
        Xw = X * w[:, None]
        beta = np.linalg.solve(X.T @ Xw + 1e-8 * np.eye(9), Xw.T @ y)
        pred = X @ beta
        chi2 = float(np.sum(w * ((y - pred) ** 2)))
        if chi2 < best_chi2:
            best_chi2 = chi2
            bg_5p = X[:, :5] @ beta[:5]
            best_orb_obs = y - bg_5p
            best_phase = ph
            e_g = _solve_kepler_np(2.0 * np.pi * best_curve_ph, ecc_c)
            xg = np.cos(e_g) - ecc_c
            yg = np.sqrt(max(1.0 - ecc_c**2, 1e-6)) * np.sin(e_g)
            amp_c = float(np.hypot(beta[5], beta[6]))
            amp_s = float(np.hypot(beta[7], beta[8]))
            best_curve_y = 0.707 * (amp_c * xg + amp_s * yg)

    return best_phase, best_orb_obs, ye, best_curve_ph, best_curve_y


def draw_m1_m2_cloud(row: pd.Series, phot_row: pd.Series, n_draws: int = 2500, seed: int = 77) -> tuple[np.ndarray, np.ndarray]:
    """Generate joint (M1, M2) posterior samples for Panel E."""
    rng = np.random.default_rng(seed)
    m1_m = _sf(row.get("m1_sed_msun"), 0.45)
    m1_e = max(_sf(row.get("m1_sed_err_msun"), 0.05), 0.015)
    m1_s = np.clip(rng.normal(m1_m, m1_e, size=n_draws), 0.08, None)

    plx = _sf(row.get("parallax_corr_mas"), 2.0)
    plx_e = float(np.hypot(max(_sf(row.get("parallax_err_mas", row.get("parallax_error", 0.05)), 0.02), 0.0), PARALLAX_BIAS_NOISE_MAS))
    per = _sf(row.get("period"), 500.0)
    per_e = max(_sf(row.get("period_error"), 1.0), 0.0)
    a0 = _sf(row.get("semi_major_axis"), float("nan"))
    a0_e = max(_sf(row.get("semi_major_axis_error"), 0.05), 0.0)

    if np.isfinite(a0) and a0 > 0.0:
        b_idx = int(phot_row["bit_index"]) if pd.notna(phot_row.get("bit_index")) else None
        corrs = phot_row.get("correlations")
        r12 = extract_pairwise_correlation(b_idx, corrs, "parallax", "period")
        r13 = extract_pairwise_correlation(b_idx, corrs, "parallax", "semi_major_axis")
        r23 = extract_pairwise_correlation(b_idx, corrs, "period", "semi_major_axis")
        cmat = np.array([[1.0, r12, r13], [r12, 1.0, r23], [r13, r23, 1.0]], dtype=float)
        ev, evec = np.linalg.eigh(cmat)
        cmat = evec @ np.diag(np.clip(ev, 1e-6, None)) @ evec.T
        stds = np.array([plx_e, per_e, a0_e])
        draws = rng.multivariate_normal([plx, per, a0], np.outer(stds, stds) * cmat, size=n_draws)
        fm_s = astrometric_mass_function(draws[:, 2], draws[:, 0], draws[:, 1])
    else:
        fm = _sf(row.get("computed_fms_msun", row.get("computed_fma_msun")), 1.0)
        fm_s = np.clip(rng.normal(fm, 0.12 * fm, size=n_draws), 0.05, None)

    m2_s = solve_dark_companion_mass(fm_s, m1_s, flux_ratio=0.0)
    ok = np.isfinite(m2_s) & (m2_s > 0.05) & (m2_s < 40.0)
    return m1_s[ok], m2_s[ok]


def render_six_panel_sheet(
    row: pd.Series,
    bg_cmd_df: pd.DataFrame,
    tr_df: pd.DataFrame,
    phot_row: pd.Series,
    boot_res: dict[str, object],
    out_path: Path,
    title_prefix: str = "Candidate",
) -> None:
    """Render standardized 6-panel visual diagnostic vetting sheet."""
    sid = int(row["source_id"])
    cohort = str(row.get("cohort", row.get("host_type", "Unknown")))
    fig, axes = plt.subplots(2, 3, figsize=(15.6, 9.4), dpi=135)
    (ax_cmd, ax_tr, ax_boot), (ax_sed, ax_post, ax_txt) = axes

    # --- Panel A: Gaia DR4 Dereddened CMD ---
    for coh_k, col_k, lbl_k in [("WD", "#93c5fd", "WD Pool"), ("sdB", "#c4b5fd", "sdB Pool"), ("M_dwarf", "#fca5a5", "M-Dwarf Pool")]:
        sub = bg_cmd_df[bg_cmd_df["cohort"] == coh_k]
        if not sub.empty:
            ax_cmd.scatter(sub["bp_rp_0"], sub["abs_g_0"], s=14, c=col_k, alpha=0.55, label=lbl_k)
    bprp0 = _sf(row.get("bp_rp_0"), _sf(row.get("bp_rp"), 0.5))
    absg0 = _sf(row.get("abs_g_0"), _sf(row.get("abs_g_mag_approx"), 10.0))
    ax_cmd.scatter([bprp0], [absg0], marker="*", s=210, c="#eab308", edgecolors="#1e293b", linewidths=1.1, zorder=6, label="Target")
    ax_cmd.invert_yaxis()
    ax_cmd.set_xlabel("$(G_{\\mathrm{BP}} - G_{\\mathrm{RP}})_0$ [mag]", fontsize=9.2)
    ax_cmd.set_ylabel("$M_{G,0}$ [mag]", fontsize=9.2)
    ax_cmd.set_title(f"A. Gaia DR4 CMD Locus ({cohort})", fontsize=9.8, fontweight="bold")
    ax_cmd.grid(True, ls=":", alpha=0.45)
    ax_cmd.legend(loc="upper right", fontsize=7.3)

    # --- Panel B: Raw Transit Astrometry Orbital Signal ---
    per_d = _sf(row.get("period"))
    ecc = _sf(row.get("eccentricity"), 0.0)
    ph_tr, orb_tr, err_tr, c_ph, c_y = compute_transit_orbital_residuals(tr_df, per_d, ecc)
    if len(ph_tr) > 0:
        ax_tr.errorbar(ph_tr, orb_tr, yerr=err_tr, fmt="o", markersize=3.8, color="#2563eb", alpha=0.78, elinewidth=0.7, label=f"FOV Transits (n={len(ph_tr)})")
        ax_tr.plot(c_ph, c_y, "-", color="#dc2626", lw=1.6, label="1D Projection Envelope")
        ax_tr.axhline(0.0, color="#64748b", ls="--", lw=0.9)
    else:
        ax_tr.text(0.5, 0.5, "No astrometric orbit", ha="center", va="center", transform=ax_tr.transAxes)
    ax_tr.set_xlabel(f"Orbital Phase ($P = {per_d:.2f}$ d)", fontsize=9.2)
    ax_tr.set_ylabel("5p-Subtracted AL Position [mas]", fontsize=9.2)
    ax_tr.set_title("B. Raw Transit Astrometry Wobble", fontsize=9.8, fontweight="bold")
    ax_tr.grid(True, ls=":", alpha=0.45)
    if len(ph_tr) > 0:
        ax_tr.legend(loc="upper right", fontsize=7.3)

    # --- Panel C: 500x JAX Blind Bootstrap P vs a0 ---
    bp = boot_res.get("boot_p_samples")
    ba = boot_res.get("boot_a0_samples")
    if bp is not None and len(bp) > 0:
        ax_boot.scatter(bp, ba, s=13, c="#0284c7", alpha=0.65, label="500× Blind Resamples")
        a0_pub = _sf(row.get("semi_major_axis"))
        if np.isfinite(per_d) and np.isfinite(a0_pub):
            ax_boot.plot(per_d, a0_pub, marker="+", markersize=12, markeredgewidth=2.2, color="#dc2626", label="Published Orbit")
        ax_boot.set_xscale("log")
    frac_p = _sf(boot_res.get("boot_frac_near_pub_p"), _sf(row.get("boot_frac_near_pub_p"), 0.0))
    ax_boot.set_xlabel("Bootstrap Period $P$ [days]", fontsize=9.2)
    ax_boot.set_ylabel("Semi-major Axis $a_0$ [mas]", fontsize=9.2)
    ax_boot.set_title(f"C. 500× JAX Bootstrap (frac near P = {frac_p:.2f})", fontsize=9.8, fontweight="bold")
    ax_boot.grid(True, which="both", ls=":", alpha=0.45)
    ax_boot.legend(loc="upper left", fontsize=7.3)

    # --- Panel D: 15-Band UV-Optical-IR SED ---
    obs_fl, uls = extract_star_sed_dict(phot_row)
    plx_c = _sf(row.get("parallax_corr_mas"), 2.0)
    dist_pc = 1000.0 / max(plx_c, 0.05)
    ebv = _sf(row.get("ebv_adopted"), 0.0)
    r_sed = _sf(row.get("radius_sed_rsun"), 0.1)
    t_sed = _sf(row.get("teff_sed_k"), 5000.0)
    m1_v = _sf(row.get("m1_sed_msun"), 0.45)
    m2_p16 = _sf(row.get("m2_sed_p16_msun"), 1.2)
    logg = 7.8 if cohort == "WD" else (5.4 if cohort == "sdB" else 4.8)

    # For M dwarfs, plot empirical Pecaut & Mamajek (2013) template across bands; for WD/sdB plot continuum
    b_all = [b.name for b in BAND_SPECS]
    lam_um = np.array([b.lambda_nm / 1000.0 for b in BAND_SPECS])
    lam_a = np.array([b.lambda_nm * 10.0 for b in BAND_SPECS])
    if cohort == "M_dwarf" and np.isfinite(m1_v) and 0.07 <= m1_v <= 0.85:
        f_host_emp = main_sequence_apparent_flambda(m1_v, dist_pc, ebv, b_all)
        if "G" in obs_fl and f_host_emp[b_all.index("G")] > 0:
            f_host_emp = f_host_emp * (obs_fl["G"][0] / f_host_emp[b_all.index("G")])
        ax_sed.plot(lam_um, lam_a * f_host_emp, color="#1e293b", lw=1.6, label=f"Empirical Host ({m1_v:.2f} M☉)")
    else:
        lam_grid_nm = np.geomspace(145.0, 4800.0, 220)
        r_ebv_cont = np.interp(lam_grid_nm, [b.lambda_nm for b in BAND_SPECS], [b.r_ebv for b in BAND_SPECS])
        dilation = ((r_sed * RSUN_CM) / (dist_pc * PC_CM)) ** 2
        f_cont = stellar_surface_flambda(t_sed, lam_grid_nm, logg=logg) * dilation * (10.0 ** (-0.4 * ebv * r_ebv_cont))
        ax_sed.plot(lam_grid_nm / 1000.0, (lam_grid_nm * 10.0) * f_cont, color="#1e293b", lw=1.6, label=f"Host ({m1_v:.2f} M☉)")

    f_s = main_sequence_apparent_flambda(m2_p16, dist_pc, ebv, b_all)
    f_t = 2.0 * main_sequence_apparent_flambda(0.5 * m2_p16, dist_pc, ebv, b_all)
    ax_sed.plot(lam_um, lam_a * f_s, "--", color="#dc2626", lw=1.3, label=f"Single MS ({m2_p16:.2f} M☉)")
    ax_sed.plot(lam_um, lam_a * f_t, ":", color="#d97706", lw=1.5, label=f"Twin MS (2×{0.5*m2_p16:.2f} M☉)")

    obs_b = [b for b in BAND_SPECS if b.name in obs_fl]
    if obs_b:
        ox = np.array([b.lambda_nm / 1000.0 for b in obs_b])
        oy = np.array([(b.lambda_nm * 10.0) * obs_fl[b.name][0] for b in obs_b])
        oe = np.array([(b.lambda_nm * 10.0) * np.hypot(obs_fl[b.name][1], 0.08 * obs_fl[b.name][0]) for b in obs_b])
        ax_sed.errorbar(ox, oy, yerr=oe, fmt="o", color="#2563eb", markersize=5.0, capsize=2.0, zorder=5, label=f"Observed ({len(obs_b)} bands)")
    if uls:
        ux = np.array([BAND_MAP[k].lambda_nm / 1000.0 for k in uls])
        uy = np.array([(BAND_MAP[k].lambda_nm * 10.0) * float(mag_to_flambda(uls[k], k)) for k in uls])
        ax_sed.scatter(ux, uy, marker="v", s=36, color="#64748b", zorder=4, label="5σ Upper Limit")

    ax_sed.set_xscale("log")
    ax_sed.set_yscale("log")
    ax_sed.set_xlim(0.13, 5.4)
    ax_sed.xaxis.set_major_locator(FixedLocator([0.15, 0.3, 0.5, 1.0, 2.2, 4.6]))
    ax_sed.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax_sed.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
    ax_sed.set_xlabel("Wavelength $\\lambda$ [$\\mu$m]", fontsize=9.2)
    ax_sed.set_ylabel("$\\lambda F_\\lambda$ [erg s$^{-1}$ cm$^{-2}$]", fontsize=9.2)
    dmag_t = _sf(row.get("delta_mag_twin_max"), float("nan"))
    sig_t = _sf(row.get("max_excess_sigma_twin_ms"), 0.0)
    t_lbl = f"Δm={dmag_t:+.1f} mag, {sig_t:.1f}σ" if np.isfinite(dmag_t) else f"{sig_t:.1f}σ"
    ax_sed.set_title(f"D. UV–IR SED (Twin MS: {t_lbl})", fontsize=9.6, fontweight="bold")
    ax_sed.grid(True, which="both", ls=":", alpha=0.45)
    ax_sed.legend(loc="lower left", fontsize=7.0, framealpha=0.9)

    # --- Panel E: Full-Covariance M1 vs M2 Posterior ---
    m1_c, m2_c = draw_m1_m2_cloud(row, phot_row, n_draws=2500, seed=sid % 100000)
    if len(m1_c) > 0:
        ax_post.scatter(m1_c, m2_c, s=9, c="#7c3aed", alpha=0.28, edgecolors="none")
    ax_post.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.5, label="NS Regime (1.38–2.5 M☉)")
    ax_post.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, label="Mass-Gap BH (2.5–5 M☉)")
    ax_post.axhline(1.38, color="#1e40af", ls="--", lw=1.0)
    ax_post.axhline(2.50, color="#b45309", ls="--", lw=1.0)
    m2_med = _sf(row.get("m2_sed_med_msun"))
    p_ns = _sf(row.get("prob_m2_gt_1p38"), 0.0) * 100.0
    ax_post.set_xlabel("Host Mass $M_1$ [$M_\\odot$]", fontsize=9.2)
    ax_post.set_ylabel("Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=9.2)
    ax_post.set_title(f"E. Covariance Posterior ($M_2={m2_med:.2f}\\,M_\\odot$, P>1.38={p_ns:.0f}%)", fontsize=9.8, fontweight="bold")
    ax_post.grid(True, ls=":", alpha=0.45)
    ax_post.legend(loc="upper left", fontsize=7.2)

    # --- Panel F: Quantitative Vetting Scorecard ---
    ax_txt.axis("off")
    degen_note = (
        "WD host: NS vs. close double-WD inner binary degeneracy"
        if cohort == "WD"
        else ("sdB host: stripped-star prior M2=" + f"{_sf(row.get('m2_stripped_sdb_med_msun'), 0.0):.2f} M☉" if cohort == "sdB" else "M-dwarf host: luminous MS & twin MS >3σ ruled out")
    )
    ir_ex = _sf(row.get("max_ir_excess_sigma_over_host"), float("nan"))
    ir_str = f"{ir_ex:.1f}σ" if np.isfinite(ir_ex) else "N/A (no IR)"
    lines = [
        f"{title_prefix}: Gaia DR4 {sid}",
        f"Cohort: {cohort}  |  Regime: {row.get('phase3_remnant_regime', 'N/A')}",
        f"Solution: {row.get('solution_type', 'N/A')}  |  Dist: {dist_pc:.1f} pc  |  G = {_sf(row.get('phot_g_mean_mag')):.2f}",
        f"Period: {per_d:.2f} d  |  a0 = {_sf(row.get('semi_major_axis')):.2f} mas  |  ecc = {ecc:.2f}",
        f"Significance = {_sf(row.get('significance')):.1f}  |  TUWE = {_sf(row.get('tuwe'), 1.0):.2f}  |  PDC p = {_sf(row.get('pdc_pvalue'), 0.5):.3f}",
        f"Bootstrap Unimodality: {frac_p*100:.1f}% near P_pub  |  Neighbors: {int(_sf(row.get('n_window_neighbors'), 0))}",
        f"Host M1: {m1_v:.2f} +/- {_sf(row.get('m1_sed_err_msun')):.2f} M☉ ({str(row.get('m1_method', ''))[:24]})",
        f"Dark M2: {m2_med:.2f} [{_sf(row.get('m2_sed_p16_msun')):.2f}, {_sf(row.get('m2_sed_p84_msun')):.2f}] M☉",
        f"SED Bands: {int(_sf(row.get('n_sed_bands'), 0))} det + {int(_sf(row.get('n_ir_upper_limits'), 0))} IR ULs | IR Excess: {ir_str}",
        f"Time-Domain: TESS={int(_sf(row.get('tess_n_sectors'), 0))} sec | ZTF={int(_sf(row.get('alerce_ztf_n_det'), 0))} | Rubin={int(_sf(row.get('rubin_pitt_n_epochs'), 0))} alerts",
        f"X-Ray: {bool(row.get('xray_detected', False))} ({str(row.get('xray_catalogs', '') or 'none')[:28]})",
        f"Gate Status: P2={bool(row.get('phase2_orbit_clean', True))} | P3={bool(row.get('phase3_sed_clean', True))} | P4={bool(row.get('phase4_clean', True))}",
        f"Note: {degen_note}",
    ]
    ax_txt.text(
        0.02,
        0.97,
        "\n".join(lines),
        va="top",
        ha="left",
        fontsize=8.5,
        family="monospace",
        bbox={"boxstyle": "round,pad=0.5", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1"},
        transform=ax_txt.transAxes,
    )
    ax_txt.set_title("F. Multi-Survey Vetting Dossier", fontsize=9.8, fontweight="bold")

    fig.suptitle(f"Gaia DR4 {sid} — Track A Dark-Remnant Vetting Sheet ({cohort})", fontsize=12.0, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    p1_bg = pd.read_parquet(DATA_DIR / "phase1_candidates.parquet")
    p4_surv = pd.read_parquet(DATA_DIR / "phase4_survivors.parquet")
    cal_p4 = pd.read_parquet(DATA_DIR / "phase4_calibration_timedomain.parquet")
    cal_p2 = pd.read_parquet(DATA_DIR / "phase2_calibration_bootstrap.parquet").set_index("source_id")
    transits_all = pd.read_parquet(DATA_DIR / "phase2_transit_astrometry.parquet")
    phot_all = pd.read_parquet(DATA_DIR / "phase3_sed_photometry.parquet")

    tr_map = {int(sid): grp.reset_index(drop=True) for sid, grp in transits_all.groupby("source_id")}
    phot_map = {int(r["source_id"]): r for _, r in phot_all.iterrows()}

    # 1. Render ALL 10 Calibration Suite benchmark sheets (6 positive + 4 negative controls)
    bench_sids = [int(x) for x in cal_p4["source_id"].tolist()]
    print(f"1. Generating 6-panel vetting sheets for all {len(bench_sids)} Calibration Suite benchmarks...", flush=True)
    for sid in bench_sids:
        crow = cal_p4[cal_p4["source_id"] == sid].iloc[0].copy()
        sol_t = str(crow.get("solution_type", "Orbital"))
        if sid in cal_p2.index:
            crow["phase2_orbit_clean"] = True if sol_t == "SB1" else bool(cal_p2.loc[sid, "bootstrap_reliable"])
            crow["pdc_pvalue"] = cal_p2.loc[sid, "pdc_pvalue"]
        tr = tr_map.get(sid, pd.DataFrame())
        bres = run_bootstrap_astrometry_vetting(
            tr,
            published_period_d=_sf(crow.get("period")),
            published_period_err_d=_sf(crow.get("period_error")),
            published_a0_mas=_sf(crow.get("semi_major_axis")),
            published_a0_err_mas=_sf(crow.get("semi_major_axis_error")),
            published_ecc=_sf(crow.get("eccentricity"), 0.0),
            n_boot=500,
            seed=42 + (sid % 10000),
        )
        render_six_panel_sheet(
            crow,
            p1_bg,
            tr,
            phot_map[sid],
            bres,
            SHEETS_DIR / f"calib_{sid}.png",
            title_prefix=str(crow["name"])[:28],
        )

    # 2. Render 6-panel vetting sheets for all 45 Phase 4 novel survivors
    print(f"2. Generating 6-panel diagnostic vetting sheets for all {len(p4_surv)} Phase 4 novel survivors...", flush=True)
    for idx, row in p4_surv.iterrows():
        sid = int(row["source_id"])
        tr = tr_map.get(sid, pd.DataFrame())
        bres = run_bootstrap_astrometry_vetting(
            tr,
            published_period_d=_sf(row.get("period")),
            published_period_err_d=_sf(row.get("period_error")),
            published_a0_mas=_sf(row.get("semi_major_axis")),
            published_a0_err_mas=_sf(row.get("semi_major_axis_error")),
            published_ecc=_sf(row.get("eccentricity"), 0.0),
            n_boot=500,
            seed=100 + idx,
        )
        render_six_panel_sheet(
            row,
            p1_bg,
            tr,
            phot_map[sid],
            bres,
            SHEETS_DIR / f"vetting_{sid}.png",
            title_prefix=f"Rank #{idx+1}",
        )
        if (idx + 1) % 15 == 0 or (idx + 1) == len(p4_surv):
            print(f"   progress: {idx + 1}/{len(p4_surv)} sheets rendered...", flush=True)

    print(f"3. Rendered {len(bench_sids) + len(p4_surv)} 6-panel diagnostic sheets in {time.perf_counter() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
