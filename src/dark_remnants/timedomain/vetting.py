"""Phase 4 physics & time-domain vetting:
- Astrometric-to-RVS radial velocity prediction and Keplerian single-epoch RVS orbit fitting
  (reproducing arXiv:2612.04279v1 Appendix B Fig. B.1 & Gaia BH4).
- Gaia DR4 vari_summary + phase-folded Rubin/ZTF light-curve eclipse rejection vs.
  short-period tidal ellipsoidal modulation (reproducing 5606657871648966016 & Gaia BH4).
- Isotropic X-ray luminosity (eROSITA / Swift 2SXPS / XMM / Chandra, reproducing Gaia BH10).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

TWO_PI_AU_PER_YR_KMS = 29.7846918  # 2 * pi * AU / JulianYear [km/s]
PC_TO_CM = 3.085677581491367e18
RSUN_AU = 0.00465047  # R_sun in AU


def _sf(val: object) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else float("nan")
    except Exception:
        return float("nan")


def predicted_astrometric_k1_kms(
    a0_mas: float,
    parallax_corr_mas: float,
    period_days: float,
    inclination_deg: float,
    eccentricity: float = 0.0,
) -> float:
    """Predict primary RV semi-amplitude K1 [km/s] for a dark companion from astrometric elements."""
    if not (np.isfinite(a0_mas) and np.isfinite(parallax_corr_mas) and np.isfinite(period_days)):
        return float("nan")
    if parallax_corr_mas <= 0.0 or period_days <= 0.0 or a0_mas <= 0.0:
        return float("nan")
    inc = inclination_deg if np.isfinite(inclination_deg) else 60.0
    ecc = float(np.clip(eccentricity if np.isfinite(eccentricity) else 0.0, 0.0, 0.98))
    a1_au = a0_mas / parallax_corr_mas
    p_yr = period_days / 365.25
    return float(TWO_PI_AU_PER_YR_KMS * (a1_au / p_yr) * abs(np.sin(np.deg2rad(inc))) / np.sqrt(1.0 - ecc**2))


def solve_kepler_numpy(mean_anom: np.ndarray, ecc: float) -> np.ndarray:
    """Solve E - e sin(E) = M via 6 Newton-Raphson iterations."""
    m = np.mod(mean_anom, 2.0 * np.pi)
    e_anom = m + ecc * np.sin(m) + 0.5 * (ecc**2) * np.sin(2.0 * m)
    for _ in range(6):
        f = e_anom - ecc * np.sin(e_anom) - m
        fp = 1.0 - ecc * np.cos(e_anom)
        e_anom = e_anom - f / np.maximum(fp, 1e-12)
    return e_anom


def fit_keplerian_rvs_epochs(
    rvs_df: pd.DataFrame,
    period_days: float,
    eccentricity: float = 0.0,
) -> dict[str, float | bool]:
    """Fit v(t) = gamma + C cos(nu) + S sin(nu) to Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE transits."""
    if rvs_df.empty or not (np.isfinite(period_days) and period_days > 0.0):
        return {
            "n_rvs_good": 0,
            "k1_rvs_fit_kms": float("nan"),
            "k1_rvs_fit_err_kms": float("nan"),
            "gamma_rvs_kms": float("nan"),
            "rms_rvs_kms": float("nan"),
            "iqr_rvs_kms": float("nan"),
            "r2_orbital_rv": float("nan"),
            "delta_chi2_orbital_rv": 0.0,
            "frac_sb2_epochs": 0.0,
        }

    df = rvs_df.copy()
    if "rv_validity_flag" in df.columns:
        valid_mask = df["rv_validity_flag"].fillna(1).astype(int) == 1
        df = df[valid_mask]
    t = pd.to_numeric(df["obs_time_rv"], errors="coerce").to_numpy(dtype=float)
    v = pd.to_numeric(df["radial_velocity"], errors="coerce").to_numpy(dtype=float)
    ve = pd.to_numeric(df["radial_velocity_error"], errors="coerce").to_numpy(dtype=float)
    sb2 = pd.to_numeric(df.get("rv_assumed_sb2", pd.Series(0, index=df.index)), errors="coerce").fillna(0).to_numpy(dtype=float)

    ok = np.isfinite(t) & np.isfinite(v) & np.isfinite(ve) & (ve > 0.0) & (ve < 60.0)
    n_good = int(np.sum(ok))
    if n_good < 5:
        return {
            "n_rvs_good": n_good,
            "k1_rvs_fit_kms": float("nan"),
            "k1_rvs_fit_err_kms": float("nan"),
            "gamma_rvs_kms": float("nan"),
            "rms_rvs_kms": float(np.std(v[ok])) if n_good >= 2 else float("nan"),
            "iqr_rvs_kms": float(np.percentile(v[ok], 75.0) - np.percentile(v[ok], 25.0)) if n_good >= 4 else float("nan"),
            "r2_orbital_rv": float("nan"),
            "delta_chi2_orbital_rv": 0.0,
            "frac_sb2_epochs": float(np.mean(sb2[ok] > 0)) if n_good >= 1 else 0.0,
        }

    t_ok, v_ok, ve_ok = t[ok], v[ok], np.hypot(ve[ok], 0.5)
    w = 1.0 / (ve_ok**2)
    gamma0 = float(np.sum(w * v_ok) / np.sum(w))
    chi2_const = float(np.sum(w * ((v_ok - gamma0) ** 2)))
    ss_tot = float(np.sum((v_ok - np.mean(v_ok)) ** 2))
    rms_rv = float(np.std(v_ok, ddof=1))
    iqr_rv = float(np.percentile(v_ok, 75.0) - np.percentile(v_ok, 25.0))
    ecc = float(np.clip(eccentricity if np.isfinite(eccentricity) else 0.0, 0.0, 0.95))

    # Scan 72 periastron phases phi0 in [0, 2*pi) so fit is independent of T0 epoch convention!
    n_phi = 72 if ecc > 0.02 else 1
    phi_grid = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    best_chi2 = np.inf
    best_ss_res = np.inf
    best_k1 = 0.0
    best_k1_err = float("nan")
    best_gamma = gamma0

    for phi0 in phi_grid:
        m_anom = (2.0 * np.pi * (t_ok - t_ok[0]) / period_days) - phi0
        e_anom = solve_kepler_numpy(m_anom, ecc)
        nu = 2.0 * np.arctan2(np.sqrt(1.0 + ecc) * np.sin(0.5 * e_anom), np.sqrt(1.0 - ecc) * np.cos(0.5 * e_anom))
        design = np.column_stack([np.ones_like(nu), np.cos(nu), np.sin(nu)])
        w_design = design * w[:, None]
        xtwx = design.T @ w_design + 1e-8 * np.eye(3)
        cov = np.linalg.inv(xtwx)
        beta = cov @ (w_design.T @ v_ok)
        pred = design @ beta
        chi2 = float(np.sum(w * ((v_ok - pred) ** 2)))
        # Also evaluate unweighted OLS residual sum of squares for R^2 orbital coherence
        beta_ols, _, _, _ = np.linalg.lstsq(design, v_ok, rcond=None)
        ss_res = float(np.sum((v_ok - (design @ beta_ols)) ** 2))
        if ss_res < best_ss_res:
            best_ss_res = ss_res
        if chi2 < best_chi2:
            best_chi2 = chi2
            a_c, b_s = float(beta[1]), float(beta[2])
            k1_val = float(np.hypot(a_c, b_s))
            if k1_val > 1e-6:
                grad = np.array([a_c / k1_val, b_s / k1_val])
                var_k1 = float(grad @ cov[1:, 1:] @ grad)
                best_k1_err = float(np.sqrt(max(var_k1, 0.25)))
            else:
                best_k1_err = float(np.sqrt(max(0.5 * (cov[1, 1] + cov[2, 2]), 0.25)))
            best_k1 = k1_val
            best_gamma = float(beta[0])

    r2_orb = float(np.clip(1.0 - (best_ss_res / max(ss_tot, 1e-9)), 0.0, 1.0))
    return {
        "n_rvs_good": n_good,
        "k1_rvs_fit_kms": best_k1,
        "k1_rvs_fit_err_kms": best_k1_err,
        "gamma_rvs_kms": best_gamma,
        "rms_rvs_kms": rms_rv,
        "iqr_rvs_kms": iqr_rv,
        "r2_orbital_rv": r2_orb,
        "delta_chi2_orbital_rv": max(chi2_const - best_chi2, 0.0),
        "frac_sb2_epochs": float(np.mean(sb2[ok] > 0)),
    }


def expected_ellipsoidal_semi_amp_mag(
    m1_msun: float,
    m2_msun: float,
    radius1_rsun: float,
    period_days: float,
    inclination_deg: float = 60.0,
) -> float:
    """Morris & Naftilan (1993) leading-order tidal ellipsoidal semi-amplitude [mag]."""
    if not (np.isfinite(m1_msun) and np.isfinite(m2_msun) and np.isfinite(radius1_rsun) and np.isfinite(period_days)):
        return 0.0
    if m1_msun <= 0.0 or m2_msun <= 0.0 or radius1_rsun <= 0.0 or period_days <= 0.0:
        return 0.0
    p_yr = period_days / 365.25
    a_tot_au = ((m1_msun + m2_msun) * (p_yr**2)) ** (1.0 / 3.0)
    r_over_a = (radius1_rsun * RSUN_AU) / max(a_tot_au, 1e-6)
    if r_over_a > 0.65:
        r_over_a = 0.65
    q = m2_msun / m1_msun
    inc = inclination_deg if np.isfinite(inclination_deg) else 60.0
    sin2_i = float(np.sin(np.deg2rad(inc)) ** 2)
    # Typical optical limb/gravity darkening prefactor alpha_ellip ~ 0.18 * 1.0857 mag
    return float(0.195 * q * (r_over_a**3) * sin2_i)


def evaluate_phase_folded_lc(lc_df: pd.DataFrame, period_days: float) -> dict[str, float | bool]:
    """Phase-fold external Rubin/ZTF epochs to search for localized eclipses or ellipsoidal waves."""
    if lc_df.empty or not (np.isfinite(period_days) and period_days > 0.0):
        return {
            "ext_lc_n_epochs": 0,
            "ext_lc_eclipse_dip_sigma": 0.0,
            "ext_lc_flag_eclipse": False,
        }

    # Subtract per-(survey, band) median magnitude so multi-band ugrizy / gr epochs combine cleanly!
    df = lc_df.copy()
    df["dmag"] = df["mag"] - df.groupby(["survey", "band"])["mag"].transform("median")
    df = df[np.isfinite(df["dmag"]) & np.isfinite(df["mag_err"]) & (df["mag_err"] > 0.0)]
    n_ep = len(df)
    if n_ep < 18:
        return {
            "ext_lc_n_epochs": int(n_ep),
            "ext_lc_eclipse_dip_sigma": 0.0,
            "ext_lc_flag_eclipse": False,
        }

    phase = np.mod(df["mjd"].to_numpy(dtype=float), period_days) / period_days
    dmag = df["dmag"].to_numpy(dtype=float)
    merr = np.hypot(df["mag_err"].to_numpy(dtype=float), 0.015)

    # Scan 20 overlapping phase windows of width 0.08 searching for positive dmag (faintward eclipse dip)
    # requiring >= 3 in-dip points so single-epoch cosmic-ray/cloud outliers never trigger false eclipses!
    max_dip_sig = 0.0
    max_dip_mag = 0.0
    centers = np.linspace(0.0, 1.0, 25, endpoint=False)
    for c in centers:
        dist_p = np.abs(((phase - c + 0.5) % 1.0) - 0.5)
        in_dip = dist_p <= 0.045
        out_dip = dist_p >= 0.12
        if int(np.sum(in_dip)) >= 3 and int(np.sum(out_dip)) >= 10:
            w_in = 1.0 / (merr[in_dip] ** 2)
            mean_in = float(np.sum(w_in * dmag[in_dip]) / np.sum(w_in))
            err_in = float(1.0 / np.sqrt(np.sum(w_in)))
            base_out = float(np.median(dmag[out_dip]))
            scatter_out = float(1.4826 * np.median(np.abs(dmag[out_dip] - base_out)))
            eff_err = float(np.hypot(err_in, max(scatter_out / np.sqrt(np.sum(in_dip)), 0.01)))
            dip_mag = mean_in - base_out
            dip_sig = dip_mag / eff_err
            if dip_sig > max_dip_sig:
                max_dip_sig = dip_sig
                max_dip_mag = dip_mag

    flag_ecl = bool(max_dip_sig >= 5.0 and max_dip_mag >= 0.07)
    return {
        "ext_lc_n_epochs": int(n_ep),
        "ext_lc_eclipse_dip_sigma": float(max_dip_sig),
        "ext_lc_flag_eclipse": flag_ecl,
    }


def evaluate_phase4_star(
    cand_row: pd.Series,
    md_row: pd.Series,
    rvs_df: pd.DataFrame,
    lc_df: pd.DataFrame,
) -> dict[str, object]:
    """Evaluate all Phase 4 photometric, RVS/ground-RV, and X-ray/pulsar gates for one star."""
    sol_type = str(cand_row.get("solution_type", "Orbital"))
    period_d = _sf(cand_row.get("period"))
    ecc = _sf(cand_row.get("eccentricity", 0.0))
    inc = _sf(cand_row.get("inclination", 60.0))
    a0_mas = _sf(cand_row.get("semi_major_axis"))
    plx_mas = _sf(cand_row.get("parallax_corr_mas"))
    dist_pc = 1000.0 / max(plx_mas, 0.05) if np.isfinite(plx_mas) else _sf(cand_row.get("distance_pc", 500.0))
    k1_pub = _sf(cand_row.get("semi_amplitude_primary"))

    m1 = _sf(cand_row.get("m1_sed_msun", cand_row.get("published_m1_msun", 0.45)))
    m2 = _sf(cand_row.get("m2_sed_med_msun", cand_row.get("computed_m2_dark_msun", 1.5)))
    r1 = _sf(cand_row.get("radius_sed_rsun", 0.35))

    # 1. RVS Single-Epoch & Summary Velocity Vetting
    k1_pred = predicted_astrometric_k1_kms(a0_mas, plx_mas, period_d, inc, ecc)
    rvs_fit = fit_keplerian_rvs_epochs(rvs_df, period_d, ecc)
    n_rvs = int(rvs_fit["n_rvs_good"])
    k1_obs = float(rvs_fit["k1_rvs_fit_kms"])
    k1_obs_err = float(rvs_fit["k1_rvs_fit_err_kms"])
    r2_rv = float(rvs_fit["r2_orbital_rv"])
    iqr_rv = float(rvs_fit["iqr_rvs_kms"])

    # Fallback to vari_rad_vel_statistics ONLY when DataLink RVS epochs were not downloaded
    vrv_n = _sf(md_row.get("num_selected_rv", 0))
    vrv_std = _sf(md_row.get("std_dev_rv"))
    if rvs_df.empty and n_rvs < 5 and np.isfinite(vrv_n) and vrv_n >= 8 and np.isfinite(vrv_std):
        n_rvs = int(vrv_n)
        k1_obs = float(np.sqrt(2.0) * vrv_std)
        k1_obs_err = max(0.25 * k1_obs, 3.0)

    # Gate A: Astrometric orbit predicts large RV wobble, but RVS shows nearly stationary star (Appendix B impostor!)
    flag_rvs_astrom_mismatch = False
    if sol_type != "SB1" and np.isfinite(k1_pred) and k1_pred >= 18.0 and n_rvs >= 6 and np.isfinite(k1_obs):
        diff_sig = (k1_pred - k1_obs) / float(np.hypot(k1_obs_err if np.isfinite(k1_obs_err) else 4.0, 0.15 * k1_pred))
        if k1_obs < 0.38 * k1_pred and diff_sig >= 3.5:
            flag_rvs_astrom_mismatch = True

    # Gate B: Short-period SB1 orbit coherence check on raw EPOCH_PARAMETERS_RVS_SINGLE
    # Eliminates faint-RVS (SNR ~ 1-2) CCF noise-spike & 2-outlier eccentric spike artifacts while passing Gaia BH4 (R2=0.984, IQR/K=1.02)
    frac_dbl = _sf(cand_row.get("fraction_double_lined", 0.0))
    flag_sb1_rvs_spurious = False
    if sol_type == "SB1":
        if (np.isfinite(frac_dbl) and frac_dbl > 0.25) or float(rvs_fit["frac_sb2_epochs"]) > 0.25:
            flag_sb1_rvs_spurious = True
        elif n_rvs >= 6 and np.isfinite(k1_pub) and k1_pub > 15.0:
            if (
                (not np.isfinite(k1_obs))
                or (k1_obs < 0.65 * k1_pub)
                or (np.isfinite(r2_rv) and r2_rv < 0.65)
                or ((not np.isfinite(ecc) or ecc < 0.75) and np.isfinite(iqr_rv) and iqr_rv < 0.45 * k1_pub)
            ):
                flag_sb1_rvs_spurious = True

    # 2. Photometric Eclipse Rejection & Ellipsoidal Confirmation
    in_veb = bool(cand_row.get("in_vari_eclipsing_binary", False)) or pd.notna(md_row.get("veb_frequency"))
    in_flare = bool(md_row.get("in_vari_flaring_star", False))
    g_med = _sf(md_row.get("median_mag_g_fov"))
    g_min = _sf(md_row.get("min_mag_g_fov"))
    g_max = _sf(md_row.get("max_mag_g_fov"))
    g_range = _sf(md_row.get("range_mag_g_fov"))
    g_skew = _sf(md_row.get("skewness_mag_g_fov"))
    g_snr = _sf(md_row.get("std_dev_over_rms_err_mag_g_fov"))
    g_out = _sf(md_row.get("outlier_median_g_fov"))

    faint_excursion = (g_max - g_med) if (np.isfinite(g_max) and np.isfinite(g_med)) else 0.0
    bright_excursion = (g_med - g_min) if (np.isfinite(g_med) and np.isfinite(g_min)) else 0.0

    # Gaia vari_summary eclipse detector (positive mag skewness = downward flux dips; calibrated on 5606657871648966016!)
    gaia_summary_eclipse = bool(
        (not in_flare)
        and np.isfinite(g_skew)
        and np.isfinite(g_snr)
        and (g_skew >= 0.90)
        and (faint_excursion >= 0.08)
        and (faint_excursion >= 1.8 * max(bright_excursion, 0.01))
        and (g_snr >= 8.0 or (np.isfinite(g_out) and g_out >= 25.0))
    )

    lc_eval = evaluate_phase_folded_lc(lc_df, period_d)
    flag_eclipse = bool(in_veb or gaia_summary_eclipse or bool(lc_eval["ext_lc_flag_eclipse"]))

    # Ellipsoidal / Beaming modulation check on short-period binaries (P < 12 d, e.g., Gaia BH4!)
    a_ellip_pred = expected_ellipsoidal_semi_amp_mag(m1, m2, r1, period_d, inc)
    ellipsoidal_candidate = bool(
        (not flag_eclipse)
        and np.isfinite(period_d)
        and (period_d < 12.0)
        and np.isfinite(g_snr)
        and (g_snr >= 3.5)
        and np.isfinite(g_range)
        and (0.008 <= g_range <= 0.22)
        and (not np.isfinite(g_skew) or abs(g_skew) < 0.75)
    )

    # 3. High-Energy X-Ray Luminosity & Pulsar Counterpart
    xray_det = bool(md_row.get("xray_detected", False))
    fx_cgs = _sf(md_row.get("xray_flux_cgs"))
    lx_erg_s = float(4.0 * np.pi * ((dist_pc * PC_TO_CM) ** 2) * fx_cgs) if (xray_det and np.isfinite(fx_cgs) and fx_cgs > 0) else float("nan")
    psr_name = str(md_row.get("pulsar_match", "")).strip() if pd.notna(md_row.get("pulsar_match")) else ""

    reasons: list[str] = []
    if flag_rvs_astrom_mismatch:
        reasons.append(f"rvs_amplitude_mismatch(obs={k1_obs:.1f}_vs_pred={k1_pred:.1f}kms)")
    if flag_sb1_rvs_spurious:
        reasons.append("sb1_rvs_spurious_or_sb2")
    if flag_eclipse:
        reasons.append("photometric_eclipse_detected")

    return {
        "source_id": int(cand_row["source_id"]),
        "k1_astrom_pred_kms": k1_pred,
        "n_rvs_epochs": n_rvs,
        "k1_rvs_obs_kms": k1_obs,
        "k1_rvs_obs_err_kms": k1_obs_err,
        "rms_rvs_kms": rvs_fit["rms_rvs_kms"],
        "iqr_rvs_kms": iqr_rv,
        "r2_orbital_rv": r2_rv,
        "delta_chi2_orbital_rv": float(rvs_fit["delta_chi2_orbital_rv"]),
        "gaia_g_var_snr": g_snr,
        "gaia_g_range_mag": g_range,
        "gaia_g_skewness": g_skew,
        "ellipsoidal_pred_mag": a_ellip_pred,
        "ellipsoidal_candidate": ellipsoidal_candidate,
        "rubin_pitt_n_epochs": int(md_row.get("rubin_pitt_n_epochs", 0) or 0),
        "fink_lsst_n_alerts": int(md_row.get("fink_lsst_n_alerts", 0) or 0),
        "alerce_ztf_n_det": int(md_row.get("alerce_ztf_n_det", 0) or 0),
        "tess_n_sectors": int(md_row.get("tess_n_sectors", 0) or 0),
        "ext_lc_n_epochs": int(lc_eval["ext_lc_n_epochs"]),
        "ext_lc_eclipse_dip_sigma": float(lc_eval["ext_lc_eclipse_dip_sigma"]),
        "xray_detected": xray_det,
        "xray_catalogs": str(md_row.get("xray_catalogs", "") or ""),
        "lx_erg_s": lx_erg_s,
        "pulsar_match": psr_name,
        "lamost_rv_kms": _sf(md_row.get("lamost_rv_kms")),
        "apogee_rv_kms": _sf(md_row.get("apogee_rv_kms")),
        "flag_rvs_astrom_mismatch": flag_rvs_astrom_mismatch,
        "flag_sb1_rvs_spurious": flag_sb1_rvs_spurious,
        "flag_photometric_eclipse": flag_eclipse,
        "phase4_clean": len(reasons) == 0,
        "phase4_reject_reasons": "; ".join(reasons) if reasons else "ok",
    }
