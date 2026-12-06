"""Phase 3 Step B: Infer cohort host masses (M1), full-covariance companion masses (M2),
and vet all Phase 2 survivors + Calibration Suite benchmarks against UV-optical-IR SEDs.
"""

from __future__ import annotations

import json
from pathlib import Path
import time
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import save_parquet
from dark_remnants.cohorts import classify_remnant_regime
from dark_remnants.sed.stellar_models import (
    BAND_MAP,
    BAND_SPECS,
    evaluate_sed_luminous_rejection,
    fit_single_star_sed,
    mag_to_flambda,
    main_sequence_apparent_flambda,
    mann2019_mass_from_mks,
    model_apparent_flambda,
    monte_carlo_companion_mass_cov,
    wd_mass_from_radius_teff,
    wd_radius_rsun_from_mass_teff,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

# Conservative all-sky 5-sigma non-detection thresholds (2MASS PSC & CatWISE2020)
ALLSKY_IR_5SIG_UL = {
    "J": 16.2,
    "H": 15.5,
    "Ks": 15.1,
    "W1": 17.4,
    "W2": 16.3,
}


def _sf(val: object) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else float("nan")
    except Exception:
        return float("nan")


def extract_star_sed_dict(phot_row: pd.Series) -> tuple[dict[str, tuple[float, float]], dict[str, float]]:
    """Build {band_name: (F_lambda, sigma_F_lambda)} and {band_name: upper_limit_mag} for one star."""
    obs: dict[str, tuple[float, float]] = {}

    def add_mag_err(band: str, mag_val: float, err_val: float) -> None:
        if np.isfinite(mag_val) and 2.0 < mag_val < 26.0:
            sig_m = err_val if (np.isfinite(err_val) and err_val > 0.002) else 0.03
            sig_m = float(np.clip(sig_m, 0.015, 0.50))
            fl = float(mag_to_flambda(mag_val, band))
            fl_err = fl * (np.log(10.0) / 2.5) * sig_m
            obs[band] = (fl, fl_err)

    def add_gaia_band(band: str, mag_col: str, snr_col: str) -> None:
        m = _sf(phot_row.get(mag_col))
        snr = _sf(phot_row.get(snr_col))
        err = (1.0857 / snr) if (np.isfinite(snr) and snr > 1.0) else 0.03
        add_mag_err(band, m, err)

    # UV: GALEX
    add_mag_err("FUV", _sf(phot_row.get("fuv_mag")), _sf(phot_row.get("fuv_err")))
    add_mag_err("NUV", _sf(phot_row.get("nuv_mag")), _sf(phot_row.get("nuv_err")))

    # Optical: Gaia DR4 core photometry
    add_gaia_band("BP", "phot_bp_mean_mag", "phot_bp_mean_flux_over_error")
    add_gaia_band("G", "phot_g_mean_mag", "phot_g_mean_flux_over_error")
    add_gaia_band("RP", "phot_rp_mean_mag", "phot_rp_mean_flux_over_error")

    # Optical narrow/medium bands: prefer Gaia XP GSPC synthetic SDSS, fallback to PS1 or SkyMapper
    for b_sed, gspc_m, gspc_snr, ps1_m, ps1_e, sm_m, sm_e in [
        ("u_sdss", "u_sdss_mag", "u_sdss_flux_over_error", "", "", "smss_u_mag", "smss_u_err"),
        ("g_sdss", "g_sdss_mag", "g_sdss_flux_over_error", "ps1_g_mag", "ps1_g_err", "smss_g_mag", "smss_g_err"),
        ("r_sdss", "r_sdss_mag", "r_sdss_flux_over_error", "ps1_r_mag", "ps1_r_err", "smss_r_mag", "smss_r_err"),
        ("i_sdss", "i_sdss_mag", "i_sdss_flux_over_error", "ps1_i_mag", "ps1_i_err", "smss_i_mag", "smss_i_err"),
        ("z_sdss", "z_sdss_mag", "z_sdss_flux_over_error", "ps1_z_mag", "ps1_z_err", "smss_z_mag", "smss_z_err"),
    ]:
        gm = _sf(phot_row.get(gspc_m))
        gsnr = _sf(phot_row.get(gspc_snr))
        if np.isfinite(gm) and (not np.isfinite(gsnr) or gsnr >= 3.0):
            add_mag_err(b_sed, gm, (1.0857 / gsnr) if (np.isfinite(gsnr) and gsnr > 1.0) else 0.04)
        elif ps1_m and np.isfinite(_sf(phot_row.get(ps1_m))):
            add_mag_err(b_sed, _sf(phot_row.get(ps1_m)), _sf(phot_row.get(ps1_e)))
        elif sm_m and np.isfinite(_sf(phot_row.get(sm_m))):
            add_mag_err(b_sed, _sf(phot_row.get(sm_m)), _sf(phot_row.get(sm_e)))

    # Near-IR: 2MASS
    add_mag_err("J", _sf(phot_row.get("j_mag")), _sf(phot_row.get("j_err")))
    add_mag_err("H", _sf(phot_row.get("h_mag")), _sf(phot_row.get("h_err")))
    add_mag_err("Ks", _sf(phot_row.get("ks_mag")), _sf(phot_row.get("ks_err")))

    # Mid-IR: AllWISE / CatWISE2020
    add_mag_err("W1", _sf(phot_row.get("w1_mag")), _sf(phot_row.get("w1_err")))
    add_mag_err("W2", _sf(phot_row.get("w2_mag")), _sf(phot_row.get("w2_err")))

    # Build genuine non-detection upper limits for all-sky IR bands
    uls: dict[str, float] = {}
    tmass_unmatched = not np.isfinite(_sf(phot_row.get("tmass_sep_arcsec")))
    for jb in ("J", "H", "Ks"):
        if jb not in obs and tmass_unmatched:
            uls[jb] = ALLSKY_IR_5SIG_UL[jb]
    wise_unmatched = (not np.isfinite(_sf(phot_row.get("allwise_sep_arcsec")))) and (
        not np.isfinite(_sf(phot_row.get("catwise_sep_arcsec")))
    )
    for wb in ("W1", "W2"):
        if wb not in obs and wise_unmatched:
            uls[wb] = ALLSKY_IR_5SIG_UL[wb]

    return obs, uls


def galactic_latitude_deg(phot_row: pd.Series) -> float:
    """Compute Galactic latitude b [deg] from (ra, dec) ICRS coordinates (never substituting dec)."""
    b_cached = _sf(phot_row.get("b"))
    if np.isfinite(b_cached):
        return float(b_cached)
    ra_deg = _sf(phot_row.get("ra"))
    dec_deg = _sf(phot_row.get("dec"))
    if np.isfinite(ra_deg) and np.isfinite(dec_deg):
        return float(SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs").galactic.b.deg)
    return 30.0


def infer_ebv(phot_row: pd.Series, distance_pc: float) -> float:
    """Adopt physical line-of-sight E(B-V) [mag] combining Apsis 3D priors and Galactic latitude geometry."""
    candidates = [
        _sf(phot_row.get("ebminv_esphs")),
        _sf(phot_row.get("ebminv_gspphot")),
        _sf(phot_row.get("ag_gspphot")) / 2.74 if np.isfinite(_sf(phot_row.get("ag_gspphot"))) else float("nan"),
        _sf(phot_row.get("ag")) / 2.74 if np.isfinite(_sf(phot_row.get("ag"))) else float("nan"),
    ]
    finite_c = [max(c, 0.0) for c in candidates if np.isfinite(c)]
    if finite_c:
        ebv = float(finite_c[0])
    else:
        sfd = _sf(phot_row.get("ebv_sfd_galex"))
        if np.isfinite(sfd) and sfd >= 0.0:
            # Exponential disk dust fraction integrated to distance_pc using true Galactic latitude |b| (scale height ~ 140 pc)
            b_rad = abs(np.deg2rad(galactic_latitude_deg(phot_row)))
            z_pc = distance_pc * max(np.sin(b_rad), 0.12)
            frac = 1.0 - np.exp(-z_pc / 140.0)
            ebv = float(sfd * frac)
        else:
            ebv = 0.0

    # Stars inside the 85 pc Local Bubble cavity have negligible foreground dust (< 0.025 mag)
    if distance_pc < 85.0:
        ebv = min(ebv, 0.025)
    return float(np.clip(ebv, 0.0, 2.5))


def infer_host_mass_m1(
    cohort: str,
    phot_row: pd.Series,
    sed_fit: dict[str, float],
    distance_pc: float,
    distance_err_pc: float,
    ebv: float,
    fallback_m1: float,
    fallback_m1_err: float,
) -> tuple[float, float, str]:
    """Infer cohort-appropriate primary stellar mass M1 +/- sigma_M1 [Msun] and method tag."""
    dm = 5.0 * np.log10(max(distance_pc, 0.1)) - 5.0
    dm_err = (5.0 / np.log(10.0)) * (distance_err_pc / max(distance_pc, 0.1))

    if cohort == "M_dwarf":
        ks = _sf(phot_row.get("ks_mag"))
        ks_e = _sf(phot_row.get("ks_err"))
        if np.isfinite(ks):
            mks_0 = ks - dm - ebv * BAND_MAP["Ks"].r_ebv
            mks_err = float(np.hypot(ks_e if np.isfinite(ks_e) else 0.04, dm_err))
            if 3.8 <= mks_0 <= 11.2:
                m1, m1_e = mann2019_mass_from_mks(mks_0, mks_err)
                return m1, m1_e, "Mann+2019_2MASS_MKs"

        w1 = _sf(phot_row.get("w1_mag"))
        w1_e = _sf(phot_row.get("w1_err"))
        if np.isfinite(w1):
            mw1_0 = w1 - dm - ebv * BAND_MAP["W1"].r_ebv
            # Empirical (Ks - W1)_0 ~ +0.15 +/- 0.07 mag across M0V-M6V (Pecaut & Mamajek 2013)
            mks_est = mw1_0 + 0.15
            mks_err = float(np.sqrt((w1_e if np.isfinite(w1_e) else 0.05) ** 2 + dm_err**2 + 0.08**2))
            if 3.8 <= mks_est <= 11.2:
                m1, m1_e = mann2019_mass_from_mks(mks_est, mks_err)
                return m1, float(np.hypot(m1_e, 0.02)), "Mann+2019_WISE_MW1_proxy"

        # Fallback: Mann+19-anchored M_G,0 interpolation
        g_mag = _sf(phot_row.get("phot_g_mean_mag"))
        if np.isfinite(g_mag):
            mg_0 = g_mag - dm - ebv * BAND_MAP["G"].r_ebv
            # Empirical M_G,0 -> M_Ks,0 mapping for single M dwarfs
            mg_pts = np.array([7.85, 8.82, 9.82, 10.80, 11.65, 12.65, 14.35, 16.20])
            mks_pts = np.array([4.66, 5.29, 6.02, 6.80, 7.45, 8.17, 9.25, 10.05])
            mks_est = float(np.interp(np.clip(mg_0, 7.8, 16.2), mg_pts, mks_pts))
            m1, m1_e = mann2019_mass_from_mks(mks_est, float(np.hypot(dm_err, 0.20)))
            return m1, max(m1_e, 0.10 * m1), "Mann+2019_MG0_fallback"

    elif cohort == "WD":
        r_sed = _sf(sed_fit.get("radius_sed_rsun"))
        r_err = _sf(sed_fit.get("radius_sed_err_rsun"))
        t_sed = _sf(sed_fit.get("teff_sed_k"))
        t_err = _sf(sed_fit.get("teff_sed_err_k"))
        gf_m = _sf(phot_row.get("gf21_mass_h"))
        gf_me = _sf(phot_row.get("gf21_mass_h_err"))

        if np.isfinite(r_sed) and np.isfinite(t_sed) and r_sed > 0.0:
            m_sed, me_sed = wd_mass_from_radius_teff(r_sed, r_err, t_sed, t_err)
            if np.isfinite(gf_m) and 0.18 <= gf_m <= 1.36 and abs(gf_m - m_sed) < 0.18:
                # Inverse-variance consensus of our multi-band SED fit and Gentile Fusillo+21 H-atmosphere fit
                w1 = 1.0 / max(me_sed**2, 0.03**2)
                w2 = 1.0 / max((gf_me if np.isfinite(gf_me) else 0.06) ** 2, 0.03**2)
                m_c = (w1 * m_sed + w2 * gf_m) / (w1 + w2)
                me_c = float(np.hypot(1.0 / np.sqrt(w1 + w2), 0.5 * abs(m_sed - gf_m)))
                return float(m_c), me_c, "WD_SED_and_GF21_consensus"
            return m_sed, me_sed, "WD_SED_Bedard20_Althaus13"

    elif cohort == "sdB":
        return 0.45, 0.10, "sdB_canonical_0.45Msun"

    # Generic / benchmark fallback
    m_fb = fallback_m1 if (np.isfinite(fallback_m1) and fallback_m1 > 0.0) else 0.60
    me_fb = fallback_m1_err if (np.isfinite(fallback_m1_err) and fallback_m1_err > 0.0) else 0.10
    return float(m_fb), float(me_fb), "published_or_prior_fallback"


def _build_coupled_m1_sampler(
    cohort: str,
    m1_method: str,
    phot_row: pd.Series,
    sed_fit: dict[str, float],
    plx_corr: float,
    ebv: float,
    ebv_err: float,
    m1_nom: float,
    m1_err_nom: float,
):
    """Build a vectorized M1(parallax_draw) callback so Cov(M1, parallax) is propagated exactly."""
    mann_coeffs = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4], dtype=float)

    def _mann_vec(mks_arr: np.ndarray) -> np.ndarray:
        x = np.clip(mks_arr, 4.0, 11.0) - 7.5
        log_m = (
            mann_coeffs[0]
            + mann_coeffs[1] * x
            + mann_coeffs[2] * (x**2)
            + mann_coeffs[3] * (x**3)
            + mann_coeffs[4] * (x**4)
            + mann_coeffs[5] * (x**5)
        )
        return 10.0**log_m

    if cohort == "M_dwarf" and m1_method == "Mann+2019_2MASS_MKs":
        ks = _sf(phot_row.get("ks_mag"))
        ks_e = _sf(phot_row.get("ks_err"))
        sig_ks = float(np.hypot(ks_e if np.isfinite(ks_e) else 0.04, ebv_err * BAND_MAP["Ks"].r_ebv))

        def _sample_mdwarf_ks(plx_s: np.ndarray, rng: np.random.Generator) -> np.ndarray:
            d_s = 1000.0 / np.clip(plx_s, 0.05, None)
            dm_s = 5.0 * np.log10(d_s) - 5.0
            ks_s = rng.normal(ks, max(sig_ks, 0.02), size=len(plx_s))
            mks_0_s = ks_s - dm_s - ebv * BAND_MAP["Ks"].r_ebv
            m_base = _mann_vec(mks_0_s)
            # 2.5% intrinsic Mann+2019 scatter (plus 5% margin outside core [4.5, 10.0] domain)
            frac_sc = np.where((mks_0_s < 4.5) | (mks_0_s > 10.0), np.hypot(0.025, 0.05), 0.025)
            return m_base * (1.0 + rng.normal(0.0, frac_sc))

        return _sample_mdwarf_ks

    if cohort == "M_dwarf" and m1_method == "Mann+2019_WISE_MW1_proxy":
        w1 = _sf(phot_row.get("w1_mag"))
        w1_e = _sf(phot_row.get("w1_err"))
        sig_w1 = float(np.sqrt((w1_e if np.isfinite(w1_e) else 0.05) ** 2 + 0.08**2 + (ebv_err * BAND_MAP["W1"].r_ebv) ** 2))

        def _sample_mdwarf_w1(plx_s: np.ndarray, rng: np.random.Generator) -> np.ndarray:
            d_s = 1000.0 / np.clip(plx_s, 0.05, None)
            dm_s = 5.0 * np.log10(d_s) - 5.0
            w1_s = rng.normal(w1, sig_w1, size=len(plx_s))
            mks_est_s = (w1_s - dm_s - ebv * BAND_MAP["W1"].r_ebv) + 0.15
            m_base = _mann_vec(mks_est_s)
            return m_base * (1.0 + rng.normal(0.0, 0.035, size=len(plx_s))) + rng.normal(0.0, 0.02, size=len(plx_s))

        return _sample_mdwarf_w1

    if cohort == "WD" and m1_method in ("WD_SED_Bedard20_Althaus13", "WD_SED_and_GF21_consensus"):
        r_sed = _sf(sed_fit.get("radius_sed_rsun"))
        r_err_tot = _sf(sed_fit.get("radius_sed_err_rsun"))
        t_sed = _sf(sed_fit.get("teff_sed_k"))
        t_err = _sf(sed_fit.get("teff_sed_err_k"))
        if np.isfinite(r_sed) and np.isfinite(t_sed) and r_sed > 0.0:
            # Remove distance component from r_err_tot to avoid double-counting parallax error
            plx_e_nom = _sf(phot_row.get("parallax_err_mas"))
            if not np.isfinite(plx_e_nom):
                plx_e_nom = 0.05
            frac_dist = plx_e_nom / max(plx_corr, 0.05)
            frac_tot = r_err_tot / max(r_sed, 1e-6)
            frac_nondist = float(np.sqrt(max(frac_tot**2 - frac_dist**2, 0.04**2)))
            m_grid = np.linspace(0.16, 1.35, 1200)
            r_grid_nom = wd_radius_rsun_from_mass_teff(m_grid, t_sed)
            # Sensitivity dR/dT for fast vectorized Teff propagation
            r_grid_hi = wd_radius_rsun_from_mass_teff(m_grid, min(t_sed + max(t_err, 250.0), 80000.0))
            gf_m = _sf(phot_row.get("gf21_mass_h"))
            gf_me = _sf(phot_row.get("gf21_mass_h_err"))
            use_gf = m1_method == "WD_SED_and_GF21_consensus" and np.isfinite(gf_m)

            def _sample_wd(plx_s: np.ndarray, rng: np.random.Generator) -> np.ndarray:
                r_s = r_sed * (plx_corr / np.clip(plx_s, 0.05, None)) * np.clip(rng.normal(1.0, frac_nondist, size=len(plx_s)), 0.3, 3.0)
                m_nom_s = np.interp(r_s, r_grid_nom[::-1], m_grid[::-1])
                m_hi_s = np.interp(r_s, r_grid_hi[::-1], m_grid[::-1])
                dm_teff = np.abs(m_hi_s - m_nom_s)
                m_sed_s = m_nom_s + rng.normal(0.0, np.hypot(dm_teff, 0.03))
                if use_gf:
                    w1 = 1.0 / max(m1_err_nom**2, 0.03**2)
                    w2 = 1.0 / max((gf_me if np.isfinite(gf_me) else 0.06) ** 2, 0.03**2)
                    gf_s = rng.normal(gf_m, max(gf_me if np.isfinite(gf_me) else 0.06, 0.03), size=len(plx_s))
                    return (w1 * m_sed_s + w2 * gf_s) / (w1 + w2)
                return m_sed_s

            return _sample_wd

    return None


def evaluate_one_target(base_row: pd.Series, phot_row: pd.Series, seed: int) -> dict[str, object]:
    """Run full Phase 3 M1, full-covariance coupled M2, and multi-wavelength SED vetting for one star."""
    sid = int(base_row["source_id"])
    plx_corr = _sf(base_row.get("parallax_corr_mas"))
    plx_err = _sf(base_row.get("parallax_err_mas"))
    if not np.isfinite(plx_err):
        plx_err = _sf(base_row.get("parallax_error", 0.05))
    dist_pc = 1000.0 / max(plx_corr, 0.05)
    dist_err_pc = dist_pc * (plx_err / max(plx_corr, 0.05))

    cohort = str(base_row.get("cohort", base_row.get("host_type", "Unknown")))
    if cohort == "Low-Mass MS":
        cohort = "M_dwarf"

    ebv = infer_ebv(phot_row, dist_pc)
    ebv_err = float(max(0.02, 0.15 * ebv))
    obs_flambda, ir_uls = extract_star_sed_dict(phot_row)
    sed_fit = fit_single_star_sed(obs_flambda, dist_pc, dist_err_pc, ebv, cohort=cohort, ebv_err=ebv_err)

    fb_m1 = _sf(base_row.get("published_m1_msun"))
    if not np.isfinite(fb_m1):
        fb_m1 = _sf(base_row.get("nss_m1"))
    if not np.isfinite(fb_m1):
        fb_m1 = _sf(base_row.get("m1_prior_msun", 0.60))
    fb_m1_e = _sf(base_row.get("published_m1_err_msun"))
    if not np.isfinite(fb_m1_e):
        fb_m1_e = _sf(base_row.get("m1_prior_err_msun", 0.10))

    m1, m1_err, m1_method = infer_host_mass_m1(cohort, phot_row, sed_fit, dist_pc, dist_err_pc, ebv, fb_m1, fb_m1_e)
    m1_sampler = _build_coupled_m1_sampler(cohort, m1_method, phot_row, sed_fit, plx_corr, ebv, ebv_err, m1, m1_err)

    gal_b_deg = galactic_latitude_deg(phot_row)
    edsd_l_pc = float(min(1350.0, 300.0 / max(abs(np.sin(np.deg2rad(gal_b_deg))), 0.15)))

    mc = monte_carlo_companion_mass_cov(
        solution_type=str(base_row.get("solution_type", "Orbital")),
        parallax_corr_mas=plx_corr,
        parallax_err_mas=plx_err,
        period_days=_sf(base_row.get("period")),
        period_err_days=_sf(base_row.get("period_error", 0.0)),
        a0_mas=_sf(base_row.get("semi_major_axis")),
        a0_err_mas=_sf(base_row.get("semi_major_axis_error", 0.0)),
        k1_kms=_sf(base_row.get("semi_amplitude_primary")),
        k1_err_kms=_sf(base_row.get("semi_amplitude_primary_error", 0.0)),
        ecc=_sf(base_row.get("eccentricity", 0.0)),
        ecc_err=_sf(base_row.get("eccentricity_error", 0.0)),
        m1_msun=m1,
        m1_err_msun=m1_err,
        bit_index=int(phot_row["bit_index"]) if pd.notna(phot_row.get("bit_index")) else None,
        correlations=phot_row.get("correlations"),
        n_samples=25_000,
        seed=seed,
        m1_from_plx_fn=m1_sampler,
        edsd_l_scale_pc=edsd_l_pc,
    )

    # Mandatory stripped-star sensitivity calculation for sdB hosts (M1 = 0.25 +/- 0.05 Msun)
    m2_stripped_med = float("nan")
    m2_stripped_p16 = float("nan")
    if cohort == "sdB":
        mc_strip = monte_carlo_companion_mass_cov(
            solution_type=str(base_row.get("solution_type", "Orbital")),
            parallax_corr_mas=plx_corr,
            parallax_err_mas=plx_err,
            period_days=_sf(base_row.get("period")),
            period_err_days=_sf(base_row.get("period_error", 0.0)),
            a0_mas=_sf(base_row.get("semi_major_axis")),
            a0_err_mas=_sf(base_row.get("semi_major_axis_error", 0.0)),
            k1_kms=_sf(base_row.get("semi_amplitude_primary")),
            k1_err_kms=_sf(base_row.get("semi_amplitude_primary_error", 0.0)),
            ecc=_sf(base_row.get("eccentricity", 0.0)),
            ecc_err=_sf(base_row.get("eccentricity_error", 0.0)),
            m1_msun=0.25,
            m1_err_msun=0.05,
            bit_index=int(phot_row["bit_index"]) if pd.notna(phot_row.get("bit_index")) else None,
            correlations=phot_row.get("correlations"),
            n_samples=15_000,
            seed=seed + 777,
        )
        m2_stripped_med = mc_strip["m2_med_msun"]
        m2_stripped_p16 = mc_strip["m2_p16_msun"]

    m2_test = mc["m2_p16_msun"] if np.isfinite(mc["m2_p16_msun"]) else mc["m2_med_msun"]
    sed_rej = evaluate_sed_luminous_rejection(
        obs_flambda=obs_flambda,
        host_teff_k=sed_fit["teff_sed_k"],
        host_radius_rsun=sed_fit["radius_sed_rsun"],
        cohort=cohort,
        distance_pc=dist_pc,
        ebv=ebv,
        m2_test_msun=m2_test,
        allsky_upper_limits_mag=ir_uls,
        host_m1_msun=m1,
    )

    # Flag strong Be/disk emission lines (e.g. HIP 15429) on hot/luminous systems
    frac_em = _sf(phot_row.get("fraction_emission_lines", 0.0))
    ew_ha = _sf(phot_row.get("ew_espels_halpha", 0.0))
    flag_be_or_disk_emission = bool(
        (cohort not in ("M_dwarf", "WD")) and ((np.isfinite(frac_em) and frac_em > 0.30) or (np.isfinite(ew_ha) and ew_ha < -5.0))
    )

    reasons: list[str] = []
    if not (np.isfinite(mc["m2_med_msun"]) and mc["m2_med_msun"] >= 1.20):
        reasons.append(f"m2_below_1.20Msun({mc['m2_med_msun']:.2f})")
    if not bool(sed_rej["sed_single_ms_ruled_out"]):
        reasons.append(f"single_ms_fits_sed({sed_rej['max_excess_sigma_single_ms']:.1f}sig)")
    if not bool(sed_rej["sed_twin_ms_ruled_out"]):
        reasons.append(f"twin_ms_fits_sed({sed_rej['max_excess_sigma_twin_ms']:.1f}sig)")
    if bool(sed_rej["flag_ir_or_composite_excess"]):
        reasons.append(f"ir_companion_or_disk_excess({sed_rej['max_ir_excess_sigma_over_host']:.1f}sig)")
    if flag_be_or_disk_emission:
        reasons.append("hot_emission_be_impostor")

    p3_clean = len(reasons) == 0
    regime = str(np.asarray(classify_remnant_regime(mc["m2_med_msun"], cohort)).item()) if np.isfinite(mc["m2_med_msun"]) else "sub_chandrasekhar"

    return {
        "source_id": sid,
        "ebv_adopted": ebv,
        "n_sed_bands": int(sed_rej["n_sed_bands"]),
        "n_ir_upper_limits": len(ir_uls),
        "sed_bands_csv": ",".join(b.name for b in BAND_SPECS if b.name in obs_flambda),
        "teff_sed_k": sed_fit["teff_sed_k"],
        "teff_sed_err_k": sed_fit["teff_sed_err_k"],
        "radius_sed_rsun": sed_fit["radius_sed_rsun"],
        "radius_sed_err_rsun": sed_fit["radius_sed_err_rsun"],
        "chi2_red_host_opt": sed_fit["chi2_red_host_opt"],
        "m1_sed_msun": m1,
        "m1_sed_err_msun": m1_err,
        "m1_method": m1_method,
        "gf21_mass_h": _sf(phot_row.get("gf21_mass_h")),
        "fm_cov_med_msun": mc["fm_med_msun"],
        "m2_sed_med_msun": mc["m2_med_msun"],
        "m2_sed_p16_msun": mc["m2_p16_msun"],
        "m2_sed_p84_msun": mc["m2_p84_msun"],
        "prob_m2_gt_1p38": mc["prob_m2_gt_1p38"],
        "prob_m2_gt_2p50": mc["prob_m2_gt_2p50"],
        "m2_edsd_med_msun": mc["m2_edsd_med_msun"],
        "prob_m2_gt_2p50_edsd": mc["prob_m2_gt_2p50_edsd"],
        "rho_plx_p": mc["rho_plx_p"],
        "rho_plx_a0": mc["rho_plx_a0"],
        "rho_p_a0": mc["rho_p_a0"],
        "m2_stripped_sdb_med_msun": m2_stripped_med,
        "m2_stripped_sdb_p16_msun": m2_stripped_p16,
        "max_excess_sigma_single_ms": sed_rej["max_excess_sigma_single_ms"],
        "max_excess_sigma_twin_ms": sed_rej["max_excess_sigma_twin_ms"],
        "delta_mag_twin_max": sed_rej["delta_mag_twin_max"],
        "flux_ratio_twin_max": sed_rej["flux_ratio_twin_max"],
        "max_ir_excess_sigma_over_host": sed_rej["max_ir_excess_sigma_over_host"],
        "flux_ratio_g_single_ms": sed_rej["flux_ratio_g_single_ms"],
        "flux_ratio_g_twin_ms": sed_rej["flux_ratio_g_twin_ms"],
        "sed_single_ms_ruled_out": sed_rej["sed_single_ms_ruled_out"],
        "sed_twin_ms_ruled_out": sed_rej["sed_twin_ms_ruled_out"],
        "flag_ir_or_composite_excess": sed_rej["flag_ir_or_composite_excess"],
        "flag_be_or_disk_emission": flag_be_or_disk_emission,
        "phase3_remnant_regime": regime,
        "phase3_sed_clean": p3_clean,
        "phase3_reject_reasons": "; ".join(reasons) if reasons else "ok",
    }


def plot_benchmark_seds(
    cal_merged: pd.DataFrame,
    phot_map: dict[int, pd.Series],
    out_path: Path,
) -> None:
    """Plot 3-panel UV-to-MIR benchmark validation: Gaia BH21, 5476577876477650944, and HIP 15429."""
    targets = [
        (4967649197068254080, "Gaia BH21 (0.37 M☉ He-WD + BH — PASSED)"),
        (5476577876477650944, "5476577876477650944 (0.17 M☉ M-Dwarf + 2.67 M☉ — PASSED)"),
        (442992311418593664, "HIP 15429 (Stripped + Be Impostor — REJECTED)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=160)
    lam_grid_nm = np.geomspace(145.0, 4800.0, 260)

    for ax, (sid, title) in zip(axes, targets):
        r = cal_merged[cal_merged["source_id"] == sid].iloc[0]
        pr = phot_map[sid]
        obs, uls = extract_star_sed_dict(pr)
        dist_pc = 1000.0 / max(float(r["parallax_corr_mas"]), 0.05)
        ebv = float(r["ebv_adopted"])
        cohort = "WD" if sid == 4967649197068254080 else ("M_dwarf" if sid == 5476577876477650944 else "Impostor")
        logg = 7.8 if cohort == "WD" else (4.8 if cohort == "M_dwarf" else 3.2)

        # Continuous host model curve: lambda * F_lambda [erg s^-1 cm^-2]
        from dark_remnants.sed.stellar_models import PC_CM, RSUN_CM, stellar_surface_flambda

        r_ebv_cont = np.interp(
            lam_grid_nm,
            [b.lambda_nm for b in BAND_SPECS],
            [b.r_ebv for b in BAND_SPECS],
        )
        dilation = ((float(r["radius_sed_rsun"]) * RSUN_CM) / (dist_pc * PC_CM)) ** 2
        f_cont = stellar_surface_flambda(float(r["teff_sed_k"]), lam_grid_nm, logg=logg) * dilation * (10.0 ** (-0.4 * ebv * r_ebv_cont))
        ax.plot(lam_grid_nm / 1000.0, (lam_grid_nm * 10.0) * f_cont, color="#1e293b", lw=1.8, label=f"Host SED ({r['m1_sed_msun']:.2f} M☉)")

        # Companion single-MS and twin-MS predicted band curves
        m2_t = float(r["m2_sed_p16_msun"])
        b_all = [b.name for b in BAND_SPECS]
        lam_um = np.array([b.lambda_nm / 1000.0 for b in BAND_SPECS])
        lam_a = np.array([b.lambda_nm * 10.0 for b in BAND_SPECS])
        f_s = main_sequence_apparent_flambda(m2_t, dist_pc, ebv, b_all)
        f_t = 2.0 * main_sequence_apparent_flambda(0.5 * m2_t, dist_pc, ebv, b_all)
        ax.plot(lam_um, lam_a * f_s, "--", color="#dc2626", lw=1.4, label=f"Single MS ({m2_t:.2f} M☉)")
        ax.plot(lam_um, lam_a * f_t, ":", color="#d97706", lw=1.6, label=f"Twin MS (2×{0.5*m2_t:.2f} M☉)")

        # Observed detections
        obs_b = [b for b in BAND_SPECS if b.name in obs]
        ox = np.array([b.lambda_nm / 1000.0 for b in obs_b])
        oy = np.array([(b.lambda_nm * 10.0) * obs[b.name][0] for b in obs_b])
        oe = np.array([(b.lambda_nm * 10.0) * np.hypot(obs[b.name][1], 0.08 * obs[b.name][0]) for b in obs_b])
        ax.errorbar(ox, oy, yerr=oe, fmt="o", color="#2563eb", markersize=5.8, capsize=2.5, zorder=5, label=f"Observed ({len(obs_b)} bands)")

        # Non-detection 5-sigma upper limits
        if uls:
            ux = np.array([BAND_MAP[k].lambda_nm / 1000.0 for k in uls])
            uy = np.array([(BAND_MAP[k].lambda_nm * 10.0) * float(mag_to_flambda(uls[k], k)) for k in uls])
            ax.scatter(ux, uy, marker="v", s=42, color="#64748b", alpha=0.85, zorder=4, label="5σ Survey Upper Limit")

        from matplotlib.ticker import FixedLocator, FuncFormatter

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.13, 5.4)
        ax.xaxis.set_major_locator(FixedLocator([0.15, 0.3, 0.5, 1.0, 2.2, 4.6]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
        ax.set_xlabel("Wavelength $\\lambda$ [$\\mu$m]", fontsize=10.0)
        ax.set_ylabel("$\\lambda F_\\lambda$ [erg s$^{-1}$ cm$^{-2}$]", fontsize=10.0)
        ax.set_title(title, fontsize=9.8, fontweight="bold")
        ax.grid(True, which="both", linestyle=":", alpha=0.45)
        ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_phase3_posteriors(p3_novel: pd.DataFrame, out_path: Path) -> None:
    """Plot 2-panel Phase 3 refined M1 vs M2 posteriors and P vs M2 survivor summary."""
    surv = p3_novel[p3_novel["phase3_survivor"]].copy()
    rej = p3_novel[~p3_novel["phase3_survivor"]].copy()

    style_map = {
        "WD": ("#1d4ed8", "o", "White Dwarfs (WD)"),
        "sdB": ("#7c3aed", "D", "Hot Subdwarfs (sdB/sdO)"),
        "M_dwarf": ("#dc2626", "s", "Low-Mass M Dwarfs"),
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=160)

    if not rej.empty:
        ax1.scatter(rej["m1_sed_msun"], rej["m2_sed_med_msun"], marker="x", s=34, c="#94a3b8", label=f"Rejected in Phase 3 (n={len(rej)})")
        ax2.scatter(rej["period"], rej["m2_sed_med_msun"], marker="x", s=34, c="#94a3b8", label=f"Rejected in Phase 3 (n={len(rej)})")

    for coh, (col, mk, lbl) in style_map.items():
        sub = surv[surv["cohort"] == coh]
        if sub.empty:
            continue
        yerr_lo = np.maximum(sub["m2_sed_med_msun"] - sub["m2_sed_p16_msun"], 0.0)
        yerr_hi = np.maximum(sub["m2_sed_p84_msun"] - sub["m2_sed_med_msun"], 0.0)
        ax1.errorbar(
            sub["m1_sed_msun"],
            sub["m2_sed_med_msun"],
            xerr=sub["m1_sed_err_msun"],
            yerr=[yerr_lo, yerr_hi],
            fmt=mk,
            color=col,
            ecolor=col,
            elinewidth=0.9,
            alpha=0.85,
            markersize=5.8,
            capsize=2.0,
            label=f"{lbl} PASS (n={len(sub)})",
        )
        ax2.errorbar(
            sub["period"],
            sub["m2_sed_med_msun"],
            yerr=[yerr_lo, yerr_hi],
            fmt=mk,
            color=col,
            ecolor=col,
            elinewidth=0.9,
            alpha=0.85,
            markersize=5.8,
            capsize=2.0,
            label=f"{lbl} PASS (n={len(sub)})",
        )

    for ax in (ax1, ax2):
        ax.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.5, label="Neutron Star Band (1.38–2.5 M☉)")
        ax.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, label="Lower Mass-Gap BH Band (2.5–5.0 M☉)")
        ax.axhline(1.38, color="#1e40af", linestyle="--", lw=0.9, alpha=0.7)
        ax.set_yscale("log")
        ax.set_ylim(1.05, 16.0)
        ax.grid(True, which="both", linestyle=":", alpha=0.45)

    ax1.set_xlabel("SED / Empirical Host Mass $M_1$ [$M_\\odot$]", fontsize=10.5)
    ax1.set_ylabel("Full-Covariance Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax1.set_title("Phase 3 Host Mass ($M_1$) vs. Dark Companion Mass ($M_2$)", fontsize=11.0, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.9, framealpha=0.92)

    ax2.set_xscale("log")
    ax2.set_xlabel("Orbital Period $P$ [days]", fontsize=10.5)
    ax2.set_ylabel("Full-Covariance Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax2.set_title("UV–IR SED-Vetted Novel Survivors Advancing to Phase 4", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.9, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    phot_df = pd.read_parquet(DATA_DIR / "phase3_sed_photometry.parquet")
    phot_map = {int(r["source_id"]): r for _, r in phot_df.iterrows()}

    cal_df = pd.read_parquet(DATA_DIR / "phase0_calibration_suite.parquet")
    p2_all = pd.read_parquet(DATA_DIR / "phase2_vetted_candidates.parquet")
    p2_entering = p2_all[p2_all["phase2_orbit_clean"]].copy().reset_index(drop=True)

    print("1. Validating Phase 3 M1, full-covariance M2, and UV-IR SED rejection on Calibration Suite...")
    cal_evals = []
    for idx, row in cal_df.iterrows():
        sid = int(row["source_id"])
        ev = evaluate_one_target(row, phot_map[sid], seed=900 + idx)
        cal_evals.append(ev)
        print(
            f"   [Calib] {str(row['name'])[:40]:40s} | M1={ev['m1_sed_msun']:.2f}+/-{ev['m1_sed_err_msun']:.2f} ({ev['m1_method'][:18]}) "
            f"| M2={ev['m2_sed_med_msun']:.2f} | twin_sig={ev['max_excess_sigma_twin_ms']:.1f} | clean={ev['phase3_sed_clean']} ({ev['phase3_reject_reasons']})"
        )
    cal_p3 = cal_df.merge(pd.DataFrame(cal_evals), on="source_id", how="left")
    save_parquet(cal_p3, DATA_DIR / "phase3_calibration_sed.parquet")
    plot_benchmark_seds(cal_p3, phot_map, FIG_DIR / "phase3_benchmark_sed_validation.png")

    print(f"\n2. Running Phase 3 M1 + full-covariance M2 + UV-IR SED vetting on {len(p2_entering)} Phase 2 clean orbits...")
    p3_evals = []
    for idx, row in p2_entering.iterrows():
        sid = int(row["source_id"])
        p3_evals.append(evaluate_one_target(row, phot_map[sid], seed=2000 + idx))

    p3_df = p2_entering.merge(pd.DataFrame(p3_evals), on="source_id", how="left")
    p3_df["phase3_survivor"] = p3_df["phase3_sed_clean"] & (~p3_df["flag_published_solid_bh"])

    save_parquet(p3_df, DATA_DIR / "phase3_vetted_candidates.parquet")
    survivors = p3_df[p3_df["phase3_survivor"]].sort_values("m2_sed_med_msun", ascending=False).reset_index(drop=True)
    save_parquet(survivors, DATA_DIR / "phase3_survivors.parquet")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_cols = [
        "source_id",
        "cohort",
        "phase3_remnant_regime",
        "solution_type",
        "phase3_sed_clean",
        "phase3_survivor",
        "phase3_reject_reasons",
        "distance_pc",
        "phot_g_mean_mag",
        "ebv_adopted",
        "n_sed_bands",
        "n_ir_upper_limits",
        "teff_sed_k",
        "radius_sed_rsun",
        "m1_sed_msun",
        "m1_sed_err_msun",
        "m1_method",
        "gf21_mass_h",
        "period",
        "semi_major_axis",
        "m2_sed_med_msun",
        "m2_sed_p16_msun",
        "m2_sed_p84_msun",
        "prob_m2_gt_1p38",
        "prob_m2_gt_2p50",
        "m2_stripped_sdb_med_msun",
        "max_excess_sigma_single_ms",
        "max_excess_sigma_twin_ms",
        "max_ir_excess_sigma_over_host",
        "gaia_black_hole_name",
    ]
    out_cols = [c for c in out_cols if c in p3_df.columns]
    p3_df[out_cols].to_csv(RESULTS_DIR / "phase3_vetted_summary.csv", index=False)
    survivors[out_cols].to_csv(RESULTS_DIR / "phase3_novel_survivors.csv", index=False)

    novel_pool = p3_df[~p3_df["flag_published_solid_bh"]]
    plot_phase3_posteriors(novel_pool, FIG_DIR / "phase3_m1_m2_posteriors_and_regimes.png")

    elapsed = time.perf_counter() - t0
    funnel_p3 = {
        "runtime_seconds": round(elapsed, 2),
        "entered_phase3_clean_orbits": int(len(p3_df)),
        "published_solid_bhs_passed": int((p3_df["phase3_sed_clean"] & p3_df["flag_published_solid_bh"]).sum()),
        "published_solid_bhs_total": int(p3_df["flag_published_solid_bh"].sum()),
        "novel_entered_phase3": int(len(novel_pool)),
        "novel_rejected_phase3": int((~novel_pool["phase3_sed_clean"]).sum()),
        "novel_rejection_breakdown": {
            "m2_dropped_below_1p20_msun": int((novel_pool["m2_sed_med_msun"] < 1.20).sum()),
            "single_ms_not_ruled_out": int((~novel_pool["sed_single_ms_ruled_out"]).sum()),
            "twin_ms_not_ruled_out": int((~novel_pool["sed_twin_ms_ruled_out"]).sum()),
            "ir_companion_or_disk_excess": int(novel_pool["flag_ir_or_composite_excess"].sum()),
            "hot_emission_be_impostor": int(novel_pool["flag_be_or_disk_emission"].sum()),
        },
        "novel_survivors_total": int(len(survivors)),
        "novel_survivors_by_cohort": survivors["cohort"].value_counts().to_dict(),
        "novel_survivors_by_regime": survivors["phase3_remnant_regime"].value_counts().to_dict(),
        "novel_survivors_gt_1p38_p50": int((survivors["m2_sed_med_msun"] >= 1.38).sum()),
        "novel_survivors_gt_1p38_95pct_conf": int((survivors["prob_m2_gt_1p38"] >= 0.95).sum()),
    }
    (RESULTS_DIR / "phase3_funnel_counts.json").write_text(json.dumps(funnel_p3, indent=2), encoding="utf-8")
    print("\n=== Phase 3 Funnel Summary ===")
    print(json.dumps(funnel_p3, indent=2))


if __name__ == "__main__":
    main()
