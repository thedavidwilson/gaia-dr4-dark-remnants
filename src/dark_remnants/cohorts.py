"""Color-Magnitude Diagram (CMD) cohort selection and preliminary host-mass priors.

Selects the three Track A intrinsically faint primary-star families directly from
dust-corrected Gaia DR4 photometry and bias-corrected parallaxes, avoiding reliance
on gaiadr4.nss_masses (which lacks sdB isochrones and assigns a fixed ~0.65 Msun
placeholder to low-mass mass-transfer white dwarfs).
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def compute_cmd_quantities(
    phot_g_mean_mag: np.ndarray,
    bp_rp: np.ndarray,
    parallax_corr_mas: np.ndarray,
    ag: np.ndarray | None = None,
    ebpminrp: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Compute raw and dust-corrected absolute G magnitude and BP-RP color."""
    g = np.asarray(phot_g_mean_mag, dtype=float)
    col = np.asarray(bp_rp, dtype=float)
    plx = np.asarray(parallax_corr_mas, dtype=float)

    ag_clean = np.zeros_like(g) if ag is None else np.clip(np.nan_to_num(np.asarray(ag, dtype=float), nan=0.0), 0.0, 5.0)
    ebprp_clean = (
        np.zeros_like(g)
        if ebpminrp is None
        else np.clip(np.nan_to_num(np.asarray(ebpminrp, dtype=float), nan=0.0), 0.0, 3.0)
    )

    with np.errstate(divide="ignore", invalid="ignore"):
        abs_g_raw = np.where(plx > 0.0, g + 5.0 * np.log10(plx / 100.0), np.nan)
    abs_g_0 = abs_g_raw - ag_clean
    bp_rp_0 = col - ebprp_clean

    return {
        "ag_clamped": ag_clean,
        "ebpminrp_clamped": ebprp_clean,
        "abs_g_raw": abs_g_raw,
        "abs_g_0": abs_g_0,
        "bp_rp_0": bp_rp_0,
    }


def classify_faint_host_cohort(
    abs_g_0: np.ndarray,
    bp_rp_0: np.ndarray,
    phot_variable_best_class: np.ndarray | pd.Series | None = None,
) -> np.ndarray:
    """Assign each star to 'WD', 'sdB', 'M_dwarf', or 'other'.

    Boundaries are calibrated against Gaia BH21 (0.37 Msun He-WD), Gaia BH6 & BH10
    (0.45 Msun sdBs), Gaia DR4 5476577876477650944 (0.17 Msun M dwarf), Gentile Fusillo
    et al. (2021) WD selection, and Culpan et al. (2022) hot subdwarf loci.
    """
    mg0 = np.asarray(abs_g_0, dtype=float)
    c0 = np.asarray(bp_rp_0, dtype=float)
    n = mg0.shape[0]
    cohort = np.full(n, "other", dtype=object)

    has_mg = np.isfinite(mg0)
    has_c = np.isfinite(c0)

    # 1. White Dwarfs (canonical CO/ONe cooling track + ELM/mass-transfer He-WD upper envelope)
    is_wd = has_mg & has_c & (mg0 >= 7.5) & (c0 <= 1.85) & (mg0 >= 3.2 * c0 + 5.5)

    # 2. Hot Subdwarfs (sdB / sdO / extreme horizontal branch below upper B/A main sequence)
    is_sdb = has_mg & has_c & (mg0 >= 2.0) & (mg0 < 7.5) & (c0 <= 0.35) & (mg0 >= 4.5 * c0 + 2.8)
    if phot_variable_best_class is not None:
        var_cls = np.asarray([str(x).upper() if pd.notna(x) else "" for x in phot_variable_best_class], dtype=object)
        is_sdb = is_sdb | (has_mg & (mg0 >= 1.5) & (mg0 < 7.8) & (var_cls == "SDB"))

    # 3. Low-Mass M Dwarfs (M0V-M9V and metal-poor sdM subdwarfs, M1 <= ~0.58 Msun)
    is_mdwarf = (
        has_mg
        & (~is_wd)
        & (~is_sdb)
        & (
            (has_c & (mg0 >= 8.0) & (c0 >= 1.45))
            | ((~has_c) & (mg0 >= 9.5))
        )
    )

    cohort[is_mdwarf] = "M_dwarf"
    cohort[is_sdb] = "sdB"
    cohort[is_wd] = "WD"
    return cohort


def estimate_host_mass_prior(
    cohort: np.ndarray,
    abs_g_0: np.ndarray,
    bp_rp_0: np.ndarray,
    nss_m1: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return preliminary (m1_est_msun, m1_err_msun) for Phase 1 dark-mass screening.

    Phase 3 replaces these CMD priors with full multi-band UV-optical-IR SED +
    white-dwarf/sdB/M-dwarf atmosphere & cooling-track fits.
    """
    coh = np.asarray(cohort, dtype=object)
    mg0 = np.asarray(abs_g_0, dtype=float)
    c0 = np.nan_to_num(np.asarray(bp_rp_0, dtype=float), nan=0.2)

    m1 = np.full(coh.shape, np.nan, dtype=float)
    m1_err = np.full(coh.shape, np.nan, dtype=float)

    # Hot subdwarfs: canonical M1 = 0.45 +/- 0.10 Msun (Han et al. 2002; Mazeh et al. 2026)
    mask_sdb = coh == "sdB"
    m1[mask_sdb] = 0.45
    m1_err[mask_sdb] = 0.10

    # White dwarfs: empirical offset Delta_MG relative to canonical 0.60 Msun DA sequence
    # Canonical 0.60 Msun DA track ~ 11.2 + 4.3 * (BP - RP)_0 for -0.4 <= BP-RP <= 1.5
    mask_wd = coh == "WD"
    if np.any(mask_wd):
        mg_canon = 11.2 + 4.3 * np.clip(c0[mask_wd], -0.5, 1.8)
        delta_mg = mg0[mask_wd] - mg_canon  # positive = fainter/smaller/more massive; negative = brighter/He-WD
        wd_mass = np.clip(0.60 + 0.16 * delta_mg, 0.25, 1.15)
        m1[mask_wd] = wd_mass
        m1_err[mask_wd] = 0.12

    # M dwarfs: empirical M_G,0 -> mass relation along the lower main sequence (0.08 - 0.58 Msun)
    mask_md = coh == "M_dwarf"
    if np.any(mask_md):
        # Anchor points: M_G0 = [8.0, 9.5, 11.0, 12.5, 14.5, 16.5] -> M1 = [0.58, 0.42, 0.26, 0.165, 0.10, 0.08]
        md_mass = np.interp(
            mg0[mask_md],
            [8.0, 9.5, 11.0, 12.5, 14.5, 16.5],
            [0.58, 0.42, 0.26, 0.165, 0.10, 0.08],
        )
        if nss_m1 is not None:
            nss_arr = np.asarray(nss_m1, dtype=float)[mask_md]
            use_nss = np.isfinite(nss_arr) & (nss_arr >= 0.08) & (nss_arr <= 0.62)
            md_mass = np.where(use_nss, nss_arr, md_mass)
        m1[mask_md] = md_mass
        m1_err[mask_md] = np.maximum(0.08 * md_mass, 0.02)

    return m1, m1_err


def classify_remnant_regime(m2_msun: np.ndarray, cohort: np.ndarray) -> np.ndarray:
    """Assign physical dark-companion regime label given inferred M2 (assuming F2=0)."""
    m2 = np.asarray(m2_msun, dtype=float)
    coh = np.asarray(cohort, dtype=object)
    out = np.full(m2.shape, "sub_threshold", dtype=object)

    out[(m2 >= 1.20) & (m2 < 1.38)] = "massive_wd_or_ns_boundary"
    out[(m2 >= 1.38) & (m2 < 2.50)] = "neutron_star_regime"
    out[(m2 >= 2.50) & (m2 < 5.00)] = "mass_gap_bh_regime"
    out[m2 >= 5.00] = "stellar_bh_regime"

    # Note explicit double-WD inner-binary degeneracy window for WD hosts at 1.38-2.50 Msun
    wd_ns_mask = (coh == "WD") & (m2 >= 1.38) & (m2 < 2.50)
    out[wd_ns_mask] = "neutron_star_or_double_wd_regime"
    return out
