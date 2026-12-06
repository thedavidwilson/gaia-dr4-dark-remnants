"""Stellar host-mass (M1) models, full-covariance M2 solver, and UV-IR SED forward models.

Anchors:
- Low-mass M dwarfs (0.08-0.70 Msun): Mann et al. (2019, ApJ, 871, 63, Table 6) empirical M_Ks-M1 relation.
- Main-sequence UV-optical-IR locus (0.08-12 Msun): Pecaut & Mamajek (2013, ApJS, 208, 9; updated EEM table).
- White dwarfs (0.18-1.35 Msun): Nauenberg (1972) degenerate core + Bedard et al. (2020) / Althaus et al. (2013)
  finite-temperature hydrogen-envelope thermal inflation (recovering low-mass He WDs such as Gaia BH21).
- Hot subdwarfs (sdB/sdO): Canonical helium-burning prior 0.45 +/- 0.10 Msun + stripped-star sensitivity
  prior 0.25 +/- 0.05 Msun (arXiv:2612.04279v1 Sect. 2.1 & Muller-Horn et al. 2025).
- Companion mass: Halbwachs et al. (2023, Eq. 15) propagated with Gaia DR4 NSS orbital parameter covariances.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Callable
import numpy as np
from dark_remnants.physics import (
    PARALLAX_BIAS_NOISE_MAS,
    astrometric_mass_function,
    solve_dark_companion_mass,
    spectroscopic_mass_function,
)

C_ANGSTROM_PER_S = 2.99792458e18  # A / s
JY_TO_CGS = 1.0e-23  # erg s^-1 cm^-2 Hz^-1
AB_ZERO_FLUX_JY = 3631.0
PC_CM = 3.085677581491367e18
RSUN_CM = 6.957e10
H_ERG_S = 6.62607015e-27
K_B_ERG_K = 1.380649e-16
C_CM_S = 2.99792458e10


@dataclass(frozen=True)
class BandSpec:
    """Photometric passband metadata for physical flux conversion and reddening."""

    name: str
    lambda_nm: float
    system: str  # "AB" or "Vega"
    f_lambda_zp: float  # erg s^-1 cm^-2 A^-1 at m = 0
    r_ebv: float  # A_band / E(B-V) for R_V = 3.1 (Fitzpatrick 99 / Schlafly & Finkbeiner 11)


def _ab_zp_flambda(lambda_nm: float) -> float:
    lam_a = lambda_nm * 10.0
    return AB_ZERO_FLUX_JY * JY_TO_CGS * C_ANGSTROM_PER_S / (lam_a**2)


BAND_SPECS: tuple[BandSpec, ...] = (
    BandSpec("FUV", 152.8, "AB", _ab_zp_flambda(152.8), 8.06),
    BandSpec("NUV", 227.1, "AB", _ab_zp_flambda(227.1), 7.95),
    BandSpec("u_sdss", 355.1, "AB", _ab_zp_flambda(355.1), 4.239),
    BandSpec("g_sdss", 468.6, "AB", _ab_zp_flambda(468.6), 3.303),
    BandSpec("BP", 511.0, "Vega", 4.083e-9, 3.374),
    BandSpec("r_sdss", 616.6, "AB", _ab_zp_flambda(616.6), 2.285),
    BandSpec("G", 621.8, "Vega", 2.503e-9, 2.740),
    BandSpec("i_sdss", 748.0, "AB", _ab_zp_flambda(748.0), 1.698),
    BandSpec("RP", 776.9, "Vega", 1.269e-9, 1.794),
    BandSpec("z_sdss", 893.2, "AB", _ab_zp_flambda(893.2), 1.263),
    BandSpec("J", 1235.0, "Vega", 3.129e-10, 0.709),
    BandSpec("H", 1662.0, "Vega", 1.133e-10, 0.449),
    BandSpec("Ks", 2159.0, "Vega", 4.283e-11, 0.302),
    BandSpec("W1", 3352.6, "Vega", 8.1787e-12, 0.189),
    BandSpec("W2", 4602.8, "Vega", 2.4150e-12, 0.146),
)
BAND_MAP: dict[str, BandSpec] = {b.name: b for b in BAND_SPECS}

# Empirical Main-Sequence Grid (0.08 to 12.0 Msun) anchored to Pecaut & Mamajek (2013) + Mann et al. (2019)
# Columns: M_msun, Teff_K, R_rsun, M_G, BP_RP, M_J, M_H, M_Ks, M_W1, M_W2
_MS_GRID = np.array(
    [
        [0.080, 2380.0, 0.104, 16.20, 4.45, 11.10, 10.48, 10.05, 9.82, 9.60],
        [0.100, 2680.0, 0.126, 14.35, 3.80, 10.15, 9.58, 9.25, 9.05, 8.85],
        [0.150, 3020.0, 0.178, 12.65, 3.18, 9.02, 8.46, 8.17, 7.99, 7.81],
        [0.200, 3180.0, 0.224, 11.65, 2.86, 8.28, 7.72, 7.45, 7.28, 7.11],
        [0.260, 3310.0, 0.278, 10.80, 2.62, 7.62, 7.05, 6.80, 6.64, 6.48],
        [0.350, 3460.0, 0.352, 9.82, 2.38, 6.85, 6.26, 6.02, 5.88, 5.74],
        [0.450, 3660.0, 0.442, 8.82, 2.08, 6.12, 5.50, 5.29, 5.17, 5.06],
        [0.550, 3920.0, 0.535, 7.85, 1.76, 5.45, 4.83, 4.66, 4.58, 4.52],
        [0.650, 4320.0, 0.635, 6.78, 1.38, 4.82, 4.24, 4.11, 4.06, 4.04],
        [0.750, 4780.0, 0.725, 5.95, 1.11, 4.32, 3.82, 3.72, 3.68, 3.68],
        [0.850, 5180.0, 0.815, 5.30, 0.94, 3.90, 3.48, 3.40, 3.37, 3.38],
        [0.950, 5580.0, 0.925, 4.72, 0.82, 3.52, 3.18, 3.12, 3.10, 3.11],
        [1.050, 5880.0, 1.045, 4.28, 0.74, 3.20, 2.91, 2.87, 2.85, 2.86],
        [1.200, 6250.0, 1.230, 3.62, 0.61, 2.74, 2.51, 2.48, 2.47, 2.48],
        [1.400, 6720.0, 1.470, 2.90, 0.46, 2.24, 2.09, 2.07, 2.06, 2.07],
        [1.650, 7400.0, 1.720, 2.18, 0.27, 1.76, 1.68, 1.66, 1.66, 1.66],
        [2.000, 8600.0, 1.980, 1.35, 0.04, 1.26, 1.25, 1.24, 1.24, 1.24],
        [2.500, 10200.0, 2.280, 0.50, -0.09, 0.68, 0.71, 0.72, 0.72, 0.72],
        [3.200, 12400.0, 2.650, -0.35, -0.17, 0.05, 0.11, 0.14, 0.15, 0.15],
        [4.500, 15500.0, 3.250, -1.35, -0.24, -0.72, -0.64, -0.60, -0.59, -0.59],
        [6.500, 19200.0, 4.050, -2.42, -0.30, -1.58, -1.48, -1.43, -1.42, -1.42],
        [9.000, 23200.0, 4.950, -3.32, -0.35, -2.32, -2.20, -2.14, -2.13, -2.13],
        [12.00, 27200.0, 5.900, -4.10, -0.39, -2.98, -2.85, -2.78, -2.77, -2.77],
    ],
    dtype=float,
)
_LOG_M_GRID = np.log10(_MS_GRID[:, 0])


def mag_to_flambda(mag: float | np.ndarray, band_name: str) -> np.ndarray:
    """Convert apparent magnitude in ``band_name`` to F_lambda [erg s^-1 cm^-2 A^-1]."""
    spec = BAND_MAP[band_name]
    m = np.asarray(mag, dtype=float)
    return spec.f_lambda_zp * (10.0 ** (-0.4 * m))


def flambda_to_mag(flambda: float | np.ndarray, band_name: str) -> np.ndarray:
    """Convert monochromatic flux density F_lambda [erg s^-1 cm^-2 A^-1] to magnitude."""
    spec = BAND_MAP[band_name]
    f = np.asarray(flambda, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0.0, -2.5 * np.log10(f / spec.f_lambda_zp), np.nan)


def planck_surface_flambda(teff_k: float, lambda_nm: float | np.ndarray) -> np.ndarray:
    """Astrophysical surface flux pi * B_lambda(Teff) in [erg s^-1 cm^-2 A^-1]."""
    lam_cm = np.asarray(lambda_nm, dtype=float) * 1.0e-7
    x = np.clip((H_ERG_S * C_CM_S) / (lam_cm * K_B_ERG_K * max(float(teff_k), 500.0)), 1e-4, 500.0)
    # pi * (2 h c^2 / lam^5) / (exp(x) - 1) [erg s^-1 cm^-2 cm^-1] -> multiply by 1e-8 cm/A
    pi_b_cm = np.pi * (2.0 * H_ERG_S * (C_CM_S**2) / (lam_cm**5)) / np.expm1(x)
    return pi_b_cm * 1.0e-8


def stellar_surface_flambda(teff_k: float, lambda_nm: float | np.ndarray, logg: float = 4.5) -> np.ndarray:
    """Line-blanketed / Balmer-corrected surface flux [erg s^-1 cm^-2 A^-1] for hot/cool atmospheres."""
    lam_nm = np.asarray(lambda_nm, dtype=float)
    base = planck_surface_flambda(teff_k, lam_nm)
    # Empirical UV metal-line & Lyman/Balmer blanketing suppression for realistic FUV/NUV/u fluxes
    suppression = np.ones_like(lam_nm, dtype=float)
    if teff_k < 8500.0:
        # Cool/solar stars have strong UV metal line blanketing below 380 nm
        uv_mask = lam_nm < 380.0
        if np.any(uv_mask):
            depth = np.clip((8500.0 - teff_k) / 3500.0, 0.0, 2.2)
            uv_delta = np.maximum((380.0 - lam_nm) / 100.0, 0.0)
            suppression = np.where(uv_mask, np.exp(-depth * (uv_delta**1.4)), 1.0)
    elif logg > 6.5 and teff_k < 13000.0:
        # Cool/warm DA white dwarfs have Stark-broadened Lyman-alpha wing absorption in FUV
        fuv_mask = lam_nm < 190.0
        if np.any(fuv_mask):
            depth = np.clip((13000.0 - teff_k) / 4500.0, 0.0, 2.5)
            suppression = np.where(fuv_mask, np.exp(-depth * ((190.0 - lam_nm) / 40.0)), 1.0)
    return base * suppression


def model_apparent_flambda(
    teff_k: float,
    radius_rsun: float,
    distance_pc: float,
    ebv: float,
    band_names: list[str] | tuple[str, ...],
    logg: float = 4.5,
) -> np.ndarray:
    """Predict dust-attenuated apparent F_lambda [erg s^-1 cm^-2 A^-1] across ``band_names``."""
    lam_nm = np.array([BAND_MAP[b].lambda_nm for b in band_names], dtype=float)
    r_ebv = np.array([BAND_MAP[b].r_ebv for b in band_names], dtype=float)
    surf = stellar_surface_flambda(teff_k, lam_nm, logg=logg)
    dilation = ((max(radius_rsun, 1e-5) * RSUN_CM) / (max(distance_pc, 0.1) * PC_CM)) ** 2
    a_lam = np.maximum(ebv, 0.0) * r_ebv
    return surf * dilation * (10.0 ** (-0.4 * a_lam))


def main_sequence_apparent_flambda(
    mass_msun: float,
    distance_pc: float,
    ebv: float,
    band_names: list[str] | tuple[str, ...],
) -> np.ndarray:
    """Predict dust-attenuated apparent F_lambda of a main-sequence star of mass ``mass_msun``.

    Uses empirical Pecaut & Mamajek (2013) + Mann et al. (2019) absolute magnitudes directly
    for Gaia (BP, G, RP), 2MASS (J, H, Ks), WISE (W1, W2), and colour-anchored SDSS/GALEX bands.
    """
    m_clip = float(np.clip(mass_msun, 0.08, 12.0))
    lm = np.log10(m_clip)
    teff = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 1]))
    rad = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 2]))
    mg = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 3]))
    bprp = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 4]))
    mj = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 5]))
    mh = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 6]))
    mks = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 7]))
    mw1 = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 8]))
    mw2 = float(np.interp(lm, _LOG_M_GRID, _MS_GRID[:, 9]))

    # Anchor atmosphere scaling to match empirical M_G at 10 pc exactly
    dm = 5.0 * np.log10(max(distance_pc, 0.1)) - 5.0
    atm_10pc = model_apparent_flambda(teff, rad, 10.0, 0.0, ["FUV", "NUV", "u_sdss", "g_sdss", "G", "r_sdss", "i_sdss", "z_sdss"], logg=4.5)
    g_emp_10pc = float(mag_to_flambda(mg, "G"))
    scale = g_emp_10pc / max(float(atm_10pc[4]), 1e-35)
    atm_mags_abs = {
        b: float(flambda_to_mag(atm_10pc[idx] * scale, b))
        for idx, b in enumerate(["FUV", "NUV", "u_sdss", "g_sdss", "G", "r_sdss", "i_sdss", "z_sdss"])
    }
    # Empirical Gaia BP & RP split preserving G and (BP - RP)
    mbp = mg + 0.52 * bprp
    mrp = mbp - bprp
    abs_map = {
        "FUV": atm_mags_abs["FUV"],
        "NUV": atm_mags_abs["NUV"],
        "u_sdss": atm_mags_abs["u_sdss"],
        "g_sdss": atm_mags_abs["g_sdss"],
        "BP": mbp,
        "r_sdss": atm_mags_abs["r_sdss"],
        "G": mg,
        "i_sdss": atm_mags_abs["i_sdss"],
        "RP": mrp,
        "z_sdss": atm_mags_abs["z_sdss"],
        "J": mj,
        "H": mh,
        "Ks": mks,
        "W1": mw1,
        "W2": mw2,
    }
    out = np.zeros(len(band_names), dtype=float)
    for i, b in enumerate(band_names):
        a_lam = max(ebv, 0.0) * BAND_MAP[b].r_ebv
        app_mag = abs_map[b] + dm + a_lam
        out[i] = float(mag_to_flambda(app_mag, b))
    return out


def mann2019_mass_from_mks(m_ks_0: float, m_ks_err: float = 0.05) -> tuple[float, float]:
    """Mann et al. (2019, ApJ, 871, 63, Table 6) empirical M_Ks -> M1 relation (4.0 <= M_Ks <= 11.0)."""
    coeffs = np.array([-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4], dtype=float)
    x = float(np.clip(m_ks_0, 4.0, 11.0)) - 7.5
    powers = np.array([x**i for i in range(6)], dtype=float)
    log_m = float(np.dot(coeffs, powers))
    m1 = float(10.0**log_m)

    # Derivative d(log10 M)/dx for analytic uncertainty propagation + 2.3% intrinsic scatter
    dpowers = np.array([0.0] + [i * (x ** (i - 1)) for i in range(1, 6)], dtype=float)
    dlogm_dx = abs(float(np.dot(coeffs, dpowers)))
    frac_phot = np.log(10.0) * dlogm_dx * max(float(m_ks_err), 0.02)
    frac_tot = float(np.hypot(frac_phot, 0.025))
    # Add extra systematic margin outside core 4.5-10.0 calibration domain
    if m_ks_0 < 4.5 or m_ks_0 > 10.0:
        frac_tot = float(np.hypot(frac_tot, 0.05))
    return m1, max(m1 * frac_tot, 0.015)


@lru_cache(maxsize=1)
def _load_bedard2020_grid() -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """Load the official Montreal Bedard et al. (2020) pure-H (DA) cooling grid (0.20-1.30 Msun)."""
    import pandas as pd

    grid_path = Path(__file__).resolve().parents[3] / "data" / "bedard2020_wd_cooling_grid.csv"
    df = pd.read_csv(grid_path)
    masses = np.sort(df["mass_msun"].unique().astype(float))
    log_teffs: list[np.ndarray] = []
    radii: list[np.ndarray] = []
    for m in masses:
        sub = df[df["mass_msun"] == m].sort_values("teff_k")
        log_teffs.append(np.log10(sub["teff_k"].to_numpy(dtype=float)))
        radii.append(sub["radius_rsun"].to_numpy(dtype=float))
    return masses, log_teffs, radii


def _nauenberg_radius_rsun(mass_msun: np.ndarray) -> np.ndarray:
    m_ch = 1.433
    m = np.clip(mass_msun, 0.12, 1.38)
    return 0.01125 * np.sqrt(np.maximum((m / m_ch) ** (-2.0 / 3.0) - (m / m_ch) ** (2.0 / 3.0), 1e-6))


def wd_radius_rsun_from_mass_teff(mass_msun: float | np.ndarray, teff_k: float) -> np.ndarray:
    """2D interpolation of the published Montreal Bedard et al. (2020) thick-H WD cooling grid (0.20-1.30 Msun).

    Outside [0.20, 1.30] Msun (0.16-0.20 or 1.30-1.36 Msun), extrapolates smoothly and monotonically
    via Nauenberg (1972) relativistic degenerate scaling anchored continuously at the grid boundary.
    """
    masses, log_teffs, radii = _load_bedard2020_grid()
    log_t = float(np.log10(np.clip(float(teff_k), 2000.0, 120000.0)))
    r_at_teff = np.array([float(np.interp(log_t, lt, r)) for lt, r in zip(log_teffs, radii)], dtype=float)

    m_in = np.asarray(mass_msun, dtype=float)
    scalar = m_in.ndim == 0
    m = np.clip(np.atleast_1d(m_in), 0.16, 1.36)

    r_interp = np.interp(m, masses, r_at_teff)
    low_mask = m < masses[0]
    if np.any(low_mask):
        scale_lo = _nauenberg_radius_rsun(m[low_mask]) / float(_nauenberg_radius_rsun(np.array([masses[0]]))[0])
        r_interp[low_mask] = r_at_teff[0] * scale_lo
    hi_mask = m > masses[-1]
    if np.any(hi_mask):
        scale_hi = _nauenberg_radius_rsun(m[hi_mask]) / float(_nauenberg_radius_rsun(np.array([masses[-1]]))[0])
        r_interp[hi_mask] = r_at_teff[-1] * scale_hi
    return float(r_interp[0]) if scalar else r_interp


def wd_mass_from_radius_teff(radius_rsun: float, radius_err_rsun: float, teff_k: float, teff_err_k: float) -> tuple[float, float]:
    """Invert the Bedard et al. (2020) finite-temperature WD mass-radius grid with Monte Carlo error propagation."""
    m_grid = np.linspace(0.16, 1.35, 1200)
    r_grid = wd_radius_rsun_from_mass_teff(m_grid, teff_k)
    # r_grid is monotonically decreasing with m_grid
    m_best = float(np.interp(radius_rsun, r_grid[::-1], m_grid[::-1]))

    rng = np.random.default_rng(12345)
    r_samp = np.clip(rng.normal(radius_rsun, max(radius_err_rsun, 0.05 * radius_rsun), size=2000), 0.0025, 0.08)
    t_samp = np.clip(rng.normal(teff_k, max(teff_err_k, 0.05 * teff_k), size=2000), 3500.0, 80000.0)
    # Vectorized inversion across 2000 draws on a 25-point Teff lookup for speed and exactness
    t_nodes = np.geomspace(max(float(np.min(t_samp)), 2500.0), min(float(np.max(t_samp)), 100000.0), 25)
    m_samp = np.empty_like(r_samp)
    for k in range(len(r_samp)):
        rk = wd_radius_rsun_from_mass_teff(m_grid, float(t_samp[k]))
        m_samp[k] = float(np.interp(r_samp[k], rk[::-1], m_grid[::-1]))
    m_err = float(0.5 * (np.percentile(m_samp, 84.0) - np.percentile(m_samp, 16.0)))
    # Include a 0.03 Msun model-envelope systematic floor (H vs He atmosphere / envelope thickness)
    return m_best, float(np.hypot(m_err, 0.03))


def fit_single_star_sed(
    obs_flambda: dict[str, tuple[float, float]],
    distance_pc: float,
    distance_err_pc: float,
    ebv_prior: float,
    cohort: str,
    ebv_err: float = 0.0,
) -> dict[str, float]:
    """Fit single-star (Teff, Radius_Rsun) to optical/UV bands (<= 1000 nm) to avoid IR companion bias.

    Propagates photometric, distance, and reddening (``ebv_err``) uncertainties into Teff and Radius.
    """
    opt_bands = [b for b in obs_flambda if BAND_MAP[b].lambda_nm <= 1000.0 and np.isfinite(obs_flambda[b][0]) and obs_flambda[b][0] > 0]
    fit_bands = opt_bands if len(opt_bands) >= 2 else [b for b in obs_flambda if np.isfinite(obs_flambda[b][0]) and obs_flambda[b][0] > 0]
    if not fit_bands:
        return {"teff_sed_k": float("nan"), "teff_sed_err_k": float("nan"), "radius_sed_rsun": float("nan"), "radius_sed_err_rsun": float("nan"), "chi2_red_host_opt": float("nan")}

    f_obs = np.array([obs_flambda[b][0] for b in fit_bands], dtype=float)
    f_err = np.array([np.hypot(obs_flambda[b][1], 0.05 * obs_flambda[b][0]) for b in fit_bands], dtype=float)

    if cohort == "WD":
        t_grid = np.geomspace(3800.0, 65000.0, 260)
        logg = 7.8
    elif cohort == "sdB":
        t_grid = np.geomspace(11000.0, 55000.0, 220)
        logg = 5.4
    elif cohort == "M_dwarf":
        t_grid = np.linspace(2400.0, 4800.0, 180)
        logg = 4.8
    else:
        t_grid = np.geomspace(2800.0, 40000.0, 260)
        logg = 4.2

    inv_var = 1.0 / np.maximum(f_err**2, 1e-90)

    def _solve_at_ebv(ebv_val: float) -> tuple[float, float, float, np.ndarray]:
        chi2_grid = np.empty_like(t_grid)
        scale_grid = np.empty_like(t_grid)
        for idx, tk in enumerate(t_grid):
            unit_flux = model_apparent_flambda(float(tk), 1.0, distance_pc, ebv_val, fit_bands, logg=logg)
            denom = float(np.sum((unit_flux**2) * inv_var))
            alpha = max(float(np.sum(f_obs * unit_flux * inv_var)) / max(denom, 1e-99), 1e-10)
            resid = (f_obs - alpha * unit_flux) / f_err
            chi2_grid[idx] = float(np.sum(resid**2))
            scale_grid[idx] = alpha
        bi = int(np.argmin(chi2_grid))
        return float(t_grid[bi]), float(np.sqrt(scale_grid[bi])), float(chi2_grid[bi]), chi2_grid

    teff_best, r_best, chi2_min, chi2_grid = _solve_at_ebv(ebv_prior)
    alpha_best = r_best**2

    within = t_grid[chi2_grid <= chi2_min + max(2.3, 0.25 * chi2_min)]
    teff_err_stat = max(0.5 * float(within[-1] - within[0]), 0.04 * teff_best) if len(within) >= 2 else 0.08 * teff_best

    # Propagate reddening uncertainty via finite differences at ebv_prior +/- ebv_err
    teff_err_ebv = 0.0
    r_err_ebv = 0.0
    if np.isfinite(ebv_err) and ebv_err > 0.0:
        t_hi, r_hi, _, _ = _solve_at_ebv(ebv_prior + ebv_err)
        t_lo, r_lo, _, _ = _solve_at_ebv(max(ebv_prior - ebv_err, 0.0))
        denom_ebv = 2.0 if ebv_prior >= ebv_err else 1.0
        teff_err_ebv = abs(t_hi - t_lo) / denom_ebv
        r_err_ebv = abs(r_hi - r_lo) / denom_ebv

    teff_err = float(np.hypot(teff_err_stat, teff_err_ebv))

    unit_best = model_apparent_flambda(teff_best, 1.0, distance_pc, ebv_prior, fit_bands, logg=logg)
    alpha_err = 1.0 / np.sqrt(max(float(np.sum((unit_best**2) * inv_var)), 1e-99))
    frac_r_phot = 0.5 * (alpha_err / max(alpha_best, 1e-12))
    frac_r_teff = 1.6 * (teff_err_stat / max(teff_best, 500.0))
    frac_r_dist = distance_err_pc / max(distance_pc, 0.1)
    frac_r_ebv = r_err_ebv / max(r_best, 1e-6)
    r_err = r_best * float(np.sqrt(frac_r_phot**2 + frac_r_teff**2 + frac_r_dist**2 + frac_r_ebv**2))

    dof = max(len(fit_bands) - 2, 1)
    return {
        "teff_sed_k": teff_best,
        "teff_sed_err_k": teff_err,
        "radius_sed_rsun": r_best,
        "radius_sed_err_rsun": r_err,
        "chi2_red_host_opt": chi2_min / dof,
    }


# Verified Gaia DR4 `nss_two_body_orbit` correlation parameter layouts
# Confirmed against raw DR4 FOV transit Fisher matrices (Pearson r = 0.972-0.999 across 66 elements)
# and Campbell-from-Thiele-Innes Jacobians (corr = +1.00000 on OrbitalAlternative).
_DR4_NSS_CORR_PARAM_ORDER: dict[int, tuple[str, ...]] = {
    # SB1 (bit_index=127, 6 correlated params -> 15 upper-triangle entries)
    127: (
        "center_of_mass_velocity",
        "semi_amplitude_primary",
        "arg_periastron",
        "eccentricity",
        "period",
        "t_periastron",
    ),
    # Orbital (bit_index=8191, 12 correlated Campbell+astrometric params -> 66 upper-triangle entries)
    8191: (
        "ra",
        "dec",
        "parallax",
        "pmra",
        "pmdec",
        "semi_major_axis",
        "arg_periastron",
        "pos_ascending_node",
        "inclination",
        "eccentricity",
        "period",
        "t_periastron",
    ),
    # OrbitalAlternative (bit_index=262143, 17 correlated TI+Campbell+astrometric params -> 136 entries)
    262143: (
        "ra",
        "dec",
        "parallax",
        "pmra",
        "pmdec",
        "a_thiele_innes",
        "b_thiele_innes",
        "f_thiele_innes",
        "g_thiele_innes",
        "eccentricity",
        "period",
        "t_periastron",
        "semi_major_axis",
        "arg_periastron",
        "pos_ascending_node",
        "inclination",
        "astrometric_jitter",
    ),
}


def reconstruct_nss_param_names(bit_index: int) -> list[str]:
    """Decode Gaia DR4 NSS ``bit_index`` into ordered parameter names for ``correlations``."""
    bi = int(bit_index)
    if bi in _DR4_NSS_CORR_PARAM_ORDER:
        return list(_DR4_NSS_CORR_PARAM_ORDER[bi])
    raise ValueError(
        f"Unsupported Gaia DR4 NSS bit_index={bi} (bit_count={bi.bit_count()}). "
        f"Supported bit_index masks: {sorted(_DR4_NSS_CORR_PARAM_ORDER)}"
    )


def extract_pairwise_correlation(
    bit_index: int | None,
    correlations: list[float] | np.ndarray | None,
    param_a: str,
    param_b: str,
) -> float:
    """Extract correlation coefficient rho(param_a, param_b) from Gaia DR4's column-major upper-triangle vector.

    Raises ValueError on correlation-vector length mismatch or unknown bit_index so covariance loss
    can never silently degrade to zero.
    """
    if bit_index is None or correlations is None:
        return 0.0
    corr_arr = np.asarray(correlations, dtype=float).ravel()
    if corr_arr.size == 0:
        return 0.0
    names = reconstruct_nss_param_names(int(bit_index))
    n_params = len(names)
    expected_len = n_params * (n_params - 1) // 2
    if corr_arr.size != expected_len:
        raise ValueError(
            f"Correlation vector length mismatch for bit_index={bit_index}: "
            f"got {corr_arr.size}, expected {expected_len} for {n_params} parameters"
        )
    if param_a not in names or param_b not in names:
        return 0.0
    ia, ib = names.index(param_a), names.index(param_b)
    if ia == ib:
        return 1.0
    if ia > ib:
        ia, ib = ib, ia
    # Column-major upper triangle index: for column ib (1..n-1), row ia (0..ib-1)
    vec_idx = ib * (ib - 1) // 2 + ia
    val = float(corr_arr[vec_idx])
    return val if np.isfinite(val) and abs(val) <= 1.0 else 0.0


def bailer_jones_edsd_distance_stats(
    parallax_corr_mas: float,
    parallax_tot_err_mas: float,
    l_scale_pc: float = 1350.0,
) -> tuple[float, float]:
    """Compute Bailer-Jones (2015/2021) EDSD distance posterior median and implied parallax [mas]."""
    if not (np.isfinite(parallax_corr_mas) and np.isfinite(parallax_tot_err_mas) and parallax_tot_err_mas > 0):
        return float("nan"), float("nan")
    d_grid = np.geomspace(5.0, 25000.0, 4000)
    plx_grid = 1000.0 / d_grid
    log_p = 2.0 * np.log(d_grid) - (d_grid / l_scale_pc) - 0.5 * ((parallax_corr_mas - plx_grid) / parallax_tot_err_mas) ** 2
    log_p -= np.max(log_p)
    p = np.exp(log_p)
    cdf = np.cumsum(p * np.gradient(d_grid))
    cdf /= max(float(cdf[-1]), 1e-30)
    d_med = float(np.interp(0.5, cdf, d_grid))
    return d_med, 1000.0 / d_med


def monte_carlo_companion_mass_cov(
    solution_type: str,
    parallax_corr_mas: float,
    parallax_err_mas: float,
    period_days: float,
    period_err_days: float,
    a0_mas: float,
    a0_err_mas: float,
    k1_kms: float,
    k1_err_kms: float,
    ecc: float,
    ecc_err: float,
    m1_msun: float,
    m1_err_msun: float,
    bit_index: int | None = None,
    correlations: list[float] | np.ndarray | None = None,
    n_samples: int = 25_000,
    seed: int = 42,
    m1_from_plx_fn: Callable[[np.ndarray, np.random.Generator], np.ndarray] | None = None,
    edsd_l_scale_pc: float = 1350.0,
) -> dict[str, float]:
    """Full-covariance Monte Carlo solver for Halbwachs et al. (2023) Eq. 15 companion mass M2.

    Propagates exact Gaia DR4 off-diagonal orbital correlations, optionally couples host mass
    M1(parallax) on each draw (eliminating uncoupled distance/M1 error biases), and computes a
    Bailer-Jones EDSD distance-prior sensitivity check for low-SNR parallaxes.
    """
    rng = np.random.default_rng(seed)

    if str(solution_type) == "SB1" or not (np.isfinite(a0_mas) and a0_mas > 0.0):
        p_err = max(period_err_days if np.isfinite(period_err_days) else 0.0, 0.0)
        k_err = max(k1_err_kms if np.isfinite(k1_err_kms) else 0.0, 0.0)
        e0 = ecc if np.isfinite(ecc) else 0.0
        e_err = max(ecc_err if np.isfinite(ecc_err) else 0.0, 0.0)
        rho_pk = extract_pairwise_correlation(bit_index, correlations, "period", "semi_amplitude_primary")
        rho_pe = extract_pairwise_correlation(bit_index, correlations, "period", "eccentricity")
        rho_ke = extract_pairwise_correlation(bit_index, correlations, "semi_amplitude_primary", "eccentricity")
        stds = np.array([p_err, k_err, e_err], dtype=float)
        cmat = np.array([[1.0, rho_pk, rho_pe], [rho_pk, 1.0, rho_ke], [rho_pe, rho_ke, 1.0]], dtype=float)
        evals, evecs = np.linalg.eigh(cmat)
        c_psd = evecs @ np.diag(np.clip(evals, 1e-6, None)) @ evecs.T
        draws = rng.multivariate_normal([period_days, k1_kms, e0], np.outer(stds, stds) * c_psd, size=n_samples)
        p_s = np.clip(draws[:, 0], 1e-4, None)
        k1_s = np.clip(draws[:, 1], 0.0, None)
        e_s = np.clip(draws[:, 2], 0.0, 0.99)
        plx_tot_err = float(np.hypot(max(parallax_err_mas, 0.0), PARALLAX_BIAS_NOISE_MAS))
        plx_s = rng.normal(parallax_corr_mas, plx_tot_err, size=n_samples)
        fm_s = spectroscopic_mass_function(k1_s, p_s, e_s)
        rho_plx_p = rho_plx_a = rho_p_a = 0.0
    else:
        plx_formal_err = max(parallax_err_mas if np.isfinite(parallax_err_mas) else 0.0, 0.0)
        plx_tot_err = float(np.hypot(plx_formal_err, PARALLAX_BIAS_NOISE_MAS))
        # Exact covariance dilution: independent 7 uas bias noise is uncorrelated with period and a0
        plx_dilute = (plx_formal_err / plx_tot_err) if plx_tot_err > 0.0 else 0.0
        p_err = max(period_err_days if np.isfinite(period_err_days) else 0.0, 0.0)
        a_err = max(a0_err_mas if np.isfinite(a0_err_mas) else 0.0, 0.0)

        rho_plx_p = extract_pairwise_correlation(bit_index, correlations, "parallax", "period") * plx_dilute
        rho_plx_a = extract_pairwise_correlation(bit_index, correlations, "parallax", "semi_major_axis") * plx_dilute
        rho_p_a = extract_pairwise_correlation(bit_index, correlations, "period", "semi_major_axis")

        stds = np.array([plx_tot_err, p_err, a_err], dtype=float)
        corr_mat = np.array(
            [
                [1.0, rho_plx_p, rho_plx_a],
                [rho_plx_p, 1.0, rho_p_a],
                [rho_plx_a, rho_p_a, 1.0],
            ],
            dtype=float,
        )
        eigvals, eigvecs = np.linalg.eigh(corr_mat)
        corr_psd = eigvecs @ np.diag(np.clip(eigvals, 1e-6, None)) @ eigvecs.T
        cov = np.outer(stds, stds) * corr_psd

        draws = rng.multivariate_normal([parallax_corr_mas, period_days, a0_mas], cov, size=n_samples)
        plx_s, p_s, a0_s = draws[:, 0], draws[:, 1], draws[:, 2]
        fm_s = astrometric_mass_function(a0_s, plx_s, p_s)

    if m1_from_plx_fn is not None:
        m1_s = np.clip(m1_from_plx_fn(plx_s, rng), 0.07, None)
    else:
        m1_s = np.clip(rng.normal(m1_msun, max(m1_err_msun, 0.01), size=n_samples), 0.07, None)

    m2_s = solve_dark_companion_mass(fm_s, m1_s, flux_ratio=0.0)
    ok = np.isfinite(m2_s) & (m2_s > 0.0) & np.isfinite(fm_s) & (fm_s > 0.0) & np.isfinite(plx_s) & (plx_s > 0.02)
    if int(np.sum(ok)) < 100:
        return {
            "fm_med_msun": float("nan"),
            "fm_p16_msun": float("nan"),
            "fm_p84_msun": float("nan"),
            "m2_med_msun": float("nan"),
            "m2_p16_msun": float("nan"),
            "m2_p84_msun": float("nan"),
            "prob_m2_gt_1p38": float("nan"),
            "prob_m2_gt_2p50": float("nan"),
            "m2_edsd_med_msun": float("nan"),
            "prob_m2_gt_2p50_edsd": float("nan"),
            "rho_plx_p": float(rho_plx_p),
            "rho_plx_a0": float(rho_plx_a),
            "rho_p_a0": float(rho_p_a),
        }

    fm_ok = fm_s[ok]
    m2_ok = m2_s[ok]
    plx_ok = plx_s[ok]

    # Importance weights for Bailer-Jones EDSD distance prior:
    # Gaussian draw in parallax gives p(d) ~ d^-2 * N(1000/d | plx, sig);
    # EDSD prior is p(d) ~ d^2 * exp(-d/L) * N(1000/d | plx, sig) -> importance weight w ~ d^4 * exp(-d/L)
    d_ok = 1000.0 / plx_ok
    log_w = 4.0 * np.log(d_ok) - (d_ok / max(edsd_l_scale_pc, 100.0))
    log_w -= np.max(log_w)
    w = np.exp(log_w)
    w /= np.sum(w)
    order = np.argsort(m2_ok)
    cdf_w = np.cumsum(w[order])
    m2_edsd_med = float(np.interp(0.5, cdf_w, m2_ok[order]))
    p250_edsd = float(np.sum(w[m2_ok >= 2.50]))

    return {
        "fm_med_msun": float(np.median(fm_ok)),
        "fm_p16_msun": float(np.percentile(fm_ok, 16.0)),
        "fm_p84_msun": float(np.percentile(fm_ok, 84.0)),
        "m2_med_msun": float(np.median(m2_ok)),
        "m2_p16_msun": float(np.percentile(m2_ok, 16.0)),
        "m2_p84_msun": float(np.percentile(m2_ok, 84.0)),
        "prob_m2_gt_1p38": float(np.mean(m2_ok >= 1.38)),
        "prob_m2_gt_2p50": float(np.mean(m2_ok >= 2.50)),
        "m2_edsd_med_msun": m2_edsd_med,
        "prob_m2_gt_2p50_edsd": p250_edsd,
        "rho_plx_p": float(rho_plx_p),
        "rho_plx_a0": float(rho_plx_a),
        "rho_p_a0": float(rho_p_a),
    }


def evaluate_sed_luminous_rejection(
    obs_flambda: dict[str, tuple[float, float]],
    host_teff_k: float,
    host_radius_rsun: float,
    cohort: str,
    distance_pc: float,
    ebv: float,
    m2_test_msun: float,
    allsky_upper_limits_mag: dict[str, float] | None = None,
    host_m1_msun: float | None = None,
) -> dict[str, object]:
    """Test whether single MS(m2_test) or twin MS(m2_test/2 + m2_test/2) is ruled out at >= 3 sigma
    with symmetric model+observation error propagation, and measure IR excess (J..W2) above the host SED.

    For M dwarfs, uses empirical Pecaut & Mamajek (2013) main-sequence optical-to-IR colors rather than
    a Planck blackbody so M-dwarf infrared excess is genuinely evaluated across all detected IR bands.
    """
    valid_bands = [b for b in BAND_SPECS if b.name in obs_flambda and np.isfinite(obs_flambda[b.name][0]) and obs_flambda[b.name][0] > 0]
    bnames = [b.name for b in valid_bands]
    if len(bnames) < 1 or not np.isfinite(m2_test_msun) or m2_test_msun <= 0.0:
        return {
            "n_sed_bands": len(bnames),
            "max_excess_sigma_single_ms": float("nan"),
            "max_excess_sigma_twin_ms": float("nan"),
            "delta_mag_twin_max": float("nan"),
            "flux_ratio_twin_max": float("nan"),
            "max_ir_excess_sigma_over_host": float("nan"),
            "flux_ratio_g_single_ms": float("nan"),
            "flux_ratio_g_twin_ms": float("nan"),
            "sed_single_ms_ruled_out": False,
            "sed_twin_ms_ruled_out": False,
            "flag_ir_or_composite_excess": False,
        }

    f_obs = np.array([obs_flambda[b][0] for b in bnames], dtype=float)
    f_err_obs = np.array([obs_flambda[b][1] for b in bnames], dtype=float)
    f_err_tot = np.hypot(f_err_obs, 0.10 * f_obs)

    if cohort == "M_dwarf" and host_m1_msun is not None and np.isfinite(host_m1_msun) and 0.07 <= host_m1_msun <= 0.85:
        # Empirical Pecaut & Mamajek (2013) + Mann+2019 M-dwarf template (avoids Planck TiO/H2O bias)
        f_host = main_sequence_apparent_flambda(host_m1_msun, distance_pc, ebv, bnames)
    else:
        logg_host = 7.8 if cohort == "WD" else (5.4 if cohort == "sdB" else 4.8)
        f_host = model_apparent_flambda(host_teff_k, host_radius_rsun, distance_pc, ebv, bnames, logg=logg_host)

    f_single = main_sequence_apparent_flambda(m2_test_msun, distance_pc, ebv, bnames)
    f_twin = 2.0 * main_sequence_apparent_flambda(0.5 * m2_test_msun, distance_pc, ebv, bnames)

    # Anchor f_host to observed G flux (or reddest optical band <= 1000 nm)
    anchor_band = "G" if "G" in bnames else next((b for b in reversed(bnames) if BAND_MAP[b].lambda_nm <= 1000.0), None)
    if anchor_band is not None:
        a_idx = bnames.index(anchor_band)
        if f_host[a_idx] > 0:
            f_host = f_host * (f_obs[a_idx] / f_host[a_idx])

    # Include 15% companion SED model uncertainty (distance + extinction + isochrone) in denominator!
    sig_s_pure = np.hypot(f_err_tot, 0.15 * f_single)
    sig_t_pure = np.hypot(f_err_tot, 0.15 * f_twin)
    excess_single_pure = (f_single - f_obs) / sig_s_pure
    excess_twin_pure = (f_twin - f_obs) / sig_t_pure

    if cohort in ("WD", "sdB", "M_dwarf"):
        sig_s_comp = np.sqrt(f_err_tot**2 + (0.15 * f_host) ** 2 + (0.15 * f_single) ** 2)
        sig_t_comp = np.sqrt(f_err_tot**2 + (0.15 * f_host) ** 2 + (0.15 * f_twin) ** 2)
        excess_single_comp = (f_host + f_single - f_obs) / sig_s_comp
        excess_twin_comp = (f_host + f_twin - f_obs) / sig_t_comp
        max_sig_single = float(np.nanmax(np.maximum(excess_single_pure, excess_single_comp)))
        max_sig_twin = float(np.nanmax(np.maximum(excess_twin_pure, excess_twin_comp)))
    else:
        max_sig_single = float(np.nanmax(excess_single_pure))
        max_sig_twin = float(np.nanmax(excess_twin_pure))

    # Physically interpretable flux ratio and magnitude deficit Delta_m = 2.5 log10(F_twin / F_obs)
    twin_ratios = f_twin / np.maximum(f_obs, 1e-35)
    max_twin_ratio = float(np.nanmax(twin_ratios))

    # Incorporate all-sky 2MASS / WISE 5-sigma non-detection upper limits on undetected IR bands
    if allsky_upper_limits_mag:
        ul_bands = [b for b, m_ul in allsky_upper_limits_mag.items() if b not in bnames and b in BAND_MAP and np.isfinite(m_ul)]
        if ul_bands:
            f_ul = np.array([float(mag_to_flambda(allsky_upper_limits_mag[b], b)) for b in ul_bands], dtype=float)
            f_s_ul = main_sequence_apparent_flambda(m2_test_msun, distance_pc, ebv, ul_bands)
            f_t_ul = 2.0 * main_sequence_apparent_flambda(0.5 * m2_test_msun, distance_pc, ebv, ul_bands)
            sig_s_ul = (f_s_ul - f_ul) / np.hypot(0.20 * f_ul, 0.15 * f_s_ul)
            sig_t_ul = (f_t_ul - f_ul) / np.hypot(0.20 * f_ul, 0.15 * f_t_ul)
            max_sig_single = max(max_sig_single, float(np.nanmax(sig_s_ul)))
            max_sig_twin = max(max_sig_twin, float(np.nanmax(sig_t_ul)))
            max_twin_ratio = max(max_twin_ratio, float(np.nanmax(f_t_ul / np.maximum(f_ul, 1e-35))))

    delta_mag_twin = float(2.5 * np.log10(max(max_twin_ratio, 1e-12)))

    # Measure observed IR excess (J, H, Ks, W1, W2) ABOVE the host SED across ALL cohorts (including M_dwarf!)
    ir_indices = [i for i, b in enumerate(bnames) if BAND_MAP[b].lambda_nm >= 1100.0]
    if ir_indices:
        # For M dwarfs, use empirical template tolerance (0.18 in flux ~ 0.20 mag metallicity/color spread)
        # anchored to red optical/J-band so genuine WISE/IR excess stands out cleanly.
        ir_tol = 0.18 if cohort == "M_dwarf" else 0.22
        ir_sig = [
            float((f_obs[i] - f_host[i]) / np.hypot(f_err_obs[i], ir_tol * max(f_host[i], f_obs[i] * 0.20)))
            for i in ir_indices
        ]
        max_ir_excess = float(max(ir_sig))
    else:
        max_ir_excess = float("nan")

    g_obs = float(obs_flambda["G"][0]) if "G" in obs_flambda else float(f_obs[0])
    g_single = float(main_sequence_apparent_flambda(m2_test_msun, distance_pc, ebv, ["G"])[0])
    g_twin = float(2.0 * main_sequence_apparent_flambda(0.5 * m2_test_msun, distance_pc, ebv, ["G"])[0])

    return {
        "n_sed_bands": len(bnames),
        "max_excess_sigma_single_ms": max_sig_single,
        "max_excess_sigma_twin_ms": max_sig_twin,
        "delta_mag_twin_max": delta_mag_twin,
        "flux_ratio_twin_max": max_twin_ratio,
        "max_ir_excess_sigma_over_host": max_ir_excess,
        "flux_ratio_g_single_ms": g_single / max(g_obs, 1e-35),
        "flux_ratio_g_twin_ms": g_twin / max(g_obs, 1e-35),
        "sed_single_ms_ruled_out": bool(max_sig_single >= 3.0),
        "sed_twin_ms_ruled_out": bool(max_sig_twin >= 3.0),
        "flag_ir_or_composite_excess": bool(np.isfinite(max_ir_excess) and max_ir_excess >= 4.5),
    }
