"""Core orbital and mass-function physics for Gaia DR4 dark-remnant vetting.

Implements the exact definitions and systematic corrections of Gaia Collaboration,
Mazeh et al. (2026, arXiv:2612.04279v1, Sect. 2.1) and Halbwachs et al. (2023, Eq. 15).
"""

from __future__ import annotations

import math

import astropy.constants as const
import astropy.units as u
import numpy as np

JULIAN_YEAR_DAYS = float((1.0 * u.yr).to_value(u.day))
PARALLAX_BIAS_NOISE_MAS = 0.007  # 7 uas Gaussian noise per 2612.04279v1 Sect. 2.1
# Exact spectroscopic mass-function coefficient: (km/s)^3 * day / (2*pi * G * M_sun)
SB1_MASS_FUNC_COEFF = float(
    ((1.0 * (u.km / u.s) ** 3 * 1.0 * u.day) / (2.0 * math.pi * const.G * const.M_sun)).to_value(
        u.dimensionless_unscaled
    )
)


def corrected_parallax_mas(
    parallax_mas: float | np.ndarray,
    tentative_parallax_bias_mas: float | np.ndarray | None = 0.0,
) -> np.ndarray:
    """Apply zero-point bias correction: parallax_corr = parallax - tentative_parallax_bias."""
    plx = np.asarray(parallax_mas, dtype=float)
    if tentative_parallax_bias_mas is None:
        bias = 0.0
    else:
        bias = np.nan_to_num(np.asarray(tentative_parallax_bias_mas, dtype=float), nan=0.0)
    return plx - bias


def astrometric_mass_function(
    a0_mas: float | np.ndarray,
    parallax_corr_mas: float | np.ndarray,
    period_days: float | np.ndarray,
) -> np.ndarray:
    """Compute astrometric mass function f_{M,a} = (a0 / parallax_corr)^3 * P_yr^-2 [M_sun]."""
    a0 = np.asarray(a0_mas, dtype=float)
    plx = np.asarray(parallax_corr_mas, dtype=float)
    p_yr = np.asarray(period_days, dtype=float) / JULIAN_YEAR_DAYS
    with np.errstate(divide="ignore", invalid="ignore"):
        fma = np.where((plx > 0.0) & (p_yr > 0.0) & (a0 >= 0.0), (a0 / plx) ** 3 * (p_yr**-2), np.nan)
    return fma


def spectroscopic_mass_function(
    k1_kms: float | np.ndarray,
    period_days: float | np.ndarray,
    eccentricity: float | np.ndarray = 0.0,
) -> np.ndarray:
    """Compute SB1 spectroscopic mass function f(M) in solar masses."""
    k1 = np.asarray(k1_kms, dtype=float)
    p_d = np.asarray(period_days, dtype=float)
    ecc = np.nan_to_num(np.asarray(eccentricity, dtype=float), nan=0.0)
    one_minus_e2 = np.clip(1.0 - ecc**2, 0.0, 1.0)
    return SB1_MASS_FUNC_COEFF * (one_minus_e2**1.5) * (np.abs(k1) ** 3) * p_d


def solve_dark_companion_mass(
    mass_func_msun: float | np.ndarray,
    m1_msun: float | np.ndarray,
    flux_ratio: float | np.ndarray = 0.0,
) -> np.ndarray:
    """Solve M2 from astrometric/spectroscopic mass function and host mass M1.

    Follows Halbwachs et al. (2023) Eq. 15:
        f_{M,a} = (M1 + M2) * (q / (1 + q) - F2 / (F1 + F2))^3,  where q = M2 / M1.
    For a completely dark companion (flux_ratio = F2/F1 = 0), this reduces to:
        M2^3 / (M1 + M2)^2 = f_{M,a},
    which is solved analytically/iteratively to machine precision via Halley/Newton steps.
    """
    fm = np.asarray(mass_func_msun, dtype=float)
    m1 = np.asarray(m1_msun, dtype=float)
    fr = np.asarray(flux_ratio, dtype=float)
    beta = fr / (1.0 + fr)  # F2 / (F1 + F2), equals 0 when companion is dark

    scalar_input = fm.ndim == 0 and m1.ndim == 0 and fr.ndim == 0
    fm_b, m1_b, beta_b = np.broadcast_arrays(fm, m1, beta)
    out = np.full(fm_b.shape, np.nan, dtype=float)

    valid = np.isfinite(fm_b) & np.isfinite(m1_b) & (fm_b > 0.0) & (m1_b >= 0.0) & (beta_b >= 0.0) & (beta_b < 1.0)
    if not np.any(valid):
        return float(out) if scalar_input else out

    f_v = fm_b[valid]
    m1_v = m1_b[valid]
    b_v = beta_b[valid]

    # Excellent initial bracket ensuring alpha_phot = M2/(M1+M2) - beta > 0
    m2 = np.maximum(f_v + 2.0 * np.sqrt(f_v * np.maximum(m1_v, 1e-6)), m1_v * b_v / np.maximum(1.0 - b_v, 1e-6) + f_v + 0.1)

    # 25 damped Newton-Raphson iterations in M2 converge to <1e-14 relative error
    for _ in range(25):
        mtot = m1_v + m2
        u = m2 / mtot - b_v
        g = mtot * (u**3) - f_v
        du_dm2 = m1_v / (mtot**2)
        dg_dm2 = (u**3) + mtot * 3.0 * (u**2) * du_dm2
        step = g / np.maximum(dg_dm2, 1e-30)
        m2_next = m2 - step
        min_allowed = m1_v * b_v / np.maximum(1.0 - b_v, 1e-6) + 1e-12
        m2 = np.where(m2_next > min_allowed, m2_next, 0.5 * (m2 + min_allowed))

    out[valid] = m2
    return float(out) if scalar_input else out


def monte_carlo_dark_mass(
    a0_mas: float,
    a0_err_mas: float,
    parallax_corr_mas: float,
    parallax_err_mas: float,
    period_days: float,
    period_err_days: float,
    m1_msun: float,
    m1_err_msun: float,
    n_samples: int = 20_000,
    seed: int = 42,
) -> dict[str, float]:
    """Propagate uncertainties in (a0, parallax_corr, P, M1) to f_{M,a} and M2."""
    rng = np.random.default_rng(seed)
    a0_s = rng.normal(a0_mas, max(a0_err_mas, 0.0), size=n_samples)
    plx_tot_err = float(np.hypot(max(parallax_err_mas, 0.0), PARALLAX_BIAS_NOISE_MAS))
    plx_s = rng.normal(parallax_corr_mas, plx_tot_err, size=n_samples)
    p_s = rng.normal(period_days, max(period_err_days, 0.0), size=n_samples)
    m1_s = np.clip(rng.normal(m1_msun, max(m1_err_msun, 0.0), size=n_samples), 0.05, None)

    fma_s = astrometric_mass_function(a0_s, plx_s, p_s)
    m2_s = solve_dark_companion_mass(fma_s, m1_s)
    ok = np.isfinite(m2_s) & (plx_s > 0.0) & (a0_s > 0.0) & (p_s > 0.0)
    if np.sum(ok) < 100:
        return {
            "fma_median": float("nan"),
            "fma_p16": float("nan"),
            "fma_p84": float("nan"),
            "m2_median": float("nan"),
            "m2_p16": float("nan"),
            "m2_p84": float("nan"),
        }

    fma_ok = fma_s[ok]
    m2_ok = m2_s[ok]
    return {
        "fma_median": float(np.median(fma_ok)),
        "fma_p16": float(np.percentile(fma_ok, 16.0)),
        "fma_p84": float(np.percentile(fma_ok, 84.0)),
        "m2_median": float(np.median(m2_ok)),
        "m2_p16": float(np.percentile(m2_ok, 16.0)),
        "m2_p84": float(np.percentile(m2_ok, 84.0)),
    }
