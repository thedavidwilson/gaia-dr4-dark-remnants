"""Parse and bin per-CCD Gaia DR4 EPOCH_ASTROMETRY + EPOCH_FLAGS_NSS into transits."""

from __future__ import annotations

import io
from astropy.io.votable import parse as parse_votable
import numpy as np
import pandas as pd

# Gaia DR4 reference epoch J2017.5 relative to J2010.0 TCB zero point (7.5 * 365.25 days)
J2017_5_DAYS_FROM_J2010 = 7.5 * 365.25
JULIAN_YEAR_DAYS = 365.25


def parse_nss_flags_votable(xml_bytes: bytes) -> dict[int, tuple[bool, np.ndarray | None]]:
    """Map transit_id -> (al_used, al_ccd_used_bool_array) from EPOCH_FLAGS_NSS."""
    if not xml_bytes or b"<TABLE" not in xml_bytes:
        return {}
    vot = parse_votable(io.BytesIO(xml_bytes))
    out: dict[int, tuple[bool, np.ndarray | None]] = {}
    for tbl_elem in vot.iter_tables():
        if tbl_elem.nrows == 0:
            continue
        t = tbl_elem.to_table(use_names_over_ids=True)
        if len(t) == 0 or "transit_id" not in t.colnames:
            continue
        has_sol = "solution_type" in t.colnames
        for r_idx in range(len(t)):
            # Prefer Orbital / AstroSpectroSB1 flags over SB1 when multiple rows exist
            tid = int(t["transit_id"][r_idx])
            sol = str(t["solution_type"][r_idx]) if has_sol else ""
            al_used = bool(t["al_used"][r_idx]) if "al_used" in t.colnames and not np.ma.is_masked(t["al_used"][r_idx]) else True
            ccd_arr = None
            if "al_ccd_used" in t.colnames:
                raw_ccd = t["al_ccd_used"][r_idx]
                ccd_arr = np.asarray(np.ma.filled(raw_ccd, False), dtype=bool)
            if tid not in out or ("Orbital" in sol or "Astro" in sol):
                out[tid] = (al_used, ccd_arr)
    return out


def parse_and_bin_epoch_astrometry(
    source_id: int,
    astrom_xml_bytes: bytes,
    nss_flags_xml_bytes: bytes | None = None,
) -> pd.DataFrame:
    """Bin per-CCD along-scan (AL) centroids into one inverse-variance row per transit.

    Applies AGIS along-scan quality masks (`used_by_agis_al`), excludes multipeak
    and blended transits, applies `EPOCH_FLAGS_NSS` (`al_used` & `al_ccd_used`)
    when available, and inflates transit formal errors by sqrt(chi2_reduced) when
    internal 9-CCD scatter exceeds unity.
    """
    if not astrom_xml_bytes or b"<TABLE" not in astrom_xml_bytes:
        return pd.DataFrame()

    nss_map = parse_nss_flags_votable(nss_flags_xml_bytes) if nss_flags_xml_bytes else {}
    vot = parse_votable(io.BytesIO(astrom_xml_bytes))
    tbl_elem = vot.get_first_table()
    t = tbl_elem.to_table(use_names_over_ids=True)
    if len(t) == 0:
        return pd.DataFrame()

    params = {p.name: p.value for p in tbl_elem.params}
    ra0 = float(params.get("ra0", np.nan))
    dec0 = float(params.get("dec0", np.nan))

    rows: list[dict[str, object]] = []
    for i in range(len(t)):
        tid = int(t["transit_id"][i])
        is_multipeak = bool(t["multipeak"][i]) if not np.ma.is_masked(t["multipeak"][i]) else False
        is_blended = bool(t["blended"][i]) if not np.ma.is_masked(t["blended"][i]) else False
        plx_fac = float(t["parallax_factor_al"][i]) if not np.ma.is_masked(t["parallax_factor_al"][i]) else np.nan
        bary_corr_ns = float(t["obs_time_bary_corr"][i]) if not np.ma.is_masked(t["obs_time_bary_corr"][i]) else 0.0
        excess_noise = float(t["agis_source_excess_noise"][i]) if not np.ma.is_masked(t["agis_source_excess_noise"][i]) else 0.0

        t_ns_ma = t["obs_time_tcb"][i]
        psi_deg_ma = t["scan_pos_angle"][i]
        w_ma = t["centroid_pos_al"][i]
        w_err_ma = t["centroid_pos_error_al"][i]
        agis_ma = t["used_by_agis_al"][i]

        n_slots = len(w_ma)
        if n_slots == 0 or not np.isfinite(plx_fac):
            continue

        valid = (
            (~np.ma.getmaskarray(t_ns_ma))
            & (~np.ma.getmaskarray(psi_deg_ma))
            & (~np.ma.getmaskarray(w_ma))
            & (~np.ma.getmaskarray(w_err_ma))
            & np.asarray(np.ma.filled(agis_ma, False), dtype=bool)
        )

        nss_transit_used = True
        if tid in nss_map:
            al_used, ccd_mask = nss_map[tid]
            nss_transit_used = al_used
            if ccd_mask is not None and len(ccd_mask) == n_slots:
                valid = valid & ccd_mask

        if is_multipeak or is_blended or (not nss_transit_used):
            continue

        w_ccd = np.asarray(w_ma[valid], dtype=np.float64)
        err_ccd = np.asarray(w_err_ma[valid], dtype=np.float64)
        t_ns_ccd = np.asarray(t_ns_ma[valid], dtype=np.float64)
        psi_rad_ccd = np.deg2rad(np.asarray(psi_deg_ma[valid], dtype=np.float64))

        good = np.isfinite(w_ccd) & np.isfinite(err_ccd) & (err_ccd > 1e-5) & np.isfinite(t_ns_ccd) & np.isfinite(psi_rad_ccd)
        if np.sum(good) == 0:
            continue

        w_ccd = w_ccd[good]
        err_ccd = err_ccd[good]
        t_ns_ccd = t_ns_ccd[good]
        psi_rad_ccd = psi_rad_ccd[good]

        # Intra-transit 4-sigma MAD outlier clip when >= 4 CCDs are present
        if len(w_ccd) >= 4:
            med_w = float(np.median(w_ccd))
            mad_sig = max(1.4826 * float(np.median(np.abs(w_ccd - med_w))), float(np.median(err_ccd)))
            keep = np.abs(w_ccd - med_w) <= 4.0 * mad_sig
            if np.sum(keep) >= 2:
                w_ccd = w_ccd[keep]
                err_ccd = err_ccd[keep]
                t_ns_ccd = t_ns_ccd[keep]
                psi_rad_ccd = psi_rad_ccd[keep]

        inv_var = 1.0 / (err_ccd**2)
        sum_w = float(np.sum(inv_var))
        w_mean = float(np.sum(inv_var * w_ccd) / sum_w)

        n_ccd = len(w_ccd)
        if n_ccd > 1:
            chi2_red = float(np.sum(inv_var * ((w_ccd - w_mean) ** 2)) / (n_ccd - 1))
        else:
            chi2_red = 1.0
        # Inflate formal error smoothly if internal CCD scatter exceeds formal error
        w_err_transit = float(np.sqrt((1.0 / sum_w) * max(1.0, chi2_red)))

        t_bary_days = float(np.sum(inv_var * (t_ns_ccd + bary_corr_ns)) / sum_w) * 1e-9 / 86400.0
        t_yr_rel = (t_bary_days - J2017_5_DAYS_FROM_J2010) / JULIAN_YEAR_DAYS
        psi_mean = float(np.arctan2(np.sum(inv_var * np.sin(psi_rad_ccd)), np.sum(inv_var * np.cos(psi_rad_ccd))))

        rows.append(
            {
                "source_id": int(source_id),
                "transit_id": tid,
                "t_bary_days_j2010": t_bary_days,
                "t_yr_rel_2017_5": t_yr_rel,
                "scan_angle_rad": psi_mean,
                "parallax_factor_al": plx_fac,
                "w_al_mas": w_mean,
                "w_err_mas": w_err_transit,
                "intra_transit_chi2_red": chi2_red,
                "agis_excess_noise_mas": excess_noise,
                "n_ccd_used": int(n_ccd),
                "ra0_deg": ra0,
                "dec0_deg": dec0,
            }
        )

    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values("t_bary_days_j2010").reset_index(drop=True)
