"""Phase 6 Step 1: Export VO-compliant machine-readable catalog of the 45 vetted
ESA Gaia DR4 faint-host dark-remnant candidates in FITS, VOTable (.vot), CSV, and Parquet,
plus an auto-generated Markdown Data Dictionary (`docs/CATALOG_SCHEMA.md`) with
spectroscopic and timing follow-up predictions ($K_{1,\\mathrm{pred}}$, $K_{1,\\max}$,
Rømer delay $\\tau_{\\mathrm{Romer}}$, and angular separation).
"""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Column, Table
import numpy as np
import pandas as pd
from dark_remnants.physics import PARALLAX_BIAS_NOISE_MAS

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
DOCS_DIR = ROOT / "docs"

AU_LIGHT_SEC = 499.00478384
K_PREFAC_KMS = 212.908328  # (2*pi*G / day)^(1/3) in km/s / Msun^(1/3)


def compute_inclination_from_ti(row: pd.Series) -> float:
    """Recover orbital inclination [deg] from Campbell inclination or Thiele-Innes (A,B,F,G)."""
    inc = float(row.get("inclination", float("nan")))
    if np.isfinite(inc):
        return inc
    a_ti = float(row.get("a_thiele_innes", float("nan")))
    b_ti = float(row.get("b_thiele_innes", float("nan")))
    f_ti = float(row.get("f_thiele_innes", float("nan")))
    g_ti = float(row.get("g_thiele_innes", float("nan")))
    if all(np.isfinite(x) for x in (a_ti, b_ti, f_ti, g_ti)):
        p_v = 0.5 * (a_ti**2 + b_ti**2 + f_ti**2 + g_ti**2)
        q_v = a_ti * g_ti - b_ti * f_ti
        disc = np.sqrt(max(p_v**2 - q_v**2, 0.0))
        a0_sq = max(p_v + disc, 1e-18)
        cos_i = np.clip(q_v / a0_sq, -1.0, 1.0)
        return float(np.degrees(np.arccos(cos_i)))
    return float("nan")


def recommend_spectrograph(cohort: str, dec_deg: float, g_mag: float) -> str:
    hemi = "North" if dec_deg >= 15.0 else ("South" if dec_deg <= -15.0 else "Equatorial")
    if cohort == "WD":
        return "Keck/LRIS or Gemini-N/GMOS" if hemi == "North" else "VLT/X-shooter or Magellan/MagE"
    if cohort == "sdB":
        return "Keck/ESI or WHT/WEAVE" if hemi == "North" else "VLT/UVES or VLT/X-shooter"
    if g_mag <= 17.5:
        return "Keck/HIRES or HET/HPF" if hemi == "North" else "VLT/ESPRESSO or Magellan/MIKE"
    return "Keck/DEIMOS or Gemini/MAROON-X" if hemi == "North" else "VLT/X-shooter or Gemini-S/GHOST"


COLUMN_SPECS: list[tuple[str, str | None, str, str]] = [
    ("catalog_rank", None, "meta.id;meta.number", "Catalog priority rank sorted by Tier then median M2"),
    ("source_id", None, "meta.id;meta.main", "ESA Gaia DR4 unique 64-bit source identifier"),
    ("final_catalog_tier", None, "meta.code.qual", "Final Track A catalog tier (Gold, Silver, Uncertain)"),
    ("discovery_status", None, "meta.note", "Novelty status vs. Gaia DR3 NSS and Gaia DR4 BHOI tables"),
    ("catalog_origin", None, "meta.dataset", "Gaia DR4 source table (nss_two_body_orbit vs. nss_two_body_orbit_supp)"),
    ("solution_type", None, "meta.code.class", "Gaia DR4 NSS orbital solution type (Orbital or OrbitalAlternative)"),
    ("cohort", None, "src.class", "Faint luminous host cohort (M_dwarf, WD, sdB)"),
    ("remnant_regime", None, "src.class", "Inferred dark companion mass regime"),
    ("ra_deg", "deg", "pos.eq.ra;meta.main", "Gaia DR4 barycentric right ascension (ICRS, J2017.5)"),
    ("dec_deg", "deg", "pos.eq.dec;meta.main", "Gaia DR4 barycentric declination (ICRS, J2017.5)"),
    ("ra_hms", None, "pos.eq.ra", "ICRS right ascension sexagesimal string (HH:MM:SS.ss)"),
    ("dec_dms", None, "pos.eq.dec", "ICRS declination sexagesimal string (+DD:MM:SS.s)"),
    ("parallax_corr_mas", "mas", "pos.parallax.trig", "Zero-point-corrected astrometric binary parallax (DR4 tentative_parallax_bias subtracted)"),
    ("parallax_err_mas", "mas", "stat.error;pos.parallax.trig", "Total parallax uncertainty including 0.007 mas (7 uas) DR4 systematic floor in quadrature"),
    ("distance_pc", "pc", "pos.distance", "Inferred heliocentric distance (1000 / parallax_corr_mas)"),
    ("phot_g_mag", "mag", "phot.mag;em.opt", "Gaia DR4 mean G-band apparent magnitude"),
    ("bp_rp_0_mag", "mag", "phot.color;em.opt", "Dereddened Gaia DR4 (BP - RP)_0 intrinsic color"),
    ("abs_g_0_mag", "mag", "phys.magAbs;em.opt", "Dereddened absolute G-band magnitude M_{G,0}"),
    ("period_d", "d", "time.period", "Astrometric orbital period P"),
    ("period_err_d", "d", "stat.error;time.period", "Formal 1-sigma uncertainty on orbital period"),
    ("semi_major_axis_mas", "mas", "phys.angSize.smajAxis", "Photocenter angular semi-major axis a0"),
    ("semi_major_axis_err_mas", "mas", "stat.error;phys.angSize.smajAxis", "Formal 1-sigma uncertainty on a0"),
    ("eccentricity", None, "src.orbital.eccentricity", "Orbital eccentricity e"),
    ("eccentricity_err", None, "stat.error;src.orbital.eccentricity", "Formal 1-sigma uncertainty on eccentricity"),
    ("inclination_deg", "deg", "src.orbital.inclination", "Orbital inclination i derived from Thiele-Innes elements"),
    ("significance", None, "stat.snr", "Gaia DR4 NSS astrometric orbital significance (a0 / sigma_a0)"),
    ("tuwe", None, "stat.fit.goodness", "Two-body Unit Weight Error goodness-of-fit metric"),
    ("n_fov_transits", None, "meta.number", "Number of clean Gaia DR4 FOV along-scan transits analyzed"),
    ("boot_unimodal_frac", None, "stat.probability", "Fraction of 500 blind JAX bootstrap resamples within 15% of P"),
    ("boot_p_med_d", "d", "time.period;stat.median", "Median period across 500 blind JAX bootstrap resamples"),
    ("boot_a0_med_mas", "mas", "phys.angSize.smajAxis;stat.median", "Median semi-major axis across 500 blind JAX bootstrap resamples"),
    ("pdc_pvalue", None, "stat.fit.goodness", "Circular phase vs. scan-angle (2*psi) window-function PDC permutation p-value"),
    ("m1_sed_msun", "solMass", "phys.mass", "Adopted host star mass M1 from UV-IR SED / empirical relations"),
    ("m1_sed_err_msun", "solMass", "stat.error;phys.mass", "1-sigma uncertainty on host star mass M1"),
    ("m1_method", None, "meta.note", "Physical calibration method used for host mass M1"),
    ("fm_cov_med_msun", "solMass", "phys.mass", "Full-covariance astrometric mass function median f(M)"),
    ("m2_med_msun", "solMass", "phys.mass", "Full-covariance dark companion mass median M2 (zero-light)"),
    ("m2_p16_msun", "solMass", "phys.mass;stat.min", "16th percentile of dark companion mass posterior M2"),
    ("m2_p84_msun", "solMass", "phys.mass;stat.max", "84th percentile of dark companion mass posterior M2"),
    ("prob_m2_gt_1p38", None, "stat.probability", "Posterior probability P(M2 >= 1.38 Msun) above Chandrasekhar limit"),
    ("prob_m2_gt_2p50", None, "stat.probability", "Posterior probability P(M2 >= 2.50 Msun) in BH mass-gap regime"),
    ("m2_edsd_med_msun", "solMass", "phys.mass", "EDSD Galactic-disk distance-prior sensitivity median M2"),
    ("n_sed_bands", None, "meta.number", "Number of detected UV-optical-IR SED bands (out of 15)"),
    ("delta_mag_twin_max", "mag", "phot.mag;arith.diff", "Maximum magnitude deficit 2.5 log10(F_twin / F_obs) ruling out twin-MS companion"),
    ("twin_ms_excess_sigma", None, "stat.snr", "Model-variance-bounded rejection significance against a luminous twin-MS (M2/2 + M2/2) model"),
    ("ir_excess_sigma", None, "stat.snr", "Maximum infrared excess significance above single-host photosphere (NaN if no IR bands)"),
    ("k1_pred_kms", "km / s", "spect.dopplerVeloc", "Predicted host RV semi-amplitude K1 using Gaia orbital inclination"),
    ("k1_edgeon_max_kms", "km / s", "spect.dopplerVeloc;stat.max", "Maximum edge-on (sin i = 1) host RV semi-amplitude K1_max"),
    ("romer_pulsar_proj_sec", "s", "time.interval", "Projected dark-companion (pulsar) Rømer delay a2 * sin(i) / c"),
    ("romer_pulsar_edgeon_sec", "s", "time.interval;stat.max", "Edge-on dark-companion (pulsar) Rømer delay a2 / c"),
    ("romer_host_proj_sec", "s", "time.interval", "Projected luminous-host Rømer delay a1 * sin(i) / c (for pulsating WD/sdB timing)"),
    ("rel_sep_mas", "mas", "pos.angDistance", "Estimated total sky-projected binary semi-major axis a_rel"),
    ("gd1_quality_score", None, "stat.fit.param", "Calibrated multimodal gemini-decision-1 rubric score [0-3]"),
    ("gd1_score_confidence", None, "stat.probability", "Calibrated confidence of gemini-decision-1 rubric score"),
    ("simbad_main_id", None, "meta.id.cross", "Cross-matched SIMBAD primary identifier (if known)"),
    ("recommended_spectrograph", None, "meta.note", "Recommended optical/NIR spectroscopic follow-up facility"),
]


def main() -> None:
    p5_df = pd.read_parquet(DATA_DIR / "phase5_triage_catalog.parquet").copy()
    p4_surv = pd.read_parquet(DATA_DIR / "phase4_survivors.parquet")
    assert len(p5_df) == len(p4_surv) and len(p5_df) > 0, f"Expected {len(p4_surv)} vetted candidates, got {len(p5_df)}"

    coords = SkyCoord(ra=p5_df["ra"].to_numpy(dtype=float) * u.deg, dec=p5_df["dec"].to_numpy(dtype=float) * u.deg, frame="icrs")
    ra_hms = coords.ra.to_string(unit=u.hourangle, sep=":", precision=2, pad=True)
    dec_dms = coords.dec.to_string(unit=u.deg, sep=":", precision=1, alwayssign=True, pad=True)

    inc_deg = np.array([compute_inclination_from_ti(r) for _, r in p5_df.iterrows()], dtype=float)
    sin_i = np.where(np.isfinite(inc_deg), np.abs(np.sin(np.deg2rad(inc_deg))), 0.866)

    per_d = p5_df["period"].to_numpy(dtype=float)
    ecc = np.clip(p5_df["eccentricity"].fillna(0.0).to_numpy(dtype=float), 0.0, 0.95)
    m1 = p5_df["m1_sed_msun"].to_numpy(dtype=float)
    m2 = p5_df["m2_sed_med_msun"].to_numpy(dtype=float)
    mtot = m1 + m2

    k1_max = K_PREFAC_KMS * (per_d ** (-1.0 / 3.0)) * m2 * (mtot ** (-2.0 / 3.0)) / np.sqrt(1.0 - ecc**2)
    k1_pred = k1_max * sin_i

    # Barycentric semi-major axes in AU:
    #   Host star (M1): a1 = a_tot * (M2 / Mtot)
    #   Dark companion / pulsar (M2): a2 = a_tot * (M1 / Mtot) = a1 * (M1 / M2)
    p_yr = per_d / 365.25
    a_tot_au = (mtot * (p_yr**2)) ** (1.0 / 3.0)
    a1_au = a_tot_au * (m2 / mtot)
    a2_au = a_tot_au * (m1 / mtot)
    romer_pulsar_edgeon_sec = a2_au * AU_LIGHT_SEC
    romer_pulsar_proj_sec = romer_pulsar_edgeon_sec * sin_i
    romer_host_proj_sec = a1_au * AU_LIGHT_SEC * sin_i
    rel_sep_mas = p5_df["semi_major_axis"].to_numpy(dtype=float) * (mtot / np.maximum(m2, 0.1))

    # Apply the 0.007 mas (7 uas) Gaia DR4 parallax systematic floor in quadrature (Mazeh+2026 Sect. 2.1)
    plx_err_tot = np.hypot(p5_df["parallax_err_mas"].to_numpy(dtype=float), PARALLAX_BIAS_NOISE_MAS)
    cat_origin = (
        p5_df["catalog_origin"].fillna("nss_two_body_orbit").astype(str)
        if "catalog_origin" in p5_df.columns
        else pd.Series(["nss_two_body_orbit"] * len(p5_df))
    )

    recs_spec = [
        recommend_spectrograph(str(r["cohort"]), float(r["dec"]), float(r["phot_g_mean_mag"]))
        for _, r in p5_df.iterrows()
    ]

    export_df = pd.DataFrame(
        {
            "catalog_rank": np.arange(1, len(p5_df) + 1, dtype=np.int32),
            "source_id": p5_df["source_id"].astype(np.int64),
            "final_catalog_tier": p5_df["final_catalog_tier"].astype(str),
            "discovery_status": p5_df["discovery_status"].astype(str),
            "catalog_origin": cat_origin.to_numpy(dtype=str),
            "solution_type": p5_df["solution_type"].astype(str),
            "cohort": p5_df["cohort"].astype(str),
            "remnant_regime": p5_df["phase3_remnant_regime"].astype(str),
            "ra_deg": np.round(p5_df["ra"].to_numpy(dtype=float), 7),
            "dec_deg": np.round(p5_df["dec"].to_numpy(dtype=float), 7),
            "ra_hms": [str(s) for s in ra_hms],
            "dec_dms": [str(s) for s in dec_dms],
            "parallax_corr_mas": np.round(p5_df["parallax_corr_mas"].to_numpy(dtype=float), 4),
            "parallax_err_mas": np.round(plx_err_tot, 4),
            "distance_pc": np.round(p5_df["distance_pc"].to_numpy(dtype=float), 2),
            "phot_g_mag": np.round(p5_df["phot_g_mean_mag"].to_numpy(dtype=float), 3),
            "bp_rp_0_mag": np.round(p5_df["bp_rp_0"].to_numpy(dtype=float), 3),
            "abs_g_0_mag": np.round(p5_df["abs_g_0"].to_numpy(dtype=float), 3),
            "period_d": np.round(per_d, 4),
            "period_err_d": np.round(p5_df["period_error"].fillna(0.0).to_numpy(dtype=float), 4),
            "semi_major_axis_mas": np.round(p5_df["semi_major_axis"].to_numpy(dtype=float), 4),
            "semi_major_axis_err_mas": np.round(p5_df["semi_major_axis_error"].fillna(0.0).to_numpy(dtype=float), 4),
            "eccentricity": np.round(ecc, 4),
            "eccentricity_err": np.round(p5_df["eccentricity_error"].fillna(0.0).to_numpy(dtype=float), 4),
            "inclination_deg": np.round(inc_deg, 2),
            "significance": np.round(p5_df["significance"].to_numpy(dtype=float), 2),
            "tuwe": np.round(p5_df["tuwe"].fillna(1.0).to_numpy(dtype=float), 3),
            "n_fov_transits": p5_df["n_transits"].astype(np.int32),
            "boot_unimodal_frac": np.round(p5_df["boot_frac_near_pub_p"].to_numpy(dtype=float), 3),
            "boot_p_med_d": np.round(p5_df["boot_p_med_d"].to_numpy(dtype=float), 3),
            "boot_a0_med_mas": np.round(p5_df["boot_a0_med_mas"].to_numpy(dtype=float), 4),
            "pdc_pvalue": np.round(p5_df["pdc_pvalue"].to_numpy(dtype=float), 4),
            "m1_sed_msun": np.round(m1, 3),
            "m1_sed_err_msun": np.round(p5_df["m1_sed_err_msun"].to_numpy(dtype=float), 3),
            "m1_method": p5_df["m1_method"].astype(str),
            "fm_cov_med_msun": np.round(p5_df["fm_cov_med_msun"].to_numpy(dtype=float), 4),
            "m2_med_msun": np.round(m2, 3),
            "m2_p16_msun": np.round(p5_df["m2_sed_p16_msun"].to_numpy(dtype=float), 3),
            "m2_p84_msun": np.round(p5_df["m2_sed_p84_msun"].to_numpy(dtype=float), 3),
            "prob_m2_gt_1p38": np.round(p5_df["prob_m2_gt_1p38"].to_numpy(dtype=float), 4),
            "prob_m2_gt_2p50": np.round(p5_df["prob_m2_gt_2p50"].to_numpy(dtype=float), 4),
            "m2_edsd_med_msun": np.round(p5_df["m2_edsd_med_msun"].to_numpy(dtype=float), 3),
            "n_sed_bands": p5_df["n_sed_bands"].astype(np.int32),
            "delta_mag_twin_max": np.round(p5_df["delta_mag_twin_max"].to_numpy(dtype=float), 2),
            "twin_ms_excess_sigma": np.round(p5_df["max_excess_sigma_twin_ms"].to_numpy(dtype=float), 2),
            "ir_excess_sigma": np.round(p5_df["max_ir_excess_sigma_over_host"].to_numpy(dtype=float), 2),
            "k1_pred_kms": np.round(k1_pred, 2),
            "k1_edgeon_max_kms": np.round(k1_max, 2),
            "romer_pulsar_proj_sec": np.round(romer_pulsar_proj_sec, 1),
            "romer_pulsar_edgeon_sec": np.round(romer_pulsar_edgeon_sec, 1),
            "romer_host_proj_sec": np.round(romer_host_proj_sec, 1),
            "rel_sep_mas": np.round(rel_sep_mas, 2),
            "gd1_quality_score": np.round(p5_df["gd1_quality_score"].to_numpy(dtype=float), 3),
            "gd1_score_confidence": np.round(p5_df["gd1_score_confidence"].to_numpy(dtype=float), 3),
            "simbad_main_id": p5_df["simbad_main_id"].fillna("").astype(str),
            "recommended_spectrograph": recs_spec,
        }
    )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Save CSV & Parquet
    csv_path = RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv"
    pq_path = RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.parquet"
    export_df.to_csv(csv_path, index=False)
    export_df.to_parquet(pq_path, index=False)

    # 2. Build Astropy Table with IVOA UCDs, units, and descriptions for FITS & VOTable
    tab = Table()
    tab.meta["EXTNAME"] = "GAIA_DR4_DARK_REMNANTS"
    tab.meta["AUTHOR"] = "David Wilson"
    tab.meta["REFERENC"] = "Gaia DR4 Faint-Host Dark Remnant Catalog (2026)"
    for col_name, unit_str, ucd_str, desc_str in COLUMN_SPECS:
        vals = export_df[col_name].to_numpy()
        if vals.dtype.kind in ("U", "O"):
            str_vals = [str(v) for v in vals]
            max_len = max(max(len(s) for s in str_vals), 1)
            c = Column(np.array(str_vals, dtype=f"U{max_len}"), name=col_name, description=desc_str)
        else:
            c = Column(vals, name=col_name, unit=u.Unit(unit_str) if unit_str else None, description=desc_str)
        c.meta["ucd"] = ucd_str
        tab.add_column(c)

    fits_path = RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.fits"
    vot_path = RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.vot"
    tab.write(fits_path, format="fits", overwrite=True)
    tab.write(vot_path, format="votable", overwrite=True)

    # 3. Generate Markdown Data Dictionary
    md_lines = [
        "# Machine-Readable Catalog Schema (`gaia_dr4_dark_remnants_catalog`)",
        "",
        "Available in four synchronized formats under `results/`:",
        "- `gaia_dr4_dark_remnants_catalog.fits` (FITS Binary Table with units & descriptions)",
        "- `gaia_dr4_dark_remnants_catalog.vot` (IVOA VOTable 1.4 XML with UCDs for TOPCAT / Aladin)",
        "- `gaia_dr4_dark_remnants_catalog.csv` (UTF-8 CSV)",
        "- `gaia_dr4_dark_remnants_catalog.parquet` (Apache Parquet)",
        "",
        "| # | Column | Unit | IVOA UCD | Description |",
        "|---:|:---|:---|:---|:---|",
    ]
    for idx, (col_name, unit_str, ucd_str, desc_str) in enumerate(COLUMN_SPECS, start=1):
        md_lines.append(f"| {idx} | `{col_name}` | `{unit_str or '-'}` | `{ucd_str}` | {desc_str} |")
    (DOCS_DIR / "CATALOG_SCHEMA.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    print(f"Exported {len(export_df)}-row VO-compliant catalog ({len(COLUMN_SPECS)} columns) to FITS, VOTable, CSV, and Parquet!")
    print(export_df.head(8)[["catalog_rank", "source_id", "final_catalog_tier", "cohort", "m2_med_msun", "k1_pred_kms", "romer_pulsar_proj_sec", "recommended_spectrograph"]].to_string(index=False))


if __name__ == "__main__":
    main()
