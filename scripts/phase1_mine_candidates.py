"""Phase 1: Server-side ESA Gaia DR4 ADQL mining for Track A faint-host binaries.

Uses a fast Two-Stage Indexed Query architecture to avoid 2.8-billion-row joins:
  Stage 1A: Single-table scan of gaiadr4.nss_two_body_orbit (and _supp) for all
            astrometric/combined and SB1 orbits above the conservative mass-function
            floor (f_M >= 0.35 Msun), completing in seconds with zero table joins.
  Stage 1B: Batched B-tree primary-key lookups on gaiadr4.gaia_source (source_id IN (...))
            filtered on the server to the faint-host CMD bounding box, followed by
            exact dust-corrected cohort classification and auxiliary DR4 enrichment.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import run_adql, save_parquet
from dark_remnants.cohorts import (
    classify_faint_host_cohort,
    classify_remnant_regime,
    compute_cmd_quantities,
    estimate_host_mass_prior,
)
from dark_remnants.physics import (
    PARALLAX_BIAS_NOISE_MAS,
    astrometric_mass_function,
    corrected_parallax_mas,
    solve_dark_companion_mass,
    spectroscopic_mass_function,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"

SOLUTION_PRIORITY = {
    "AstroSpectroSB1": 0,
    "Orbital": 1,
    "OrbitalTargetedSearch": 2,
    "OrbitalAlternative": 3,
    "SB1": 4,
    "OrbitalPoorlyConstrained": 5,
}

NSS_COLS = """
    solution_id, source_id, solution_type, gof, significance, tuwe,
    astrometric_n_obs_al, astrometric_n_good_obs_al,
    parallax AS nss_parallax, parallax_error AS nss_parallax_error,
    pmra AS nss_pmra, pmdec AS nss_pmdec,
    period, period_error, t_periastron, t_periastron_error,
    eccentricity, eccentricity_error, inclination, inclination_error,
    arg_periastron, pos_ascending_node,
    semi_major_axis, semi_major_axis_error,
    a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes,
    semi_amplitude_primary, semi_amplitude_primary_error,
    center_of_mass_velocity, rv_n_good_obs_primary, bootstrap_probability
"""


def build_single_table_astro_query(nss_table: str) -> str:
    """Single-table ADQL scan for astrometric/combined orbits with conservative f_Ma >= 0.35 Msun."""
    return f"""
    SELECT {NSS_COLS}
    FROM {nss_table}
    WHERE solution_type IN ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative', 'OrbitalPoorlyConstrained')
      AND semi_major_axis IS NOT NULL
      AND parallax > 0.10
      AND period > 0.0
      AND parallax / parallax_error >= 4.5
      AND POWER(semi_major_axis / (parallax + 0.08), 3) * POWER(365.25 / period, 2) >= 0.35
    """


def build_single_table_sb1_query(nss_table: str) -> str:
    """Single-table ADQL scan for SB1 spectroscopic orbits with conservative f(M)_spec >= 0.38 Msun."""
    return f"""
    SELECT {NSS_COLS}
    FROM {nss_table}
    WHERE solution_type = 'SB1'
      AND semi_amplitude_primary > 0.0
      AND period > 0.0
      AND (eccentricity IS NULL OR (eccentricity >= 0.0 AND eccentricity < 0.99))
      AND (0.0000001036149 * POWER(semi_amplitude_primary, 3) * period) >= 0.38
    """


def query_in_batches(source_ids: list[int], sql_template: str, batch_size: int = 1200) -> pd.DataFrame:
    """Execute indexed source_id IN (...) queries in fast batches."""
    if not source_ids:
        return pd.DataFrame()
    chunks: list[pd.DataFrame] = []
    total_batches = (len(source_ids) + batch_size - 1) // batch_size
    for b_idx, start in enumerate(range(0, len(source_ids), batch_size), start=1):
        id_csv = ", ".join(str(sid) for sid in source_ids[start : start + batch_size])
        df_chunk = run_adql(sql_template.format(id_list=id_csv), maxrec=50_000)
        if not df_chunk.empty:
            chunks.append(df_chunk)
        if total_batches > 3 and (b_idx % 5 == 0 or b_idx == total_batches):
            print(f"      batch {b_idx}/{total_batches} complete...")
    return pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame()


def vectorized_m2_percentiles(
    df: pd.DataFrame,
    n_samples: int = 4_000,
    seed: int = 20261204,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute (m2_p16, m2_p84) dark-companion mass bounds across all rows."""
    rng = np.random.default_rng(seed)
    n_rows = len(df)
    p16 = np.full(n_rows, np.nan, dtype=float)
    p84 = np.full(n_rows, np.nan, dtype=float)

    a0 = df["semi_major_axis"].to_numpy(dtype=float)
    a0_err = np.nan_to_num(df["semi_major_axis_error"].to_numpy(dtype=float), nan=0.0)
    plx = df["parallax_corr_mas"].to_numpy(dtype=float)
    plx_err = np.hypot(np.nan_to_num(df["parallax_err_mas"].to_numpy(dtype=float), nan=0.0), PARALLAX_BIAS_NOISE_MAS)
    per = df["period"].to_numpy(dtype=float)
    per_err = np.nan_to_num(df["period_error"].to_numpy(dtype=float), nan=0.0)
    k1 = df["semi_amplitude_primary"].to_numpy(dtype=float)
    k1_err = np.nan_to_num(df["semi_amplitude_primary_error"].to_numpy(dtype=float), nan=0.0)
    ecc = np.nan_to_num(df["eccentricity"].to_numpy(dtype=float), nan=0.0)
    ecc_err = np.nan_to_num(df["eccentricity_error"].to_numpy(dtype=float), nan=0.0)
    m1 = df["m1_prior_msun"].to_numpy(dtype=float)
    m1_err = np.nan_to_num(df["m1_prior_err_msun"].to_numpy(dtype=float), nan=0.05)

    for idx in range(n_rows):
        m1_s = np.clip(rng.normal(m1[idx], m1_err[idx], size=n_samples), 0.06, None)
        p_s = rng.normal(per[idx], per_err[idx], size=n_samples)
        if np.isfinite(a0[idx]) and a0[idx] > 0:
            a0_s = rng.normal(a0[idx], a0_err[idx], size=n_samples)
            plx_s = rng.normal(plx[idx], plx_err[idx], size=n_samples)
            fm_s = astrometric_mass_function(a0_s, plx_s, p_s)
        else:
            k1_s = rng.normal(k1[idx], k1_err[idx], size=n_samples)
            e_s = np.clip(rng.normal(ecc[idx], ecc_err[idx], size=n_samples), 0.0, 0.995)
            fm_s = spectroscopic_mass_function(k1_s, p_s, e_s)
        m2_s = solve_dark_companion_mass(fm_s, m1_s)
        ok = np.isfinite(m2_s) & (m2_s > 0) & (p_s > 0)
        if np.sum(ok) >= 100:
            p16[idx] = float(np.percentile(m2_s[ok], 16.0))
            p84[idx] = float(np.percentile(m2_s[ok], 84.0))
    return p16, p84


def main() -> None:
    funnel: dict[str, object] = {}

    print("1. Stage 1A: Fast single-table orbital scans (no gaia_source join)...")
    main_astro = run_adql(build_single_table_astro_query("gaiadr4.nss_two_body_orbit"), maxrec=50_000)
    main_astro["catalog_origin"] = "nss_two_body_orbit"
    print(f"   main astrometric/combined high-f_Ma rows: {len(main_astro)}")

    main_sb1 = run_adql(build_single_table_sb1_query("gaiadr4.nss_two_body_orbit"), maxrec=50_000)
    main_sb1["catalog_origin"] = "nss_two_body_orbit"
    print(f"   main SB1 high-f_Ms rows:                  {len(main_sb1)}")

    supp_astro = run_adql(build_single_table_astro_query("gaiadr4.nss_two_body_orbit_supp"), maxrec=50_000)
    supp_astro["catalog_origin"] = "nss_two_body_orbit_supp"
    print(f"   supp astrometric/combined high-f_Ma rows: {len(supp_astro)}")

    supp_sb1 = run_adql(build_single_table_sb1_query("gaiadr4.nss_two_body_orbit_supp"), maxrec=50_000)
    supp_sb1["catalog_origin"] = "nss_two_body_orbit_supp"
    print(f"   supp SB1 high-f_Ms rows:                  {len(supp_sb1)}")

    funnel["stage1a_all_sky_high_fm_rows"] = {
        "main_astro": int(len(main_astro)),
        "main_sb1": int(len(main_sb1)),
        "supp_astro": int(len(supp_astro)),
        "supp_sb1": int(len(supp_sb1)),
    }

    frames = [f for f in (main_astro, main_sb1, supp_astro, supp_sb1) if not f.empty]
    orbits_all = pd.concat(frames, ignore_index=True)

    # Filter OrbitalPoorlyConstrained noise early before B-tree lookup
    is_poor = orbits_all["solution_type"] == "OrbitalPoorlyConstrained"
    poor_ok = (
        (orbits_all["semi_major_axis"] >= 5.0 * orbits_all["semi_major_axis_error"])
        & (orbits_all["period_error"] <= 0.25 * orbits_all["period"])
    )
    orbits_all = orbits_all[(~is_poor) | poor_ok].copy()

    orbits_all["_cat_prio"] = np.where(orbits_all["catalog_origin"] == "nss_two_body_orbit", 0, 1)
    orbits_all["_sol_prio"] = orbits_all["solution_type"].map(lambda s: SOLUTION_PRIORITY.get(str(s), 99))
    orbits_dedup = (
        orbits_all.sort_values(["source_id", "_cat_prio", "_sol_prio", "significance"], ascending=[True, True, True, False])
        .drop_duplicates("source_id", keep="first")
        .drop(columns=["_cat_prio", "_sol_prio"])
        .reset_index(drop=True)
    )
    all_ids = orbits_dedup["source_id"].astype("int64").tolist()
    funnel["stage1a_unique_high_fm_stars"] = int(len(all_ids))
    print(f"   Unique sky-wide high-mass-function stars to check in gaia_source: {len(all_ids)}")

    print("\n2. Stage 1B: Indexed B-tree lookups on gaiadr4.gaia_source (faint-host bounding box)...")
    gs_faint = query_in_batches(
        all_ids,
        """
        SELECT
            source_id, ra, dec, l, b,
            parallax AS gs_parallax, parallax_error AS gs_parallax_error,
            tentative_parallax_bias, ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
            blended, unreliable_astrometry,
            phot_g_mean_mag, bp_rp, grvs_mag,
            radial_velocity, radial_velocity_error, rv_nb_transits,
            rv_assumed_sb2, fraction_double_lined, fraction_emission_lines,
            phot_variable_flag, phot_variable_best_class,
            teff, logg, mh, ag, ebpminrp
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({id_list})
          AND parallax > 0.10
          AND parallax / parallax_error >= 4.5
          AND (
              (phot_g_mean_mag + 5.0 * LOG10(parallax / 100.0)) >= 7.2
              OR (
                  (phot_g_mean_mag + 5.0 * LOG10(parallax / 100.0)) >= 1.8
                  AND bp_rp <= 1.25
              )
          )
        """,
        batch_size=1200,
    )
    print(f"   Matched {len(gs_faint)} stars in faint-host CMD bounding box.")

    dedup = orbits_dedup.merge(gs_faint, on="source_id", how="inner")
    save_parquet(dedup, DATA_DIR / "phase1_raw_faint_locus.parquet")
    funnel["stage1b_faint_bounding_box_stars"] = int(len(dedup))

    # Compute bias-corrected parallax, CMD coordinates, and cohort assignments
    raw_plx = dedup["nss_parallax"].combine_first(dedup["gs_parallax"]).to_numpy(dtype=float)
    plx_err = dedup["nss_parallax_error"].combine_first(dedup["gs_parallax_error"]).to_numpy(dtype=float)
    plx_corr = corrected_parallax_mas(raw_plx, dedup["tentative_parallax_bias"].to_numpy(dtype=float))
    dedup["parallax_corr_mas"] = plx_corr
    dedup["parallax_err_mas"] = plx_err
    dedup["parallax_corr_over_error"] = plx_corr / plx_err
    dedup = dedup[dedup["parallax_corr_over_error"] >= 5.0].copy().reset_index(drop=True)
    dedup["distance_pc"] = 1000.0 / dedup["parallax_corr_mas"].to_numpy(dtype=float)

    cmd = compute_cmd_quantities(
        dedup["phot_g_mean_mag"].to_numpy(dtype=float),
        dedup["bp_rp"].to_numpy(dtype=float),
        dedup["parallax_corr_mas"].to_numpy(dtype=float),
        ag=dedup["ag"].to_numpy(dtype=float),
        ebpminrp=dedup["ebpminrp"].to_numpy(dtype=float),
    )
    dedup["abs_g_raw"] = cmd["abs_g_raw"]
    dedup["abs_g_0"] = cmd["abs_g_0"]
    dedup["bp_rp_0"] = cmd["bp_rp_0"]
    dedup["cohort"] = classify_faint_host_cohort(
        cmd["abs_g_0"],
        cmd["bp_rp_0"],
        dedup["phot_variable_best_class"],
    )

    funnel["cohort_counts_before_mass_cut"] = dedup["cohort"].value_counts().to_dict()
    print("   Cohort counts in broad box:", funnel["cohort_counts_before_mass_cut"])

    # Keep only the 3 Track A faint-host cohorts (WD, sdB, M_dwarf)
    cand = dedup[dedup["cohort"].isin(["WD", "sdB", "M_dwarf"])].copy().reset_index(drop=True)

    print(f"\n3. Enriching {len(cand)} faint-cohort binaries across Gaia DR4 auxiliary tables...")
    cand_ids = cand["source_id"].astype("int64").tolist()

    masses_df = query_in_batches(
        cand_ids,
        """
        SELECT source_id, m1 AS nss_m1, m1_lower AS nss_m1_lower, m1_upper AS nss_m1_upper,
               m2 AS nss_m2, m2_lower AS nss_m2_lower, m2_upper AS nss_m2_upper,
               fluxratio AS nss_fluxratio, combination_method AS nss_combination_method
        FROM gaiadr4.nss_masses
        WHERE source_id IN ({id_list})
        """,
        batch_size=800,
    )
    spurious_df = query_in_batches(
        cand_ids,
        """
        SELECT source_id, astro_scanangle_ampl35_over_error, phot_g_scanangle_ampl24_over_error,
               astro_scanangle_red_chi2
        FROM gaiadr4.spurious_signal
        WHERE source_id IN ({id_list})
        """,
        batch_size=800,
    )
    eb_df = query_in_batches(
        cand_ids,
        "SELECT source_id FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({id_list})",
        batch_size=800,
    )
    vcc_df = query_in_batches(
        cand_ids,
        "SELECT source_id FROM gaiadr4.vari_compact_companion WHERE source_id IN ({id_list})",
        batch_size=800,
    )
    lia_df = query_in_batches(
        cand_ids,
        """
        SELECT source_id, period AS lia_period, semi_amplitude_primary AS lia_k1,
               max_line_integral AS lia_max_line_integral
        FROM gaiadr4.rvs_two_body_orbit
        WHERE source_id IN ({id_list})
        """,
        batch_size=800,
    )

    if not masses_df.empty:
        cand = cand.merge(masses_df.drop_duplicates("source_id"), on="source_id", how="left")
    else:
        cand["nss_m1"] = np.nan
        cand["nss_m2"] = np.nan
        cand["nss_m2_lower"] = np.nan

    if not spurious_df.empty:
        cand = cand.merge(spurious_df.drop_duplicates("source_id"), on="source_id", how="left")
    else:
        cand["astro_scanangle_ampl35_over_error"] = np.nan
        cand["phot_g_scanangle_ampl24_over_error"] = np.nan

    eb_set = set(eb_df["source_id"].astype("int64").tolist()) if not eb_df.empty else set()
    vcc_set = set(vcc_df["source_id"].astype("int64").tolist()) if not vcc_df.empty else set()
    cand["in_vari_eclipsing_binary"] = cand["source_id"].isin(eb_set)
    cand["in_vari_compact_companion"] = cand["source_id"].isin(vcc_set)

    if not lia_df.empty:
        cand = cand.merge(lia_df.drop_duplicates("source_id"), on="source_id", how="left")
    else:
        cand["lia_period"] = np.nan
        cand["lia_k1"] = np.nan

    bh_ref_path = DATA_DIR / "reference_bh_two_body_orbit.parquet"
    if bh_ref_path.exists():
        bh_ref = pd.read_parquet(bh_ref_path)[
            ["source_id", "gaia_black_hole_candidate_id", "gaia_black_hole_name", "confidence_level", "refute_reason"]
        ].rename(
            columns={
                "confidence_level": "bhoi_confidence_level",
                "refute_reason": "bhoi_refute_reason",
            }
        )
        cand = cand.merge(bh_ref, on="source_id", how="left")

    # Compute mass functions, host-mass priors, and dark-companion masses
    fma = astrometric_mass_function(
        cand["semi_major_axis"].to_numpy(dtype=float),
        cand["parallax_corr_mas"].to_numpy(dtype=float),
        cand["period"].to_numpy(dtype=float),
    )
    fms = spectroscopic_mass_function(
        cand["semi_amplitude_primary"].to_numpy(dtype=float),
        cand["period"].to_numpy(dtype=float),
        cand["eccentricity"].to_numpy(dtype=float),
    )
    cand["computed_fma_msun"] = fma
    cand["computed_fms_msun"] = fms
    cand["effective_fm_msun"] = np.where(np.isfinite(fma) & (fma > 0), fma, fms)

    m1_est, m1_err = estimate_host_mass_prior(
        cand["cohort"].to_numpy(),
        cand["abs_g_0"].to_numpy(dtype=float),
        cand["bp_rp_0"].to_numpy(dtype=float),
        nss_m1=cand["nss_m1"].to_numpy(dtype=float),
    )
    cand["m1_prior_msun"] = m1_est
    cand["m1_prior_err_msun"] = m1_err
    cand["m2_dark_msun"] = solve_dark_companion_mass(cand["effective_fm_msun"].to_numpy(dtype=float), m1_est)

    m2_p16, m2_p84 = vectorized_m2_percentiles(cand)
    cand["m2_dark_p16_msun"] = m2_p16
    cand["m2_dark_p84_msun"] = m2_p84
    cand["remnant_regime"] = classify_remnant_regime(cand["m2_dark_msun"].to_numpy(dtype=float), cand["cohort"].to_numpy())

    scanangle_val = np.nan_to_num(cand["astro_scanangle_ampl35_over_error"].to_numpy(dtype=float), nan=0.0)
    per_days = cand["period"].to_numpy(dtype=float)
    ecc_val = np.nan_to_num(cand["eccentricity"].to_numpy(dtype=float), nan=0.0)
    bhoi_conf = cand.get("bhoi_confidence_level", pd.Series(index=cand.index, dtype=float)).fillna(0).to_numpy(dtype=float)

    # Implied photocentre semi-major axis a0_implied [mas] for dark companion (checks SB1 consistency, Sect. 2.2 of 2612.04279v1)
    mtot = cand["m1_prior_msun"].to_numpy(dtype=float) + cand["m2_dark_msun"].to_numpy(dtype=float)
    a_tot_au = np.cbrt(np.maximum(mtot, 1e-6)) * np.power(np.maximum(per_days / 365.25, 1e-6), 2.0 / 3.0)
    cand["a0_implied_mas"] = (
        cand["parallax_corr_mas"].to_numpy(dtype=float)
        * (cand["m2_dark_msun"].to_numpy(dtype=float) / np.maximum(mtot, 1e-6))
        * a_tot_au
    )
    ruwe_val = np.nan_to_num(cand["ruwe"].to_numpy(dtype=float), nan=1.0)

    cand["flag_scanangle_beat"] = (scanangle_val > 5.0) & (per_days < 365.25)
    cand["flag_extreme_ecc"] = ecc_val > 0.98
    cand["flag_known_eclipsing"] = cand["in_vari_eclipsing_binary"].astype(bool) | (
        cand["phot_variable_best_class"].fillna("").astype(str).str.upper().str.contains("ECL")
    )
    cand["flag_published_solid_bh"] = bhoi_conf == 1
    cand["flag_bhoi_refuted"] = bhoi_conf == 3
    cand["flag_sb1_missing_astrometry"] = (
        (cand["solution_type"] == "SB1")
        & (cand["a0_implied_mas"] > 3.0)
        & (per_days >= 15.0)
        & (per_days <= 2500.0)
        & (ruwe_val < 2.0)
    )

    track_a = cand[cand["m2_dark_msun"] >= 1.20].copy()
    track_a = track_a.sort_values("m2_dark_msun", ascending=False).reset_index(drop=True)

    funnel["track_a_m2_ge_120_total"] = int(len(track_a))
    funnel["track_a_by_cohort"] = track_a["cohort"].value_counts().to_dict()
    funnel["track_a_by_solution_type"] = track_a["solution_type"].value_counts().to_dict()
    funnel["track_a_by_regime"] = track_a["remnant_regime"].value_counts().to_dict()

    clean_prelim = track_a[
        (~track_a["flag_scanangle_beat"])
        & (~track_a["flag_extreme_ecc"])
        & (~track_a["flag_known_eclipsing"])
        & (~track_a["flag_published_solid_bh"])
        & (~track_a["flag_bhoi_refuted"])
        & (~track_a["flag_sb1_missing_astrometry"])
        & (track_a["solution_type"] != "OrbitalPoorlyConstrained")
    ]
    funnel["unvetted_novel_standard_pre_phase2"] = int(len(clean_prelim))
    funnel["unvetted_novel_standard_by_cohort"] = clean_prelim["cohort"].value_counts().to_dict()
    funnel["unvetted_novel_standard_by_regime"] = clean_prelim["remnant_regime"].value_counts().to_dict()

    out_parquet = save_parquet(track_a, DATA_DIR / "phase1_candidates.parquet")
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    summary_cols = [
        "source_id",
        "cohort",
        "remnant_regime",
        "catalog_origin",
        "solution_type",
        "distance_pc",
        "phot_g_mean_mag",
        "abs_g_0",
        "bp_rp_0",
        "period",
        "eccentricity",
        "semi_major_axis",
        "semi_amplitude_primary",
        "parallax_corr_mas",
        "parallax_corr_over_error",
        "significance",
        "gof",
        "tuwe",
        "effective_fm_msun",
        "m1_prior_msun",
        "m2_dark_msun",
        "m2_dark_p16_msun",
        "m2_dark_p84_msun",
        "nss_m1",
        "nss_m2_lower",
        "astro_scanangle_ampl35_over_error",
        "flag_scanangle_beat",
        "flag_extreme_ecc",
        "flag_known_eclipsing",
        "flag_published_solid_bh",
        "flag_bhoi_refuted",
        "flag_sb1_missing_astrometry",
        "a0_implied_mas",
        "in_vari_compact_companion",
        "lia_period",
        "gaia_black_hole_name",
        "bhoi_confidence_level",
        "bhoi_refute_reason",
    ]
    summary_cols = [c for c in summary_cols if c in track_a.columns]
    csv_path = RESULTS_DIR / "phase1_candidates_summary.csv"
    track_a[summary_cols].to_csv(csv_path, index=False)

    funnel_path = RESULTS_DIR / "phase1_funnel_counts.json"
    funnel_path.write_text(json.dumps(funnel, indent=2), encoding="utf-8")

    print(f"\n4. Saved {len(track_a)} Track A candidates to {out_parquet.relative_to(ROOT)} and {csv_path.relative_to(ROOT)}")
    print("\n=== Phase 1 Funnel Summary ===")
    print(json.dumps(funnel, indent=2))


if __name__ == "__main__":
    main()
