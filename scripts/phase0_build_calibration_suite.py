"""Phase 0 Step B: Build and verify the 10-star Ground-Truth Calibration Suite."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import run_adql, save_parquet
from dark_remnants.calibration import calibration_targets_dataframe
from dark_remnants.physics import (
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
    "SB1": 2,
}


def main() -> None:
    targets_df = calibration_targets_dataframe()
    id_list_sql = ", ".join(str(sid) for sid in targets_df["source_id"].tolist())

    print("1. Querying gaiadr4.gaia_source for the 10 Calibration Suite stars...")
    gs_df = run_adql(
        f"""
        SELECT source_id, ra, dec, parallax, parallax_error, tentative_parallax_bias,
               pmra, pmdec, ruwe, ipd_frac_multi_peak, blended, unreliable_astrometry,
               phot_g_mean_mag, bp_rp, grvs_mag, radial_velocity, radial_velocity_error,
               rv_nb_transits, fraction_double_lined, fraction_emission_lines,
               phot_variable_flag, phot_variable_best_class, teff, logg, mh, ag, ebpminrp
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({id_list_sql})
        """
    )
    print(f"   Retrieved {len(gs_df)}/10 rows from gaiadr4.gaia_source.")

    print("2. Querying gaiadr4.nss_two_body_orbit...")
    nss_df = run_adql(
        f"""
        SELECT solution_id, source_id, solution_type, gof, significance, tuwe,
               period, period_error, eccentricity, eccentricity_error,
               semi_major_axis, semi_major_axis_error, inclination, inclination_error,
               semi_amplitude_primary, semi_amplitude_primary_error,
               mass_function, rv_n_good_obs_primary, astrometric_n_good_obs_al,
               bootstrap_probability
        FROM gaiadr4.nss_two_body_orbit
        WHERE source_id IN ({id_list_sql})
        """
    )
    print(f"   Retrieved {len(nss_df)} orbital solution rows across {nss_df['source_id'].nunique()} stars.")

    print("3. Querying gaiadr4.nss_masses, spurious_signal, and vari_eclipsing_binary...")
    masses_df = run_adql(
        f"""
        SELECT source_id, solution_id, m1 AS nss_m1, m1_lower AS nss_m1_lower, m1_upper AS nss_m1_upper,
               m2 AS nss_m2, m2_lower AS nss_m2_lower, m2_upper AS nss_m2_upper,
               fluxratio AS nss_fluxratio, combination_method AS nss_combination_method
        FROM gaiadr4.nss_masses
        WHERE source_id IN ({id_list_sql})
        """
    )
    spurious_df = run_adql(
        f"""
        SELECT source_id, astro_scanangle_ampl35_over_error, phot_g_scanangle_ampl24_over_error
        FROM gaiadr4.spurious_signal
        WHERE source_id IN ({id_list_sql})
        """
    )
    eb_df = run_adql(
        f"""
        SELECT source_id
        FROM gaiadr4.vari_eclipsing_binary
        WHERE source_id IN ({id_list_sql})
        """
    )

    # Pick highest-priority NSS orbit per source_id when multiple exist
    if not nss_df.empty:
        nss_df = nss_df.copy()
        nss_df["_prio"] = nss_df["solution_type"].map(lambda s: SOLUTION_PRIORITY.get(str(s), 99))
        nss_best = nss_df.sort_values(["source_id", "_prio"]).drop_duplicates("source_id", keep="first").drop(columns=["_prio"])
    else:
        nss_best = nss_df

    masses_best = masses_df.drop_duplicates("source_id", keep="first") if not masses_df.empty else masses_df
    spurious_best = spurious_df.drop_duplicates("source_id", keep="first") if not spurious_df.empty else spurious_df
    eb_ids = set(eb_df["source_id"].astype("int64").tolist()) if not eb_df.empty else set()

    merged = (
        targets_df.merge(gs_df, on="source_id", how="left")
        .merge(nss_best, on="source_id", how="left")
        .merge(masses_best.drop(columns=["solution_id"], errors="ignore"), on="source_id", how="left")
        .merge(spurious_best, on="source_id", how="left")
    )
    merged["in_vari_eclipsing_binary"] = merged["source_id"].isin(eb_ids)
    merged["has_nss_masses_entry"] = merged["nss_m1"].notna()

    # Merge official BH reference columns if cached locally
    bh_ref_path = DATA_DIR / "reference_bh_two_body_orbit.parquet"
    if bh_ref_path.exists():
        bh_ref = pd.read_parquet(bh_ref_path)[
            [
                "source_id",
                "gaia_black_hole_candidate_id",
                "gaia_black_hole_name",
                "confidence_level",
                "refute_reason",
                "m1",
                "m2",
                "mass_function_astro",
            ]
        ].rename(
            columns={
                "confidence_level": "bhoi_confidence_level",
                "refute_reason": "bhoi_refute_reason",
                "m1": "bhoi_m1",
                "m2": "bhoi_m2",
                "mass_function_astro": "bhoi_fma",
            }
        )
        merged = merged.merge(bh_ref, on="source_id", how="left")

    # Compute independent physics quantities
    plx_corr = corrected_parallax_mas(
        merged["parallax"].to_numpy(dtype=float),
        merged["tentative_parallax_bias"].to_numpy(dtype=float),
    )
    merged["parallax_corr_mas"] = plx_corr
    merged["abs_g_mag_approx"] = merged["phot_g_mean_mag"].to_numpy(dtype=float) + 5.0 * np.log10(
        np.where(plx_corr > 0, plx_corr / 100.0, np.nan)
    )

    fma = astrometric_mass_function(
        merged["semi_major_axis"].to_numpy(dtype=float),
        plx_corr,
        merged["period"].to_numpy(dtype=float),
    )
    fms = spectroscopic_mass_function(
        merged["semi_amplitude_primary"].to_numpy(dtype=float),
        merged["period"].to_numpy(dtype=float),
        merged["eccentricity"].to_numpy(dtype=float),
    )
    merged["computed_fma_msun"] = fma
    merged["computed_fms_msun"] = fms

    # Effective mass function (astrometric if available, else spectroscopic lower limit)
    eff_fm = np.where(np.isfinite(fma) & (fma > 0), fma, fms)
    m1_for_solve = merged["published_m1_msun"].combine_first(merged["nss_m1"]).to_numpy(dtype=float)
    merged["computed_m2_dark_msun"] = solve_dark_companion_mass(eff_fm, m1_for_solve)

    parquet_out = save_parquet(merged, DATA_DIR / "phase0_calibration_suite.parquet")
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    csv_out = RESULTS_DIR / "phase0_calibration_suite.csv"
    merged.to_csv(csv_out, index=False)

    print(f"\n4. Saved Calibration Suite to {parquet_out.relative_to(ROOT)} and {csv_out.relative_to(ROOT)}")
    display_cols = [
        "name",
        "expected_outcome",
        "solution_type",
        "has_nss_masses_entry",
        "computed_fma_msun",
        "computed_m2_dark_msun",
        "published_m2_msun",
        "in_vari_eclipsing_binary",
    ]
    if "bhoi_confidence_level" in merged.columns:
        display_cols.append("bhoi_confidence_level")
    print("\n=== Calibration Suite Summary ===")
    print(merged[display_cols].to_string(index=False))


if __name__ == "__main__":
    main()
