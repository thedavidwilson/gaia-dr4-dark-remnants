"""Probe remaining Gaia DR4 SB1, _supp, and rvs_two_body_orbit counts."""

from __future__ import annotations

from dark_remnants.archive.gaia_tap import get_table_columns, run_adql


def main() -> None:
    print("=== 1. SB1 high-mass-function counts in nss_two_body_orbit ===")
    sb1_counts = run_adql(
        """
        SELECT solution_type, COUNT(*) AS n_fms_cand
        FROM gaiadr4.nss_two_body_orbit
        WHERE semi_amplitude_primary > 0
          AND period > 0
          AND (eccentricity IS NULL OR (eccentricity >= 0.0 AND eccentricity < 0.999))
          AND (0.0000001036149 * POWER(semi_amplitude_primary, 3) * period) >= 0.35
        GROUP BY solution_type
        ORDER BY n_fms_cand DESC
        """
    )
    print(sb1_counts.to_string(index=False))

    print("\n=== 2. Solution counts in gaiadr4.nss_two_body_orbit_supp ===")
    supp_counts = run_adql(
        """
        SELECT solution_type, COUNT(*) AS n_rows
        FROM gaiadr4.nss_two_body_orbit_supp
        GROUP BY solution_type
        ORDER BY n_rows DESC
        """
    )
    print(supp_counts.to_string(index=False) if not supp_counts.empty else "  (0 rows)")

    print("\n=== 3. Columns & count of gaiadr4.rvs_two_body_orbit ===")
    rvs_cnt = run_adql("SELECT COUNT(*) AS n_rows FROM gaiadr4.rvs_two_body_orbit")
    print(rvs_cnt.to_string(index=False))
    rvs_cols = get_table_columns("gaiadr4.rvs_two_body_orbit")
    print("rvs_two_body_orbit columns:", rvs_cols["column_name"].tolist())


if __name__ == "__main__":
    main()
