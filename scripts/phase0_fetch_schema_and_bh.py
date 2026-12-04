"""Phase 0 Step A: Verify Gaia DR4 TAP schemas and fetch gaiadr4.bh_two_body_orbit."""

from __future__ import annotations

import json
from pathlib import Path
from dark_remnants.archive.gaia_tap import (
    get_table_columns,
    list_gaia_dr4_tables,
    run_adql,
    save_parquet,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DOCS_DIR = ROOT / "docs"
RESULTS_DIR = ROOT / "results"

CORE_TABLES = [
    "gaiadr4.bh_two_body_orbit",
    "gaiadr4.nss_two_body_orbit",
    "gaiadr4.nss_two_body_orbit_supp",
    "gaiadr4.nss_masses",
    "gaiadr4.spurious_signal",
    "gaiadr4.gaia_source",
]


def main() -> None:
    schema_path = DOCS_DIR / "gaia_dr4_schema_summary.json"
    if schema_path.exists():
        print(f"1. Schema summary already cached at {schema_path.relative_to(ROOT)}")
    else:
        print("1. Listing gaiadr4 tables on ESA Gaia TAP...")
        dr4_tables = list_gaia_dr4_tables("gaiadr4.%")
        print(f"   Found {len(dr4_tables)} tables in gaiadr4 schema.")

        schema_info: dict[str, object] = {
            "all_gaiadr4_tables": dr4_tables.to_dict(orient="records"),
            "core_table_columns": {},
        }

        for tbl in CORE_TABLES:
            matches = dr4_tables[dr4_tables["table_name"].str.lower() == tbl.lower()]
            if matches.empty:
                print(f"   WARNING: {tbl} not found in TAP_SCHEMA.tables!")
                continue
            exact_name = str(matches.iloc[0]["table_name"])
            cols = get_table_columns(exact_name)
            print(f"   {exact_name}: {len(cols)} columns")
            schema_info["core_table_columns"][exact_name] = cols.to_dict(orient="records")

        DOCS_DIR.mkdir(parents=True, exist_ok=True)
        schema_path.write_text(json.dumps(schema_info, indent=2, default=str), encoding="utf-8")
        print(f"   Saved schema summary to {schema_path.relative_to(ROOT)}")

    print("\n2. Fetching full official gaiadr4.bh_two_body_orbit reference catalog...")
    bh_df = run_adql("SELECT * FROM gaiadr4.bh_two_body_orbit ORDER BY gaia_black_hole_candidate_id")
    print(f"   Retrieved {len(bh_df)} rows and {len(bh_df.columns)} columns.")

    bh_parquet = save_parquet(bh_df, DATA_DIR / "reference_bh_two_body_orbit.parquet")
    print(f"   Saved Parquet cache to {bh_parquet.relative_to(ROOT)}")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    if "confidence_level" in bh_df.columns:
        counts = bh_df["confidence_level"].value_counts(dropna=False).sort_index().to_dict()
        print(f"   Confidence level breakdown (1=solid, 2=uncertain, 3=refuted/unreliable): {counts}")

    summary_cols = [
        c
        for c in [
            "gaia_black_hole_candidate_id",
            "gaia_black_hole_name",
            "source_id",
            "confidence_level",
            "solution_type",
            "period",
            "semi_major_axis",
            "eccentricity",
            "parallax",
            "tentative_parallax_bias",
            "mass_function_astro",
            "mass_function_spectro",
            "m1",
            "m2",
            "m1_ref",
            "phot_g_mean_mag",
            "bp_rp",
            "abs_g_mag_dereddened",
            "bp_rp_dereddened",
            "refute_reason",
            "notes",
        ]
        if c in bh_df.columns
    ]
    summary_csv = RESULTS_DIR / "phase0_reference_gaia_dr4_bh.csv"
    bh_df[summary_cols].to_csv(summary_csv, index=False)
    print(f"   Saved summary CSV to {summary_csv.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
