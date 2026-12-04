"""Phase 2 Step B: Calibrate 22-thread JAX 500x bootstrap engine and vet all Phase 1 candidates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import save_parquet
from dark_remnants.astrometry.jax_bootstrap import run_bootstrap_astrometry_vetting

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"


def summarize_crowding(targets_df: pd.DataFrame, env_df: pd.DataFrame) -> pd.DataFrame:
    """Compute close-window neighbor counts and delta-G blending metrics from SEAPipe."""
    out = pd.DataFrame({"source_id": targets_df["source_id"].astype("int64")})
    if env_df.empty:
        out["n_window_neighbors"] = 0
        out["brightest_neighbor_delta_g"] = np.nan
        return out

    g_map = dict(zip(targets_df["source_id"].astype("int64"), targets_df["phot_g_mean_mag"].astype(float)))
    # Filter out the primary parent source itself
    sec = env_df[
        (env_df["neighbor_source_id"].astype("int64") != env_df["source_id"].astype("int64"))
        & (env_df["matched_to_parent"].fillna(0).astype(int) != 1)
    ].copy()
    if sec.empty:
        out["n_window_neighbors"] = 0
        out["brightest_neighbor_delta_g"] = np.nan
        return out

    sec["parent_g"] = sec["source_id"].astype("int64").map(g_map)
    sec["delta_g"] = sec["neighbor_g_mag"].astype(float) - sec["parent_g"]
    grp = sec.groupby("source_id", as_index=False).agg(
        n_window_neighbors=("neighbor_source_id", "count"),
        brightest_neighbor_delta_g=("delta_g", "min"),
    )
    out = out.merge(grp, on="source_id", how="left")
    out["n_window_neighbors"] = out["n_window_neighbors"].fillna(0).astype(int)
    return out


def plot_appendix_a_reproduction(
    bad_res: dict[str, object],
    bad_row: pd.Series,
    good_res: dict[str, object],
    good_row: pd.Series,
    out_path: Path,
) -> None:
    """Reproduce Appendix A Figs. A.2 & A.4 of arXiv:2612.04279v1 (500x bootstrap P vs a0)."""
    fig, (ax_bad, ax_good) = plt.subplots(1, 2, figsize=(13.0, 5.4), dpi=160)

    # Left: Multimodal impostor Gaia DR4 2143673707068703744
    sc1 = ax_bad.scatter(
        bad_res["boot_p_samples"],
        bad_res["boot_a0_samples"],
        c=bad_res["boot_plx_samples"],
        cmap="viridis",
        s=15,
        alpha=0.78,
        edgecolors="none",
    )
    ax_bad.plot(
        float(bad_row["period"]),
        float(bad_row["semi_major_axis"]),
        marker="+",
        markersize=12,
        markeredgewidth=2.2,
        color="#dc2626",
        label=f"Published P={float(bad_row['period']):.2f} d",
    )
    ax_bad.set_xscale("log")
    ax_bad.set_xlabel("Bootstrap Period $P$ [days]", fontsize=10.5)
    ax_bad.set_ylabel("Semi-major axis $a_0$ [mas]", fontsize=10.5)
    ax_bad.set_title(
        f"Impostor 2143673707068703744 (REJECTED)\n"
        f"frac near P_pub = {bad_res['boot_frac_near_pub_p']:.2f} (multimodal jump!)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_bad.grid(True, which="both", linestyle=":", alpha=0.45)
    ax_bad.legend(loc="upper left", fontsize=8.8)
    cb1 = fig.colorbar(sc1, ax=ax_bad)
    cb1.set_label("Bootstrap Parallax [mas]", fontsize=9.0)

    # Right: Gold-standard unimodal benchmark Gaia BH11 (2078568806098099840)
    sc2 = ax_good.scatter(
        good_res["boot_p_samples"],
        good_res["boot_a0_samples"],
        c=good_res["boot_plx_samples"],
        cmap="viridis",
        s=15,
        alpha=0.78,
        edgecolors="none",
    )
    ax_good.plot(
        float(good_row["period"]),
        float(good_row["semi_major_axis"]),
        marker="+",
        markersize=12,
        markeredgewidth=2.2,
        color="#dc2626",
        label=f"Published P={float(good_row['period']):.2f} d",
    )
    ax_good.set_xlabel("Bootstrap Period $P$ [days]", fontsize=10.5)
    ax_good.set_ylabel("Semi-major axis $a_0$ [mas]", fontsize=10.5)
    ax_good.set_title(
        f"Gaia BH11 2078568806098099840 (PASSED)\n"
        f"frac near P_pub = {good_res['boot_frac_near_pub_p']:.2f} (unimodal)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_good.grid(True, linestyle=":", alpha=0.45)
    ax_good.legend(loc="upper right", fontsize=8.8)
    cb2 = fig.colorbar(sc2, ax=ax_good)
    cb2.set_label("Bootstrap Parallax [mas]", fontsize=9.0)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_phase2_survivors(vetted_df: pd.DataFrame, out_path: Path) -> None:
    """Plot Phase 2 dynamically vetted novel survivors on CMD and Period-Mass plane."""
    novel_pass = vetted_df[vetted_df["phase2_novel_survivor"]].copy()
    novel_fail = vetted_df[(~vetted_df["flag_published_solid_bh"]) & (~vetted_df["phase2_novel_survivor"])].copy()

    style_map = {
        "WD": ("#1d4ed8", "o", "White Dwarfs (WD)"),
        "sdB": ("#7c3aed", "D", "Hot Subdwarfs (sdB/sdO)"),
        "M_dwarf": ("#dc2626", "s", "Low-Mass M Dwarfs"),
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6), dpi=160)

    if not novel_fail.empty:
        ax1.scatter(
            novel_fail["bp_rp_0"],
            novel_fail["abs_g_0"],
            s=22,
            c="#94a3b8",
            marker="x",
            alpha=0.65,
            label=f"Rejected in Phase 1/2 (n={len(novel_fail)})",
        )
        ax2.scatter(
            novel_fail["period"],
            novel_fail["m2_dark_msun"],
            s=22,
            c="#94a3b8",
            marker="x",
            alpha=0.65,
            label=f"Rejected in Phase 1/2 (n={len(novel_fail)})",
        )

    for coh, (col, mk, lbl) in style_map.items():
        sub = novel_pass[novel_pass["cohort"] == coh]
        if not sub.empty:
            ax1.scatter(
                sub["bp_rp_0"],
                sub["abs_g_0"],
                s=42,
                c=col,
                marker=mk,
                edgecolors="white",
                linewidths=0.45,
                label=f"{lbl} PASS (n={len(sub)})",
                zorder=4,
            )
            ax2.scatter(
                sub["period"],
                sub["m2_dark_msun"],
                s=42,
                c=col,
                marker=mk,
                edgecolors="white",
                linewidths=0.45,
                label=f"{lbl} PASS (n={len(sub)})",
                zorder=4,
            )

    ax1.invert_yaxis()
    ax1.set_xlabel("Dereddened Gaia Color $(G_{\\mathrm{BP}} - G_{\\mathrm{RP}})_0$ [mag]", fontsize=10.5)
    ax1.set_ylabel("Absolute Magnitude $M_{G,0}$ [mag]", fontsize=10.5)
    ax1.set_title("Phase 2 Orbit-Vetted Survivors on Gaia DR4 CMD", fontsize=11.0, fontweight="bold")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=8.3, framealpha=0.92)

    ax2.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.5, label="Neutron Star Band (1.38–2.5 M☉)")
    ax2.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, label="Lower Mass-Gap BH Band (2.5–5.0 M☉)")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_ylim(1.15, 20.0)
    ax2.set_xlabel("Orbital Period $P$ [days]", fontsize=10.5)
    ax2.set_ylabel("Preliminary Dark-Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax2.set_title("Dynamically Reliable Novel Candidates Advancing to Phase 3", fontsize=11.0, fontweight="bold")
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def evaluate_phase2_gates(p2_df: pd.DataFrame) -> pd.DataFrame:
    """Apply Phase 2 astrometric reliability, crowding, and SB1 implied-wobble gates."""
    p2_df = p2_df.copy()
    ipd_multi = np.nan_to_num(p2_df["ipd_frac_multi_peak"].to_numpy(dtype=float), nan=0.0)
    bright_dg = p2_df["brightest_neighbor_delta_g"].to_numpy(dtype=float)
    p2_df["flag_crowded_blend"] = (ipd_multi > 15.0) | (np.isfinite(bright_dg) & (bright_dg < 2.5))

    # Direct epoch-astrometry check for 12.5-2800 d SB1 orbits: if a companion were truly dark,
    # the photocentre wobble must equal the primary's barycentric wobble a0_implied_mas.
    per_d = p2_df["period"].to_numpy(dtype=float)
    a0_imp = p2_df["a0_implied_mas"].to_numpy(dtype=float)
    a0_p84 = np.nan_to_num(p2_df["boot_a0_p84_mas"].to_numpy(dtype=float), nan=0.0)
    p2_df["flag_sb1_epoch_astrom_refuted"] = (
        (p2_df["solution_type"] == "SB1")
        & (a0_imp >= 1.2)
        & (per_d >= 12.5)
        & (per_d <= 2800.0)
        & (a0_p84 < 0.35 * a0_imp)
    )

    reject_lists: list[str] = []
    pass_flags: list[bool] = []
    for _, r in p2_df.iterrows():
        reasons: list[str] = []
        if bool(r.get("flag_scanangle_beat", False)):
            reasons.append("scanangle_beat_period")
        if bool(r.get("flag_extreme_ecc", False)):
            reasons.append("extreme_eccentricity")
        if bool(r.get("flag_known_eclipsing", False)):
            reasons.append("known_eclipsing_binary")
        if bool(r.get("flag_bhoi_refuted", False)):
            reasons.append(f"bhoi_refuted({r.get('bhoi_refute_reason', '')})")
        if bool(r.get("flag_sb1_missing_astrometry", False)) or bool(r.get("flag_sb1_epoch_astrom_refuted", False)):
            reasons.append("sb1_missing_implied_astrometry")
        if bool(r.get("flag_crowded_blend", False)):
            reasons.append("crowded_or_multipeak_blend")
        if r["solution_type"] != "SB1" and not bool(r.get("bootstrap_reliable", False)):
            reasons.append(f"bootstrap_failed({r.get('bootstrap_fail_reason', '')})")
        if str(r["solution_type"]) == "OrbitalPoorlyConstrained":
            reasons.append("poorly_constrained_orbit")

        pass_flags.append(len(reasons) == 0)
        reject_lists.append("; ".join(reasons) if reasons else "ok")

    p2_df["phase2_orbit_clean"] = pass_flags
    p2_df["phase2_novel_survivor"] = p2_df["phase2_orbit_clean"] & (~p2_df["flag_published_solid_bh"])
    p2_df["phase2_reject_reasons"] = reject_lists
    return p2_df


def main() -> None:
    parser = argparse.ArgumentParser(description="Run or update Phase 2 JAX 500x bootstrap vetting.")
    parser.add_argument(
        "--recompute-flags-only",
        action="store_true",
        help="Re-evaluate Phase 2 flags, CSVs, funnel counts, and plots from cached phase2_vetted_candidates.parquet.",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.recompute_flags_only and (DATA_DIR / "phase2_vetted_candidates.parquet").exists():
        prev_funnel_path = RESULTS_DIR / "phase2_funnel_counts.json"
        prev_runtime = None
        if prev_funnel_path.exists():
            prev_runtime = json.loads(prev_funnel_path.read_text(encoding="utf-8")).get("runtime_seconds")
        p2_df = pd.read_parquet(DATA_DIR / "phase2_vetted_candidates.parquet")
        p2_df = evaluate_phase2_gates(p2_df)
        elapsed = float(prev_runtime) if prev_runtime is not None else round(time.perf_counter() - t0, 2)
    else:
        p1_df = pd.read_parquet(DATA_DIR / "phase1_candidates.parquet")
        cal_df = pd.read_parquet(DATA_DIR / "phase0_calibration_suite.parquet")
        transits_all = pd.read_parquet(DATA_DIR / "phase2_transit_astrometry.parquet")
        env_df = pd.read_parquet(DATA_DIR / "phase2_environment_neighbors.parquet")

        grouped_tr = {int(sid): grp.reset_index(drop=True) for sid, grp in transits_all.groupby("source_id")}

        print("1. Validating 22-thread JAX 500x bootstrap engine on Calibration Suite benchmarks...")
        cal_records: list[dict[str, object]] = []
        bad_res_plot = None
        bad_row_plot = None
        good_res_plot = None
        good_row_plot = None

        for _, row in cal_df.iterrows():
            sid = int(row["source_id"])
            tr = grouped_tr.get(sid, pd.DataFrame())
            res = run_bootstrap_astrometry_vetting(
                tr,
                published_period_d=float(row["period"]) if pd.notna(row["period"]) else float("nan"),
                published_period_err_d=float(row["period_error"]) if pd.notna(row["period_error"]) else float("nan"),
                published_a0_mas=float(row["semi_major_axis"]) if pd.notna(row["semi_major_axis"]) else float("nan"),
                published_a0_err_mas=float(row["semi_major_axis_error"]) if pd.notna(row["semi_major_axis_error"]) else float("nan"),
                published_ecc=float(row["eccentricity"]) if pd.notna(row["eccentricity"]) else 0.0,
                n_boot=500,
                seed=42 + (sid % 10000),
            )
            if sid == 2143673707068703744:
                bad_res_plot, bad_row_plot = res, row
            elif sid == 2078568806098099840:
                good_res_plot, good_row_plot = res, row

            scalar_res = {k: v for k, v in res.items() if not k.endswith("_samples")}
            scalar_res["source_id"] = sid
            scalar_res["name"] = row["name"]
            scalar_res["expected_outcome"] = row["expected_outcome"]
            scalar_res["test_role"] = row["test_role"]
            cal_records.append(scalar_res)
            print(
                f"   [Calib] {str(row['name'])[:42]:42s} | n_tr={res.get('n_transits',0):3d} | "
                f"reliable={res.get('bootstrap_reliable')} | frac_P={res.get('boot_frac_near_pub_p', float('nan')):.2f} | "
                f"reason={res.get('bootstrap_fail_reason')}",
                flush=True,
            )

        cal_boot_df = pd.DataFrame(cal_records)
        save_parquet(cal_boot_df, DATA_DIR / "phase2_calibration_bootstrap.parquet")

        if bad_res_plot is not None and good_res_plot is not None:
            plot_appendix_a_reproduction(
                bad_res_plot,
                bad_row_plot,
                good_res_plot,
                good_row_plot,
                FIG_DIR / "phase2_appendix_a_benchmark_validation.png",
            )
            print("   Saved Appendix A benchmark reproduction plot to figures/phase2_appendix_a_benchmark_validation.png")

        print(f"\n2. Running 500x JAX bootstrap + PDC + crowding vetting on all {len(p1_df)} Phase 1 candidates...")
        crowd_df = summarize_crowding(p1_df, env_df)
        p2_df = p1_df.merge(crowd_df, on="source_id", how="left")

        boot_rows: list[dict[str, object]] = []
        for idx, row in p2_df.iterrows():
            sid = int(row["source_id"])
            tr = grouped_tr.get(sid, pd.DataFrame())
            res = run_bootstrap_astrometry_vetting(
                tr,
                published_period_d=float(row["period"]) if pd.notna(row["period"]) else float("nan"),
                published_period_err_d=float(row["period_error"]) if pd.notna(row["period_error"]) else float("nan"),
                published_a0_mas=float(row["semi_major_axis"]) if pd.notna(row["semi_major_axis"]) else float("nan"),
                published_a0_err_mas=float(row["semi_major_axis_error"]) if pd.notna(row["semi_major_axis_error"]) else float("nan"),
                published_ecc=float(row["eccentricity"]) if pd.notna(row["eccentricity"]) else 0.0,
                n_boot=500,
                seed=100 + idx,
            )
            scalar_res = {k: v for k, v in res.items() if not k.endswith("_samples")}
            scalar_res["source_id"] = sid
            boot_rows.append(scalar_res)
            if (idx + 1) % 30 == 0 or (idx + 1) == len(p2_df):
                print(f"   progress: {idx + 1}/{len(p2_df)} candidates bootstrapped...", flush=True)

        boot_df = pd.DataFrame(boot_rows)
        p2_df = p2_df.merge(boot_df, on="source_id", how="left")
        p2_df = evaluate_phase2_gates(p2_df)
        elapsed = time.perf_counter() - t0
        print(f"\n3. Completed 500x JAX bootstrap across Calibration + {len(p2_df)} candidates in {elapsed:.1f}s!")

    save_parquet(p2_df, DATA_DIR / "phase2_vetted_candidates.parquet")
    survivors = p2_df[p2_df["phase2_novel_survivor"]].sort_values("m2_dark_msun", ascending=False).reset_index(drop=True)
    save_parquet(survivors, DATA_DIR / "phase2_reliable_orbits.parquet")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    summary_cols = [
        "source_id",
        "cohort",
        "remnant_regime",
        "solution_type",
        "phase2_orbit_clean",
        "phase2_novel_survivor",
        "phase2_reject_reasons",
        "distance_pc",
        "phot_g_mean_mag",
        "abs_g_0",
        "bp_rp_0",
        "period",
        "boot_p_med_d",
        "boot_frac_near_pub_p",
        "semi_major_axis",
        "boot_a0_med_mas",
        "eccentricity",
        "significance",
        "tuwe",
        "ruwe_empirical_5p",
        "pdc_dcor",
        "pdc_pvalue",
        "n_transits",
        "n_window_neighbors",
        "brightest_neighbor_delta_g",
        "m1_prior_msun",
        "m2_dark_msun",
        "m2_dark_p16_msun",
        "m2_dark_p84_msun",
        "gaia_black_hole_name",
        "bhoi_confidence_level",
    ]
    summary_cols = [c for c in summary_cols if c in p2_df.columns]
    p2_df[summary_cols].to_csv(RESULTS_DIR / "phase2_vetted_summary.csv", index=False)
    survivors[summary_cols].to_csv(RESULTS_DIR / "phase2_novel_survivors.csv", index=False)

    novel_pool = p2_df[~p2_df["flag_published_solid_bh"]]
    novel_rejected = novel_pool[~novel_pool["phase2_orbit_clean"]]
    flag_counts = {
        "bootstrap_failed_astrometric": int(
            ((novel_pool["solution_type"] != "SB1") & (~novel_pool["bootstrap_reliable"].fillna(False))).sum()
        ),
        "poorly_constrained_orbit": int((novel_pool["solution_type"] == "OrbitalPoorlyConstrained").sum()),
        "scanangle_beat_period": int(novel_pool["flag_scanangle_beat"].fillna(False).sum()),
        "extreme_eccentricity": int(novel_pool["flag_extreme_ecc"].fillna(False).sum()),
        "sb1_missing_implied_astrometry": int(
            (novel_pool["flag_sb1_missing_astrometry"].fillna(False) | novel_pool["flag_sb1_epoch_astrom_refuted"].fillna(False)).sum()
        ),
        "crowded_or_multipeak_blend": int(novel_pool["flag_crowded_blend"].fillna(False).sum()),
        "bhoi_refuted": int(novel_pool["flag_bhoi_refuted"].fillna(False).sum()),
        "known_eclipsing_binary": int(novel_pool["flag_known_eclipsing"].fillna(False).sum()),
    }

    funnel_p2 = {
        "runtime_seconds": round(elapsed, 2),
        "entered_phase2_total": int(len(p2_df)),
        "published_solid_bhs_passed": int((p2_df["phase2_orbit_clean"] & p2_df["flag_published_solid_bh"]).sum()),
        "published_solid_bhs_total_in_sample": int(p2_df["flag_published_solid_bh"].sum()),
        "novel_entered_total": int(len(novel_pool)),
        "novel_rejected_total": int(len(novel_rejected)),
        "novel_rejection_flag_counts": flag_counts,
        "novel_survivors_total": int(len(survivors)),
        "novel_survivors_by_cohort": survivors["cohort"].value_counts().to_dict(),
        "novel_survivors_by_regime": survivors["remnant_regime"].value_counts().to_dict(),
        "novel_survivors_by_solution_type": survivors["solution_type"].value_counts().to_dict(),
    }
    (RESULTS_DIR / "phase2_funnel_counts.json").write_text(json.dumps(funnel_p2, indent=2), encoding="utf-8")

    plot_phase2_survivors(p2_df, FIG_DIR / "phase2_cohort_survivors_summary.png")
    print("\n=== Phase 2 Funnel Summary ===")
    print(json.dumps(funnel_p2, indent=2))


if __name__ == "__main__":
    main()
