"""Phase 4 Step B: Validate RVS / eclipse / ellipsoidal / X-ray gates on the Calibration Suite
and vet all 51 Phase 3 SED-clean novel candidates.
"""

from __future__ import annotations

import json
from pathlib import Path
import time
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import save_parquet
from dark_remnants.timedomain.vetting import (
    evaluate_phase4_star,
    predicted_astrometric_k1_kms,
    solve_kepler_numpy,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"


def plot_phase4_benchmarks(
    cal_p4: pd.DataFrame,
    p4_novel: pd.DataFrame,
    rvs_map: dict[int, pd.DataFrame],
    out_path: Path,
) -> None:
    """Plot 3-panel Phase 4 benchmark validation: Appendix B RVS mismatch, Gaia BH4 RVS, and Eclipse plane."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.8, 4.9), dpi=160)

    # Panel 1: Appendix B RVS Amplitude Mismatch Impostor (4254464831022874240)
    imp_sid = 4254464831022874240
    imp_row = cal_p4[cal_p4["source_id"] == imp_sid].iloc[0]
    imp_rvs = rvs_map.get(imp_sid, pd.DataFrame())
    p_imp = float(imp_row["period"])
    ecc_imp = float(imp_row["eccentricity"]) if pd.notna(imp_row["eccentricity"]) else 0.0
    k1_pred_imp = float(imp_row["k1_astrom_pred_kms"])

    ph_grid = np.linspace(0.0, 1.0, 300)
    e_grid = solve_kepler_numpy(2.0 * np.pi * ph_grid, ecc_imp)
    nu_grid = 2.0 * np.arctan2(np.sqrt(1.0 + ecc_imp) * np.sin(0.5 * e_grid), np.sqrt(1.0 - ecc_imp) * np.cos(0.5 * e_grid))

    if not imp_rvs.empty:
        ok = imp_rvs["rv_validity_flag"].fillna(1).astype(int) == 1
        sub = imp_rvs[ok]
        t_v = sub["obs_time_rv"].to_numpy(dtype=float)
        rv_v = sub["radial_velocity"].to_numpy(dtype=float)
        rve_v = sub["radial_velocity_error"].to_numpy(dtype=float)
        gam = float(np.median(rv_v))
        ph_obs = np.mod(t_v - t_v[0], p_imp) / p_imp
        ax1.errorbar(ph_obs, rv_v - gam, yerr=rve_v, fmt="o", color="#2563eb", markersize=5.2, capsize=2.2, label=f"Gaia DR4 Epoch RVS (n={len(sub)})")
    ax1.plot(ph_grid, k1_pred_imp * np.cos(nu_grid), "--", color="#dc2626", lw=1.9, label=f"Astrometric Orbit ($K_{{1,\\mathrm{{pred}}}}={k1_pred_imp:.1f}$ km/s)")
    ax1.axhline(0.0, color="#64748b", ls=":", lw=1.0)
    ax1.set_xlabel("Orbital Phase ($P = 83.65$ d)", fontsize=10.0)
    ax1.set_ylabel("$\\Delta \\mathrm{RV}$ [km s$^{-1}$]", fontsize=10.0)
    ax1.set_title("Appendix B 4254464831022874240 (REJECTED)\nRVS Stationary vs. 50.5 km/s Prediction", fontsize=9.8, fontweight="bold")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.7, framealpha=0.92)

    # Panel 2: Gaia BH4 (6081751760764752640, P = 1.878 d SB1) single-epoch RVS Keplerian curve
    bh4_sid = 6081751760764752640
    bh4_row = cal_p4[cal_p4["source_id"] == bh4_sid].iloc[0]
    bh4_rvs = rvs_map.get(bh4_sid, pd.DataFrame())
    p_bh4 = float(bh4_row["period"])
    if not bh4_rvs.empty:
        ok = bh4_rvs["rv_validity_flag"].fillna(1).astype(int) == 1
        sub = bh4_rvs[ok].copy()
        t_v = sub["obs_time_rv"].to_numpy(dtype=float)
        rv_v = sub["radial_velocity"].to_numpy(dtype=float)
        rve_v = np.hypot(sub["radial_velocity_error"].to_numpy(dtype=float), 1.0)
        ph_obs = np.mod(t_v - t_v[0], p_bh4) / p_bh4
        # Fit circular sinusoid for visual phase alignment
        X = np.column_stack([np.ones_like(ph_obs), np.cos(2.0 * np.pi * ph_obs), np.sin(2.0 * np.pi * ph_obs)])
        w = 1.0 / (rve_v**2)
        beta = np.linalg.solve((X.T * w) @ X, (X.T * w) @ rv_v)
        k_fit = float(np.hypot(beta[1], beta[2]))
        ax2.errorbar(ph_obs, rv_v, yerr=rve_v, fmt="o", color="#16a34a", markersize=5.0, capsize=2.0, label=f"Gaia DR4 Epoch RVS (n={len(sub)})")
        ax2.plot(
            ph_grid,
            beta[0] + beta[1] * np.cos(2.0 * np.pi * ph_grid) + beta[2] * np.sin(2.0 * np.pi * ph_grid),
            "-",
            color="#1e293b",
            lw=1.8,
            label=f"Keplerian Fit ($K_1={k_fit:.0f}$ km/s)",
        )
    ax2.set_xlabel(f"Orbital Phase ($P = {p_bh4:.4f}$ d)", fontsize=10.0)
    ax2.set_ylabel("Radial Velocity [km s$^{-1}$]", fontsize=10.0)
    ax2.set_title("Gaia BH4 6081751760764752640 (PASSED)\nShort-Period SB1 + Ellipsoidal Benchmark", fontsize=9.8, fontweight="bold")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=7.7, framealpha=0.92)

    # Panel 3: Gaia G Variability SNR vs Magnitude Skewness (Eclipse vs Ellipsoidal vs Survivors)
    valid_nov = p4_novel[np.isfinite(p4_novel["gaia_g_var_snr"]) & np.isfinite(p4_novel["gaia_g_skewness"])]
    nov_pass = valid_nov[valid_nov["phase4_survivor"]]
    nov_fail = valid_nov[~valid_nov["phase4_survivor"]]
    if not nov_pass.empty:
        ax3.scatter(nov_pass["gaia_g_skewness"], nov_pass["gaia_g_var_snr"], c="#2563eb", s=34, alpha=0.82, label=f"Novel Survivors (n={len(nov_pass)})")
    if not nov_fail.empty:
        ax3.scatter(nov_fail["gaia_g_skewness"], nov_fail["gaia_g_var_snr"], c="#94a3b8", marker="x", s=45, label=f"Rejected in Phase 4 (n={len(nov_fail)})")

    ecl_row = cal_p4[cal_p4["source_id"] == 5606657871648966016].iloc[0]
    ax3.scatter([ecl_row["gaia_g_skewness"]], [ecl_row["gaia_g_var_snr"]], c="#dc2626", marker="X", s=95, zorder=6, label="Eclipse Impostor 5606657871648966016")
    ax3.scatter([bh4_row["gaia_g_skewness"]], [bh4_row["gaia_g_var_snr"]], c="#16a34a", marker="*", s=130, zorder=6, label="Gaia BH4 (Ellipsoidal)")
    ax3.axvspan(0.90, 4.5, ymin=0.2, color="#fee2e2", alpha=0.45, label="Eclipse Dimming Zone (skew > +0.9)")
    ax3.set_yscale("log")
    ax3.set_xlim(-3.2, 3.2)
    ax3.set_ylim(0.6, 150.0)
    ax3.set_xlabel("Gaia $G$ Magnitude Skewness (+ = Dimming Dips)", fontsize=10.0)
    ax3.set_ylabel("Variability SNR ($\\sigma_G / \\overline{\\epsilon}_G$)", fontsize=10.0)
    ax3.set_title("Photometric Eclipse vs. Ellipsoidal Plane", fontsize=9.8, fontweight="bold")
    ax3.grid(True, which="both", linestyle=":", alpha=0.45)
    ax3.legend(loc="upper left", fontsize=7.4, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_phase4_survivors(p4_novel: pd.DataFrame, cal_p4: pd.DataFrame, out_path: Path) -> None:
    """Plot 2-panel Phase 4 Single-Epoch RVS Coherence Plane and final vetted Period vs M2 summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=160)

    # Panel 1: Single-Epoch RVS Keplerian Coherence Plane (IQR/K_ref vs Orbital Variance Explained R^2)
    sb1_nov = p4_novel[(p4_novel["solution_type"] == "SB1") & (p4_novel["n_rvs_epochs"] >= 6)].copy()
    if not sb1_nov.empty:
        k_ref = sb1_nov["semi_amplitude_primary"].to_numpy(dtype=float)
        iqr_rat = sb1_nov["iqr_rvs_kms"].to_numpy(dtype=float) / np.maximum(k_ref, 1.0)
        r2_vals = sb1_nov["r2_orbital_rv"].to_numpy(dtype=float)
        ax1.scatter(
            iqr_rat,
            r2_vals,
            marker="X",
            s=80,
            color="#dc2626",
            zorder=5,
            label=f"Faint-RVS SB1 Noise Artifacts Rejected (n={len(sb1_nov)})",
        )

    bh4_row = cal_p4[cal_p4["source_id"] == 6081751760764752640].iloc[0]
    ax1.scatter(
        [float(bh4_row["iqr_rvs_kms"]) / float(bh4_row["semi_amplitude_primary"])],
        [float(bh4_row["r2_orbital_rv"])],
        marker="*",
        s=155,
        color="#16a34a",
        zorder=6,
        label="Gaia BH4 Benchmark (PASSED, R²=0.98)",
    )
    imp_row = cal_p4[cal_p4["source_id"] == 4254464831022874240].iloc[0]
    ax1.scatter(
        [float(imp_row["iqr_rvs_kms"]) / float(imp_row["k1_astrom_pred_kms"])],
        [float(imp_row["r2_orbital_rv"])],
        marker="D",
        s=85,
        color="#b91c1c",
        zorder=6,
        label="Appendix B 4254464831022874240 (REJECTED)",
    )
    ax1.axvspan(0.45, 1.55, ymin=0.65 / 1.05, ymax=1.0, color="#dcfce7", alpha=0.55, label="Coherent Keplerian RV Zone")
    ax1.axvline(0.45, color="#15803d", ls="--", lw=1.0, alpha=0.8)
    ax1.axhline(0.65, color="#15803d", ls="--", lw=1.0, alpha=0.8)
    ax1.set_xlim(0.0, 1.45)
    ax1.set_ylim(0.0, 1.05)
    ax1.set_xlabel("Single-Epoch RV Interquartile Spread $\\mathrm{IQR}(\\mathrm{RV}) / K_1$", fontsize=10.5)
    ax1.set_ylabel("Keplerian Orbital Variance Explained $R^2$", fontsize=10.5)
    ax1.set_title("Gaia DR4 Single-Epoch RVS Coherence Gate", fontsize=11.0, fontweight="bold")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    # Panel 2: Period vs Full-Covariance M2 of Phase 4 Clean Survivors
    surv = p4_novel[p4_novel["phase4_survivor"]].copy()
    rej = p4_novel[~p4_novel["phase4_survivor"]].copy()
    style_map = {
        "WD": ("#1d4ed8", "o", "White Dwarfs (WD)"),
        "sdB": ("#7c3aed", "D", "Hot Subdwarfs (sdB/sdO)"),
        "M_dwarf": ("#dc2626", "s", "Low-Mass M Dwarfs"),
    }
    if not rej.empty:
        ax2.scatter(rej["period"], rej["m2_sed_med_msun"], marker="x", s=45, c="#94a3b8", label=f"Rejected in Phase 4 (n={len(rej)})")
    for coh, (col, mk, lbl) in style_map.items():
        sub = surv[surv["cohort"] == coh]
        if sub.empty:
            continue
        yerr_lo = np.maximum(sub["m2_sed_med_msun"] - sub["m2_sed_p16_msun"], 0.0)
        yerr_hi = np.maximum(sub["m2_sed_p84_msun"] - sub["m2_sed_med_msun"], 0.0)
        ax2.errorbar(
            sub["period"],
            sub["m2_sed_med_msun"],
            yerr=[yerr_lo, yerr_hi],
            fmt=mk,
            color=col,
            ecolor=col,
            elinewidth=0.9,
            alpha=0.85,
            markersize=5.8,
            capsize=2.0,
            label=f"{lbl} PASS (n={len(sub)})",
        )
    # Highlight X-ray or ellipsoidal detections with gold halos
    x_sub = surv[surv["xray_detected"]]
    if not x_sub.empty:
        ax2.scatter(x_sub["period"], x_sub["m2_sed_med_msun"], s=145, facecolors="none", edgecolors="#eab308", linewidths=2.0, zorder=6, label=f"X-Ray Counterpart (n={len(x_sub)})")
    e_sub = surv[surv["ellipsoidal_candidate"]]
    if not e_sub.empty:
        ax2.scatter(e_sub["period"], e_sub["m2_sed_med_msun"], s=135, facecolors="none", edgecolors="#16a34a", linewidths=1.8, zorder=6, label=f"Ellipsoidal Candidate (n={len(e_sub)})")

    ax2.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.5, label="Neutron Star Band (1.38–2.5 M☉)")
    ax2.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, label="Lower Mass-Gap BH Band (2.5–5.0 M☉)")
    ax2.axhline(1.38, color="#1e40af", linestyle="--", lw=0.9, alpha=0.7)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_ylim(1.10, 16.0)
    ax2.set_xlabel("Orbital Period $P$ [days]", fontsize=10.5)
    ax2.set_ylabel("Full-Covariance Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax2.set_title("Phase 4 Fully Vetted Survivors Advancing to Phase 5", fontsize=11.0, fontweight="bold")
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    md_df = pd.read_parquet(DATA_DIR / "phase4_multidomain_summary.parquet")
    rvs_all = pd.read_parquet(DATA_DIR / "phase4_rvs_epochs.parquet")
    lc_all = pd.read_parquet(DATA_DIR / "phase4_lightcurve_epochs.parquet")

    md_map = {int(r["source_id"]): r for _, r in md_df.iterrows()}
    rvs_map = {int(sid): grp.reset_index(drop=True) for sid, grp in rvs_all.groupby("source_id")} if not rvs_all.empty else {}
    lc_map = {int(sid): grp.reset_index(drop=True) for sid, grp in lc_all.groupby("source_id")} if not lc_all.empty else {}

    cal_p3 = pd.read_parquet(DATA_DIR / "phase3_calibration_sed.parquet")
    p3_all = pd.read_parquet(DATA_DIR / "phase3_vetted_candidates.parquet")
    p3_entering = p3_all[p3_all["phase3_sed_clean"]].copy().reset_index(drop=True)

    print("1. Validating Phase 4 Light-Curve, RVS, and X-Ray gates on Calibration Suite...")
    cal_evals = []
    for _, row in cal_p3.iterrows():
        sid = int(row["source_id"])
        ev = evaluate_phase4_star(row, md_map[sid], rvs_map.get(sid, pd.DataFrame()), lc_map.get(sid, pd.DataFrame()))
        cal_evals.append(ev)
        print(
            f"   [Calib] {str(row['name'])[:40]:40s} | n_rvs={ev['n_rvs_epochs']:2d} | K1_pred={ev['k1_astrom_pred_kms']:5.1f} "
            f"| K1_obs={ev['k1_rvs_obs_kms']:5.1f} | xray={ev['xray_detected']} | ellip={ev['ellipsoidal_candidate']} "
            f"| clean={ev['phase4_clean']} ({ev['phase4_reject_reasons']})"
        )
    cal_p4 = cal_p3.merge(pd.DataFrame(cal_evals), on="source_id", how="left")
    save_parquet(cal_p4, DATA_DIR / "phase4_calibration_timedomain.parquet")

    print(f"\n2. Running Phase 4 multi-domain vetting on {len(p3_entering)} Phase 3 SED-clean candidates...")
    p4_evals = []
    for _, row in p3_entering.iterrows():
        sid = int(row["source_id"])
        p4_evals.append(evaluate_phase4_star(row, md_map[sid], rvs_map.get(sid, pd.DataFrame()), lc_map.get(sid, pd.DataFrame())))

    p4_df = p3_entering.merge(pd.DataFrame(p4_evals), on="source_id", how="left")
    p4_df["phase4_survivor"] = p4_df["phase4_clean"] & (~p4_df["flag_published_solid_bh"])

    save_parquet(p4_df, DATA_DIR / "phase4_vetted_candidates.parquet")
    survivors = p4_df[p4_df["phase4_survivor"]].sort_values("m2_sed_med_msun", ascending=False).reset_index(drop=True)
    save_parquet(survivors, DATA_DIR / "phase4_survivors.parquet")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_cols = [
        "source_id",
        "cohort",
        "phase3_remnant_regime",
        "solution_type",
        "phase4_clean",
        "phase4_survivor",
        "phase4_reject_reasons",
        "distance_pc",
        "phot_g_mean_mag",
        "period",
        "semi_major_axis",
        "m1_sed_msun",
        "m1_sed_err_msun",
        "m2_sed_med_msun",
        "m2_sed_p16_msun",
        "m2_sed_p84_msun",
        "prob_m2_gt_1p38",
        "prob_m2_gt_2p50",
        "k1_astrom_pred_kms",
        "n_rvs_epochs",
        "k1_rvs_obs_kms",
        "iqr_rvs_kms",
        "r2_orbital_rv",
        "gaia_g_var_snr",
        "gaia_g_range_mag",
        "gaia_g_skewness",
        "ellipsoidal_candidate",
        "rubin_pitt_n_epochs",
        "alerce_ztf_n_det",
        "tess_n_sectors",
        "xray_detected",
        "xray_catalogs",
        "lx_erg_s",
        "lamost_rv_kms",
        "apogee_rv_kms",
        "gaia_black_hole_name",
    ]
    out_cols = [c for c in out_cols if c in p4_df.columns]
    p4_df[out_cols].to_csv(RESULTS_DIR / "phase4_vetted_summary.csv", index=False)
    survivors[out_cols].to_csv(RESULTS_DIR / "phase4_novel_survivors.csv", index=False)

    novel_pool = p4_df[~p4_df["flag_published_solid_bh"]]
    plot_phase4_benchmarks(cal_p4, novel_pool, rvs_map, FIG_DIR / "phase4_rvs_and_eclipse_benchmarks.png")
    plot_phase4_survivors(novel_pool, cal_p4, FIG_DIR / "phase4_survivors_multidomain_summary.png")

    elapsed = time.perf_counter() - t0
    funnel_p4 = {
        "runtime_seconds": round(elapsed, 2),
        "entered_phase4_sed_clean": int(len(p4_df)),
        "published_solid_bhs_passed": int((p4_df["phase4_clean"] & p4_df["flag_published_solid_bh"]).sum()),
        "published_solid_bhs_total": int(p4_df["flag_published_solid_bh"].sum()),
        "novel_entered_phase4": int(len(novel_pool)),
        "novel_rejected_phase4": int((~novel_pool["phase4_clean"]).sum()),
        "novel_rejection_breakdown": {
            "rvs_amplitude_mismatch": int(novel_pool["flag_rvs_astrom_mismatch"].sum()),
            "sb1_rvs_spurious_or_sb2": int(novel_pool["flag_sb1_rvs_spurious"].sum()),
            "photometric_eclipse": int(novel_pool["flag_photometric_eclipse"].sum()),
        },
        "novel_survivors_total": int(len(survivors)),
        "novel_survivors_by_cohort": survivors["cohort"].value_counts().to_dict(),
        "novel_survivors_by_regime": survivors["phase3_remnant_regime"].value_counts().to_dict(),
        "novel_survivors_with_rvs_epochs": int((survivors["n_rvs_epochs"] >= 5).sum()),
        "novel_survivors_with_tess_sectors": int((survivors["tess_n_sectors"] > 0).sum()),
        "novel_survivors_with_xray": int(survivors["xray_detected"].sum()),
        "novel_survivors_ellipsoidal_candidates": int(survivors["ellipsoidal_candidate"].sum()),
    }
    (RESULTS_DIR / "phase4_funnel_counts.json").write_text(json.dumps(funnel_p4, indent=2), encoding="utf-8")
    print("\n=== Phase 4 Funnel Summary ===")
    print(json.dumps(funnel_p4, indent=2))


if __name__ == "__main__":
    main()
