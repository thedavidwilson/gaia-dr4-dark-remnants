"""Phase 6 Step 2: Render publication-ready multi-panel figures for the Research Note:
- `figures/paper_fig1_discovery_funnel_and_orbits.png`: 6-stage vetting funnel + Period vs. Dark Companion Mass M2 across cohorts & Gaia BH benchmarks.
- `figures/paper_fig2_top_gold_silver_examples.png`: Side-by-side orbital & 15-band UV-IR SED panels for the #1 M-dwarf, #1 nearby WD, and #1 sdB candidates.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
import pandas as pd
from dark_remnants.sed.stellar_models import (
    BAND_MAP,
    BAND_SPECS,
    PC_CM,
    RSUN_CM,
    mag_to_flambda,
    main_sequence_apparent_flambda,
    stellar_surface_flambda,
)
from scripts.phase3_run_sed_vetting import extract_star_sed_dict
from scripts.phase5_generate_vetting_sheets import compute_transit_orbital_residuals

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"


def make_fig1_funnel_and_orbits() -> None:
    cat = pd.read_parquet(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.parquet")
    cal_sed = pd.read_parquet(DATA_DIR / "phase3_calibration_sed.parquet")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.8), dpi=200, gridspec_kw={"width_ratios": [1.0, 1.25]})

    p2_f = json.loads((RESULTS_DIR / "phase2_funnel_counts.json").read_text(encoding="utf-8"))
    p3_f = json.loads((RESULTS_DIR / "phase3_funnel_counts.json").read_text(encoding="utf-8"))
    p4_f = json.loads((RESULTS_DIR / "phase4_funnel_counts.json").read_text(encoding="utf-8"))
    n_p1 = int(p2_f["novel_entered_total"])
    n_p2 = int(p2_f["novel_survivors_total"])
    n_p3 = int(p3_f["novel_survivors_total"])
    n_p4 = int(p4_f["novel_survivors_total"])
    n_gs = int(cat["final_catalog_tier"].isin(["Gold", "Silver"]).sum())

    # --- Panel A: Horizontal Log Selection Funnel ---
    stages = [
        "Gaia DR4 Binary Orbits\n(nss_two_body_orbit)",
        "Server-Side ADQL\nHigh-f(M) Cut",
        "Faint-Host CMD Locus\n(WD + sdB + M dwarf)",
        "Phase 1 Dark M2 >= 1.2 M☉\n& Scan-Angle Cut",
        "Phase 2 Raw Transit\n500× JAX Bootstrap",
        "Phase 3 15-Band UV–IR\nSED & Twin-MS Gate",
        "Phase 4 Epoch RVS,\nRubin/ZTF/TESS & X-Ray",
        "Phase 5 Gold + Silver\n(M2 >= 1.38 M☉)",
    ]
    counts = [5_942_108, 17_172, 861, n_p1, n_p2, n_p3, n_p4, n_gs]
    y_pos = np.arange(len(stages))[::-1]
    colors = ["#94a3b8", "#64748b", "#475569", "#3b82f6", "#0284c7", "#7c3aed", "#2563eb", "#eab308"]

    bars = ax1.barh(y_pos, counts, height=0.64, color=colors, edgecolor="#1e293b", linewidth=0.7)
    ax1.set_xscale("log")
    ax1.set_xlim(10, 2.2e8)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(stages, fontsize=8.8)
    for bar, cnt in zip(bars, counts):
        ax1.text(cnt * 1.22, bar.get_y() + bar.get_height() / 2.0, f"{cnt:,}", va="center", ha="left", fontsize=8.8, fontweight="bold", color="#0f172a")
    ax1.set_xlabel("Number of Binary Systems (log scale)", fontsize=10.2)
    ax1.set_title("A. Six-Stage Gaia DR4 Dark-Remnant Vetting Funnel", fontsize=10.8, fontweight="bold")
    ax1.grid(True, axis="x", which="both", ls=":", alpha=0.45)

    # --- Panel B: Orbital Period vs. Dark Companion Mass M2 ---
    ax2.axhspan(1.20, 1.38, color="#f1f5f9", alpha=0.8, zorder=0)
    ax2.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.45, zorder=0, label="Neutron Star Regime (1.38–2.5 M☉)")
    ax2.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, zorder=0, label="Lower Mass Gap (2.5–5.0 M☉)")
    ax2.axhline(1.38, color="#1e40af", ls="--", lw=1.0, zorder=1)
    ax2.axhline(2.50, color="#b45309", ls="--", lw=1.0, zorder=1)

    cohort_styles = {
        "M_dwarf": ("s", "#dc2626", f"Low-Mass M Dwarfs (n={(cat['cohort'] == 'M_dwarf').sum()})"),
        "WD": ("o", "#2563eb", f"White Dwarfs (n={(cat['cohort'] == 'WD').sum()})"),
        "sdB": ("D", "#7c3aed", f"Hot Subdwarfs sdB (n={(cat['cohort'] == 'sdB').sum()})"),
    }
    for coh, (mk, col, lbl) in cohort_styles.items():
        sub = cat[cat["cohort"] == coh]
        yerr_lo = np.maximum(sub["m2_med_msun"] - sub["m2_p16_msun"], 0.02)
        yerr_hi = np.maximum(sub["m2_p84_msun"] - sub["m2_med_msun"], 0.02)
        is_new = sub["discovery_status"] == "NEW_GaiaDR4_Discovery"
        ax2.errorbar(
            sub["period_d"],
            sub["m2_med_msun"],
            yerr=[yerr_lo, yerr_hi],
            fmt="none",
            ecolor=col,
            elinewidth=0.85,
            alpha=0.45,
            zorder=3,
        )
        ax2.scatter(
            sub.loc[is_new, "period_d"],
            sub.loc[is_new, "m2_med_msun"],
            marker=mk,
            s=56,
            c=col,
            edgecolors="#0f172a",
            linewidths=0.65,
            zorder=5,
            label=lbl,
        )
        if (~is_new).any():
            ax2.scatter(
                sub.loc[~is_new, "period_d"],
                sub.loc[~is_new, "m2_med_msun"],
                marker=mk,
                s=56,
                facecolors="white",
                edgecolors=col,
                linewidths=1.8,
                zorder=5,
            )

    # Highlight Gold Tier halos
    gold = cat[cat["final_catalog_tier"] == "Gold"]
    ax2.scatter(gold["period_d"], gold["m2_med_msun"], s=145, facecolors="none", edgecolors="#eab308", linewidths=2.0, zorder=6, label=f"Gold Tier Halo (n={len(gold)})")

    # Plot faint-host Gaia BH positive benchmarks for scale
    bhs = cal_sed[cal_sed["source_id"].isin([4967649197068254080, 482419939396318208, 6281177228434199040])]
    ax2.scatter(bhs["period"], bhs["m2_sed_med_msun"], marker="*", s=165, c="#16a34a", edgecolors="#0f172a", zorder=7, label="Published Faint-Host Gaia BHs")
    for _, b in bhs.iterrows():
        short_nm = str(b["name"]).split("(")[0].strip()
        ax2.annotate(short_nm, (float(b["period"]), float(b["m2_sed_med_msun"])), xytext=(6, -3), textcoords="offset points", fontsize=7.8, fontweight="bold", color="#14532d")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(11.0, 5600.0)
    ax2.set_ylim(1.12, 16.0)
    ax2.yaxis.set_major_locator(FixedLocator([1.2, 1.4, 2.0, 2.5, 3.5, 5.0, 10.0]))
    ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax2.yaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
    ax2.set_xlabel("Astrometric Orbital Period $P$ [days]", fontsize=10.2)
    ax2.set_ylabel("Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.2)
    ax2.set_title("B. Vetted Faint-Host Dark Remnants (Filled = New in DR4; Open = DR3/BHOI)", fontsize=10.4, fontweight="bold")
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.8, ncol=2, framealpha=0.93)

    fig.tight_layout()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "paper_fig1_discovery_funnel_and_orbits.png")
    plt.close(fig)


def make_fig2_cohort_examples() -> None:
    p5_df = pd.read_parquet(DATA_DIR / "phase5_triage_catalog.parquet").set_index("source_id")
    transits_all = pd.read_parquet(DATA_DIR / "phase2_transit_astrometry.parquet")
    phot_all = pd.read_parquet(DATA_DIR / "phase3_sed_photometry.parquet").set_index("source_id")

    target_specs = [
        (3529448096281322368, "M_dwarf", "Gold #1 M Dwarf (NEW DR4): 3529448096281322368"),
        (3985781052856829440, "WD", "Nearby Silver White Dwarf (NEW DR4, 151 pc): SDSS J1039+1739"),
        (931348922106072704, "sdB", "Silver #1 Hot Subdwarf (NEW DR4): PG 0812+482"),
    ]
    targets = []
    for sid, coh, prefix in target_specs:
        r0 = p5_df.loc[sid]
        title = (
            f"{prefix} — M2 = {float(r0['m2_sed_med_msun']):.2f} "
            f"[{float(r0['m2_sed_p16_msun']):.2f}, {float(r0['m2_sed_p84_msun']):.2f}] M☉"
        )
        targets.append((sid, coh, title))

    fig, axes = plt.subplots(3, 2, figsize=(13.4, 10.6), dpi=200)
    for row_idx, (sid, coh, row_title) in enumerate(targets):
        r = p5_df.loc[sid]
        tr = transits_all[transits_all["source_id"] == sid].reset_index(drop=True)
        phot_r = phot_all.loc[sid]
        ax_orb, ax_sed = axes[row_idx]

        per_d = float(r["period"])
        ecc = float(r["eccentricity"])
        ph_tr, orb_tr, err_tr, c_ph, c_y = compute_transit_orbital_residuals(tr, per_d, ecc)
        ax_orb.errorbar(ph_tr, orb_tr, yerr=err_tr, fmt="o", markersize=4.0, color="#2563eb", alpha=0.8, elinewidth=0.75, label=f"Gaia DR4 FOV Transits (n={len(ph_tr)})")
        ax_orb.plot(c_ph, c_y, "-", color="#dc2626", lw=1.7, label=f"Keplerian Envelope (P={per_d:.1f} d, e={ecc:.2f})")
        ax_orb.axhline(0.0, color="#64748b", ls="--", lw=0.8)
        ax_orb.set_ylabel("5p-Subtracted AL [mas]", fontsize=9.0)
        if row_idx == 2:
            ax_orb.set_xlabel("Orbital Phase", fontsize=9.5)
        ax_orb.set_title(row_title, fontsize=9.5, fontweight="bold", loc="left")
        ax_orb.grid(True, ls=":", alpha=0.45)
        ax_orb.legend(loc="upper right", fontsize=7.5)

        obs_fl, uls = extract_star_sed_dict(phot_r)
        dist_pc = float(r["distance_pc"])
        ebv = float(r["ebv_adopted"])
        r_sed = float(r["radius_sed_rsun"])
        t_sed = float(r["teff_sed_k"])
        m1_v = float(r["m1_sed_msun"])
        m2_p16 = float(r["m2_sed_p16_msun"])
        logg = 7.8 if coh == "WD" else (5.4 if coh == "sdB" else 4.8)

        b_all = [b.name for b in BAND_SPECS]
        lam_um = np.array([b.lambda_nm / 1000.0 for b in BAND_SPECS])
        lam_a = np.array([b.lambda_nm * 10.0 for b in BAND_SPECS])
        if coh == "M_dwarf":
            f_host_emp = main_sequence_apparent_flambda(m1_v, dist_pc, ebv, b_all)
            ax_sed.plot(lam_um, lam_a * f_host_emp, color="#0f172a", lw=1.6, label=f"Empirical M-Dwarf Host ({m1_v:.2f} M☉)")
        else:
            lam_grid_nm = np.geomspace(145.0, 4800.0, 220)
            r_ebv_cont = np.interp(lam_grid_nm, [b.lambda_nm for b in BAND_SPECS], [b.r_ebv for b in BAND_SPECS])
            dilation = ((r_sed * RSUN_CM) / (dist_pc * PC_CM)) ** 2
            f_cont = stellar_surface_flambda(t_sed, lam_grid_nm, logg=logg) * dilation * (10.0 ** (-0.4 * ebv * r_ebv_cont))
            ax_sed.plot(lam_grid_nm / 1000.0, (lam_grid_nm * 10.0) * f_cont, color="#0f172a", lw=1.6, label=f"Host Photosphere ({m1_v:.2f} M☉)")

        f_s = main_sequence_apparent_flambda(m2_p16, dist_pc, ebv, b_all)
        f_t = 2.0 * main_sequence_apparent_flambda(0.5 * m2_p16, dist_pc, ebv, b_all)
        ax_sed.plot(lam_um, lam_a * f_s, "--", color="#dc2626", lw=1.3, label=f"Single MS ({m2_p16:.2f} M☉)")
        ax_sed.plot(lam_um, lam_a * f_t, ":", color="#d97706", lw=1.5, label=f"Twin MS (2×{0.5*m2_p16:.2f} M☉)")

        obs_b = [b for b in BAND_SPECS if b.name in obs_fl]
        ox = np.array([b.lambda_nm / 1000.0 for b in obs_b])
        oy = np.array([(b.lambda_nm * 10.0) * obs_fl[b.name][0] for b in obs_b])
        oe = np.array([(b.lambda_nm * 10.0) * np.hypot(obs_fl[b.name][1], 0.08 * obs_fl[b.name][0]) for b in obs_b])
        ax_sed.errorbar(ox, oy, yerr=oe, fmt="o", color="#2563eb", markersize=4.8, capsize=2.0, zorder=5, label=f"Observed ({len(obs_b)} bands)")
        if uls:
            ux = np.array([BAND_MAP[k].lambda_nm / 1000.0 for k in uls])
            uy = np.array([(BAND_MAP[k].lambda_nm * 10.0) * float(mag_to_flambda(uls[k], k)) for k in uls])
            ax_sed.scatter(ux, uy, marker="v", s=34, color="#64748b", zorder=4, label="5σ Upper Limit")

        ax_sed.set_xscale("log")
        ax_sed.set_yscale("log")
        ax_sed.set_xlim(0.13, 5.4)
        ax_sed.xaxis.set_major_locator(FixedLocator([0.15, 0.3, 0.5, 1.0, 2.2, 4.6]))
        ax_sed.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax_sed.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
        ax_sed.set_ylabel("$\\lambda F_\\lambda$ [erg s$^{-1}$ cm$^{-2}$]", fontsize=9.0)
        if row_idx == 2:
            ax_sed.set_xlabel("Wavelength $\\lambda$ [$\\mu$m]", fontsize=9.5)
        dm_twin = float(r.get("delta_mag_twin_max", float("nan")))
        sig_twin = float(r["max_excess_sigma_twin_ms"])
        dm_str = f"Δm = +{dm_twin:.1f} mag, " if np.isfinite(dm_twin) else ""
        ax_sed.set_title(f"15-Band UV–IR SED (Twin-MS {dm_str}{sig_twin:.1f}σ)", fontsize=9.5, fontweight="bold")
        ax_sed.grid(True, which="both", ls=":", alpha=0.45)
        ax_sed.legend(loc="lower left", fontsize=7.2, ncol=2, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "paper_fig2_top_gold_silver_examples.png")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1_funnel_and_orbits()
    make_fig2_cohort_examples()
    print("Generated paper_fig1_discovery_funnel_and_orbits.png and paper_fig2_top_gold_silver_examples.png!")
