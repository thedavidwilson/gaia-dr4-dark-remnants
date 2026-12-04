"""Generate a 2-panel Phase 1 CMD and Period-Mass overview plot."""

from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

COHORT_STYLE = {
    "WD": {"color": "#1d4ed8", "marker": "o", "label": "White Dwarfs (WD)"},
    "sdB": {"color": "#7c3aed", "marker": "D", "label": "Hot Subdwarfs (sdB/sdO)"},
    "M_dwarf": {"color": "#dc2626", "marker": "s", "label": "Low-Mass M Dwarfs"},
}


def main() -> None:
    cand_path = DATA_DIR / "phase1_candidates.parquet"
    bh_path = DATA_DIR / "reference_bh_two_body_orbit.parquet"
    if not cand_path.exists():
        raise FileNotFoundError(f"Missing {cand_path}; run phase1_mine_candidates.py first.")

    df = pd.read_parquet(cand_path)
    clean = df[
        (~df["flag_scanangle_beat"])
        & (~df["flag_extreme_ecc"])
        & (~df["flag_known_eclipsing"])
        & (~df["flag_published_solid_bh"])
        & (~df.get("flag_bhoi_refuted", False))
        & (~df.get("flag_sb1_missing_astrometry", False))
        & (df["solution_type"] != "OrbitalPoorlyConstrained")
    ].copy()

    fig, (ax_cmd, ax_pm) = plt.subplots(1, 2, figsize=(13.5, 5.8), dpi=160)

    # Panel 1: Dust-corrected Color-Magnitude Diagram
    for cohort_key, style in COHORT_STYLE.items():
        sub_all = df[df["cohort"] == cohort_key]
        sub_clean = clean[clean["cohort"] == cohort_key]
        if not sub_all.empty:
            ax_cmd.scatter(
                sub_all["bp_rp_0"],
                sub_all["abs_g_0"],
                s=14,
                c="#cbd5e1",
                alpha=0.45,
                edgecolors="none",
                zorder=1,
            )
        if not sub_clean.empty:
            ax_cmd.scatter(
                sub_clean["bp_rp_0"],
                sub_clean["abs_g_0"],
                s=28,
                c=style["color"],
                marker=style["marker"],
                alpha=0.82,
                edgecolors="white",
                linewidths=0.35,
                label=f"{style['label']} (n={len(sub_clean)} prelim clean)",
                zorder=3,
            )

    if bh_path.exists():
        bh = pd.read_parquet(bh_path)
        solid_bh = bh[bh["confidence_level"] == 1]
        ax_cmd.scatter(
            solid_bh["bp_rp_dereddened"].fillna(solid_bh["bp_rp"]),
            solid_bh["abs_g_mag_dereddened"].fillna(solid_bh["abs_g_mag"]),
            s=65,
            c="#f59e0b",
            marker="*",
            edgecolors="#1e293b",
            linewidths=0.6,
            label="Official Gaia DR4 Solid BHs (n=26)",
            zorder=5,
        )

    ax_cmd.invert_yaxis()
    ax_cmd.set_xlabel("Dereddened Gaia Color $(G_{\\mathrm{BP}} - G_{\\mathrm{RP}})_0$ [mag]", fontsize=10.5)
    ax_cmd.set_ylabel("Absolute Magnitude $M_{G,0}$ [mag]", fontsize=10.5)
    ax_cmd.set_title("Phase 1 Faint-Host Cohorts on Gaia DR4 CMD", fontsize=11.5, fontweight="bold")
    ax_cmd.grid(True, linestyle=":", alpha=0.45)
    ax_cmd.legend(loc="lower left", fontsize=8.3, framealpha=0.92)

    # Panel 2: Orbital Period vs Inferred Dark-Companion Mass M2
    ax_pm.axhspan(1.38, 2.50, color="#dbeafe", alpha=0.5, label="Neutron Star Band (1.38–2.5 M☉)")
    ax_pm.axhspan(2.50, 5.00, color="#fef3c7", alpha=0.55, label="Lower Mass-Gap BH Band (2.5–5.0 M☉)")
    ax_pm.axhline(5.0, color="#475569", linestyle="--", linewidth=1.0, label="Official DR4 BH Cut (5.0 M☉)")

    for cohort_key, style in COHORT_STYLE.items():
        sub_clean = clean[clean["cohort"] == cohort_key]
        if not sub_clean.empty:
            ax_pm.scatter(
                sub_clean["period"],
                sub_clean["m2_dark_msun"],
                s=28,
                c=style["color"],
                marker=style["marker"],
                alpha=0.82,
                edgecolors="white",
                linewidths=0.35,
                zorder=4,
            )

    ax_pm.set_xscale("log")
    ax_pm.set_yscale("log")
    ax_pm.set_ylim(1.1, max(35.0, float(np.nanmax(clean["m2_dark_msun"])) * 1.2 if not clean.empty else 35.0))
    ax_pm.set_xlabel("Orbital Period $P$ [days]", fontsize=10.5)
    ax_pm.set_ylabel("Preliminary Dark-Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax_pm.set_title("Unvetted Novel Candidates Entering Phase 2 Bootstrap", fontsize=11.5, fontweight="bold")
    ax_pm.grid(True, which="both", linestyle=":", alpha=0.45)
    ax_pm.legend(loc="upper left", fontsize=8.3, framealpha=0.92)

    fig.tight_layout()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_png = FIG_DIR / "phase1_cmd_and_mass_overview.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Saved overview plot to {out_png.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
