"""Generate two plain-language explanatory graphics for README.md and docs/SCIENCE-THEORY.md:
1. `figures/readme_darkroom_concept.png`: Physically computed UV-IR flux comparison showing why
   faint hosts (M dwarfs, White Dwarfs, Hot Subdwarfs) unmask luminous 0.75 + 0.75 Msun twin-MS
   impostors that hide inside the glare of a 1.0 Msun Sun-like star.
2. `figures/readme_pipeline_architecture.png`: End-to-end visual flowchart of Phases 0-6,
   external telescope surveys, calibration controls, and exact candidate survivor counts.
"""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
from dark_remnants.sed.stellar_models import (
    BAND_SPECS,
    PC_CM,
    RSUN_CM,
    main_sequence_apparent_flambda,
    stellar_surface_flambda,
)

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "figures"


def make_darkroom_concept_graphic() -> None:
    """Plot physically accurate 200 pc UV-IR spectra contrasting solar-host glare vs faint-host darkrooms."""
    dist_pc = 200.0
    ebv = 0.0
    lam_nm = np.geomspace(150.0, 4800.0, 260)
    lam_um = lam_nm / 1000.0
    lam_a = lam_nm * 10.0

    b_names = [b.name for b in BAND_SPECS]
    b_um = np.array([b.lambda_nm / 1000.0 for b in BAND_SPECS])
    b_a = np.array([b.lambda_nm * 10.0 for b in BAND_SPECS])

    # Interpolate main-sequence models across BAND_SPECS onto smooth grid for clean curves
    def ms_curve(mass_msun: float) -> np.ndarray:
        fl = main_sequence_apparent_flambda(mass_msun, dist_pc, ebv, b_names)
        return np.interp(np.log10(lam_um), np.log10(b_um), b_a * fl)

    y_sun = ms_curve(1.00)
    y_twin_impostor = 2.0 * ms_curve(0.75)  # 0.75 + 0.75 = 1.50 Msun luminous impostor
    y_single_impostor = ms_curve(1.50)      # 1.50 Msun single F-star impostor
    y_mdwarf = ms_curve(0.35)

    # White dwarf (0.60 Msun, R = 0.0126 Rsun, T = 10,000 K) & Hot subdwarf (0.45 Msun, R = 0.18 Rsun, T = 28,000 K)
    dil_wd = ((0.0126 * RSUN_CM) / (dist_pc * PC_CM)) ** 2
    y_wd = lam_a * stellar_surface_flambda(10000.0, lam_nm, logg=8.0) * dil_wd

    dil_sdb = ((0.18 * RSUN_CM) / (dist_pc * PC_CM)) ** 2
    y_sdb = lam_a * stellar_surface_flambda(28000.0, lam_nm, logg=5.5) * dil_sdb

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.8), dpi=200, sharey=True)

    # Shaded wavelength bands
    for ax in (ax1, ax2):
        ax.axvspan(0.15, 0.35, color="#ede9fe", alpha=0.35, zorder=0)
        ax.axvspan(0.35, 1.00, color="#fef9c3", alpha=0.30, zorder=0)
        ax.axvspan(1.00, 4.80, color="#fee2e2", alpha=0.25, zorder=0)
        ax.text(0.22, 1.2e-8, "UV", ha="center", fontsize=8.8, fontweight="bold", color="#6d28d9")
        ax.text(0.60, 1.2e-8, "Optical", ha="center", fontsize=8.8, fontweight="bold", color="#a16207")
        ax.text(2.30, 1.2e-8, "Infrared", ha="center", fontsize=8.8, fontweight="bold", color="#b91c1c")

    # --- Panel A: Sun-Like Star Glare ---
    ax1.plot(lam_um, y_sun, color="#0f172a", lw=2.6, label="1.0 M☉ Sun-Like Host Star")
    ax1.plot(lam_um, y_twin_impostor, "--", color="#d97706", lw=2.3, label="Impostor: Twin MS Pair (0.75 + 0.75 = 1.5 M☉)")
    ax1.plot(lam_um, y_single_impostor, ":", color="#dc2626", lw=1.9, label="Impostor: Single MS Star (1.5 M☉)")
    ax1.fill_between(lam_um, y_twin_impostor, y_sun, where=(y_sun > y_twin_impostor), color="#cbd5e1", alpha=0.50)

    ax1.annotate(
        "BLIND SPOT:\nTwin MS pair hides\nunder Sun-like glare!\n(Looks like fake 1.5 M☉ NS)",
        xy=(0.55, 5.2e-10),
        xytext=(0.18, 2.0e-13),
        fontsize=8.6,
        fontweight="bold",
        color="#92400e",
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#fffbeb", "edgecolor": "#f59e0b", "lw": 1.2},
        arrowprops={"arrowstyle": "->", "color": "#d97706", "lw": 1.6, "connectionstyle": "arc3,rad=0.18"},
    )

    ax1.set_title("A. The Classic Problem: Solar-Type Host Glare (200 pc)", fontsize=10.8, fontweight="bold")
    ax1.set_xlabel("Wavelength $\\lambda$ [$\\mu$m]", fontsize=10.0)
    ax1.set_ylabel("Apparent Brightness $\\lambda F_\\lambda$ [erg s$^{-1}$ cm$^{-2}$]", fontsize=10.0)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.14, 4.9)
    ax1.set_ylim(2e-16, 3.5e-8)
    ax1.xaxis.set_major_locator(FixedLocator([0.15, 0.3, 0.5, 1.0, 2.2, 4.6]))
    ax1.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax1.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=8.0, framealpha=0.95)

    # --- Panel B: Faint-Host Darkrooms ---
    ax2.plot(lam_um, y_twin_impostor, "--", color="#d97706", lw=2.4, zorder=5, label="Impostor: Twin MS Pair (0.75 + 0.75 = 1.5 M☉)")
    ax2.plot(lam_um, y_sdb, color="#7c3aed", lw=2.3, label="Hot Subdwarf Host (0.45 M☉, UV-bright)")
    ax2.plot(lam_um, y_mdwarf, color="#dc2626", lw=2.3, label="Low-Mass M-Dwarf Host (0.35 M☉)")
    ax2.plot(lam_um, y_wd, color="#2563eb", lw=2.3, label="White Dwarf Host (0.60 M☉)")

    ax2.annotate(
        "UNMASKED BY 30×–10,000×!\nAny twin MS impostor blazes\nfar brighter than M dwarfs\nand WDs, and flares in IR\nabove Hot Subdwarfs",
        xy=(1.35, 3.0e-10),
        xytext=(1.05, 4.5e-15),
        fontsize=8.4,
        fontweight="bold",
        color="#14532d",
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#f0fdf4", "edgecolor": "#16a34a", "lw": 1.2},
        arrowprops={"arrowstyle": "->", "color": "#16a34a", "lw": 1.6, "connectionstyle": "arc3,rad=-0.14"},
    )

    ax2.set_title("B. Our Solution: Faint-Host \"Astrophysical Darkrooms\" (200 pc)", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Wavelength $\\lambda$ [$\\mu$m]", fontsize=10.0)
    ax2.set_xscale("log")
    ax2.set_xlim(0.14, 4.9)
    ax2.xaxis.set_major_locator(FixedLocator([0.15, 0.3, 0.5, 1.0, 2.2, 4.6]))
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax2.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="lower left", fontsize=7.9, framealpha=0.95)

    fig.suptitle("Why Faint Hosts Revolutionize the Hunt for Dormant Neutron Stars & Mass-Gap Black Holes", fontsize=12.4, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "readme_darkroom_concept.png")
    plt.close(fig)


def make_pipeline_architecture_graphic() -> None:
    """Render clean visual infographic of the 6-phase discovery pipeline, surveys, and survivor counts."""
    fig, ax = plt.subplots(figsize=(15.2, 8.2), dpi=200)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # Title banner
    ax.text(50, 96.4, "Track A Six-Phase Vetting Pipeline: From 5.94 Million Gaia DR4 Orbits to 45 Clean Dark-Remnant Candidates",
            ha="center", va="center", fontsize=12.6, fontweight="bold", color="#0f172a")
    ax.text(50, 92.6, "Calibration-First Architecture  ·  10/10 Ground-Truth Benchmarks Verified Before Unblinding  ·  24 Automated pytest Checks",
            ha="center", va="center", fontsize=9.4, color="#475569")

    def draw_box(x: float, y: float, w: float, h: float, title: str, body: str, badge: str, bg: str, border: str, badge_bg: str) -> None:
        rect = patches.FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.45,rounding_size=1.5",
            facecolor=bg, edgecolor=border, linewidth=1.8, zorder=3,
        )
        ax.add_patch(rect)
        # Clean header divider line
        ax.plot([x + 0.5, x + w - 0.5], [y + h - 5.2, y + h - 5.2], color=border, lw=0.8, alpha=0.45, zorder=4)
        # Badge pill strictly on right side with plenty of clearance
        bw = 8.4
        pill = patches.FancyBboxPatch(
            (x + w - bw - 0.8, y + h - 4.3), bw, 3.2,
            boxstyle="round,pad=0.2,rounding_size=0.9",
            facecolor=badge_bg, edgecolor="none", zorder=4,
        )
        ax.add_patch(pill)
        ax.text(x + w - bw / 2.0 - 0.8, y + h - 2.7, badge, ha="center", va="center", fontsize=7.8, fontweight="bold", color="white", zorder=5)
        ax.text(x + 1.1, y + h - 2.7, title, ha="left", va="center", fontsize=9.0, fontweight="bold", color="#0f172a", zorder=5)
        ax.text(x + 1.1, y + h - 6.7, body, ha="left", va="top", fontsize=8.0, color="#334155", linespacing=1.42, zorder=5)

    def draw_arrow(x1: float, y1: float, x2: float, y2: float) -> None:
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops={"arrowstyle": "-|>,head_length=0.8,head_width=0.48", "color": "#475569", "lw": 2.2},
            zorder=2,
        )

    # Top foundation bar: Phase 0 Calibration Lock (2 clean wrapped lines!)
    p0_box = patches.FancyBboxPatch((2.0, 76.5), 96.0, 12.2, boxstyle="round,pad=0.45,rounding_size=1.5",
                                    facecolor="#f0fdf4", edgecolor="#16a34a", linewidth=1.8, zorder=3)
    ax.add_patch(p0_box)
    ax.text(50.0, 86.2, "PHASE 0 · Pre-Registered 10-Star Ground-Truth Calibration Suite (Locked Before Unblinding New Candidates)",
            ha="center", va="center", fontsize=9.8, fontweight="bold", color="#14532d", zorder=5)
    ax.text(50.0, 82.2,
            "6 Positive Controls (All Recovered):  Gaia BH21 (He-WD)  ·  Gaia BH6 & BH10 (sdB + X-ray)  ·  Gaia BH11 (bootstrap)  ·  Gaia BH4 (SB1/ellipsoidal)  ·  5476577876477650944 (NS-mass)",
            ha="center", va="center", fontsize=8.0, color="#166534", zorder=5)
    ax.text(50.0, 78.8,
            "4 Published Impostors (All Rejected):  2143673707068703744 (multimodal)  ·  HIP 15429 (Be-star SED)  ·  4254464831022874240 (RVS mismatch)  ·  5606657871648966016 (eclipse)",
            ha="center", va="center", fontsize=8.0, color="#991b1b", zorder=5)

    # Row 1: Phase 1 -> Phase 2 -> Phase 3
    draw_box(2.0, 47.0, 29.5, 24.5,
             "PHASE 1 · ADQL Mining",
             "• ESA Gaia DR4 TAP server-side cuts\n"
             "• Zero-point parallax bias + TUWE < 2.5\n"
             "• Faint-host CMD boxes (WD, sdB, M)\n"
             "• Zero-light dark mass M2 ≥ 1.20 M☉\n"
             "• 5,942,108 → 17,172 → 861 → 116 novel",
             "116 Novel", "#eff6ff", "#2563eb", "#2563eb")

    draw_box(35.25, 47.0, 29.5, 24.5,
             "PHASE 2 · JAX Bootstrap",
             "• 9,932 raw Gaia DR4 FOV transits\n"
             "• 500× blind 1,600-freq JAX + 3D zoom\n"
             "• Window-function PDC scan-angle test\n"
             "• 2.5\" crowded-neighbor blend check\n"
             "• Eliminated 51/116 spurious orbits",
             "65 Clean", "#ecfeff", "#0891b2", "#0891b2")

    draw_box(68.5, 47.0, 29.5, 24.5,
             "PHASE 3 · 15-Band SED",
             "• GALEX + Gaia + PS1 + SkyMapper\n"
             "  + 2MASS + WISE + Bédard+20 WD grid\n"
             "• Full (ϖ, P, a0) covariance + M1(ϖ)\n"
             "• Single & Twin-MS (Δm + σ) exclusion\n"
             "• Caught 3 IR composites + 3 M2 drops",
             "59 Dark", "#f5f3ff", "#7c3aed", "#7c3aed")

    draw_arrow(32.1, 59.2, 34.6, 59.2)
    draw_arrow(65.35, 59.2, 67.85, 59.2)

    # Connector from Phase 3 down to Phase 4
    ax.plot([83.25, 83.25, 16.75, 16.75], [46.3, 41.2, 41.2, 36.8], color="#475569", lw=2.2, zorder=2)
    ax.annotate("", xy=(16.75, 36.0), xytext=(16.75, 37.5),
                arrowprops={"arrowstyle": "-|>,head_length=0.8,head_width=0.48", "color": "#475569", "lw": 2.2}, zorder=2)
    ax.text(50.0, 41.2, "59 SED-Clean Faint-Host Candidates Enter Multi-Domain Time-Series & RVS Gate",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color="#0f172a",
            bbox={"boxstyle": "round,pad=0.32", "facecolor": "white", "edgecolor": "#cbd5e1", "lw": 1.0}, zorder=6)

    # Row 2: Phase 4 -> Phase 5 -> Phase 6
    draw_box(2.0, 11.2, 29.5, 24.5,
             "PHASE 4 · Multi-Domain",
             "• 1,200 single-epoch Gaia RVS RVs\n"
             "• Rubin LSST (Pitt-Google BQ & Fink)\n"
             "• ZTF (ALeRCE) + MAST TESS sectors\n"
             "• Swift / eROSITA / XMM / Chandra / ATNF\n"
             "• Unmasked all 5 faint-RVS SB1 spikes",
             "54 Final", "#fff7ed", "#ea580c", "#ea580c")

    draw_box(35.25, 11.2, 29.5, 24.5,
             "PHASE 5 · AI & Novelty",
             "• 64 six-panel diagnostic PNG sheets\n"
             "• Gaia DR3 NSS + SIMBAD + VizieR\n"
             "  → 48/54 (88.9%) NEW in Gaia DR4!\n"
             "• 10/10 calibrated gemini-decision-1\n"
             "• 5 Gold · 28 Silver · 21 Uncertain",
             "48 New DR4", "#fefce8", "#ca8a04", "#ca8a04")

    draw_box(68.5, 11.2, 29.5, 24.5,
             "PHASE 6 · Catalog & Paper",
             "• IVOA FITS, VOTable, CSV, Parquet\n"
             "• K1 (6–68 km/s) & a2 Rømer delays\n"
             "• Overleaf PDF (0 errors, 0 warnings)\n"
             "• OJAp & RNAAS AI-policy compliant\n"
             "• 10/10 PDFs citation-checked",
             "Complete", "#f0fdf4", "#15803d", "#15803d")

    draw_arrow(32.1, 23.4, 34.6, 23.4)
    draw_arrow(65.35, 23.4, 67.85, 23.4)

    # Bottom footer summary strip (2 clean centered lines!)
    footer = patches.FancyBboxPatch((2.0, 1.2), 96.0, 7.2, boxstyle="round,pad=0.35,rounding_size=1.2",
                                    facecolor="#f8fafc", edgecolor="#94a3b8", linewidth=1.2, zorder=3)
    ax.add_patch(footer)
    ax.text(50.0, 6.0,
            "Final Vetted Sample (54 Systems):   36 Low-Mass M Dwarfs (5 Gold, 19 Silver, 12 Uncertain)   ·   "
            "11 White Dwarfs (8 Silver*, 3 Uncertain)   ·   7 Hot Subdwarfs sdB (1 Silver, 6 Uncertain; 7× expansion)",
            ha="center", va="center", fontsize=8.0, fontweight="bold", color="#1e293b", zorder=5)
    ax.text(50.0, 2.9,
            "*All super-Chandrasekhar WD-host candidates are explicitly capped at Silver because a tight double-WD inner binary remains a viable dark alternative pending RV/UV/pulsar follow-up.",
            ha="center", va="center", fontsize=7.6, style="italic", color="#475569", zorder=5)

    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    fig.savefig(FIG_DIR / "readme_pipeline_architecture.png")
    plt.close(fig)


if __name__ == "__main__":
    make_darkroom_concept_graphic()
    make_pipeline_architecture_graphic()
    print("Generated readme_darkroom_concept.png and readme_pipeline_architecture.png!")
