"""Generate 2-panel archival spectroscopic confirmation plot for PG 0812+482 (Rank #28 Silver sdB)
and Gaia DR4 887357148346358656 (Rank #27 Silver M_dwarf) phase-folded on their fixed Gaia DR4 astrometric orbits.
"""

from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dark_remnants.timedomain.vetting import solve_kepler_numpy

ROOT = Path(__file__).resolve().parents[1]
MJD_REF_2017_5 = 57936.375


def predict_unit_rv(mjd: np.ndarray, p_d: float, ecc: float, t0_rel_d: float, omega_deg: float) -> np.ndarray:
    t0_mjd = MJD_REF_2017_5 + t0_rel_d
    m_anom = 2.0 * np.pi * (mjd - t0_mjd) / p_d
    e_anom = solve_kepler_numpy(m_anom, ecc)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + ecc) * np.sin(0.5 * e_anom), np.sqrt(1.0 - ecc) * np.cos(0.5 * e_anom))
    om = np.deg2rad(omega_deg)
    return np.cos(nu + om) + ecc * np.cos(om)


def main() -> None:
    hits = pd.read_parquet(ROOT / "data" / "phase7_archival_spectra_hits.parquet")
    cat = pd.read_csv(ROOT / "results" / "gaia_dr4_dark_remnants_catalog.csv").set_index("source_id")
    p5 = pd.read_parquet(ROOT / "data" / "phase5_triage_catalog.parquet").set_index("source_id")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), dpi=180)
    ph_grid = np.linspace(0.0, 1.0, 300)

    # Panel A: PG 0812+482 (931348922106072704)
    sid1 = 931348922106072704
    cr1, pr1 = cat.loc[sid1], p5.loc[sid1]
    p1, e1, t0_1, om1, k1_1 = float(pr1["period"]), float(pr1["eccentricity"]), float(pr1["t_periastron"]), float(pr1["arg_periastron"]), float(cr1["k1_pred_kms"])
    sub1 = hits[(hits["source_id"] == sid1) & (hits["archive"].isin(["LAMOST_DR7_LRS", "SDSS-V_DR19", "SDSS_SpecObjAll"])) & np.isfinite(hits["rv_kms"])].copy()
    sub1 = sub1.sort_values("obs_mjd").drop_duplicates(subset=["archive", "obs_mjd"])
    mjd1 = sub1["obs_mjd"].to_numpy(dtype=float)
    rv1 = sub1["rv_kms"].to_numpy(dtype=float)
    rve1 = np.hypot(sub1["rv_err_kms"].to_numpy(dtype=float), 3.0)
    u1 = predict_unit_rv(mjd1, p1, e1, t0_1, om1)
    w1 = 1.0 / (rve1**2)
    gam1 = float(np.sum(w1 * (rv1 - k1_1 * u1)) / np.sum(w1))
    ph1 = ((mjd1 - (MJD_REF_2017_5 + t0_1)) / p1) % 1.0

    e_g1 = solve_kepler_numpy(2.0 * np.pi * ph_grid, e1)
    nu_g1 = 2.0 * np.arctan2(np.sqrt(1.0 + e1) * np.sin(0.5 * e_g1), np.sqrt(1.0 - e1) * np.cos(0.5 * e_g1))
    rv_g1 = gam1 + k1_1 * (np.cos(nu_g1 + np.deg2rad(om1)) + e1 * np.cos(np.deg2rad(om1)))
    ax1.plot(ph_grid, rv_g1, "-", color="#dc2626", lw=2.0, label=f"Fixed Gaia DR4 Orbit ($K_{{1,\\mathrm{{pred}}}}={k1_1:.1f}$ km/s)")
    ax1.axhline(gam1, color="#94a3b8", ls=":", lw=1.0)

    styles1 = {
        "LAMOST_DR7_LRS": ("o", "#2563eb", "LAMOST DR7 LRS (n=3, SNR 21–84)"),
        "SDSS_SpecObjAll": ("s", "#16a34a", "SDSS-I Optical (n=1, SNR 58)"),
        "SDSS-V_DR19": ("D", "#7c3aed", "SDSS-V MWM BOSS (n=13; log g=5.59)"),
    }
    for arc, (mk, col, lbl) in styles1.items():
        m = sub1["archive"] == arc
        if m.any():
            ax1.errorbar(ph1[m], rv1[m], yerr=rve1[m], fmt=mk, color=col, markersize=5.8, capsize=2.5, alpha=0.88, label=lbl)
    ax1.set_xlabel(f"Gaia DR4 Orbital Phase ($P = {p1:.2f}$ d, $e = {e1:.3f}$)", fontsize=10.0)
    ax1.set_ylabel("Archival Radial Velocity [km s$^{-1}$]", fontsize=10.0)
    ax1.set_title("PG 0812+482 (Rank #28 Silver sdB; $M_2 = 1.43\\,M_\\odot$)\n$K_{1,\\mathrm{RV}} = 18.3 \\pm 2.1$ vs. $17.1$ km/s ($\\Delta\\chi^2 = +72.9$)", fontsize=10.0, fontweight="bold")
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.92)

    # Panel B: 887357148346358656 (Rank #27 Silver M_dwarf)
    sid2 = 887357148346358656
    cr2, pr2 = cat.loc[sid2], p5.loc[sid2]
    p2, e2, t0_2, om2, k1_2 = float(pr2["period"]), float(pr2["eccentricity"]), float(pr2["t_periastron"]), float(pr2["arg_periastron"]), float(cr2["k1_pred_kms"])
    sub2 = hits[(hits["source_id"] == sid2) & (hits["archive"] == "LAMOST_DR7_LRS") & np.isfinite(hits["rv_kms"])].copy()
    sub2 = sub2.sort_values("obs_mjd").drop_duplicates(subset=["obs_mjd"])
    mjd2 = sub2["obs_mjd"].to_numpy(dtype=float)
    rv2 = sub2["rv_kms"].to_numpy(dtype=float)
    rve2 = np.hypot(sub2["rv_err_kms"].to_numpy(dtype=float), 3.0)
    u2 = predict_unit_rv(mjd2, p2, e2, t0_2, om2)
    w2 = 1.0 / (rve2**2)
    gam2 = float(np.sum(w2 * (rv2 - k1_2 * u2)) / np.sum(w2))
    ph2 = ((mjd2 - (MJD_REF_2017_5 + t0_2)) / p2) % 1.0

    e_g2 = solve_kepler_numpy(2.0 * np.pi * ph_grid, e2)
    nu_g2 = 2.0 * np.arctan2(np.sqrt(1.0 + e2) * np.sin(0.5 * e_g2), np.sqrt(1.0 - e2) * np.cos(0.5 * e_g2))
    rv_g2 = gam2 + k1_2 * (np.cos(nu_g2 + np.deg2rad(om2)) + e2 * np.cos(np.deg2rad(om2)))
    ax2.plot(ph_grid, rv_g2, "-", color="#dc2626", lw=2.0, label=f"Fixed Gaia DR4 Orbit ($K_{{1,\\mathrm{{pred}}}}={k1_2:.1f}$ km/s)")
    ax2.axhline(gam2, color="#94a3b8", ls=":", lw=1.0)
    ax2.errorbar(ph2, rv2, yerr=rve2, fmt="o", color="#2563eb", markersize=6.8, capsize=3.0, label="LAMOST DR7 LRS (n=4, 2012–2016)")
    ax2.set_xlabel(f"Gaia DR4 Orbital Phase ($P = {p2:.2f}$ d, $e = {e2:.3f}$)", fontsize=10.0)
    ax2.set_ylabel("Archival Radial Velocity [km s$^{-1}$]", fontsize=10.0)
    ax2.set_title("Gaia DR4 887357148346358656 (Rank #27 Silver M Dwarf; $M_2 = 1.43\\,M_\\odot$)\n$K_{1,\\mathrm{RV}} = 38.5 \\pm 8.0$ vs. $32.7$ km/s ($\\Delta\\chi^2 = +22.4$)", fontsize=10.0, fontweight="bold")
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    fig.tight_layout()
    out_path = ROOT / "figures" / "phase7_archival_rv_confirmation.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
