"""Phase 8b: Generate 2'x2' Optical Finder Charts with Gaia DR4 Blind-Offset Reference Stars
for the Top 12 Priority Faint-Host Dark-Remnant Targets.

Fetches calibrated optical FITS cutouts (Pan-STARRS DR1 i-band / DESI Legacy DR10 i-band /
DSS2 Red fallback) via CDS Aladin HiPS2FITS and queries Gaia DR4 nearby bright offset stars
within 55" (propagated to J2027.5) for blind slit acquisition on 8-10m spectrographs.
"""

from __future__ import annotations

import io
from pathlib import Path
import time
import urllib.parse
import urllib.request
import warnings

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FINDER_DIR = FIG_DIR / "finder_charts"
FINDER_DIR.mkdir(parents=True, exist_ok=True)

TOP12_SIDS = [
    3529448096281322368,  # #1 Gold M dwarf (2.71 Msun)
    5476577876477650944,  # #2 Gold M dwarf (Gaia-BHOI-099, 2.68 Msun)
    900892175138865280,   # #3 Gold M dwarf (e=0.78, 2.48 Msun)
    2820326936759269760,  # #4 Gold M dwarf (2.01 Msun)
    3953192181044704896,  # #5 Gold M dwarf (1.99 Msun)
    6480059498710590208,  # #6 Silver WD (1.90 Msun, e=0.52)
    3985781052856829440,  # #7 Silver DA WD (SDSS J1039+1739, 151 pc, 1.73 Msun)
    4653340226178841600,  # #8 Silver M dwarf (P=109 d, K1=50.6 km/s)
    2909342818326298112,  # #9 Silver WD (GALEX J0600-2930, 83.4 pc, 1.57 Msun)
    4480561186576873856,  # #10 Silver DA WD (120 pc, P=245.7 d, log g=8.57)
    4431057530958213504,  # #14 Silver M dwarf (G=15.19, P=18.0 d rapid sprint)
    931348922106072704,   # #28 Silver sdB (PG 0812+482, RV & log g confirmed)
]


def fetch_hips_cutout(ra_deg: float, dec_deg: float, fov_arcmin: float = 2.0, pix: int = 240) -> tuple[np.ndarray, WCS, str]:
    """Fetch a 2'x2' FITS cutout (N up, E left) from CDS Aladin HiPS2FITS with deep survey priority."""
    surveys: list[tuple[str, str]] = []
    if dec_deg > -29.5:
        surveys.append(("CDS/P/PanSTARRS/DR1/i", "Pan-STARRS1 i"))
    surveys.append(("CDS/P/DESI-Legacy-Surveys/DR10/i", "Legacy Survey DR10 i"))
    surveys.append(("CDS/P/DSS2/red", "DSS2 Red"))

    fov_deg = fov_arcmin / 60.0
    for hips_id, label in surveys:
        params = urllib.parse.urlencode(
            {
                "hips": hips_id,
                "width": pix,
                "height": pix,
                "fov": f"{fov_deg:.6f}",
                "projection": "TAN",
                "coordsys": "icrs",
                "ra": f"{ra_deg:.6f}",
                "dec": f"{dec_deg:.6f}",
                "format": "fits",
            }
        )
        url = f"https://alasky.cds.unistra.fr/hips-image-services/hips2fits?{params}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-dark-remnants/1.1"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                raw = resp.read()
            with fits.open(io.BytesIO(raw)) as hdul:
                data = np.asarray(hdul[0].data, dtype=float)
                if data.ndim == 3:
                    data = data[0]
                wcs = WCS(hdul[0].header).celestial
            finite_frac = float(np.mean(np.isfinite(data)))
            # Verify cutout has real signal (not blank / all-NaN / footprint edge)
            if finite_frac > 0.92 and np.nanstd(data) > 1e-6:
                med_val = np.nanmedian(data)
                data = np.where(np.isfinite(data), data, med_val)
                return data, wcs, label
        except Exception as exc:
            print(f"    [warn] {label} failed for ({ra_deg:.3f}, {dec_deg:.3f}): {exc}")
            time.sleep(0.3)

    raise RuntimeError(f"All HiPS2FITS surveys failed for ({ra_deg}, {dec_deg})")


def query_vizier_gaia_neighbors(ra27: float, dec27: float, sid: int) -> pd.DataFrame:
    """Fast cone query for nearby bright Gaia stars (within 54\") via Harvard CfA VizieR + GAVO DR3 fallback."""
    # Primary: Harvard CfA VizieR ASU-TSV (zero-502 US mirror)
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    params = {
        "-source": "I/355/gaiadr3",
        "-c": f"{ra27:.6f} {dec27:+.6f}",
        "-c.rs": "54",
        "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag",
        "-out.max": "50",
        "Gmag": "<17.5",
    }
    try:
        resp = requests.get(url, params=params, timeout=20)
        resp.raise_for_status()
        lines = [ln for ln in resp.text.splitlines() if ln.strip() and not ln.startswith("#")]
        if len(lines) >= 3:
            # ASU-TSV has header, units, dashes, then data rows
            tsv_str = "\n".join([lines[0]] + lines[3:])
            df_nb = pd.read_csv(io.StringIO(tsv_str), sep="\t")
            df_nb = df_nb.rename(
                columns={
                    "Source": "source_id",
                    "RA_ICRS": "ra",
                    "DE_ICRS": "dec",
                    "pmRA": "pmra",
                    "pmDE": "pmdec",
                    "Gmag": "phot_g_mean_mag",
                }
            )
            df_nb["source_id"] = pd.to_numeric(df_nb["source_id"], errors="coerce")
            df_nb = df_nb.dropna(subset=["source_id", "ra", "dec", "phot_g_mean_mag"]).copy()
            df_nb["source_id"] = df_nb["source_id"].astype(np.int64)
            df_nb = df_nb[df_nb["source_id"] != sid].copy()
            return df_nb
    except Exception as exc:
        print(f"    [warn] CfA VizieR failed ({exc}); trying GAVO Heidelberg TAP...")

    # Fallback: GAVO Heidelberg TAP (gaia.dr3lite)
    adql = (
        "SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag "
        "FROM gaia.dr3lite "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra27:.6f}, {dec27:.6f}, 0.015)) "
        "AND phot_g_mean_mag < 17.5 "
        "ORDER BY phot_g_mean_mag ASC"
    )
    resp = requests.post(
        "https://dc.g-vo.org/tap/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=25,
    )
    resp.raise_for_status()
    df_nb = pd.read_csv(io.StringIO(resp.text))
    if len(df_nb) > 0:
        df_nb = df_nb[df_nb["source_id"].astype(np.int64) != sid].copy()
    return df_nb


def query_offset_stars(df_top: pd.DataFrame) -> pd.DataFrame:
    """Query Gaia nearby bright offset stars (8\"-52\") via fast VizieR TAP for all 12 priority targets."""
    cache_path = DATA_DIR / "phase8_finder_offset_stars.parquet"
    if cache_path.exists():
        cached = pd.read_parquet(cache_path)
        if set(TOP12_SIDS).issubset(set(cached["target_source_id"].unique())):
            print(f"Loaded cached offset stars from {cache_path} ({len(cached)} rows)")
            return cached

    all_rows = []
    for _, row in df_top.iterrows():
        sid = int(row["source_id"])
        ra27 = float(row["ra_j2027_5_deg"])
        dec27 = float(row["dec_j2027_5_deg"])
        df_nb = query_vizier_gaia_neighbors(ra27, dec27, sid)
        cos_d = max(np.cos(np.deg2rad(dec27)), 1e-6)
        cand_list = []
        for _, nb in df_nb.iterrows():
            pmra_nb = float(nb["pmra"]) if pd.notna(nb["pmra"]) else 0.0
            pmdec_nb = float(nb["pmdec"]) if pd.notna(nb["pmdec"]) else 0.0
            # Gaia DR3 ICRS epoch is J2016.0 -> propagate +11.5 yr to J2027.5
            ra_nb27 = (float(nb["ra"]) + (pmra_nb * 11.5) / (3_600_000.0 * cos_d)) % 360.0
            dec_nb27 = float(nb["dec"]) + (pmdec_nb * 11.5) / 3_600_000.0
            # Offset from Offset Star -> Target in arcseconds (+East, +North)
            dra_e_arcsec = ((ra27 - ra_nb27 + 180.0) % 360.0 - 180.0) * 3600.0 * cos_d
            ddec_n_arcsec = (dec27 - dec_nb27) * 3600.0
            sep_arcsec = float(np.hypot(dra_e_arcsec, ddec_n_arcsec))
            if 8.0 <= sep_arcsec <= 52.0:
                cand_list.append(
                    {
                        "target_source_id": sid,
                        "offset_source_id": int(nb["source_id"]),
                        "offset_ra_2027_5_deg": round(ra_nb27, 6),
                        "offset_dec_2027_5_deg": round(dec_nb27, 6),
                        "offset_g_mag": round(float(nb["phot_g_mean_mag"]), 2),
                        "sep_arcsec": round(sep_arcsec, 2),
                        "dra_east_to_target_arcsec": round(dra_e_arcsec, 2),
                        "ddec_north_to_target_arcsec": round(ddec_n_arcsec, 2),
                    }
                )
        # Prefer bright, non-saturated stars (G in 11.5..16.5) closest to 15-40 arcsec
        cand_df = pd.DataFrame(cand_list)
        if len(cand_df) > 0:
            cand_df["score"] = (
                np.where((cand_df["offset_g_mag"] >= 11.5) & (cand_df["offset_g_mag"] <= 16.5), 0.0, 5.0)
                + 0.4 * np.abs(cand_df["offset_g_mag"] - 14.0)
                + 0.03 * np.abs(cand_df["sep_arcsec"] - 25.0)
            )
            cand_df = cand_df.sort_values("score").head(2).drop(columns=["score"])
            cand_df["offset_label"] = [f"S{i + 1}" for i in range(len(cand_df))]
            all_rows.append(cand_df)
        print(f"  Offset stars for #{int(row['catalog_rank'])} {sid}: {len(cand_df)} selected")
        time.sleep(0.15)

    out_df = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()
    out_df.to_parquet(cache_path, index=False)
    out_df.to_csv(RESULTS_DIR / "followup_top12_offset_stars.csv", index=False)
    print(f"Saved offset stars -> {cache_path} and results/followup_top12_offset_stars.csv")
    return out_df


def stretch_image(img: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Asinh-like robust astronomical stretch for inverted grayscale finder chart."""
    p10, p50, p995 = np.percentile(img, [10.0, 50.0, 99.5])
    mad = float(np.median(np.abs(img - p50))) * 1.4826 + 1e-9
    vmin = p50 - 1.5 * mad
    vmax = max(p995, p50 + 18.0 * mad)
    norm = np.clip((img - vmin) / max(vmax - vmin, 1e-9), 0.0, 1.0)
    stretched = np.arcsinh(6.0 * norm) / np.arcsinh(6.0)
    return stretched, 0.0, 1.0


def draw_finder_on_axis(
    ax: plt.Axes,
    img: np.ndarray,
    wcs: WCS,
    survey_label: str,
    row: pd.Series,
    offsets: pd.DataFrame,
    compact: bool = False,
) -> None:
    """Render an observer-ready inverted-grayscale 2'x2' finder chart onto ax."""
    stretched, vmin, vmax = stretch_image(img)
    ny, nx = img.shape
    ax.imshow(stretched, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax, interpolation="nearest")

    # Target pixel position at J2027.5
    ra27, dec27 = float(row["ra_j2027_5_deg"]), float(row["dec_j2027_5_deg"])
    tx, ty = wcs.world_to_pixel_values(ra27, dec27)

    # Open crosshair reticle (gap in center so faint star stays fully visible!)
    gap, arm = (7.0, 19.0) if not compact else (6.0, 15.0)
    lw = 1.6 if not compact else 1.2
    ax.plot([tx - arm, tx - gap], [ty, ty], color="#dc2626", lw=lw)
    ax.plot([tx + gap, tx + arm], [ty, ty], color="#dc2626", lw=lw)
    ax.plot([tx, tx], [ty - arm, ty - gap], color="#dc2626", lw=lw)
    ax.plot([tx, tx], [ty + gap, ty + arm], color="#dc2626", lw=lw)

    # Offset stars S1, S2
    for _, ob in offsets.iterrows():
        ox, oy = wcs.world_to_pixel_values(float(ob["offset_ra_2027_5_deg"]), float(ob["offset_dec_2027_5_deg"]))
        if 4 <= ox <= nx - 4 and 4 <= oy <= ny - 4:
            circ = plt.Circle((ox, oy), radius=8.5 if not compact else 7.0, fill=False, ec="#2563eb", lw=1.4)
            ax.add_patch(circ)
            ax.text(
                ox + 9.5, oy + 4.5, f"{ob['offset_label']} (G={ob['offset_g_mag']:.1f})",
                color="#1d4ed8", fontsize=7.6 if not compact else 6.0, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#93c5fd", alpha=0.82),
            )

    # 30" scale bar at bottom-left (pix scale = 0.5"/px -> 60 px = 30")
    pix_scale = 120.0 / float(nx)  # arcsec / px for 2' FOV
    bar_px = 30.0 / pix_scale
    bx0, by0 = 14.0, 14.0
    ax.plot([bx0, bx0 + bar_px], [by0, by0], color="#111827", lw=2.4)
    ax.plot([bx0, bx0 + bar_px], [by0, by0], color="#ffffff", lw=1.0)
    ax.text(
        bx0 + 0.5 * bar_px, by0 + 5.5, '30"', color="#111827", ha="center", va="bottom",
        fontsize=7.8 if not compact else 6.3, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8),
    )

    # N-up / E-left compass at top-right
    cx, cy = nx - 18.0, ny - 26.0
    clen = 15.0 if not compact else 12.0
    ax.annotate("", xy=(cx, cy + clen), xytext=(cx, cy), arrowprops=dict(arrowstyle="->", color="#111827", lw=1.3))
    ax.annotate("", xy=(cx - clen, cy), xytext=(cx, cy), arrowprops=dict(arrowstyle="->", color="#111827", lw=1.3))
    ax.text(cx, cy + clen + 2.0, "N", ha="center", va="bottom", fontsize=7.2 if not compact else 5.8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.75))
    ax.text(cx - clen - 2.0, cy, "E", ha="right", va="center", fontsize=7.2 if not compact else 5.8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.75))

    # Survey badge at top-left
    ax.text(
        6.0, ny - 7.0, survey_label, ha="left", va="top",
        fontsize=7.4 if not compact else 6.0, fontweight="bold", color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cbd5e1", alpha=0.88),
    )

    ax.set_xlim(0, nx - 1)
    ax.set_ylim(0, ny - 1)
    ax.set_xticks([])
    ax.set_yticks([])

    if compact:
        tier_col = "#b45309" if row["final_catalog_tier"] == "Gold" else "#1e3a8a"
        ax.set_title(
            f"#{int(row['catalog_rank'])} {row['target_label']} ({row['cohort']})\n"
            f"G={row['phot_g_mag']:.2f} | {row['ra_j2027_5_hms']} {row['dec_j2027_5_dms']}",
            fontsize=7.5, fontweight="bold", color=tier_col, pad=3.5,
        )
    else:
        # Detailed header & offset footer for standalone observer finder chart
        ax.set_title(
            f"Rank #{int(row['catalog_rank'])} — {row['target_label']} ({row['final_catalog_tier']} {row['cohort']}; $M_2 = {row['m2_med_msun']:.2f}\\,M_\\odot$)\n"
            f"J2027.5: {row['ra_j2027_5_hms']}  {row['dec_j2027_5_dms']}  |  G = {row['phot_g_mag']:.2f}  |  pm = ({row['pmra_masyr']:+.1f}, {row['pmdec_masyr']:+.1f}) mas/yr",
            fontsize=9.4, fontweight="bold", pad=8.0,
        )
        lines = [
            f"Gaia DR4 {int(row['source_id'])} | P={row['period_d']:.1f} d, e={row['eccentricity']:.2f}, K1={row['k1_pred_kms']:.1f} km/s | Best: N({row['best_months_maunakea']}) / S({row['best_months_paranal']})",
            f"Next RV Extrema (2027+): {row['next_rv_ext_a_ut']} / {row['next_rv_ext_b_ut']} (±{row['ephem_err_quad_eff_2027_d']:.0f} d) | Inst: {row['recommended_instrument']} (~{int(row['est_exp_min_per_epoch'])} min)",
        ]
        for _, ob in offsets.iterrows():
            lines.append(
                f"Blind Offset {ob['offset_label']} (G={ob['offset_g_mag']:.2f}, sep={ob['sep_arcsec']:.1f}\") -> Target: "
                f"dRA(E) = {ob['dra_east_to_target_arcsec']:+.2f}\", dDec(N) = {ob['ddec_north_to_target_arcsec']:+.2f}\""
            )
        ax.set_xlabel("\n".join(lines), fontsize=8.0, labelpad=8.0)


def main() -> None:
    df_all = pd.read_csv(RESULTS_DIR / "followup_2027_ephemerides_all54.csv")
    df_top = df_all[df_all["source_id"].isin(TOP12_SIDS)].copy()
    order_map = {s: i for i, s in enumerate(TOP12_SIDS)}
    df_top["ord"] = df_top["source_id"].map(order_map)
    df_top = df_top.sort_values("ord").drop(columns=["ord"]).reset_index(drop=True)

    offsets_all = query_offset_stars(df_top)

    mosaic_fig, mosaic_axes = plt.subplots(3, 4, figsize=(16.0, 12.2), dpi=170)
    for ax_m, (_, row) in zip(mosaic_axes.ravel(), df_top.iterrows()):
        sid = int(row["source_id"])
        ra27, dec27 = float(row["ra_j2027_5_deg"]), float(row["dec_j2027_5_deg"])
        print(f"Fetching 2'x2' optical cutout for #{int(row['catalog_rank'])} {row['target_label']}...")
        img, wcs, surv = fetch_hips_cutout(ra27, dec27, fov_arcmin=2.0, pix=240)
        off_sub = offsets_all[offsets_all["target_source_id"] == sid].copy()

        # Save standalone high-res observer finder chart
        fig_s, ax_s = plt.subplots(figsize=(6.8, 7.6), dpi=180)
        draw_finder_on_axis(ax_s, img, wcs, surv, row, off_sub, compact=False)
        fig_s.tight_layout()
        out_single = FINDER_DIR / f"finder_{sid}.png"
        fig_s.savefig(out_single, bbox_inches="tight")
        plt.close(fig_s)

        # Draw panel onto 12-panel mosaic
        draw_finder_on_axis(ax_m, img, wcs, surv, row, off_sub, compact=True)
        time.sleep(0.15)

    mosaic_fig.suptitle(
        "Top 12 Priority Gaia DR4 Dark-Remnant Targets — 2' × 2' Optical Finder Charts (J2027.5, N Up / E Left)",
        fontsize=13.0, fontweight="bold", y=0.995,
    )
    mosaic_fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.975])
    out_mosaic = FIG_DIR / "followup_top12_finder_mosaic.png"
    mosaic_fig.savefig(out_mosaic, bbox_inches="tight")
    plt.close(mosaic_fig)
    print(f"Saved 12 individual finder charts in {FINDER_DIR} and mosaic -> {out_mosaic}")


if __name__ == "__main__":
    main()
