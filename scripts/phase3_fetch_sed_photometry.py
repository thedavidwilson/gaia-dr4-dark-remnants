"""Phase 3 Step A: Fetch Gaia DR4 XP synthetic photometry, Apsis/dust params, orbital covariances,
and proper-motion-propagated UV-to-MIR archival photometry (GALEX, PS1, SkyMapper, 2MASS, AllWISE, CatWISE2020).
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import io
from pathlib import Path
import time
import numpy as np
import pandas as pd
import requests
from dark_remnants.archive.gaia_tap import run_adql, save_parquet

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"

CFA_VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
IRSA_TAP_SYNC = "https://irsa.ipac.caltech.edu/TAP/sync"


def propagate_coords(ra_deg: float, dec_deg: float, pmra_masyr: float, pmdec_masyr: float, dt_yr: float) -> tuple[float, float]:
    """Propagate ICRS (ra, dec) by dt_yr years using proper motion (pmra = mu_alpha*, pmdec)."""
    pmra = 0.0 if not np.isfinite(pmra_masyr) else float(pmra_masyr)
    pmdec = 0.0 if not np.isfinite(pmdec_masyr) else float(pmdec_masyr)
    cos_dec = max(float(np.cos(np.deg2rad(dec_deg))), 1e-4)
    dra_deg = (pmra * dt_yr / 3_600_000.0) / cos_dec
    ddec_deg = pmdec * dt_yr / 3_600_000.0
    return (ra_deg + dra_deg) % 360.0, float(np.clip(dec_deg + ddec_deg, -89.9999, 89.9999))


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    """Small-angle sky separation in arcseconds."""
    ddec = (dec2 - dec1) * 3600.0
    dra = ((ra2 - ra1 + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(0.5 * (dec1 + dec2))) * 3600.0
    return float(np.hypot(dra, ddec))


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse Harvard CfA VizieR ``asu-tsv`` output (skipping comment, unit, and dashed lines)."""
    blocks = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(blocks) < 3:
        return pd.DataFrame()
    # Line 0 = column header, Line 1 = units, Line 2 = dashes ("---"), Line 3+ = data rows
    header = [c.strip() for c in blocks[0].split("\t")]
    start_idx = 1
    while start_idx < len(blocks) and (
        set(blocks[start_idx].replace("\t", "").strip()) <= {"-"} or start_idx == 1
    ):
        start_idx += 1
    if start_idx >= len(blocks):
        return pd.DataFrame(columns=header)
    body = "\n".join([blocks[0]] + blocks[start_idx:])
    return pd.read_csv(io.StringIO(body), sep="\t", skipinitialspace=True).copy()


def query_cfa_cone(
    sess: requests.Session,
    catalog: str,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 4.0,
    out_all: bool = False,
) -> pd.DataFrame:
    params = {
        "-source": catalog,
        "-c": f"{ra_deg:.7f} {dec_deg:.7f}",
        "-c.rs": f"{radius_arcsec:.2f}",
        "-out.max": "5",
    }
    if out_all:
        params["-out.all"] = "1"
    for attempt in range(3):
        try:
            r = sess.get(CFA_VIZIER_TSV, params=params, timeout=(6, 14))
            if r.status_code == 200:
                return parse_vizier_tsv(r.text)
        except Exception:
            time.sleep(0.8 * (attempt + 1))
    return pd.DataFrame()


def query_irsa_cone(
    sess: requests.Session,
    table: str,
    cols: str,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 4.0,
) -> pd.DataFrame:
    rad_deg = radius_arcsec / 3600.0
    q = f"SELECT {cols} FROM {table} WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.7f}, {dec_deg:.7f}, {rad_deg:.6f})) = 1"
    for attempt in range(3):
        try:
            r = sess.post(
                IRSA_TAP_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                timeout=(6, 14),
            )
            if r.status_code == 200 and r.text.strip() and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
        except Exception:
            time.sleep(0.8 * (attempt + 1))
    return pd.DataFrame()


def _safe_float(val: object) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else float("nan")
    except Exception:
        return float("nan")


def fetch_external_for_star(row: dict[str, object]) -> dict[str, object]:
    """Fetch proper-motion-propagated UV-optical-IR matches for a single target star."""
    sess = requests.Session()
    sid = int(row["source_id"])
    ra0 = float(row["ra"])
    dec0 = float(row["dec"])
    pmra = _safe_float(row.get("pmra", 0.0))
    pmdec = _safe_float(row.get("pmdec", 0.0))
    ref_ep = _safe_float(row.get("ref_epoch", 2017.5))
    if not np.isfinite(ref_ep):
        ref_ep = 2017.5

    out: dict[str, object] = {"source_id": sid}

    # 1. GALEX GR6+7 (epoch ~2007.0, 4.5 arcsec radius due to ~5" GALEX PSF)
    ra_gx, dec_gx = propagate_coords(ra0, dec0, pmra, pmdec, 2007.0 - ref_ep)
    gx = query_cfa_cone(sess, "II/335/galex_ais", ra_gx, dec_gx, radius_arcsec=4.5, out_all=True)
    if not gx.empty and "RAJ2000" in gx.columns:
        gx["_sep"] = [ang_sep_arcsec(ra_gx, dec_gx, _safe_float(r["RAJ2000"]), _safe_float(r["DEJ2000"])) for _, r in gx.iterrows()]
        b = gx.sort_values("_sep").iloc[0]
        out["galex_sep_arcsec"] = float(b["_sep"])
        out["fuv_mag"] = _safe_float(b.get("FUVmag"))
        out["fuv_err"] = _safe_float(b.get("e_FUVmag"))
        out["nuv_mag"] = _safe_float(b.get("NUVmag"))
        out["nuv_err"] = _safe_float(b.get("e_NUVmag"))
        out["ebv_sfd_galex"] = _safe_float(b.get("E(B-V)"))

    # 2. Pan-STARRS DR1 (North dec > -30, epoch ~2012.5, 3.0 arcsec radius)
    if dec0 > -31.0:
        ra_ps, dec_ps = propagate_coords(ra0, dec0, pmra, pmdec, 2012.5 - ref_ep)
        ps = query_cfa_cone(sess, "II/349/ps1", ra_ps, dec_ps, radius_arcsec=3.0, out_all=True)
        if not ps.empty and "RAJ2000" in ps.columns:
            ps["_sep"] = [ang_sep_arcsec(ra_ps, dec_ps, _safe_float(r["RAJ2000"]), _safe_float(r["DEJ2000"])) for _, r in ps.iterrows()]
            b = ps.sort_values("_sep").iloc[0]
            out["ps1_sep_arcsec"] = float(b["_sep"])
            for band, col_m, col_e in [
                ("ps1_g", "gmag", "e_gmag"),
                ("ps1_r", "rmag", "e_rmag"),
                ("ps1_i", "imag", "e_imag"),
                ("ps1_z", "zmag", "e_zmag"),
                ("ps1_y", "ymag", "e_ymag"),
            ]:
                out[f"{band}_mag"] = _safe_float(b.get(col_m))
                out[f"{band}_err"] = _safe_float(b.get(col_e))

    # 3. SkyMapper DR4 (South dec < +2, epoch ~2018.0, 3.0 arcsec radius)
    if dec0 < 2.0:
        ra_sm, dec_sm = propagate_coords(ra0, dec0, pmra, pmdec, 2018.0 - ref_ep)
        sm = query_cfa_cone(sess, "II/379/smssdr4", ra_sm, dec_sm, radius_arcsec=3.0, out_all=True)
        if not sm.empty and "RAICRS" in sm.columns:
            sm["_sep"] = [ang_sep_arcsec(ra_sm, dec_sm, _safe_float(r["RAICRS"]), _safe_float(r["DEICRS"])) for _, r in sm.iterrows()]
            b = sm.sort_values("_sep").iloc[0]
            out["smss_sep_arcsec"] = float(b["_sep"])
            for band, col_m, col_e in [
                ("smss_u", "uPSF", "e_uPSF"),
                ("smss_g", "gPSF", "e_gPSF"),
                ("smss_r", "rPSF", "e_rPSF"),
                ("smss_i", "iPSF", "e_iPSF"),
                ("smss_z", "zPSF", "e_zPSF"),
            ]:
                out[f"{band}_mag"] = _safe_float(b.get(col_m))
                out[f"{band}_err"] = _safe_float(b.get(col_e))

    # 4. 2MASS Point Source Catalog via IRSA TAP (epoch ~2000.0, 3.5 arcsec radius)
    ra_2m, dec_2m = propagate_coords(ra0, dec0, pmra, pmdec, 2000.0 - ref_ep)
    tm = query_irsa_cone(
        sess,
        "fp_psc",
        "ra,dec,j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,ph_qual",
        ra_2m,
        dec_2m,
        radius_arcsec=3.5,
    )
    if not tm.empty:
        tm["_sep"] = [ang_sep_arcsec(ra_2m, dec_2m, _safe_float(r["ra"]), _safe_float(r["dec"])) for _, r in tm.iterrows()]
        b = tm.sort_values("_sep").iloc[0]
        phq = str(b.get("ph_qual", "UUU")).ljust(3, "U")
        out["tmass_sep_arcsec"] = float(b["_sep"])
        out["tmass_ph_qual"] = phq
        if phq[0] in ("A", "B", "C", "D") and np.isfinite(_safe_float(b.get("j_msigcom"))):
            out["j_mag"] = _safe_float(b.get("j_m"))
            out["j_err"] = _safe_float(b.get("j_msigcom"))
        if phq[1] in ("A", "B", "C", "D") and np.isfinite(_safe_float(b.get("h_msigcom"))):
            out["h_mag"] = _safe_float(b.get("h_m"))
            out["h_err"] = _safe_float(b.get("h_msigcom"))
        if phq[2] in ("A", "B", "C", "D") and np.isfinite(_safe_float(b.get("k_msigcom"))):
            out["ks_mag"] = _safe_float(b.get("k_m"))
            out["ks_err"] = _safe_float(b.get("k_msigcom"))

    # 5. AllWISE (epoch ~2010.5) & Deep CatWISE2020 (epoch ~2015.5) via IRSA TAP
    ra_aw, dec_aw = propagate_coords(ra0, dec0, pmra, pmdec, 2010.5 - ref_ep)
    aw = query_irsa_cone(
        sess,
        "allwise_p3as_psd",
        "ra,dec,w1mpro,w1sigmpro,w1snr,w2mpro,w2sigmpro,w2snr,cc_flags",
        ra_aw,
        dec_aw,
        radius_arcsec=3.8,
    )
    if not aw.empty:
        aw["_sep"] = [ang_sep_arcsec(ra_aw, dec_aw, _safe_float(r["ra"]), _safe_float(r["dec"])) for _, r in aw.iterrows()]
        b = aw.sort_values("_sep").iloc[0]
        ccf = str(b.get("cc_flags", "0000")).ljust(4, "0")
        out["allwise_sep_arcsec"] = float(b["_sep"])
        if ccf[0] not in ("D", "P", "H", "O") and _safe_float(b.get("w1snr")) >= 3.0 and np.isfinite(_safe_float(b.get("w1sigmpro"))):
            out["w1_mag"] = _safe_float(b.get("w1mpro"))
            out["w1_err"] = _safe_float(b.get("w1sigmpro"))
            out["w1_origin"] = "AllWISE"
        if ccf[1] not in ("D", "P", "H", "O") and _safe_float(b.get("w2snr")) >= 3.0 and np.isfinite(_safe_float(b.get("w2sigmpro"))):
            out["w2_mag"] = _safe_float(b.get("w2mpro"))
            out["w2_err"] = _safe_float(b.get("w2sigmpro"))
            out["w2_origin"] = "AllWISE"

    ra_cw, dec_cw = propagate_coords(ra0, dec0, pmra, pmdec, 2015.5 - ref_ep)
    cw = query_irsa_cone(
        sess,
        "catwise_2020",
        "ra,dec,w1mpro,w1sigmpro,w1snr,w2mpro,w2sigmpro,w2snr",
        ra_cw,
        dec_cw,
        radius_arcsec=3.5,
    )
    if not cw.empty:
        cw["_sep"] = [ang_sep_arcsec(ra_cw, dec_cw, _safe_float(r["ra"]), _safe_float(r["dec"])) for _, r in cw.iterrows()]
        b = cw.sort_values("_sep").iloc[0]
        out["catwise_sep_arcsec"] = float(b["_sep"])
        if not np.isfinite(_safe_float(out.get("w1_mag"))) and _safe_float(b.get("w1snr")) >= 4.0 and np.isfinite(_safe_float(b.get("w1sigmpro"))):
            out["w1_mag"] = _safe_float(b.get("w1mpro"))
            out["w1_err"] = _safe_float(b.get("w1sigmpro"))
            out["w1_origin"] = "CatWISE2020"
        if not np.isfinite(_safe_float(out.get("w2_mag"))) and _safe_float(b.get("w2snr")) >= 4.0 and np.isfinite(_safe_float(b.get("w2sigmpro"))):
            out["w2_mag"] = _safe_float(b.get("w2mpro"))
            out["w2_err"] = _safe_float(b.get("w2sigmpro"))
            out["w2_origin"] = "CatWISE2020"

    # 6. Gentile Fusillo et al. (2021) White Dwarf reference catalog (for WD cohort validation)
    if str(row.get("cohort", "")) == "WD" or str(row.get("host_type", "")) == "WD":
        ra_wd, dec_wd = propagate_coords(ra0, dec0, pmra, pmdec, 2016.0 - ref_ep)
        wdc = query_cfa_cone(sess, "J/MNRAS/508/3877/maincat", ra_wd, dec_wd, radius_arcsec=3.0, out_all=True)
        if not wdc.empty and "RA_ICRS" in wdc.columns:
            wdc["_sep"] = [ang_sep_arcsec(ra_wd, dec_wd, _safe_float(r["RA_ICRS"]), _safe_float(r["DE_ICRS"])) for _, r in wdc.iterrows()]
            b = wdc.sort_values("_sep").iloc[0]
            out["gf21_pwd"] = _safe_float(b.get("Pwd"))
            out["gf21_teff_h"] = _safe_float(b.get("TeffH"))
            out["gf21_teff_h_err"] = _safe_float(b.get("e_TeffH"))
            out["gf21_mass_h"] = _safe_float(b.get("MassH"))
            out["gf21_mass_h_err"] = _safe_float(b.get("e_MassH"))
            out["gf21_mass_he"] = _safe_float(b.get("MassHe"))

    return out


def fetch_ps1_only(row: dict[str, object]) -> dict[str, object]:
    """Backfill Pan-STARRS DR1 grizy photometry with out_all=True."""
    sess = requests.Session()
    sid = int(row["source_id"])
    ra0, dec0 = float(row["ra"]), float(row["dec"])
    pmra = _safe_float(row.get("pmra", 0.0))
    pmdec = _safe_float(row.get("pmdec", 0.0))
    ref_ep = _safe_float(row.get("ref_epoch", 2017.5))
    if not np.isfinite(ref_ep):
        ref_ep = 2017.5
    out: dict[str, object] = {"source_id": sid}
    if dec0 > -31.0:
        ra_ps, dec_ps = propagate_coords(ra0, dec0, pmra, pmdec, 2012.5 - ref_ep)
        ps = query_cfa_cone(sess, "II/349/ps1", ra_ps, dec_ps, radius_arcsec=3.0, out_all=True)
        if not ps.empty and "RAJ2000" in ps.columns:
            ps = ps.copy()
            ps["_sep"] = [ang_sep_arcsec(ra_ps, dec_ps, _safe_float(r["RAJ2000"]), _safe_float(r["DEJ2000"])) for _, r in ps.iterrows()]
            b = ps.sort_values("_sep").iloc[0]
            out["ps1_sep_arcsec"] = float(b["_sep"])
            for band, col_m, col_e in [
                ("ps1_g", "gmag", "e_gmag"),
                ("ps1_r", "rmag", "e_rmag"),
                ("ps1_i", "imag", "e_imag"),
                ("ps1_z", "zmag", "e_zmag"),
                ("ps1_y", "ymag", "e_ymag"),
            ]:
                out[f"{band}_mag"] = _safe_float(b.get(col_m))
                out[f"{band}_err"] = _safe_float(b.get(col_e))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch Phase 3 UV-IR SED photometry.")
    parser.add_argument("--update-ps1-only", action="store_true", help="Backfill Pan-STARRS DR1 columns in cached Parquet.")
    parser.add_argument("--missing-only", action="store_true", help="Fetch only targets missing from cached phase3_sed_photometry.parquet and append.")
    args = parser.parse_args()

    out_path = DATA_DIR / "phase3_sed_photometry.parquet"
    if args.update_ps1_only and out_path.exists():
        df = pd.read_parquet(out_path)
        north = df[df["dec"] > -31.0].to_dict(orient="records")
        ps_rows: list[dict[str, object]] = []
        with ThreadPoolExecutor(max_workers=6) as pool:
            futs = [pool.submit(fetch_ps1_only, rec) for rec in north]
            for fut in as_completed(futs):
                ps_rows.append(fut.result())
        ps_df = pd.DataFrame(ps_rows)
        drop_cols = [c for c in ps_df.columns if c != "source_id" and c in df.columns]
        if drop_cols:
            df = df.drop(columns=drop_cols)
        df = df.merge(ps_df, on="source_id", how="left").sort_values("source_id").reset_index(drop=True)
        save_parquet(df, out_path)
        cnt = int(df["ps1_g_mag"].notna().sum()) if "ps1_g_mag" in df.columns else 0
        print(f"Updated Pan-STARRS1 g detections: {cnt} / {len(df)}")
        return
    t0 = time.perf_counter()
    p2_surv = pd.read_parquet(DATA_DIR / "phase2_reliable_orbits.parquet")
    p2_all = pd.read_parquet(DATA_DIR / "phase2_vetted_candidates.parquet")
    # Also include the 3 published solid faint-host Gaia BHs (BH21, BH6, BH10) from phase2_vetted_candidates
    p2_solid = p2_all[p2_all["flag_published_solid_bh"]].copy()
    cal = pd.read_parquet(DATA_DIR / "phase0_calibration_suite.parquet")

    # Build unified unique target list of 62 stars (56 novel survivors + 10 Calibration Suite stars)
    base_rows: dict[int, dict[str, object]] = {}
    for _, r in pd.concat([p2_surv, p2_solid], ignore_index=True).iterrows():
        sid = int(r["source_id"])
        base_rows[sid] = {"source_id": sid, "cohort": str(r["cohort"]), "host_type": str(r["cohort"])}
    for _, r in cal.iterrows():
        sid = int(r["source_id"])
        if sid not in base_rows:
            base_rows[sid] = {"source_id": sid, "cohort": str(r["host_type"]), "host_type": str(r["host_type"])}

    existing_df = pd.read_parquet(out_path) if (args.missing_only and out_path.exists()) else None
    if existing_df is not None:
        existing_sids = set(existing_df["source_id"].astype("int64"))
        base_rows = {sid: rec for sid, rec in base_rows.items() if sid not in existing_sids}
        if not base_rows:
            print(f"All targets already present in {out_path.name} ({len(existing_df)} rows).")
            return
        print(f"Incremental mode: fetching {len(base_rows)} missing targets (keeping {len(existing_df)} cached rows)...", flush=True)

    sids = sorted(base_rows.keys())
    sid_csv = ",".join(str(s) for s in sids)
    print(f"1. Querying ESA Gaia DR4 TAP tables (gaia_source, synthetic_photometry_gspc, ap_xp, ap_hot, nss covariances) for {len(sids)} targets...", flush=True)

    gs_df = run_adql(
        f"""
        SELECT source_id, ref_epoch, ra, dec, pmra, pmdec,
               phot_g_mean_mag, phot_g_mean_flux_over_error,
               phot_bp_mean_mag, phot_bp_mean_flux_over_error,
               phot_rp_mean_mag, phot_rp_mean_flux_over_error,
               teff, logg, mh, ag, ebpminrp, fraction_emission_lines
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    print(f"   gaia_source: {len(gs_df)} rows", flush=True)

    gspc_df = run_adql(
        f"""
        SELECT source_id,
               u_sdss_mag, u_sdss_flux_over_error, u_sdss_flag,
               g_sdss_mag, g_sdss_flux_over_error, g_sdss_flag,
               r_sdss_mag, r_sdss_flux_over_error, r_sdss_flag,
               i_sdss_mag, i_sdss_flux_over_error, i_sdss_flag,
               z_sdss_mag, z_sdss_flux_over_error, z_sdss_flag,
               u_jkc_mag, b_jkc_mag, v_jkc_mag, r_jkc_mag, i_jkc_mag
        FROM gaiadr4.synthetic_photometry_gspc
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    print(f"   synthetic_photometry_gspc: {len(gspc_df)} rows", flush=True)

    ap_xp_df = run_adql(
        f"""
        SELECT source_id,
               teff_espucd, teff_espucd_uncertainty,
               ew_espels_halpha, ew_espels_halpha_uncertainty,
               teff_gspphot, teff_gspphot_lower, teff_gspphot_upper,
               logg_gspphot, azero_gspphot, ag_gspphot, av_gspphot, ebminv_gspphot,
               radius_gspphot, mass_gspphot, radius_flame, mass_flame
        FROM gaiadr4.ap_xp
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    print(f"   ap_xp: {len(ap_xp_df)} rows", flush=True)

    ap_hot_df = run_adql(
        f"""
        SELECT source_id,
               teff_esphs, teff_esphs_uncertainty,
               logg_esphs, logg_esphs_uncertainty,
               azero_esphs, av_esphs, ebminv_esphs
        FROM gaiadr4.ap_hot
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    print(f"   ap_hot: {len(ap_hot_df)} rows", flush=True)

    nss_main = run_adql(
        f"""
        SELECT source_id, solution_id, solution_type, bit_index, correlations
        FROM gaiadr4.nss_two_body_orbit
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    nss_supp = run_adql(
        f"""
        SELECT source_id, solution_id, solution_type, bit_index, correlations
        FROM gaiadr4.nss_two_body_orbit_supp
        WHERE source_id IN ({sid_csv})
        """,
        timeout=45,
    )
    print(f"   nss_cov: main={len(nss_main)}, supp={len(nss_supp)}", flush=True)
    nss_cov = pd.concat([nss_main, nss_supp], ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")

    merged = pd.DataFrame(list(base_rows.values()))
    for sub_df in (gs_df, gspc_df, ap_xp_df, ap_hot_df, nss_cov[["source_id", "bit_index", "correlations"]]):
        if not sub_df.empty:
            merged = merged.merge(sub_df.drop_duplicates(subset=["source_id"]), on="source_id", how="left")

    print(
        f"   Gaia DR4 batch complete: GSPC XP synthetic spectra={len(gspc_df)}/{len(sids)}, "
        f"ap_xp={len(ap_xp_df)}, ap_hot={len(ap_hot_df)}, nss_cov={len(nss_cov)}",
        flush=True,
    )

    print(f"2. Cross-matching {len(merged)} stars against GALEX, PS1, SkyMapper, 2MASS, AllWISE, CatWISE2020 & GF21 WD...", flush=True)
    records = merged.to_dict(orient="records")
    ext_rows: list[dict[str, object]] = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(fetch_external_for_star, rec): int(rec["source_id"]) for rec in records}
        for idx, fut in enumerate(as_completed(futs), start=1):
            ext_rows.append(fut.result())
            if idx % 15 == 0 or idx == len(records):
                print(f"   progress: {idx}/{len(records)} multi-wavelength SEDs fetched...", flush=True)

    ext_df = pd.DataFrame(ext_rows)
    full_phot = merged.merge(ext_df, on="source_id", how="left")
    if existing_df is not None:
        # Also backfill PS1 for the newly fetched north targets
        north_new = full_phot[full_phot["dec"] > -31.0].to_dict(orient="records")
        if north_new:
            ps_rows = [fetch_ps1_only(rec) for rec in north_new]
            ps_df = pd.DataFrame(ps_rows)
            drop_cols = [c for c in ps_df.columns if c != "source_id" and c in full_phot.columns]
            if drop_cols:
                full_phot = full_phot.drop(columns=drop_cols)
            full_phot = full_phot.merge(ps_df, on="source_id", how="left")
        full_phot = pd.concat([existing_df, full_phot], ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")
    full_phot = full_phot.sort_values("source_id").reset_index(drop=True)
    out_path = DATA_DIR / "phase3_sed_photometry.parquet"
    save_parquet(full_phot, out_path)

    elapsed = time.perf_counter() - t0
    print(f"\n3. Saved {len(full_phot)} multi-wavelength SED records to {out_path.name} in {elapsed:.1f}s!")
    for col, lbl in [
        ("fuv_mag", "GALEX FUV"),
        ("nuv_mag", "GALEX NUV"),
        ("g_sdss_mag", "Gaia XP Synthetic g_sdss"),
        ("ps1_g_mag", "Pan-STARRS1 g"),
        ("smss_g_mag", "SkyMapper DR4 g"),
        ("j_mag", "2MASS J"),
        ("ks_mag", "2MASS Ks"),
        ("w1_mag", "WISE W1 (AllWISE/CatWISE)"),
        ("w2_mag", "WISE W2 (AllWISE/CatWISE)"),
        ("gf21_mass_h", "Gentile Fusillo+21 WD Mass"),
    ]:
        cnt = int(full_phot[col].notna().sum()) if col in full_phot.columns else 0
        print(f"   - {lbl:30s}: {cnt:3d} / {len(full_phot)} detections")


if __name__ == "__main__":
    main()
