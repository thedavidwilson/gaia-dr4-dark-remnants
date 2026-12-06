"""Phase 4 Step A: Fetch multi-domain time-series & archival counterparts for all 60 unique targets:
1. ESA Gaia DR4 TAP: all_source_flags, vari_summary, vari_eclipsing_binary, vari_compact_companion,
   vari_flaring_star, vari_rotation_modulation, vari_rad_vel_statistics, all_source_rvs.
2. ESA Gaia DR4 DataLink: EPOCH_PARAMETERS_RVS_SINGLE (single-epoch radial velocities).
3. Vera C. Rubin Observatory (Southern sky): Pitt-Google BigQuery (lsst.alerts_v10_0..v11_2 + prvDiaForcedSources
   via exact nside=512 NESTED HEALPix9 indexing + lsst.xmatch) and Fink LSST broker API.
4. ZTF (Northern sky via ALeRCE API) & NASA TESS sector observation counts (via MAST CAOM).
5. High-energy X-ray, radio pulsar, and ground-based RV cross-matches via Harvard CfA VizieR:
   eROSITA eRASS1, Swift 2SXPS, XMM-Newton 4XMM-DR13, Chandra CSC 2.0, ATNF Pulsars, LAMOST DR7, APOGEE DR17.
Never prints GOOGLE_CLOUD_PROJECT or any credential values.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import io
import json
import os
from pathlib import Path
import time
import warnings
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse as parse_votable
import astropy.units as u
from astropy_healpix import HEALPix
from dotenv import load_dotenv
from google.cloud import bigquery
import numpy as np
import pandas as pd
import requests
from dark_remnants.archive.gaia_tap import run_adql, save_parquet

warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
CFA_VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _sf(val: object) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else float("nan")
    except Exception:
        return float("nan")


def propagate_coords(ra_deg: float, dec_deg: float, pmra_masyr: float, pmdec_masyr: float, dt_yr: float) -> tuple[float, float]:
    pmra = 0.0 if not np.isfinite(pmra_masyr) else float(pmra_masyr)
    pmdec = 0.0 if not np.isfinite(pmdec_masyr) else float(pmdec_masyr)
    cos_dec = max(float(np.cos(np.deg2rad(dec_deg))), 1e-4)
    dra_deg = (pmra * dt_yr / 3_600_000.0) / cos_dec
    ddec_deg = pmdec * dt_yr / 3_600_000.0
    return (ra_deg + dra_deg) % 360.0, float(np.clip(dec_deg + ddec_deg, -89.9999, 89.9999))


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    ddec = (dec2 - dec1) * 3600.0
    dra = ((ra2 - ra1 + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(0.5 * (dec1 + dec2))) * 3600.0
    return float(np.hypot(dra, ddec))


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    blocks = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(blocks) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in blocks[0].split("\t")]
    start_idx = 1
    while start_idx < len(blocks) and (set(blocks[start_idx].replace("\t", "").strip()) <= {"-"} or start_idx == 1):
        start_idx += 1
    if start_idx >= len(blocks):
        return pd.DataFrame(columns=header)
    body = "\n".join([blocks[0]] + blocks[start_idx:])
    return pd.read_csv(io.StringIO(body), sep="\t", skipinitialspace=True).copy()


def query_cfa_cone(sess: requests.Session, catalog: str, ra_deg: float, dec_deg: float, radius_arcsec: float) -> pd.DataFrame:
    params = {
        "-source": catalog,
        "-c": f"{ra_deg:.7f} {dec_deg:.7f}",
        "-c.rs": f"{radius_arcsec:.2f}",
        "-out.max": "10",
        "-out.all": "1",
    }
    for attempt in range(3):
        try:
            r = sess.get(CFA_VIZIER_TSV, params=params, timeout=(6, 14))
            if r.status_code == 200:
                return parse_vizier_tsv(r.text)
        except Exception:
            time.sleep(0.8 * (attempt + 1))
    return pd.DataFrame()


def fetch_rvs_epochs_for_star(sid: int) -> pd.DataFrame:
    """Download DataLink EPOCH_PARAMETERS_RVS_SINGLE time series for one target."""
    sess = requests.Session()
    for attempt in range(3):
        try:
            r = sess.get(
                "https://gea.esac.esa.int/data-server/data",
                params={"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_PARAMETERS_RVS_SINGLE", "LINKING_PARAMETER": "SOURCE_ID"},
                timeout=(8, 22),
            )
            if r.status_code in {408, 429, 500, 502, 503, 504}:
                time.sleep(1.2 * (attempt + 1))
                continue
            if r.status_code != 200 or len(r.content) < 120:
                return pd.DataFrame()
            vot = parse_votable(io.BytesIO(r.content))
            tbl = vot.get_first_table().to_table(use_names_over_ids=True)
            if len(tbl) == 0:
                return pd.DataFrame()
            keep_cols = [
                c
                for c in (
                    "transit_id",
                    "obs_time_rv",
                    "radial_velocity",
                    "radial_velocity_error",
                    "rv_validity_flag",
                    "emission_lines",
                    "rv_assumed_sb2",
                    "rv_outlier_probability",
                    "vbroad",
                    "grvs_mag",
                    "expected_sig_to_noise",
                )
                if c in tbl.colnames
            ]
            df = tbl[keep_cols].to_pandas().copy()
            df.insert(0, "source_id", np.int64(sid))
            return df
        except Exception:
            time.sleep(1.2 * (attempt + 1))
    return pd.DataFrame()


def fetch_rubin_bigquery(targets_df: pd.DataFrame, bq_client: bigquery.Client) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Query Pitt-Google BigQuery Rubin LSST alert tables using exact nside=512 NESTED HEALPix9 cones."""
    hp512 = HEALPix(nside=512, order="nested", frame="icrs")
    pixel_set: set[int] = set()
    target_coords_2026: list[tuple[int, float, float]] = []

    for _, r in targets_df.iterrows():
        sid = int(r["source_id"])
        ra0, dec0 = float(r["ra"]), float(r["dec"])
        pmra, pmdec = _sf(r.get("pmra", 0.0)), _sf(r.get("pmdec", 0.0))
        ref_ep = _sf(r.get("ref_epoch", 2017.5))
        if not np.isfinite(ref_ep):
            ref_ep = 2017.5
        ra26, dec26 = propagate_coords(ra0, dec0, pmra, pmdec, 2026.5 - ref_ep)
        target_coords_2026.append((sid, ra26, dec26))
        if dec26 < 20.0:
            sc = SkyCoord(ra=ra26 * u.deg, dec=dec26 * u.deg)
            pixs = hp512.cone_search_skycoord(sc, radius=15.0 * u.arcsec)
            for p in pixs:
                pixel_set.add(int(p))

    if not pixel_set:
        return pd.DataFrame(), pd.DataFrame()

    hp_csv = ",".join(str(p) for p in sorted(pixel_set))
    sid_csv = ",".join(str(int(s)) for s in targets_df["source_id"])

    # 1. Check Pitt-Google's pre-computed Gaia cross-match table lsst.xmatch
    xm_sql = f"""
    SELECT diaSourceId, diaObjectId,
           closest_gaia_source.source_id AS gaia_source_id,
           closest_gaia_source.separation AS sep_arcsec
    FROM `pitt-alert-broker.lsst.xmatch`
    WHERE closest_gaia_source.source_id IN ({sid_csv})
    LIMIT 1000
    """
    xm_df = bq_client.query(xm_sql).to_dataframe()

    # 2. Query all 4 Rubin LSST alert schema tables via clustered healpix9 IN (...)
    # Unnest prvDiaForcedSources + current diaSource to build full ugrizy forced-photometry light curves!
    alert_tables = ["alerts_v10_0", "alerts_v11_0", "alerts_v11_1", "alerts_v11_2"]
    union_parts = [
        f"""
        SELECT diaObject.diaObjectId AS diaObjectId,
               diaObject.ra AS obj_ra,
               diaObject.dec AS obj_dec,
               diaSource.midpointMjdTai AS src_mjd,
               diaSource.psfFlux AS src_psf_flux,
               diaSource.psfFluxErr AS src_psf_err,
               diaSource.band AS src_band,
               prvDiaForcedSources
        FROM `pitt-alert-broker.lsst.{tb}`
        WHERE healpix9 IN ({hp_csv})
        """
        for tb in alert_tables
    ]
    full_sql = "\nUNION ALL\n".join(union_parts)
    raw_alerts = bq_client.query(full_sql).to_dataframe()

    lc_rows: list[dict[str, object]] = []
    if not raw_alerts.empty:
        for _, arow in raw_alerts.iterrows():
            ora, odec = _sf(arow.get("obj_ra")), _sf(arow.get("obj_dec"))
            if not (np.isfinite(ora) and np.isfinite(odec)):
                continue
            # Match within 3.5 arcsec of any 2026.5 target position
            matched_sid = None
            best_sep = 3.5
            for sid, tra, tdec in target_coords_2026:
                sep = ang_sep_arcsec(tra, tdec, ora, odec)
                if sep <= best_sep:
                    best_sep = sep
                    matched_sid = sid
            if matched_sid is None:
                continue

            # Current alert detection
            smjd = _sf(arow.get("src_mjd"))
            sflx = _sf(arow.get("src_psf_flux"))
            serr = _sf(arow.get("src_psf_err"))
            sbnd = str(arow.get("src_band", "r"))
            if np.isfinite(smjd) and np.isfinite(sflx) and sflx > 0:
                # Rubin LSST fluxes in nJy -> AB mag = -2.5 * log10(nJy / 3631e9) = 31.4 - 2.5 * log10(nJy)
                mag = 31.4 - 2.5 * np.log10(sflx)
                merr = 1.0857 * (serr / sflx) if (np.isfinite(serr) and serr > 0) else 0.05
                lc_rows.append(
                    {
                        "source_id": np.int64(matched_sid),
                        "survey": "Rubin_PittGoogle",
                        "band": f"lsst_{sbnd}",
                        "mjd": smjd,
                        "mag": float(mag),
                        "mag_err": float(merr),
                    }
                )

            # Unpack 12-month forced-photometry history prvDiaForcedSources
            forced_list = arow.get("prvDiaForcedSources")
            if forced_list is not None and hasattr(forced_list, "__iter__"):
                for fp in forced_list:
                    if not isinstance(fp, dict):
                        continue
                    fmjd = _sf(fp.get("midpointMjdTai"))
                    # scienceFlux is total object flux in nJy (ideal for eclipsing/ellipsoidal light curves!)
                    fflx = _sf(fp.get("scienceFlux"))
                    ferr = _sf(fp.get("scienceFluxErr"))
                    fbnd = str(fp.get("band", "r"))
                    if np.isfinite(fmjd) and np.isfinite(fflx) and fflx > 0 and (not np.isfinite(ferr) or fflx / max(ferr, 1e-9) >= 3.0):
                        mag = 31.4 - 2.5 * np.log10(fflx)
                        merr = 1.0857 * (ferr / fflx) if (np.isfinite(ferr) and ferr > 0) else 0.05
                        lc_rows.append(
                            {
                                "source_id": np.int64(matched_sid),
                                "survey": "Rubin_PittGoogle",
                                "band": f"lsst_{fbnd}",
                                "mjd": fmjd,
                                "mag": float(mag),
                                "mag_err": float(merr),
                            }
                        )

    lc_df = pd.DataFrame(lc_rows)
    if not lc_df.empty:
        lc_df = lc_df.drop_duplicates(subset=["source_id", "survey", "band", "mjd"]).reset_index(drop=True)
    return xm_df, lc_df


def fetch_external_multidomain_for_star(row: dict[str, object]) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Fetch Fink LSST, ALeRCE ZTF, MAST TESS sectors, X-ray/pulsar, and ground-RV catalogs for one star."""
    sess = requests.Session()
    sid = int(row["source_id"])
    ra0, dec0 = float(row["ra"]), float(row["dec"])
    pmra, pmdec = _sf(row.get("pmra", 0.0)), _sf(row.get("pmdec", 0.0))
    ref_ep = _sf(row.get("ref_epoch", 2017.5))
    if not np.isfinite(ref_ep):
        ref_ep = 2017.5

    summary: dict[str, object] = {
        "source_id": np.int64(sid),
        "fink_lsst_n_alerts": 0,
        "alerce_ztf_oid": "",
        "alerce_ztf_n_det": 0,
        "tess_n_sectors": 0,
        "xray_detected": False,
        "xray_catalogs": "",
        "xray_flux_cgs": float("nan"),
        "pulsar_match": "",
        "ground_rv_n_cats": 0,
        "lamost_rv_kms": float("nan"),
        "lamost_rv_err_kms": float("nan"),
        "lamost_n_spec": 0,
        "apogee_rv_kms": float("nan"),
        "apogee_vscatter_kms": float("nan"),
    }
    lc_out: list[dict[str, object]] = []

    # 1. Fink LSST public Rubin broker conesearch (epoch ~2026.5)
    if dec0 < 20.0:
        ra26, dec26 = propagate_coords(ra0, dec0, pmra, pmdec, 2026.5 - ref_ep)
        try:
            r_fk = sess.post(
                "https://api.lsst.fink-portal.org/api/v1/conesearch",
                json={"ra": ra26, "dec": dec26, "radius": 4.0},
                timeout=(5, 10),
            )
            if r_fk.status_code == 200 and r_fk.text.strip().startswith("["):
                arr = r_fk.json()
                summary["fink_lsst_n_alerts"] = len(arr)
        except Exception:
            pass

    # 2. ALeRCE ZTF public broker (Northern/equatorial dec > -29, epoch ~2021.0)
    if dec0 > -29.0:
        ra21, dec21 = propagate_coords(ra0, dec0, pmra, pmdec, 2021.0 - ref_ep)
        try:
            r_al = sess.get(
                "https://api.alerce.online/ztf/v1/objects",
                params={"ra": ra21, "dec": dec21, "radius": 3.5},
                timeout=(5, 10),
            )
            if r_al.status_code == 200:
                items = r_al.json().get("items", [])
                if items:
                    oid = str(items[0].get("oid", ""))
                    summary["alerce_ztf_oid"] = oid
                    r_lc = sess.get(f"https://api.alerce.online/ztf/v1/objects/{oid}/lightcurve", timeout=(5, 10))
                    if r_lc.status_code == 200:
                        dets = r_lc.json().get("detections", [])
                        summary["alerce_ztf_n_det"] = len(dets)
                        fmap = {1: "ztf_g", 2: "ztf_r", 3: "ztf_i"}
                        for d in dets:
                            mjd = _sf(d.get("mjd"))
                            mag = _sf(d.get("magpsf_corr"))
                            merr = _sf(d.get("sigmapsf_corr_ext"))
                            if not np.isfinite(mag):
                                mag = _sf(d.get("magpsf"))
                                merr = _sf(d.get("sigmapsf"))
                            if np.isfinite(mjd) and np.isfinite(mag):
                                lc_out.append(
                                    {
                                        "source_id": np.int64(sid),
                                        "survey": "ZTF_ALeRCE",
                                        "band": fmap.get(int(d.get("fid", 1)), "ztf_g"),
                                        "mjd": mjd,
                                        "mag": mag,
                                        "mag_err": merr if (np.isfinite(merr) and merr > 0) else 0.05,
                                    }
                                )
        except Exception:
            pass

    # 3. NASA TESS sector coverage via MAST CAOM
    try:
        req_obs = {
            "service": "Mast.Caom.Cone",
            "params": {"ra": ra0, "dec": dec0, "radius": 0.008},
            "format": "json",
            "pagesize": 50,
        }
        r_m = sess.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(req_obs)}, timeout=(5, 10))
        if r_m.status_code == 200:
            tess_rows = [x for x in r_m.json().get("data", []) if str(x.get("obs_collection", "")).upper() == "TESS"]
            summary["tess_n_sectors"] = len(tess_rows)
    except Exception:
        pass

    # 4. High-energy X-ray catalogs (Swift 2SXPS, eROSITA eRASS1, 4XMM-DR13, Chandra CSC 2.0)
    xcats: list[str] = []
    xfluxes: list[float] = []

    # Swift 2SXPS (12 arcsec search, check sep <= max(Err90 * 1.5, 6.0))
    sx = query_cfa_cone(sess, "IX/58/2sxps", ra0, dec0, radius_arcsec=12.0)
    if not sx.empty and "RAJ2000" in sx.columns:
        for _, xr in sx.iterrows():
            sep = ang_sep_arcsec(ra0, dec0, _sf(xr.get("RAJ2000")), _sf(xr.get("DEJ2000")))
            err90 = _sf(xr.get("Err90"))
            if sep <= max((err90 * 1.5) if np.isfinite(err90) else 7.0, 6.0):
                xcats.append(f"Swift_2SXPS({xr.get('IAUName', '').strip()},sep={sep:.1f}\")")
                flx = _sf(xr.get("FP0"))
                if np.isfinite(flx) and flx > 0:
                    xfluxes.append(flx)
                break

    # eROSITA eRASS1 Main (18 arcsec search, check sep <= max(posErr * 2.5, 10.0))
    er = query_cfa_cone(sess, "J/A+A/682/A34/erass1-m", ra0, dec0, radius_arcsec=18.0)
    if not er.empty and "RA_ICRS" in er.columns:
        for _, xr in er.iterrows():
            sep = ang_sep_arcsec(ra0, dec0, _sf(xr.get("RA_ICRS")), _sf(xr.get("DE_ICRS")))
            pe = _sf(xr.get("posErr"))
            if sep <= max((pe * 2.5) if np.isfinite(pe) else 12.0, 8.0):
                xcats.append(f"eROSITA_eRASS1({xr.get('IAUName', '').strip()},sep={sep:.1f}\")")
                flx = _sf(xr.get("MLFlux1"))
                if np.isfinite(flx) and flx > 0:
                    xfluxes.append(flx)
                break

    # XMM-Newton 4XMM-DR13 (8 arcsec)
    xm = query_cfa_cone(sess, "IX/69/xmm4d13s", ra0, dec0, radius_arcsec=8.0)
    if not xm.empty and "RA_ICRS" in xm.columns:
        sep = ang_sep_arcsec(ra0, dec0, _sf(xm.iloc[0].get("RA_ICRS")), _sf(xm.iloc[0].get("DE_ICRS")))
        if sep <= 6.0:
            xcats.append(f"XMM_4XMM(sep={sep:.1f}\")")
            flx = _sf(xm.iloc[0].get("Flux8"))
            if np.isfinite(flx) and flx > 0:
                xfluxes.append(flx)

    # Chandra CSC 2.0 (5 arcsec)
    ch = query_cfa_cone(sess, "IX/57/csc2master", ra0, dec0, radius_arcsec=5.0)
    if not ch.empty and "RAICRS" in ch.columns:
        sep = ang_sep_arcsec(ra0, dec0, _sf(ch.iloc[0].get("RAICRS")), _sf(ch.iloc[0].get("DEICRS")))
        if sep <= 3.5:
            xcats.append(f"Chandra_CSC2(sep={sep:.1f}\")")

    if xcats:
        summary["xray_detected"] = True
        summary["xray_catalogs"] = "; ".join(xcats)
        if xfluxes:
            summary["xray_flux_cgs"] = float(max(xfluxes))

    # 5. ATNF Pulsar Catalogue (15 arcsec)
    psr = query_cfa_cone(sess, "B/psr/psr", ra0, dec0, radius_arcsec=15.0)
    if not psr.empty and "PSRJ" in psr.columns:
        summary["pulsar_match"] = str(psr.iloc[0].get("PSRJ", "")).strip()

    # 6. Ground-based RVs: LAMOST DR7 LRS (V/156/dr7lrs) & APOGEE DR17 (III/284/allstars)
    n_grv = 0
    if dec0 > -10.0:
        ra15, dec15 = propagate_coords(ra0, dec0, pmra, pmdec, 2015.0 - ref_ep)
        lam = query_cfa_cone(sess, "V/156/dr7lrs", ra15, dec15, radius_arcsec=3.5)
        if not lam.empty and "z" in lam.columns:
            z_vals = pd.to_numeric(lam["z"], errors="coerce").dropna()
            ez_vals = pd.to_numeric(lam["e_z"], errors="coerce").dropna() if "e_z" in lam.columns else pd.Series(dtype=float)
            if not z_vals.empty:
                rv_vals = z_vals * 299792.458
                summary["lamost_n_spec"] = int(len(rv_vals))
                summary["lamost_rv_kms"] = float(rv_vals.median())
                summary["lamost_rv_err_kms"] = float(ez_vals.median() * 299792.458) if not ez_vals.empty else 7.0
                n_grv += 1

    ra16, dec16 = propagate_coords(ra0, dec0, pmra, pmdec, 2016.0 - ref_ep)
    apo = query_cfa_cone(sess, "III/284/allstars", ra16, dec16, radius_arcsec=3.5)
    if not apo.empty and "Vhelio" in apo.columns:
        vh = _sf(apo.iloc[0].get("Vhelio"))
        vs = _sf(apo.iloc[0].get("Vscatter"))
        if np.isfinite(vh):
            summary["apogee_rv_kms"] = vh
            summary["apogee_vscatter_kms"] = vs
            n_grv += 1

    summary["ground_rv_n_cats"] = n_grv
    return summary, lc_out


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch Phase 4 multi-domain time-series & archival counterparts.")
    parser.add_argument("--missing-only", action="store_true", help="Fetch only targets missing from cached phase4_multidomain_summary.parquet and append.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    load_dotenv(ROOT / ".env")
    proj = os.environ["GOOGLE_CLOUD_PROJECT"].strip()

    p3_surv = pd.read_parquet(DATA_DIR / "phase3_survivors.parquet")
    p3_all = pd.read_parquet(DATA_DIR / "phase3_vetted_candidates.parquet")
    p3_solid = p3_all[p3_all["flag_published_solid_bh"]].copy()
    cal = pd.read_parquet(DATA_DIR / "phase0_calibration_suite.parquet")
    phot = pd.read_parquet(DATA_DIR / "phase3_sed_photometry.parquet")

    # Unique target pool (Phase 3 novel survivors + solid BHs + Calibration benchmarks)
    target_sids = sorted(
        set(p3_surv["source_id"].astype("int64"))
        | set(p3_solid["source_id"].astype("int64"))
        | set(cal["source_id"].astype("int64"))
    )
    summary_cache_path = DATA_DIR / "phase4_multidomain_summary.parquet"
    lc_cache_path = DATA_DIR / "phase4_lightcurve_epochs.parquet"
    existing_md = pd.read_parquet(summary_cache_path) if (args.missing_only and summary_cache_path.exists()) else None
    existing_lc = pd.read_parquet(lc_cache_path) if (args.missing_only and lc_cache_path.exists()) else None
    if existing_md is not None:
        existing_sids = set(existing_md["source_id"].astype("int64"))
        target_sids = [s for s in target_sids if s not in existing_sids]
        if not target_sids:
            print(f"All targets already present in {summary_cache_path.name} ({len(existing_md)} rows).")
            return
        print(f"Incremental mode: fetching {len(target_sids)} missing Phase 4 targets (keeping {len(existing_md)} cached rows)...", flush=True)

    targets_df = phot[phot["source_id"].isin(target_sids)][["source_id", "ref_epoch", "ra", "dec", "pmra", "pmdec"]].copy().reset_index(drop=True)
    sid_csv = ",".join(str(int(s)) for s in target_sids)
    print(f"1. Querying ESA Gaia DR4 TAP variability & RVS summary tables for {len(targets_df)} targets...", flush=True)

    gaia_joined_df = run_adql(
        f"""
        SELECT asf.source_id, asf.has_epoch_photometry, asf.has_epoch_rv, asf.has_rvs,
               asf.phot_variable_flag AS asf_phot_variable_flag,
               asf.phot_variable_score AS asf_phot_variable_score,
               asf.phot_variable_best_class AS asf_phot_variable_best_class,
               vs.num_selected_g_fov, vs.min_mag_g_fov, vs.max_mag_g_fov, vs.median_mag_g_fov,
               vs.range_mag_g_fov, vs.trimmed_range_mag_g_fov, vs.std_dev_mag_g_fov,
               vs.skewness_mag_g_fov, vs.kurtosis_mag_g_fov, vs.iqr_mag_g_fov,
               vs.std_dev_over_rms_err_mag_g_fov, vs.outlier_median_g_fov,
               veb.frequency AS veb_frequency,
               veb.derived_primary_ecl_depth, veb.derived_secondary_ecl_depth,
               veb.geom_model_cosine_half_period_amplitude,
               vcc.period AS vcc_period, vcc.mod_min_mass_ratio, vcc.mod_min_mass_ratio_three_sigma,
               vfl.source_id AS vfl_source_id,
               vrv.num_selected_rv, vrv.min_rv, vrv.max_rv, vrv.median_rv,
               vrv.range_rv, vrv.trimmed_range_rv, vrv.std_dev_rv, vrv.std_dev_over_rms_err_rv,
               asr.radial_velocity_single, asr.radial_velocity_single_error,
               asr.rv_nb_transits AS asr_rv_nb_transits, asr.rv_chisq_pvalue,
               asr.rv_renormalised_gof, asr.rv_template_vsini
        FROM gaiadr4.all_source_flags AS asf
        LEFT OUTER JOIN gaiadr4.vari_summary AS vs ON asf.source_id = vs.source_id
        LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS veb ON asf.source_id = veb.source_id
        LEFT OUTER JOIN gaiadr4.vari_compact_companion AS vcc ON asf.source_id = vcc.source_id
        LEFT OUTER JOIN gaiadr4.vari_flaring_star AS vfl ON asf.source_id = vfl.source_id
        LEFT OUTER JOIN gaiadr4.vari_rad_vel_statistics AS vrv ON asf.source_id = vrv.source_id
        LEFT OUTER JOIN gaiadr4.all_source_rvs AS asr ON asf.source_id = asr.source_id
        WHERE asf.source_id IN ({sid_csv})
        """,
        timeout=60,
    )
    gaia_joined_df["in_vari_flaring_star"] = gaia_joined_df.pop("vfl_source_id").notna()
    flags_df = gaia_joined_df
    vs_df = pd.DataFrame()
    veb_df = pd.DataFrame()
    vcc_df = pd.DataFrame()
    vfl_df = pd.DataFrame()
    vrv_df = pd.DataFrame()
    asr_df = pd.DataFrame()
    print(f"   Gaia DR4 joined variability/RVS query returned {len(gaia_joined_df)} rows.", flush=True)

    # 2. Fetch DataLink EPOCH_PARAMETERS_RVS_SINGLE for stars with has_rvs > 0 (append in incremental mode)
    rvs_cache_path = DATA_DIR / "phase4_rvs_epochs.parquet"
    if rvs_cache_path.exists() and existing_md is None:
        rvs_epochs_df = pd.read_parquet(rvs_cache_path)
        print(f"2. Reusing cached {len(rvs_epochs_df)} single-epoch RVS measurements across {rvs_epochs_df['source_id'].nunique()} stars.", flush=True)
    else:
        existing_rvs = pd.read_parquet(rvs_cache_path) if rvs_cache_path.exists() else pd.DataFrame()
        rvs_targets = flags_df[(flags_df["has_epoch_rv"] == True) & (flags_df["has_rvs"].fillna(0).astype(int) > 0)]["source_id"].astype("int64").tolist()
        print(f"2. Downloading DataLink EPOCH_PARAMETERS_RVS_SINGLE for {len(rvs_targets)} stars with RVS transits...", flush=True)
        rvs_frames: list[pd.DataFrame] = [existing_rvs] if not existing_rvs.empty else []
        with ThreadPoolExecutor(max_workers=3) as pool:
            futs = {pool.submit(fetch_rvs_epochs_for_star, int(sid)): int(sid) for sid in rvs_targets}
            for fut in as_completed(futs):
                sub = fut.result()
                if not sub.empty:
                    rvs_frames.append(sub)
        rvs_epochs_df = pd.concat(rvs_frames, ignore_index=True) if rvs_frames else pd.DataFrame(columns=["source_id", "obs_time_rv", "radial_velocity", "radial_velocity_error"])
        save_parquet(rvs_epochs_df, rvs_cache_path)
        print(f"   Saved {len(rvs_epochs_df)} single-epoch RVS measurements across {rvs_epochs_df['source_id'].nunique() if not rvs_epochs_df.empty else 0} stars.", flush=True)

    # 3. Query Pitt-Google BigQuery Rubin LSST alerts & forced photometry
    print("3. Querying Pitt-Google BigQuery (pitt-alert-broker Rubin LSST alerts + forced photometry)...", flush=True)
    bq_client = bigquery.Client(project=proj)
    rubin_xm_df, rubin_lc_df = fetch_rubin_bigquery(targets_df, bq_client)
    print(
        f"   Pitt-Google Rubin result: xmatch_rows={len(rubin_xm_df)}, forced_phot_epochs={len(rubin_lc_df)} "
        f"across {rubin_lc_df['source_id'].nunique() if not rubin_lc_df.empty else 0} stars.",
        flush=True,
    )

    # 4. Fetch Fink LSST, ALeRCE ZTF, MAST TESS, X-ray/Pulsar, and LAMOST/APOGEE ground RVs
    print(f"4. Querying Fink LSST, ALeRCE ZTF, MAST TESS, X-ray/ATNF catalogs, and LAMOST/APOGEE RVs across {len(targets_df)} stars...", flush=True)
    ext_summaries: list[dict[str, object]] = []
    ext_lcs: list[dict[str, object]] = []
    recs = targets_df.to_dict(orient="records")
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(fetch_external_multidomain_for_star, rec): int(rec["source_id"]) for rec in recs}
        for idx, fut in enumerate(as_completed(futs), start=1):
            sm_rec, lc_list = fut.result()
            ext_summaries.append(sm_rec)
            ext_lcs.extend(lc_list)
            if idx % 15 == 0 or idx == len(recs):
                print(f"   progress: {idx}/{len(recs)} multi-domain checks complete...", flush=True)

    # Combine Rubin + ZTF external light curves
    ext_lc_df = pd.DataFrame(ext_lcs)
    all_lc_parts = [d for d in (existing_lc, rubin_lc_df, ext_lc_df) if d is not None and not d.empty]
    all_lc_df = (
        pd.concat(all_lc_parts, ignore_index=True)
        if all_lc_parts
        else pd.DataFrame(columns=["source_id", "survey", "band", "mjd", "mag", "mag_err"])
    )
    save_parquet(all_lc_df, lc_cache_path)

    # Add Rubin forced-photometry counts per star to summary
    rubin_counts = (
        rubin_lc_df.groupby("source_id", as_index=False).agg(rubin_pitt_n_epochs=("mjd", "count"))
        if not rubin_lc_df.empty
        else pd.DataFrame({"source_id": pd.Series(dtype="int64"), "rubin_pitt_n_epochs": pd.Series(dtype=int)})
    )

    md_df = targets_df.copy()
    for part_df in (flags_df, vs_df, veb_df, vcc_df, vfl_df, vrv_df, asr_df, pd.DataFrame(ext_summaries), rubin_counts):
        if not part_df.empty:
            md_df = md_df.merge(part_df.drop_duplicates(subset=["source_id"]), on="source_id", how="left")
    if "in_vari_flaring_star" not in md_df.columns:
        md_df["in_vari_flaring_star"] = False
    else:
        md_df["in_vari_flaring_star"] = md_df["in_vari_flaring_star"].fillna(False).astype(bool)
    if "rubin_pitt_n_epochs" not in md_df.columns:
        md_df["rubin_pitt_n_epochs"] = 0
    else:
        md_df["rubin_pitt_n_epochs"] = md_df["rubin_pitt_n_epochs"].fillna(0).astype(int)
    if existing_md is not None:
        md_df = pd.concat([existing_md, md_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")
    md_df = md_df.sort_values("source_id").reset_index(drop=True)
    save_parquet(md_df, summary_cache_path)

    elapsed = time.perf_counter() - t0
    print(f"\n5. Saved Phase 4 multi-domain summary ({len(md_df)} stars) in {elapsed:.1f}s!", flush=True)
    print(f"   - Gaia vari_summary entries    : {int(md_df['num_selected_g_fov'].notna().sum())} / {len(md_df)}")
    print(f"   - Gaia RVS epoch stars         : {int(rvs_epochs_df['source_id'].nunique()) if not rvs_epochs_df.empty else 0}")
    print(f"   - Rubin Pitt-Google LC stars   : {int((md_df['rubin_pitt_n_epochs'] > 0).sum())}")
    print(f"   - ZTF ALeRCE LC stars          : {int((md_df['alerce_ztf_n_det'] > 0).sum())}")
    print(f"   - NASA TESS sector stars       : {int((md_df['tess_n_sectors'] > 0).sum())}")
    print(f"   - X-Ray counterparts detected  : {int(md_df['xray_detected'].sum())}")
    print(f"   - Ground RV (LAMOST/APOGEE)    : {int((md_df['ground_rv_n_cats'] > 0).sum())}")


if __name__ == "__main__":
    main()
