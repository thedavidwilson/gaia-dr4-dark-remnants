"""Phase 7: Archival public-spectra & radial-velocity sweep across all 54 vetted Gaia DR4
faint-host dark-remnant candidates.

Queries live public astronomical archives:
  1. SDSS DR19 (SDSS-I through SDSS-V Milky Way Mapper):
     - `allspec` & `SpecObjAll` (cone search)
     - `boss_net_boss_visit` (BOSS single-visit RVs & Teff/logg/[Fe/H])
     - `corv_boss_visit` (dedicated White Dwarf single-visit Balmer RVs)
     - `m_dwarf_type_boss_visit` (M-dwarf spectral subtypes & visit RVs)
     - `apogee_drp_allvisit` (APOGEE single-visit NIR RVs)
  2. ESO Science Archive (`archive.eso.org/tap_obs/sync`, `ivoa.ObsCore`):
     - VLT/X-shooter, UVES, ESPRESSO, FORS2, MUSE, FEROS, HARPS, 4MOST, etc.
  3. Keck Observatory Archive (`koa.ipac.caltech.edu/TAP/sync`):
     - HIRES, DEIMOS, LRIS, ESI, NIRES, KCWI, MOSFIRE, NIRSPEC.
  4. VizieR Spectroscopic Surveys (`vizier.cfa.harvard.edu/viz-bin/asu-tsv`):
     - DESI EDR/DR1 (`VII/292` + DESI MWS `J/ApJ/947/37` / `J/MNRAS/533/1012`)
     - LAMOST DR7 LRS (`V/156/dr7lrs`) & MRS (`V/156/dr7mrs`)
     - APOGEE DR17 (`III/284/allstars`), GALAH DR3 (`J/MNRAS/506/150`)
     - SDSS/Gaia spectroscopic WD catalogs (`J/MNRAS/486/2169`, `J/MNRAS/508/3877`)
  5. MAST Spectroscopic Archive (`mast.stsci.edu/api/v0/invoke`):
     - HST (COS, STIS, FOS, GHRS), FUSE, JWST spectroscopy.
  6. Note on Gemini Observatory Archive:
     - Anonymous access to `archive.gemini.edu` currently returns HTTP 403 (login required)
       and CADC TAP times out; recorded explicitly rather than silently omitted.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import time
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"

SDSS_DR19_SQL = "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch"
ESO_TAP_SYNC = "https://archive.eso.org/tap_obs/sync"
KOA_TAP_SYNC = "https://koa.ipac.caltech.edu/TAP/sync"
CFA_VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
MAST_INVOKE = "https://mast.stsci.edu/api/v0/invoke"

C_KMS = 299792.458


def _sf(val: object) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else float("nan")
    except Exception:
        return float("nan")


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    ddec = (dec2 - dec1) * 3600.0
    dra = ((ra2 - ra1 + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(0.5 * (dec1 + dec2))) * 3600.0
    return float(np.hypot(dra, ddec))


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    blocks = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(blocks) < 3:
        return pd.DataFrame()
    start_idx = 1
    while start_idx < len(blocks) and (set(blocks[start_idx].replace("\t", "").strip()) <= {"-"} or start_idx == 1):
        start_idx += 1
    if start_idx >= len(blocks):
        return pd.DataFrame()
    body = "\n".join([blocks[0]] + blocks[start_idx:])
    try:
        return pd.read_csv(io.StringIO(body), sep="\t", skipinitialspace=True)
    except Exception:
        return pd.DataFrame()


def run_sdss_sql(sql: str, timeout: int = 40) -> list[dict[str, object]]:
    for attempt in range(3):
        try:
            r = requests.get(SDSS_DR19_SQL, params={"cmd": sql, "format": "json"}, timeout=(10, timeout))
            if r.status_code == 200:
                payload = r.json()
                if payload and isinstance(payload, list):
                    return payload[0].get("Rows", []) or []
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return []


def query_sdss_dr19_batch(cat: pd.DataFrame) -> list[dict[str, object]]:
    """Query SDSS DR19 (SDSS-I through SDSS-V MWM) by gaia_dr3_source_id AND cone search."""
    hits: list[dict[str, object]] = []
    sids = [int(s) for s in cat["source_id"]]
    sid_csv = ",".join(str(s) for s in sids)

    print("1. Querying SDSS DR19 (SDSS-V MWM BOSS/corv/M-dwarf/APOGEE + SDSS-I..IV SpecObjAll)...", flush=True)

    # 1a. SDSS-V boss_net_boss_visit (by gaia_dr3_source_id)
    rows = run_sdss_sql(
        f"""
        SELECT gaia_dr3_source_id AS source_id, mjd, snr, exptime, telescope, release,
               v_rad, e_v_rad, xcsao_v_rad, xcsao_e_v_rad, teff, logg, fe_h, flag_bad
        FROM boss_net_boss_visit
        WHERE gaia_dr3_source_id IN ({sid_csv})
        """
    )
    print(f"   SDSS-V boss_net_boss_visit hits: {len(rows)}", flush=True)
    for r in rows:
        rv = _sf(r.get("v_rad"))
        rve = _sf(r.get("e_v_rad"))
        if not np.isfinite(rv):
            rv = _sf(r.get("xcsao_v_rad"))
            rve = _sf(r.get("xcsao_e_v_rad"))
        hits.append(
            {
                "source_id": int(r["source_id"]),
                "archive": "SDSS-V_DR19",
                "instrument": f"BOSS({r.get('telescope', '')})",
                "obs_mjd": _sf(r.get("mjd")),
                "exptime_s": _sf(r.get("exptime")),
                "rv_kms": rv,
                "rv_err_kms": rve,
                "teff_k": _sf(r.get("teff")),
                "logg": _sf(r.get("logg")),
                "spectral_type": f"boss_net(Fe/H={_sf(r.get('fe_h')):.2f})" if np.isfinite(_sf(r.get("fe_h"))) else "boss_net",
                "snr": _sf(r.get("snr")),
                "sep_arcsec": 0.0,
                "obs_id": f"mjd={r.get('mjd')}",
            }
        )

    # 1b. SDSS-V corv_boss_visit (White Dwarf dedicated Balmer RVs!)
    rows = run_sdss_sql(
        f"""
        SELECT gaia_dr3_source_id AS source_id, mjd, snr, exptime, telescope,
               v_rad, e_v_rad, teff, logg, rchi2
        FROM corv_boss_visit
        WHERE gaia_dr3_source_id IN ({sid_csv})
        """
    )
    print(f"   SDSS-V corv_boss_visit (WD) hits: {len(rows)}", flush=True)
    for r in rows:
        hits.append(
            {
                "source_id": int(r["source_id"]),
                "archive": "SDSS-V_DR19_WD_corv",
                "instrument": f"BOSS({r.get('telescope', '')})",
                "obs_mjd": _sf(r.get("mjd")),
                "exptime_s": _sf(r.get("exptime")),
                "rv_kms": _sf(r.get("v_rad")),
                "rv_err_kms": _sf(r.get("e_v_rad")),
                "teff_k": _sf(r.get("teff")),
                "logg": _sf(r.get("logg")),
                "spectral_type": "WD(corv)",
                "snr": _sf(r.get("snr")),
                "sep_arcsec": 0.0,
                "obs_id": f"corv_mjd={r.get('mjd')}",
            }
        )

    # 1c. SDSS-V m_dwarf_type_boss_visit
    rows = run_sdss_sql(
        f"""
        SELECT gaia_dr3_source_id AS source_id, mjd, snr, exptime, telescope,
               xcsao_v_rad, xcsao_e_v_rad, spectral_type, sub_type, flag_bad
        FROM m_dwarf_type_boss_visit
        WHERE gaia_dr3_source_id IN ({sid_csv})
        """
    )
    print(f"   SDSS-V m_dwarf_type_boss_visit hits: {len(rows)}", flush=True)
    for r in rows:
        st = f"{r.get('spectral_type', '')}{r.get('sub_type', '')}".strip()
        hits.append(
            {
                "source_id": int(r["source_id"]),
                "archive": "SDSS-V_DR19_Mdwarf",
                "instrument": f"BOSS({r.get('telescope', '')})",
                "obs_mjd": _sf(r.get("mjd")),
                "exptime_s": _sf(r.get("exptime")),
                "rv_kms": _sf(r.get("xcsao_v_rad")),
                "rv_err_kms": _sf(r.get("xcsao_e_v_rad")),
                "teff_k": float("nan"),
                "logg": float("nan"),
                "spectral_type": st or "M_dwarf",
                "snr": _sf(r.get("snr")),
                "sep_arcsec": 0.0,
                "obs_id": f"mdwarf_mjd={r.get('mjd')}",
            }
        )

    # 1d. SDSS-I..V SpecObjAll & allspec cone search (catches stars without gaia_dr3_source_id match!)
    def _sdss_cone(rec: dict[str, object]) -> list[dict[str, object]]:
        sid = int(rec["source_id"])
        ra, dec = float(rec["ra_deg"]), float(rec["dec_deg"])
        out: list[dict[str, object]] = []
        # 5 arcsec cone (0.0833 arcmin) on SpecObjAll
        rs = run_sdss_sql(
            f"""
            SELECT s.specObjID, s.plate, s.mjd, s.fiberID, s.instrument, s.survey,
                   s.class, s.subClass, s.z, s.zErr, s.snMedian, s.ra, s.dec
            FROM SpecObjAll s
            JOIN dbo.fGetNearbySpecObjAllEq({ra:.6f}, {dec:.6f}, 0.12) n ON s.specObjID = n.specObjID
            """,
            timeout=25,
        )
        for r in rs:
            sep = ang_sep_arcsec(ra, dec, _sf(r.get("ra")), _sf(r.get("dec")))
            if sep <= 5.0:
                z_val = _sf(r.get("z"))
                z_err = _sf(r.get("zErr"))
                out.append(
                    {
                        "source_id": sid,
                        "archive": "SDSS_SpecObjAll",
                        "instrument": str(r.get("instrument", "SDSS")),
                        "obs_mjd": _sf(r.get("mjd")),
                        "exptime_s": float("nan"),
                        "rv_kms": z_val * C_KMS if np.isfinite(z_val) else float("nan"),
                        "rv_err_kms": abs(z_err) * C_KMS if np.isfinite(z_err) else float("nan"),
                        "teff_k": float("nan"),
                        "logg": float("nan"),
                        "spectral_type": f"{r.get('class', '')}:{r.get('subClass', '')}".strip(":"),
                        "snr": _sf(r.get("snMedian")),
                        "sep_arcsec": round(sep, 2),
                        "obs_id": f"plate={r.get('plate')},mjd={r.get('mjd')},fib={r.get('fiberID')}",
                    }
                )
        # Also check DR19 allspec bounding box (catches SDSS-V FPS fields!)
        dra = 0.002 / max(np.cos(np.deg2rad(dec)), 0.1)
        ra_rows = run_sdss_sql(
            f"""
            SELECT allspec_id, sdss_phase, instrument, mjd, survey, programname, ra, dec, cas_url
            FROM allspec
            WHERE ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f}
              AND dec BETWEEN {dec - 0.002:.6f} AND {dec + 0.002:.6f}
            """,
            timeout=25,
        )
        for r in ra_rows:
            sep = ang_sep_arcsec(ra, dec, _sf(r.get("ra")), _sf(r.get("dec")))
            if sep <= 5.0:
                out.append(
                    {
                        "source_id": sid,
                        "archive": f"SDSS_allspec_p{r.get('sdss_phase', '')}",
                        "instrument": str(r.get("instrument", "")),
                        "obs_mjd": _sf(r.get("mjd")),
                        "exptime_s": float("nan"),
                        "rv_kms": float("nan"),
                        "rv_err_kms": float("nan"),
                        "teff_k": float("nan"),
                        "logg": float("nan"),
                        "spectral_type": f"{r.get('survey', '')}/{r.get('programname', '')}",
                        "snr": float("nan"),
                        "sep_arcsec": round(sep, 2),
                        "obs_id": str(r.get("allspec_id", "")),
                    }
                )
        return out

    with ThreadPoolExecutor(max_workers=6) as pool:
        for res in pool.map(_sdss_cone, cat.to_dict(orient="records")):
            hits.extend(res)
    print(f"   Total SDSS DR19 hits (incl. SpecObjAll & allspec): {len(hits)}", flush=True)
    return hits


def query_eso_vlt(cat: pd.DataFrame) -> list[dict[str, object]]:
    """Query ESO Science Archive ObsCore TAP for all public/archival VLT/La Silla spectra."""
    print("2. Querying ESO Science Archive (VLT X-shooter, UVES, ESPRESSO, FORS2, MUSE, HARPS, FEROS)...", flush=True)
    hits: list[dict[str, object]] = []

    def _one_eso(rec: dict[str, object]) -> list[dict[str, object]]:
        sid = int(rec["source_id"])
        ra, dec = float(rec["ra_deg"]), float(rec["dec_deg"])
        if dec > 35.0:
            return []  # ESO Paranal/La Silla cannot observe dec > +35 deg
        dra = 0.0025 / max(np.cos(np.deg2rad(dec)), 0.1)
        q = (
            "SELECT instrument_name, target_name, s_ra, s_dec, t_min, t_exptime, "
            "obs_release_date, dp_id, em_min, em_max "
            "FROM ivoa.ObsCore "
            f"WHERE dataproduct_type = 'spectrum' "
            f"AND s_ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} "
            f"AND s_dec BETWEEN {dec - 0.0025:.6f} AND {dec + 0.0025:.6f}"
        )
        out: list[dict[str, object]] = []
        for attempt in range(2):
            try:
                r = requests.get(
                    ESO_TAP_SYNC,
                    params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
                    timeout=(10, 30),
                )
                if r.status_code == 200:
                    data = r.json().get("data", [])
                    for row in data:
                        sep = ang_sep_arcsec(ra, dec, _sf(row[2]), _sf(row[3]))
                        if sep <= 6.0:
                            out.append(
                                {
                                    "source_id": sid,
                                    "archive": "ESO_Archive",
                                    "instrument": str(row[0]),
                                    "obs_mjd": _sf(row[4]),
                                    "exptime_s": _sf(row[5]),
                                    "rv_kms": float("nan"),
                                    "rv_err_kms": float("nan"),
                                    "teff_k": float("nan"),
                                    "logg": float("nan"),
                                    "spectral_type": f"target={row[1]} (rel={str(row[6])[:10]})",
                                    "snr": float("nan"),
                                    "sep_arcsec": round(sep, 2),
                                    "obs_id": str(row[7]),
                                }
                            )
                    return out
            except Exception:
                time.sleep(1.0)
        return out

    with ThreadPoolExecutor(max_workers=5) as pool:
        for res in pool.map(_one_eso, cat.to_dict(orient="records")):
            hits.extend(res)
    print(f"   Total ESO VLT/La Silla spectrum hits: {len(hits)}", flush=True)
    return hits


def query_keck_koa(cat: pd.DataFrame) -> list[dict[str, object]]:
    """Query Keck Observatory Archive TAP across HIRES, DEIMOS, LRIS, ESI, NIRES, KCWI, MOSFIRE, NIRSPEC."""
    print("3. Querying Keck Observatory Archive (HIRES, DEIMOS, LRIS, ESI, NIRES, KCWI, MOSFIRE, NIRSPEC)...", flush=True)
    hits: list[dict[str, object]] = []
    tables = ["koa_hires", "koa_deimos", "koa_lris", "koa_esi", "koa_nires", "koa_kcwi", "koa_mosfire", "koa_nirspec"]

    # Build a combined OR bounding-box WHERE clause for all northern/equatorial targets (dec > -45)
    north = cat[cat["dec_deg"] > -45.0].copy()
    box_clauses = []
    for _, r in north.iterrows():
        ra, dec = float(r["ra_deg"]), float(r["dec_deg"])
        dra = 0.004 / max(np.cos(np.deg2rad(dec)), 0.1)
        box_clauses.append(f"(ra BETWEEN {ra - dra:.5f} AND {ra + dra:.5f} AND dec BETWEEN {dec - 0.004:.5f} AND {dec + 0.004:.5f})")
    where_or = " OR ".join(box_clauses)

    for tbl in tables:
        q = f"SELECT koaid, instrume, targname, ra, dec, utdatetime, progid, progpi, propint FROM {tbl} WHERE ({where_or})"
        try:
            r = requests.get(
                KOA_TAP_SYNC,
                params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
                timeout=(10, 35),
            )
            if r.status_code != 200:
                # Some tables use different target col name; fallback without targname
                q2 = f"SELECT koaid, instrume, ra, dec, utdatetime, progid, propint FROM {tbl} WHERE ({where_or})"
                r = requests.get(
                    KOA_TAP_SYNC,
                    params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q2},
                    timeout=(10, 35),
                )
            if r.status_code == 200:
                rows = r.json()
                if isinstance(rows, list):
                    for row in rows:
                        r_ra = _sf(row.get("ra"))
                        r_dec = _sf(row.get("dec"))
                        if not (np.isfinite(r_ra) and np.isfinite(r_dec)):
                            continue
                        # Match to closest catalog star within 8 arcsec
                        for _, cr in north.iterrows():
                            sep = ang_sep_arcsec(float(cr["ra_deg"]), float(cr["dec_deg"]), r_ra, r_dec)
                            if sep <= 8.0:
                                hits.append(
                                    {
                                        "source_id": int(cr["source_id"]),
                                        "archive": "Keck_KOA",
                                        "instrument": str(row.get("instrume", tbl.replace("koa_", "").upper())),
                                        "obs_mjd": float("nan"),
                                        "exptime_s": float("nan"),
                                        "rv_kms": float("nan"),
                                        "rv_err_kms": float("nan"),
                                        "teff_k": float("nan"),
                                        "logg": float("nan"),
                                        "spectral_type": f"targ={row.get('targname', '')} prog={row.get('progid', '')} ({str(row.get('utdatetime', ''))[:10]})",
                                        "snr": float("nan"),
                                        "sep_arcsec": round(sep, 2),
                                        "obs_id": str(row.get("koaid", "")),
                                    }
                                )
        except Exception as exc:
            print(f"   [KOA {tbl} warning: {exc}]", flush=True)
    print(f"   Total Keck KOA hits: {len(hits)}", flush=True)
    return hits


def query_vizier_and_mast(cat: pd.DataFrame) -> list[dict[str, object]]:
    """Query VizieR (DESI EDR/DR1, LAMOST DR7 LRS/MRS, APOGEE DR17, GALAH DR3) & MAST (HST/JWST/FUSE)."""
    print("4. Querying VizieR (DESI, LAMOST LRS/MRS, APOGEE DR17, GALAH DR3) & MAST (HST/JWST/FUSE)...", flush=True)
    hits: list[dict[str, object]] = []

    def _one_star(rec: dict[str, object]) -> list[dict[str, object]]:
        sess = requests.Session()
        sid = int(rec["source_id"])
        ra, dec = float(rec["ra_deg"]), float(rec["dec_deg"])
        out: list[dict[str, object]] = []

        # VizieR spectroscopic catalogs
        viz_cats = [
            ("V/156/dr7lrs", "LAMOST_DR7_LRS", "z", "e_z", "SubClass", "MJD", True),
            ("V/156/dr7mrs", "LAMOST_DR7_MRS", "RVb0", "e_RVb0", "Class", "MJD", False),
            ("III/284/allstars", "APOGEE_DR17", "Vhelio", "Vscatter", "Teff", "MJD", False),
            ("J/MNRAS/506/150/catalog", "GALAH_DR3", "RV", "e_RV", "Teff", "MJD", False),
            ("VII/292/edr_spec", "DESI_EDR", "z", "e_z", "SpType", "MJD", True),
            ("J/MNRAS/533/1012/mws", "DESI_EDR_MWS", "RV", "e_RV", "SpType", "MJD", False),
            ("J/MNRAS/486/2169/table1", "SDSS_WD_Kepler19", "RV", "e_RV", "Type", "MJD", False),
        ]
        for cat_id, lbl, rv_col, rve_col, cls_col, mjd_col, is_z in viz_cats:
            try:
                r = sess.get(
                    CFA_VIZIER_TSV,
                    params={"-source": cat_id, "-c": f"{ra:.6f} {dec:.6f}", "-c.rs": "5.0", "-out.max": "20", "-out.all": "1"},
                    timeout=(6, 12),
                )
                if r.status_code == 200:
                    df = parse_vizier_tsv(r.text)
                    if not df.empty:
                        for _, vr in df.iterrows():
                            rv_raw = _sf(vr.get(rv_col))
                            rve_raw = _sf(vr.get(rve_col))
                            rv = rv_raw * C_KMS if (is_z and np.isfinite(rv_raw)) else rv_raw
                            rve = abs(rve_raw) * C_KMS if (is_z and np.isfinite(rve_raw)) else rve_raw
                            out.append(
                                {
                                    "source_id": sid,
                                    "archive": lbl,
                                    "instrument": lbl,
                                    "obs_mjd": _sf(vr.get(mjd_col)),
                                    "exptime_s": float("nan"),
                                    "rv_kms": rv,
                                    "rv_err_kms": rve,
                                    "teff_k": _sf(vr.get("Teff")),
                                    "logg": _sf(vr.get("logg")),
                                    "spectral_type": str(vr.get(cls_col, "")),
                                    "snr": _sf(vr.get("snrg", vr.get("SNR", float("nan")))),
                                    "sep_arcsec": _sf(vr.get("_r", float("nan"))),
                                    "obs_id": str(vr.get("ObsID", vr.get("TargetID", vr.get("APOGEE", "")))),
                                }
                            )
            except Exception:
                pass

        # MAST HST/JWST/FUSE spectroscopy cone search
        try:
            payload = {
                "service": "Mast.Caom.Filtered.Position",
                "format": "json",
                "params": {
                    "columns": "obs_collection,instrument_name,target_name,dataproduct_type,t_min,t_exptime,obs_id,distance",
                    "filters": [
                        {"paramName": "dataproduct_type", "values": ["spectrum"]},
                        {"paramName": "obs_collection", "values": ["HST", "JWST", "FUSE", "IUE"]},
                    ],
                    "position": f"{ra:.6f}, {dec:.6f}, 0.002",
                },
            }
            rm = sess.post(MAST_INVOKE, data={"request": json.dumps(payload)}, timeout=(8, 15))
            if rm.status_code == 200:
                rows = rm.json().get("data", []) or []
                for mr in rows:
                    sep = _sf(mr.get("distance")) * 3600.0 if np.isfinite(_sf(mr.get("distance"))) else 0.0
                    if sep <= 6.0:
                        out.append(
                            {
                                "source_id": sid,
                                "archive": f"MAST_{mr.get('obs_collection', '')}",
                                "instrument": str(mr.get("instrument_name", "")),
                                "obs_mjd": _sf(mr.get("t_min")),
                                "exptime_s": _sf(mr.get("t_exptime")),
                                "rv_kms": float("nan"),
                                "rv_err_kms": float("nan"),
                                "teff_k": float("nan"),
                                "logg": float("nan"),
                                "spectral_type": f"target={mr.get('target_name', '')}",
                                "snr": float("nan"),
                                "sep_arcsec": round(sep, 2),
                                "obs_id": str(mr.get("obs_id", "")),
                            }
                        )
        except Exception:
            pass
        return out

    with ThreadPoolExecutor(max_workers=6) as pool:
        for res in pool.map(_one_star, cat.to_dict(orient="records")):
            hits.extend(res)
    print(f"   Total VizieR + MAST hits: {len(hits)}", flush=True)
    return hits


def main() -> None:
    t0 = time.perf_counter()
    cat = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    print(f"Starting archival public-spectra sweep across all {len(cat)} vetted Gaia DR4 candidates...", flush=True)

    all_hits: list[dict[str, object]] = []
    all_hits.extend(query_sdss_dr19_batch(cat))
    all_hits.extend(query_eso_vlt(cat))
    all_hits.extend(query_keck_koa(cat))
    all_hits.extend(query_vizier_and_mast(cat))

    hits_df = pd.DataFrame(all_hits)
    if hits_df.empty:
        hits_df = pd.DataFrame(
            columns=[
                "source_id", "archive", "instrument", "obs_mjd", "exptime_s",
                "rv_kms", "rv_err_kms", "teff_k", "logg", "spectral_type",
                "snr", "sep_arcsec", "obs_id",
            ]
        )
    else:
        hits_df = hits_df.sort_values(["source_id", "archive", "obs_mjd"]).reset_index(drop=True)
    hits_df.to_parquet(DATA_DIR / "phase7_archival_spectra_hits.parquet", index=False)

    # Summarize per candidate
    summary_rows: list[dict[str, object]] = []
    for _, cr in cat.iterrows():
        sid = int(cr["source_id"])
        sub = hits_df[hits_df["source_id"] == sid] if not hits_df.empty else pd.DataFrame()
        archives = sorted(sub["archive"].unique().tolist()) if not sub.empty else []
        rv_sub = sub[np.isfinite(sub["rv_kms"])] if not sub.empty else pd.DataFrame()
        # Deduplicate RV epochs by rounded MJD (0.1 d) + archive
        if not rv_sub.empty:
            rv_dedup = rv_sub.copy()
            rv_dedup["mjd_key"] = rv_dedup["obs_mjd"].round(1).fillna(-1.0)
            rv_dedup = rv_dedup.drop_duplicates(subset=["archive", "mjd_key"])
            n_rv = len(rv_dedup)
            rv_min = float(rv_dedup["rv_kms"].min())
            rv_max = float(rv_dedup["rv_kms"].max())
            drv = rv_max - rv_min if n_rv >= 2 else float("nan")
        else:
            n_rv, rv_min, rv_max, drv = 0, float("nan"), float("nan"), float("nan")

        k1_pred = float(cr["k1_pred_kms"])
        spec_types = sorted({str(x) for x in sub["spectral_type"].dropna().tolist() if str(x).strip() and str(x) != "nan"}) if not sub.empty else []
        summary_rows.append(
            {
                "catalog_rank": int(cr["catalog_rank"]),
                "source_id": sid,
                "final_catalog_tier": str(cr["final_catalog_tier"]),
                "cohort": str(cr["cohort"]),
                "simbad_main_id": str(cr["simbad_main_id"]) if pd.notna(cr["simbad_main_id"]) else "",
                "phot_g_mag": float(cr["phot_g_mag"]),
                "period_d": float(cr["period_d"]),
                "m2_med_msun": float(cr["m2_med_msun"]),
                "k1_pred_kms": k1_pred,
                "n_archival_records": int(len(sub)),
                "archives_hit": "; ".join(archives),
                "n_rv_epochs": int(n_rv),
                "rv_min_kms": round(rv_min, 2) if np.isfinite(rv_min) else np.nan,
                "rv_max_kms": round(rv_max, 2) if np.isfinite(rv_max) else np.nan,
                "delta_rv_kms": round(drv, 2) if np.isfinite(drv) else np.nan,
                "delta_rv_over_2k1": round(drv / (2.0 * k1_pred), 2) if (np.isfinite(drv) and k1_pred > 0) else np.nan,
                "archival_notes": " | ".join(spec_types[:4]),
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(RESULTS_DIR / "phase7_archival_spectra_summary.csv", index=False)

    matched = sum_df[sum_df["n_archival_records"] > 0]
    elapsed = time.perf_counter() - t0
    print(f"\nCompleted archival public-spectra sweep in {elapsed:.1f}s!", flush=True)
    print(f"Stars with >=1 archival spectrum record: {len(matched)} / {len(cat)}", flush=True)
    print(f"Stars with >=2 archival RV epochs     : {int((sum_df['n_rv_epochs'] >= 2).sum())} / {len(cat)}", flush=True)
    if not matched.empty:
        print("\n=== ARCHIVAL SPECTRA MATCHES ===")
        cols = [
            "catalog_rank", "source_id", "final_catalog_tier", "cohort", "simbad_main_id",
            "phot_g_mag", "k1_pred_kms", "n_archival_records", "n_rv_epochs", "delta_rv_kms", "archives_hit", "archival_notes"
        ]
        print(matched[cols].to_string(index=False))


if __name__ == "__main__":
    main()
