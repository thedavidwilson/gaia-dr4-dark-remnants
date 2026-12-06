"""Synchronous ADQL and DataLink client for the ESA Gaia DR4 archive."""

from __future__ import annotations

import io
from pathlib import Path
import time
from astropy.io.votable import parse as parse_votable
import numpy as np
import pandas as pd
import pyvo as vo
import requests

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
ESA_GAIA_SYNC_URL = f"{ESA_GAIA_TAP_URL}/sync"
ESA_GAIA_DATALINK_URL = "https://gea.esac.esa.int/data-server/data"


def get_tap_service(tap_url: str = ESA_GAIA_TAP_URL) -> vo.dal.TAPService:
    """Return a PyVO TAPService client pointed at the ESA Gaia archive."""
    return vo.dal.TAPService(tap_url)


def run_adql(
    adql: str,
    sync_url: str = ESA_GAIA_SYNC_URL,
    maxrec: int | None = None,
    timeout: int = 180,
) -> pd.DataFrame:
    """Execute a synchronous ADQL query using UTF-8 TABLEDATA VOTable format.

    Using ``FORMAT=votable_plain`` (XML TABLEDATA) avoids PyVO/Astropy binary
    VOTable ASCII decoding errors on accented author citations (e.g., 'Mróz')
    while preserving exact int64 ``source_id`` types and array columns such as
    orbital ``correlations``.
    """
    payload: dict[str, str | int] = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "votable_plain",
        "QUERY": adql,
    }
    if maxrec is not None:
        payload["MAXREC"] = int(maxrec)

    last_exc: Exception | None = None
    for attempt in range(8):
        try:
            resp = requests.post(sync_url, data=payload, timeout=timeout)
            if resp.status_code in {408, 429, 500, 502, 503, 504}:
                wait_s = min(2.0 * (2**attempt), 20.0)
                print(f"   [Gaia TAP HTTP {resp.status_code}; retrying in {wait_s:.0f}s...]", flush=True)
                time.sleep(wait_s)
                continue
            if resp.status_code == 400:
                raise requests.HTTPError(
                    f"400 Bad Request from Gaia TAP: {resp.text[-1200:]}",
                    response=resp,
                )
            resp.raise_for_status()
            break
        except requests.HTTPError:
            raise
        except requests.RequestException as exc:
            last_exc = exc
            if attempt == 4:
                raise
            time.sleep(2.0 * (2**attempt))
    else:
        if last_exc is not None:
            raise last_exc
        resp.raise_for_status()

    vot = parse_votable(io.BytesIO(resp.content))
    for resource in vot.resources:
        for info in resource.infos:
            if info.name == "QUERY_STATUS" and str(info.value).upper() == "OVERFLOW":
                raise RuntimeError(
                    f"Gaia TAP query hit MAXREC overflow (maxrec={maxrec})! "
                    "Increase maxrec or tighten server-side ADQL filters so no candidates are truncated."
                )
    table = vot.get_first_table().to_table(use_names_over_ids=True)
    table.convert_bytestring_to_unicode()

    # Separate 1D scalar columns (handled natively by Table.to_pandas() with
    # nullable integer/boolean dtypes) from >1D array columns (e.g. correlations).
    scalar_cols = [c for c in table.colnames if table[c].ndim == 1]
    array_cols = [c for c in table.colnames if table[c].ndim > 1]

    df = table[scalar_cols].to_pandas() if scalar_cols else pd.DataFrame()
    for colname in array_cols:
        col = table[colname]
        arr = np.ma.filled(col.astype(float), np.nan)
        df[colname] = [row.tolist() for row in arr]
    return df


def list_gaia_dr4_tables(like_pattern: str = "gaiadr4.%") -> pd.DataFrame:
    """List tables matching ``like_pattern`` in TAP_SCHEMA.tables."""
    adql = f"""
    SELECT table_name, description
    FROM TAP_SCHEMA.tables
    WHERE table_name LIKE '{like_pattern}'
    ORDER BY table_name
    """
    return run_adql(adql)


def get_table_columns(table_name: str) -> pd.DataFrame:
    """Return column names, types, units, and descriptions for a TAP table."""
    adql = f"""
    SELECT column_name, datatype, unit, description
    FROM TAP_SCHEMA.columns
    WHERE table_name = '{table_name}'
    ORDER BY column_index
    """
    return run_adql(adql)


def save_parquet(df: pd.DataFrame, path: Path) -> Path:
    """Write a DataFrame to compressed Apache Parquet, creating parent dirs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(path, index=False)
    return path
