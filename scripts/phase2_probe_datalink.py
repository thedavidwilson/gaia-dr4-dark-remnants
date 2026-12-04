"""Print exact column shapes and row 0 values of EPOCH_ASTROMETRY and EPOCH_FLAGS_NSS."""

from __future__ import annotations

import io
import time
from astropy.io.votable import parse as parse_votable
import requests


def get_with_retry(session: requests.Session, url: str, params: dict[str, str]) -> bytes:
    for attempt in range(5):
        r = session.get(url, params=params, timeout=60)
        if r.status_code in {408, 429, 500, 502, 503, 504}:
            time.sleep(1.5 * (2**attempt))
            continue
        r.raise_for_status()
        return r.content
    r.raise_for_status()
    return b""


def main() -> None:
    sess = requests.Session()
    sid = 2078568806098099840

    raw = get_with_retry(
        sess,
        "https://gea.esac.esa.int/data-server/data",
        {"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "LINKING_PARAMETER": "SOURCE_ID"},
    )
    vot = parse_votable(io.BytesIO(raw))
    tbl = vot.get_first_table()
    t = tbl.to_table(use_names_over_ids=True)
    print(f"EPOCH_ASTROMETRY nrows={len(t)}")
    for f in tbl.fields:
        val0 = t[f.name][0]
        print(f"  {f.name:28s} | arraysize={str(f.arraysize):6s} | dtype={f.datatype:8s} | row0={val0!r}")

    print("\nEPOCH_FLAGS_NSS:")
    raw_flg = get_with_retry(
        sess,
        "https://gea.esac.esa.int/data-server/data",
        {"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_FLAGS_NSS", "LINKING_PARAMETER": "SOURCE_ID"},
    )
    vot_flg = parse_votable(io.BytesIO(raw_flg))
    for tbl_f in vot_flg.iter_tables():
        tf = tbl_f.to_table(use_names_over_ids=True)
        print(f"  nrows={len(tf)} params={[(p.name, p.value) for p in tbl_f.params]}")
        for f in tbl_f.fields:
            print(f"  {f.name:28s} | arraysize={str(f.arraysize):6s} | dtype={f.datatype:8s} | row0={tf[f.name][0]!r}")


if __name__ == "__main__":
    main()
