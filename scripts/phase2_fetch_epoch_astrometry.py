"""Phase 2 Step A: Download raw Gaia DR4 epoch astrometry and crowding data.

Uses polite 2-worker keep-alive connections, short socket timeouts, real-time
log flushing, and incremental Parquet checkpointing every 20 stars.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import threading
import time
import pandas as pd
import requests
from dark_remnants.archive.gaia_tap import ESA_GAIA_DATALINK_URL, run_adql, save_parquet
from dark_remnants.astrometry.transit_binner import parse_and_bin_epoch_astrometry

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"

_thread_local = threading.local()


def _get_session() -> requests.Session:
    if not hasattr(_thread_local, "session"):
        _thread_local.session = requests.Session()
    return _thread_local.session


def fetch_datalink_bytes(source_id: int, retrieval_type: str = "EPOCH_ASTROMETRY") -> bytes:
    """Fetch a single DataLink XML product with short timeout and polite backoff."""
    sess = _get_session()
    params = {
        "ID": f"Gaia DR4 {source_id}",
        "RETRIEVAL_TYPE": retrieval_type,
        "LINKING_PARAMETER": "SOURCE_ID",
    }
    for attempt in range(4):
        try:
            resp = sess.get(ESA_GAIA_DATALINK_URL, params=params, timeout=(8, 20))
            if resp.status_code in {408, 429, 500, 502, 503, 504}:
                time.sleep(1.0 * (2**attempt))
                continue
            if resp.status_code == 404:
                return b""
            resp.raise_for_status()
            return resp.content
        except requests.RequestException:
            if attempt == 3:
                return b""
            time.sleep(1.0 * (2**attempt))
    return b""


def fetch_and_bin_one_star(source_id: int) -> tuple[int, pd.DataFrame]:
    """Download EPOCH_ASTROMETRY for one star and bin into FOV transits."""
    ast_xml = fetch_datalink_bytes(source_id, "EPOCH_ASTROMETRY")
    if not ast_xml:
        return source_id, pd.DataFrame()
    df_star = parse_and_bin_epoch_astrometry(source_id, ast_xml, None)
    return source_id, df_star


def main() -> None:
    p1_df = pd.read_parquet(DATA_DIR / "phase1_candidates.parquet")
    cal_df = pd.read_parquet(DATA_DIR / "phase0_calibration_suite.parquet")
    target_ids = sorted(set(p1_df["source_id"].astype("int64").tolist()) | set(cal_df["source_id"].astype("int64").tolist()))
    print(f"1. Target list assembled: {len(target_ids)} unique stars.", flush=True)

    env_path = DATA_DIR / "phase2_environment_neighbors.parquet"
    if env_path.exists():
        env_df = pd.read_parquet(env_path)
        print(f"2. Crowding cache already present ({len(env_df)} rows).", flush=True)
    else:
        print("2. Querying gaiadr4.gaia_source_environment for crowding...", flush=True)
        id_csv = ", ".join(str(s) for s in target_ids)
        env_df = run_adql(
            f"""
            SELECT parent_source_id AS source_id, source_id AS neighbor_source_id,
                   phot_g_mean_mag AS neighbor_g_mag, distance_to_parent_source,
                   parent_env_flag, matched_to_parent
            FROM gaiadr4.gaia_source_environment
            WHERE parent_source_id IN ({id_csv})
            """,
            maxrec=50_000,
        )
        save_parquet(env_df, env_path)
        print(f"   Saved {len(env_df)} crowding rows.", flush=True)

    out_parquet = DATA_DIR / "phase2_transit_astrometry.parquet"
    existing_ids: set[int] = set()
    cached_chunks: list[pd.DataFrame] = []
    if out_parquet.exists():
        prev = pd.read_parquet(out_parquet)
        if not prev.empty:
            existing_ids = set(prev["source_id"].astype("int64").unique().tolist())
            cached_chunks.append(prev)
            print(f"   Resuming from {len(existing_ids)} already-cached stars...", flush=True)

    todo_ids = [s for s in target_ids if s not in existing_ids]
    print(f"3. Downloading & binning DataLink EPOCH_ASTROMETRY for {len(todo_ids)} stars (2 polite workers)...", flush=True)

    completed = 0
    empty_stars: list[int] = []
    t_start = time.perf_counter()
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {pool.submit(fetch_and_bin_one_star, sid): sid for sid in todo_ids}
        for fut in as_completed(futures):
            sid, df_star = fut.result()
            completed += 1
            if df_star.empty:
                empty_stars.append(sid)
            else:
                cached_chunks.append(df_star)

            if completed % 20 == 0 or completed == len(todo_ids):
                elapsed = time.perf_counter() - t_start
                if cached_chunks:
                    save_parquet(pd.concat(cached_chunks, ignore_index=True), out_parquet)
                print(
                    f"   checkpoint: {completed}/{len(todo_ids)} fetched ({elapsed:.1f}s elapsed, empty={len(empty_stars)})",
                    flush=True,
                )

    full_transits = pd.concat(cached_chunks, ignore_index=True) if cached_chunks else pd.DataFrame()
    save_parquet(full_transits, out_parquet)
    n_stars_ok = full_transits["source_id"].nunique() if not full_transits.empty else 0
    print(
        f"\n4. Saved {len(full_transits)} binned FOV transits across {n_stars_ok}/{len(target_ids)} stars to {out_parquet.relative_to(ROOT)}",
        flush=True,
    )
    if empty_stars:
        print(f"   Stars with no EPOCH_ASTROMETRY rows ({len(empty_stars)}): {empty_stars[:10]}", flush=True)


if __name__ == "__main__":
    main()
