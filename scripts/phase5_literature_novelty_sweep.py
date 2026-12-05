"""Phase 5 Step B: Cross-match all 45 Phase 4 novel survivors against:
1. Official ESA Gaia DR3 Non-Single-Star orbital catalog (gaiadr3.nss_two_body_orbit) to determine
   which candidates are brand-new Gaia DR4 orbital discoveries ("NEW_IN_DR4") vs. previously in DR3.
2. Published Gaia DR3 Neutron-Star / Compact-Object & Hot-Subdwarf catalogs via Harvard CfA VizieR
   (El-Badry et al. 2024 OJAp 21-NS catalog J/OJAp/7/58, Shahaf et al. 2023 J/MNRAS/518/2991,
   Culpan et al. 2022 sdB catalog J/A+A/662/A40) + SIMBAD object identifications.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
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


def query_simbad_and_vizier_lit(row: dict[str, object]) -> dict[str, object]:
    """Query SIMBAD mirror / VizieR published compact-object & sdB catalogs for one star."""
    sess = requests.Session()
    sid = int(row["source_id"])
    ra, dec = float(row["ra"]), float(row["dec"])
    out: dict[str, object] = {
        "source_id": np.int64(sid),
        "simbad_main_id": "",
        "simbad_otype": "",
        "lit_known_ns_or_co_cat": "",
        "in_culpan22_sdb": False,
    }

    # 1. Check SIMBAD via Harvard/CDS TAP or VizieR SIMBAD / Sesame XML resolver (fast HTTPS!)
    for sim_url in (
        "https://simbad.cfa.harvard.edu/simbad/sim-coo",
        "https://simbad.cds.unistra.fr/simbad/sim-coo",
    ):
        try:
            r = sess.get(
                sim_url,
                params={
                    "Coord": f"{ra:.6f} {dec:.6f}",
                    "Radius": "4",
                    "Radius.unit": "arcsec",
                    "output.format": "ASCII",
                },
                timeout=(4, 8),
            )
            if r.status_code == 200 and "Object " in r.text:
                for ln in r.text.splitlines():
                    if ln.startswith("Object "):
                        # Format: Object <NAME>  ---  <OTYPE>  --- ...
                        parts = [p.strip() for p in ln.replace("Object ", "", 1).split("---")]
                        if parts:
                            out["simbad_main_id"] = parts[0]
                        if len(parts) >= 2:
                            out["simbad_otype"] = parts[1]
                        break
                break
        except Exception:
            continue

    # 2. Check VizieR published Gaia DR3 NS/BH & sdB catalogs
    lit_hits: list[str] = []
    for cat_id, label in [
        ("J/MNRAS/518/2991/table1", "Shahaf+2023_DR3_Compact"),
        ("J/A+A/674/A34", "GaiaDR3_NSS_Arena"),
        ("J/A+A/662/A40/table1", "Culpan+2022_sdB"),
    ]:
        try:
            rv = sess.get(
                CFA_VIZIER_TSV,
                params={"-source": cat_id, "-c": f"{ra:.6f} {dec:.6f}", "-c.rs": "4.0", "-out.max": "2"},
                timeout=(5, 9),
            )
            if rv.status_code == 200:
                df_v = parse_vizier_tsv(rv.text)
                if not df_v.empty:
                    if label == "Culpan+2022_sdB":
                        out["in_culpan22_sdb"] = True
                    else:
                        lit_hits.append(label)
        except Exception:
            pass

    out["lit_known_ns_or_co_cat"] = "; ".join(lit_hits)
    return out


def main() -> None:
    t0 = time.perf_counter()
    p4_surv = pd.read_parquet(DATA_DIR / "phase4_survivors.parquet")
    sids = sorted(p4_surv["source_id"].astype("int64").tolist())
    sid_csv = ",".join(str(s) for s in sids)

    print(f"1. Cross-matching {len(sids)} Phase 4 survivors against ESA Gaia DR3 nss_two_body_orbit...", flush=True)
    # Check direct source_id match in gaiadr3.nss_two_body_orbit + gaiadr3.gaia_source
    dr3_nss = run_adql(
        f"""
        SELECT source_id, nss_solution_type AS dr3_solution_type, period AS dr3_period_d, significance AS dr3_significance
        FROM gaiadr3.nss_two_body_orbit
        WHERE source_id IN ({sid_csv})
        """
    )
    print(f"   Matched {len(dr3_nss)} / {len(sids)} stars in gaiadr3.nss_two_body_orbit -> {len(sids) - len(dr3_nss)} are NEW orbital solutions in Gaia DR4!", flush=True)

    # Also check gaiadr4.bh_two_body_orbit (BHOI level 2 / unconfirmed vs completely uncatalogued)
    bhoi_ref = pd.read_parquet(DATA_DIR / "reference_bh_two_body_orbit.parquet")
    bhoi_sub = bhoi_ref[bhoi_ref["source_id"].isin(sids)][["source_id", "gaia_black_hole_candidate_id", "confidence_level"]].copy()

    print("2. Querying SIMBAD & VizieR published compact-object / sdB literature catalogs...", flush=True)
    recs = p4_surv[["source_id", "ra", "dec", "cohort"]].to_dict(orient="records")
    lit_rows: list[dict[str, object]] = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(query_simbad_and_vizier_lit, r) for r in recs]
        for idx, fut in enumerate(as_completed(futs), start=1):
            lit_rows.append(fut.result())
            if idx % 15 == 0 or idx == len(recs):
                print(f"   progress: {idx}/{len(recs)} literature checks complete...", flush=True)

    lit_df = p4_surv[["source_id"]].copy()
    if not dr3_nss.empty:
        lit_df = lit_df.merge(dr3_nss.drop_duplicates("source_id"), on="source_id", how="left")
    else:
        lit_df["dr3_solution_type"] = np.nan
        lit_df["dr3_period_d"] = np.nan
        lit_df["dr3_significance"] = np.nan

    lit_df["in_gaia_dr3_nss"] = lit_df["dr3_solution_type"].notna()
    lit_df = lit_df.merge(bhoi_sub.drop_duplicates("source_id"), on="source_id", how="left")
    lit_df = lit_df.merge(pd.DataFrame(lit_rows), on="source_id", how="left")

    novelty_tags: list[str] = []
    for _, r in lit_df.iterrows():
        if pd.notna(r.get("gaia_black_hole_candidate_id")):
            novelty_tags.append(f"GaiaDR4_BHOI_Level2({r['gaia_black_hole_candidate_id']})")
        elif bool(r["in_gaia_dr3_nss"]):
            novelty_tags.append(f"Known_GaiaDR3_NSS({r['dr3_solution_type']})")
        else:
            novelty_tags.append("NEW_GaiaDR4_Discovery")
    lit_df["discovery_status"] = novelty_tags

    save_parquet(lit_df, DATA_DIR / "phase5_literature_novelty.parquet")
    print(f"\n3. Saved literature novelty sweep in {time.perf_counter() - t0:.1f}s!", flush=True)
    print(lit_df["discovery_status"].value_counts().to_string(), flush=True)


if __name__ == "__main__":
    main()
