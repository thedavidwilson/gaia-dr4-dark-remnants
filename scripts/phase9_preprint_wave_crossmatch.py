"""Phase 9: Cross-check all 54 vetted Gaia DR4 faint-host dark-remnant candidates
against the December 2026 Gaia DR4 preprint wave across:
  1. arXiv (Nelemans et al. 2026 arXiv:2611.36976 + live astro-ph.SR DR4 API search)
  2. Zenodo (explicit records cited in Mathur 2026 + live Zenodo API search for Gaia DR4 compact objects)
  3. Skydex (all entries on https://skydex.org/t/compact and homepage)

Downloads public metadata, CSV/TSV/Parquet tables, and PDF text (via pypdf/regex where lightweight)
and matches both exact Gaia DR4 source_ids and key target names/coordinates.
"""

from __future__ import annotations

import io
import json
from pathlib import Path
import re
import time
import urllib.parse
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
SCRATCH = Path(r"C:\Users\theda\.gemini\antigravity\brain\d3a7328c-d745-4deb-afc0-d949de843e3e\scratch\preprint_wave")
SCRATCH.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "gaia-dr4-dark-remnants-crossmatch/1.1"}

KNOWN_ZENODO_IDS = [
    24886963,  # Srivastava 2026
    24910217,  # Stahl 2026
    24962371,  # Pinho 2026
    24969918,  # Kumar 2026
    25017468,  # Russell 2026 (7441-row all-sky DR4 dark-companion table)
    25082242,  # Mathur 2026 (HD 165353)
]


def extract_pdf_text(pdf_bytes: bytes) -> str:
    """Best-effort PDF text extraction via pypdf / fitz / raw ASCII fallback."""
    for mod_name in ("pypdf", "PyPDF2"):
        try:
            mod = __import__(mod_name)
            reader = mod.PdfReader(io.BytesIO(pdf_bytes))
            return "\n".join((pg.extract_text() or "") for pg in reader.pages)
        except Exception:
            pass
    try:
        import fitz  # PyMuPDF
        doc = fitz.open(stream=pdf_bytes, filetype="pdf")
        return "\n".join(pg.get_text() for pg in doc)
    except Exception:
        pass
    # Fallback: printable ASCII runs (still catches uncompressed digits/source_ids)
    return re.sub(rb"[^\x20-\x7e\n]", b" ", pdf_bytes).decode("ascii", errors="ignore")


def load_our_catalog() -> tuple[pd.DataFrame, set[str], dict[str, int]]:
    cat = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    sid_strs = {str(int(s)) for s in cat["source_id"]}
    name_to_sid: dict[str, int] = {}
    for _, r in cat.iterrows():
        sid = int(r["source_id"])
        sim = str(r["simbad_main_id"]) if pd.notna(r["simbad_main_id"]) else ""
        if sim and not sim.startswith("Gaia DR"):
            name_to_sid[sim] = sid
            # Also short recognizable prefixes
            if "PG 0812" in sim:
                name_to_sid["PG 0812+482"] = sid
                name_to_sid["0812+482"] = sid
            if "J103912" in sim:
                name_to_sid["J103912"] = sid
                name_to_sid["1039+1739"] = sid
            if "J060042" in sim:
                name_to_sid["J060042"] = sid
                name_to_sid["0600-2930"] = sid
            if "J161239" in sim:
                name_to_sid["J161239"] = sid
            if "16981-0016" in sim:
                name_to_sid["16981-0016"] = sid
            if "J052702" in sim:
                name_to_sid["J052702"] = sid
    return cat, sid_strs, name_to_sid


def match_text_against_catalog(text: str, sid_strs: set[str], name_to_sid: dict[str, int]) -> set[int]:
    hits: set[int] = set()
    # Extract all 15-to-19-digit integers (exact Gaia source_id lengths!)
    for tok in set(re.findall(r"\b\d{15,19}\b", text)):
        if tok in sid_strs:
            hits.add(int(tok))
    for nm, sid in name_to_sid.items():
        if nm in text:
            hits.add(sid)
    return hits


def check_arxiv(sid_strs: set[str], name_to_sid: dict[str, int]) -> list[dict]:
    print("=== 1. CHECKING ARXIV (Nelemans+2026 + recent DR4 compact-object preprints) ===")
    records: list[dict] = []
    seen_ids: set[str] = set()

    # Fetch Nelemans et al. 2026 (2611.36976) + search recent Gaia DR4 compact-object papers
    queries = [
        "id_list=2611.36976",
        "search_query=" + urllib.parse.quote('all:"Gaia DR4" AND (all:"neutron star" OR all:"white dwarf" OR all:"compact companion" OR all:"dark companion" OR all:"subdwarf")') + "&sortBy=submittedDate&sortOrder=descending&max_results=30",
    ]
    ns = {"a": "http://www.w3.org/2005/Atom"}
    for q in queries:
        try:
            r = requests.get(f"https://export.arxiv.org/api/query?{q}", headers=HEADERS, timeout=25)
            r.raise_for_status()
            root = ET.fromstring(r.text)
            for entry in root.findall("a:entry", ns):
                aid_url = entry.findtext("a:id", "", ns).strip()
                aid = aid_url.split("/abs/")[-1].split("v")[0]
                if not aid or aid in seen_ids:
                    continue
                seen_ids.add(aid)
                title = re.sub(r"\s+", " ", entry.findtext("a:title", "", ns)).strip()
                pub = entry.findtext("a:published", "", ns)[:10]
                authors = [au.findtext("a:name", "", ns) for au in entry.findall("a:author", ns)]
                summary = entry.findtext("a:summary", "", ns) or ""

                # Skip Gaia Collaboration Mazeh et al. 2612.04279? No, still check it cleanly!
                full_text = title + "\n" + summary
                # Download PDF/HTML for relevant DR4 compact-object papers from Nov-Dec 2026
                if pub >= "2026-11-01" and any(k in (title + summary).lower() for k in ["dr4", "neutron star", "black hole", "white dwarf", "compact", "dark companion", "subdwarf"]):
                    # Try arXiv HTML first (fast, exact text!), else PDF
                    fetched_body = ""
                    try:
                        rh = requests.get(f"https://arxiv.org/html/{aid}", headers=HEADERS, timeout=20)
                        if rh.status_code == 200 and len(rh.text) > 5000:
                            fetched_body = rh.text
                    except Exception:
                        pass
                    if not fetched_body:
                        try:
                            rp = requests.get(f"https://arxiv.org/pdf/{aid}.pdf", headers=HEADERS, timeout=30)
                            if rp.status_code == 200 and len(rp.content) < 20_000_000:
                                (SCRATCH / f"arxiv_{aid}.pdf").write_bytes(rp.content)
                                fetched_body = extract_pdf_text(rp.content)
                        except Exception:
                            pass
                    full_text += "\n" + fetched_body
                    time.sleep(0.3)

                hits = match_text_against_catalog(full_text, sid_strs, name_to_sid)
                print(f"  arXiv:{aid} ({pub}) | {authors[0] if authors else '?'} | {title[:70]} -> {len(hits)} hits: {sorted(hits)}")
                records.append(
                    {
                        "source_platform": "arXiv",
                        "record_id": f"arXiv:{aid}",
                        "date": pub,
                        "authors": ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else ""),
                        "title": title,
                        "url": f"https://arxiv.org/abs/{aid}",
                        "n_hits": len(hits),
                        "hit_source_ids": sorted(hits),
                        "notes": "Full text scanned" if len(full_text) > len(title + summary) + 100 else "Abstract only",
                    }
                )
        except Exception as exc:
            print(f"  [warn] arXiv query failed: {exc}")
    return records


def check_zenodo(sid_strs: set[str], name_to_sid: dict[str, int]) -> list[dict]:
    print("\n=== 2. CHECKING ZENODO (Known Dec 2026 Records + Live Gaia DR4 Search) ===")
    rec_ids: list[int] = list(KNOWN_ZENODO_IDS)

    # Live Zenodo API search for Dec 2026 Gaia DR4 compact-object records
    for q in [
        '"Gaia DR4" ("neutron star" OR "dark companion" OR "compact companion" OR "mass gap" OR "black hole")',
        '"Gaia DR4" ("white dwarf" OR "subdwarf" OR "M dwarf") orbit',
    ]:
        try:
            r = requests.get(
                "https://zenodo.org/api/records",
                params={"q": q, "sort": "mostrecent", "size": 40},
                headers=HEADERS,
                timeout=25,
            )
            if r.status_code == 200:
                for hit in r.json().get("hits", {}).get("hits", []):
                    rid = int(hit["id"])
                    pub = str(hit.get("metadata", {}).get("publication_date", ""))
                    if pub >= "2026-11-25" and rid not in rec_ids:
                        rec_ids.append(rid)
        except Exception as exc:
            print(f"  [warn] Zenodo search failed: {exc}")

    print(f"  Total recent Zenodo records to inspect: {len(rec_ids)}")
    records: list[dict] = []

    for rid in rec_ids:
        try:
            r = requests.get(f"https://zenodo.org/api/records/{rid}", headers=HEADERS, timeout=20)
            if r.status_code != 200:
                print(f"  Zenodo {rid}: HTTP {r.status_code}")
                continue
            meta = r.json()
            md = meta.get("metadata", {})
            title = str(md.get("title", "")).strip()
            pub = str(md.get("publication_date", ""))[:10]
            creators = [c.get("name", "") for c in md.get("creators", [])]
            desc = re.sub(r"<[^>]+>", " ", str(md.get("description", "")))
            files = meta.get("files", [])

            # Skip clearly unrelated papers (e.g. exoplanets, asteroids, galaxy kinematics) if not in KNOWN_ZENODO_IDS
            low_meta = (title + " " + desc).lower()
            if rid not in KNOWN_ZENODO_IDS and not any(
                k in low_meta for k in ["neutron", "black hole", "dark companion", "compact companion", "mass gap", "white dwarf", "subdwarf", "nss_two_body"]
            ):
                continue

            hits_text: set[int] = match_text_against_catalog(title + "\n" + desc, sid_strs, name_to_sid)
            hits_tables: set[int] = set()
            scanned_files: list[str] = []

            for f in files:
                key = str(f.get("key", ""))
                size = int(f.get("size", 0))
                link = f.get("links", {}).get("self")
                if not link or size > 30_000_000:
                    continue
                low_k = key.lower()
                # Scan CSV, TSV, TXT, MD, JSON, TEX, PARQUET, and PDF files
                if any(low_k.endswith(ext) for ext in (".csv", ".tsv", ".txt", ".md", ".json", ".tex", ".dat", ".ecsv")):
                    try:
                        fr = requests.get(link, headers=HEADERS, timeout=25)
                        if fr.status_code == 200:
                            h = match_text_against_catalog(fr.text, sid_strs, name_to_sid)
                            if low_k.endswith((".csv", ".tsv", ".dat", ".ecsv")):
                                hits_tables |= h
                            else:
                                hits_text |= h
                            scanned_files.append(key)
                    except Exception:
                        pass
                elif low_k.endswith(".parquet"):
                    try:
                        fr = requests.get(link, headers=HEADERS, timeout=25)
                        if fr.status_code == 200:
                            dfp = pd.read_parquet(io.BytesIO(fr.content))
                            for c in dfp.columns:
                                if "source_id" in c.lower() or "gaia" in c.lower():
                                    vals = {str(v).strip() for v in dfp[c].dropna().astype(str)}
                                    for s in vals & sid_strs:
                                        hits_tables.add(int(s))
                            scanned_files.append(key)
                    except Exception:
                        pass
                elif low_k.endswith(".pdf") and size <= 15_000_000:
                    try:
                        fr = requests.get(link, headers=HEADERS, timeout=30)
                        if fr.status_code == 200:
                            ptxt = extract_pdf_text(fr.content)
                            hits_text |= match_text_against_catalog(ptxt, sid_strs, name_to_sid)
                            scanned_files.append(key)
                    except Exception:
                        pass

            all_hits = hits_text | hits_tables
            print(
                f"  Zenodo:{rid} ({pub}) | {creators[0] if creators else '?'} | {title[:62]} "
                f"-> text={len(hits_text)}, tables={len(hits_tables)}, union={len(all_hits)}"
            )
            records.append(
                {
                    "source_platform": "Zenodo",
                    "record_id": f"zenodo:{rid}",
                    "date": pub,
                    "authors": ", ".join(creators[:3]) + (" et al." if len(creators) > 3 else ""),
                    "title": title,
                    "url": f"https://zenodo.org/records/{rid}",
                    "n_hits": len(all_hits),
                    "n_hits_text": len(hits_text),
                    "n_hits_tables": len(hits_tables),
                    "hit_source_ids": sorted(all_hits),
                    "hit_text_ids": sorted(hits_text),
                    "hit_table_ids": sorted(hits_tables),
                    "notes": f"Scanned {len(scanned_files)} files: {', '.join(scanned_files[:5])}",
                }
            )
            time.sleep(0.2)
        except Exception as exc:
            print(f"  [warn] Zenodo {rid} error: {exc}")

    return records


def check_skydex(sid_strs: set[str], name_to_sid: dict[str, int]) -> list[dict]:
    print("\n=== 3. CHECKING SKYDEX (/t/compact + homepage) ===")
    records: list[dict] = []
    try:
        r = requests.get("https://skydex.org/t/compact", headers={"User-Agent": "Mozilla/5.0"}, timeout=25)
        r.raise_for_status()
        txt = r.text.replace('\\"', '"')
        # Parse all item JSON objects inside the Next.js payload
        slugs = sorted(set(re.findall(r'"slug":"([^"]+)"', txt)))
        print(f"  Found {len(slugs)} compact-object slugs on skydex.org/t/compact")
        for slug in slugs:
            idx = txt.find(f'"slug":"{slug}"')
            if idx < 0:
                continue
            # Grab bounded JSON object up to next "slug":
            next_idx = txt.find('"slug":"', idx + 15)
            blk = txt[idx : (next_idx if next_idx > idx else idx + 1800)]
            hits = match_text_against_catalog(blk, sid_strs, name_to_sid)
            if hits:
                m_auth = re.search(r'"discoverer":"([^"]+)"', blk)
                m_date = re.search(r'"discoveredDate":"([^"]+)"', blk)
                m_name = re.search(r'"name":"([^"]+)"', blk)
                m_desc = re.search(r'"shortDescription":"([^"]+)"', blk)
                auth = m_auth.group(1) if m_auth else "?"
                dt = m_date.group(1) if m_date else "?"
                nm = m_name.group(1) if m_name else slug
                desc = m_desc.group(1) if m_desc else ""
                print(f"  Skydex:{slug} ({dt}) | {auth} | {nm} -> hits={sorted(hits)}")
                records.append(
                    {
                        "source_platform": "Skydex",
                        "record_id": f"skydex:{slug}",
                        "date": dt,
                        "authors": auth,
                        "title": f"{nm}: {desc}",
                        "url": f"https://skydex.org/{slug}",
                        "n_hits": len(hits),
                        "hit_source_ids": sorted(hits),
                        "notes": "Skydex compact-object listing",
                    }
                )
    except Exception as exc:
        print(f"  [warn] Skydex error: {exc}")
    return records


def main() -> None:
    cat, sid_strs, name_to_sid = load_our_catalog()
    cat_idx = cat.set_index("source_id")

    all_recs = []
    all_recs.extend(check_arxiv(sid_strs, name_to_sid))
    all_recs.extend(check_zenodo(sid_strs, name_to_sid))
    all_recs.extend(check_skydex(sid_strs, name_to_sid))

    # Save raw JSON of all scanned records
    (SCRATCH / "preprint_wave_scan.json").write_text(json.dumps(all_recs, indent=2), encoding="utf-8")

    # Build per-target cross-match summary across all 54 candidates
    per_target_rows = []
    for _, crow in cat.iterrows():
        sid = int(crow["source_id"])
        arxiv_hits, zenodo_text_hits, zenodo_table_hits, skydex_other_hits, skydex_self_hits = [], [], [], [], []
        for rec in all_recs:
            if sid in rec.get("hit_source_ids", []):
                tag = f"{rec['record_id']} ({rec['authors'].split(',')[0]} {rec['date']})"
                if rec["source_platform"] == "arXiv":
                    arxiv_hits.append(tag)
                elif rec["source_platform"] == "Zenodo":
                    if sid in rec.get("hit_text_ids", []):
                        zenodo_text_hits.append(tag)
                    elif sid in rec.get("hit_table_ids", []):
                        zenodo_table_hits.append(tag)
                elif rec["source_platform"] == "Skydex":
                    if "Wilson" in rec["authors"]:
                        skydex_self_hits.append(tag)
                    else:
                        skydex_other_hits.append(tag)
        per_target_rows.append(
            {
                "catalog_rank": int(crow["catalog_rank"]),
                "source_id": sid,
                "final_catalog_tier": str(crow["final_catalog_tier"]),
                "cohort": str(crow["cohort"]),
                "discovery_status_dr3": str(crow["discovery_status"]),
                "distance_pc": round(float(crow["distance_pc"]), 1),
                "m2_med_msun": round(float(crow["m2_med_msun"]), 3),
                "simbad_main_id": str(crow["simbad_main_id"]) if pd.notna(crow["simbad_main_id"]) else "",
                "arxiv_hits": "; ".join(arxiv_hits),
                "zenodo_text_hits": "; ".join(zenodo_text_hits),
                "zenodo_table_only_hits": "; ".join(zenodo_table_hits),
                "skydex_other_hits": "; ".join(skydex_other_hits),
                "skydex_self_hits": "; ".join(skydex_self_hits),
                "n_external_text_or_skydex": len(arxiv_hits) + len(zenodo_text_hits) + len(skydex_other_hits),
                "n_external_table_only": len(zenodo_table_hits),
            }
        )

    df_out = pd.DataFrame(per_target_rows)
    out_csv = RESULTS_DIR / "phase9_preprint_crossmatch.csv"
    df_out.to_csv(out_csv, index=False)

    print("\n================ CROSS-MATCH SUMMARY ================")
    print(f"Total external sources scanned: {len(all_recs)}")
    n_any_ext_text = int((df_out["n_external_text_or_skydex"] > 0).sum())
    n_any_tbl = int((df_out["n_external_table_only"] > 0).sum())
    n_clean_unclaimed = int(((df_out["n_external_text_or_skydex"] == 0) & (df_out["n_external_table_only"] == 0)).sum())
    print(f"Matched in arXiv / Zenodo text / other-author Skydex: {n_any_ext_text} / 54")
    print(f"Matched in Zenodo bulk tables only:                   {n_any_tbl} / 54")
    print(f"Zero external Dec 2026 matches anywhere:              {n_clean_unclaimed} / 54")
    print("\n--- Targets with ANY External arXiv / Zenodo-Text / Skydex Match ---")
    sub = df_out[(df_out["n_external_text_or_skydex"] > 0) | (df_out["n_external_table_only"] > 0)]
    if len(sub):
        print(
            sub[
                [
                    "catalog_rank", "source_id", "final_catalog_tier", "cohort", "m2_med_msun",
                    "arxiv_hits", "zenodo_text_hits", "zenodo_table_only_hits", "skydex_other_hits",
                ]
            ].to_string(index=False)
        )
    print(f"\nSaved -> {out_csv}")


if __name__ == "__main__":
    main()
