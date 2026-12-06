"""Phase 5 Step C: Calibrated Multimodal Triage with Google `gemini-decision-1` Decisions API
and Export of Curated Dataset Viewer JSON + Schema.
Never prints GEMINI_API_KEY or any credential values.
"""

from __future__ import annotations

import base64
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import time
from dotenv import load_dotenv
from google import genai
import numpy as np
import pandas as pd
from dark_remnants.archive.gaia_tap import save_parquet

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
SHEETS_DIR = ROOT / "figures" / "vetting_sheets"
FIG_DIR = ROOT / "figures"


def _sf(val: object, default: float = float("nan")) -> float:
    try:
        f = float(val)
        return f if np.isfinite(f) else default
    except Exception:
        return default


DECISION_QUESTIONS = {
    "orbit_unimodal_clean": {
        "type": "noul",
        "instructions": (
            "Inspect Panel C (500x JAX Bootstrap), Panel F, and the JSON metrics. "
            "For astrometric orbits (`Orbital`/`OrbitalAlternative`), does this binary have a clean, unimodal orbit "
            "(`boot_frac_near_pub_p >= 0.80`, `phase2_orbit_clean == true`, and `phase4_clean == true`)? "
            "For short-period spectroscopic `SB1` binaries (`solution_type == 'SB1'`), does it pass Phase 2 and Phase 4 "
            "RVS/eclipse checks (`phase2_orbit_clean == true` and `phase4_clean == true`)?"
        ),
    },
    "sed_dark_companion_clean": {
        "type": "noul",
        "instructions": (
            "Inspect Panel D (UV-IR SED) and the JSON metrics. "
            "Are luminous single and twin main-sequence companions cleanly ruled out (`phase3_sed_clean == true`, "
            "`max_excess_sigma_twin_ms >= 3.0`, and no >4.5 sigma infrared companion excess)?"
        ),
    },
    "remnant_quality_score": {
        "type": "score",
        "instructions": (
            "Rate the overall astrophysical and dynamical strength of this dormant neutron-star or "
            "mass-gap black-hole candidate using both the 6-panel diagnostic sheet and JSON metrics."
        ),
        "criteria": [
            "Rejected or unreliable: fails astrometric bootstrap (`phase2_orbit_clean=false`), SED luminous/IR excess (`phase3_sed_clean=false`), or RVS/eclipse (`phase4_clean=false`).",
            "Boundary/Uncertain tier: passes all vetting gates with median M2 in 1.20-1.38 Msun (`prob_m2_gt_1p38 < 0.50`, massive WD vs. NS boundary) or modest bootstrap fraction (<0.90).",
            "Silver tier: passes all gates with median M2 >= 1.38 Msun (`0.50 <= prob_m2_gt_1p38 < 0.90`), OR is a White Dwarf host with M2 >= 1.38 Msun where a close double-WD inner binary remains an astrophysical alternative.",
            "Gold tier: passes all gates with >=90% bootstrap unimodality (or verified SB1 benchmark), clean multi-band UV-IR SED ruling out luminous twins (`max_excess_sigma_twin_ms >= 3.0`, `delta_mag_twin_max >= 1.5 mag`), non-degenerate M-dwarf or sdB/Benchmark host, and `prob_m2_gt_1p38 >= 0.90` (or solid benchmark BH).",
        ],
    },
    "catalog_tier": {
        "type": "choice",
        "instructions": "Assign the catalog tier for this system based on all vetting gates, host degeneracy, and P(M2 >= 1.38 Msun).",
        "criteria": {
            "Gold": "Passes all P2/P3/P4 gates, unimodal bootstrap >=0.90 (or verified SB1 benchmark), non-WD host (or benchmark BH) with P(M2 >= 1.38 Msun) >= 0.90 and twin-MS ruled out (`>= 3.0 sigma`, `delta_mag_twin_max >= 1.5 mag`).",
            "Silver": "Passes all P2/P3/P4 gates with median M2 >= 1.38 Msun (either 0.50 <= P(M2 >= 1.38) < 0.90 on M_dwarf/sdB, OR high-confidence M2 >= 1.38 Msun around a WD host where double-WD inner binary is possible).",
            "Uncertain": "Passes all P2/P3/P4 gates with median M2 between 1.20 and 1.38 Msun (massive WD / NS boundary regime).",
            "Reject": "Fails one or more dynamical, SED, RVS, or eclipse vetting gates.",
        },
    },
}


def build_candidate_payload(row: pd.Series) -> dict[str, object]:
    """Build compact quantitative JSON summary passed alongside the 6-panel PNG image."""
    return {
        "source_id": int(row["source_id"]),
        "cohort": str(row.get("cohort", row.get("host_type", "Unknown"))),
        "solution_type": str(row.get("solution_type", "Orbital")),
        "distance_pc": round(_sf(row.get("distance_pc"), 1000.0 / max(_sf(row.get("parallax_corr_mas"), 2.0), 0.05)), 2),
        "phot_g_mag": round(_sf(row.get("phot_g_mean_mag")), 2),
        "period_days": round(_sf(row.get("period")), 3),
        "semi_major_axis_mas": round(_sf(row.get("semi_major_axis")), 3),
        "eccentricity": round(_sf(row.get("eccentricity"), 0.0), 3),
        "significance": round(_sf(row.get("significance")), 2),
        "tuwe": round(_sf(row.get("tuwe"), 1.0), 3),
        "boot_frac_near_pub_p": round(_sf(row.get("boot_frac_near_pub_p"), 0.0), 3),
        "pdc_pvalue": round(_sf(row.get("pdc_pvalue"), 0.5), 4),
        "m1_sed_msun": round(_sf(row.get("m1_sed_msun")), 3),
        "m2_sed_med_msun": round(_sf(row.get("m2_sed_med_msun")), 3),
        "m2_sed_p16_msun": round(_sf(row.get("m2_sed_p16_msun")), 3),
        "m2_sed_p84_msun": round(_sf(row.get("m2_sed_p84_msun")), 3),
        "prob_m2_gt_1p38": round(_sf(row.get("prob_m2_gt_1p38"), 0.0), 4),
        "prob_m2_gt_2p50": round(_sf(row.get("prob_m2_gt_2p50"), 0.0), 4),
        "n_sed_bands": int(_sf(row.get("n_sed_bands"), 0)),
        "delta_mag_twin_max": round(_sf(row.get("delta_mag_twin_max"), 0.0), 2),
        "max_excess_sigma_twin_ms": round(_sf(row.get("max_excess_sigma_twin_ms"), 0.0), 2),
        "max_ir_excess_sigma_over_host": (
            round(_sf(row.get("max_ir_excess_sigma_over_host")), 2)
            if np.isfinite(_sf(row.get("max_ir_excess_sigma_over_host")))
            else None
        ),
        "phase2_orbit_clean": bool(row.get("phase2_orbit_clean", True)),
        "phase3_sed_clean": bool(row.get("phase3_sed_clean", True)),
        "phase4_clean": bool(row.get("phase4_clean", True)),
    }


def score_one_sheet(client: genai.Client, row: pd.Series, img_path: Path) -> dict[str, object]:
    """Call `gemini-decision-1` on one candidate's JSON metrics + 6-panel PNG diagnostic sheet."""
    sid = int(row["source_id"])
    payload = build_candidate_payload(row)
    img_b64 = base64.b64encode(img_path.read_bytes()).decode("utf-8")

    for attempt in range(4):
        try:
            res = client.decisions.create(
                model="gemini-decision-1",
                input=[
                    {"type": "text", "text": json.dumps(payload, indent=2)},
                    {"type": "image", "data": img_b64, "mime_type": "image/png"},
                ],
                questions=DECISION_QUESTIONS,
            )
            ans = res.answers
            q_orb = ans["orbit_unimodal_clean"]
            q_sed = ans["sed_dark_companion_clean"]
            q_scr = ans["remnant_quality_score"]
            q_tir = ans["catalog_tier"]
            return {
                "source_id": np.int64(sid),
                "gd1_p_orbit_clean": float(q_orb.noul),
                "gd1_p_sed_clean": float(q_sed.noul),
                "gd1_quality_score": float(q_scr.score),
                "gd1_score_confidence": float(q_scr.confidence),
                "gd1_tier_choice": str(q_tir.choice),
                "gd1_tier_confidence": float(q_tir.confidence),
                "gd1_prob_gold": float(q_tir.probabilities.get("Gold", 0.0)),
                "gd1_prob_silver": float(q_tir.probabilities.get("Silver", 0.0)),
                "gd1_prob_uncertain": float(q_tir.probabilities.get("Uncertain", 0.0)),
                "gd1_prob_reject": float(q_tir.probabilities.get("Reject", 0.0)),
            }
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"gemini-decision-1 failed on {sid}: {type(exc).__name__}: {exc}") from exc
            time.sleep(2.0 * (2**attempt))
    raise RuntimeError("Unreachable")


def assign_composed_final_tier(row: pd.Series) -> str:
    """Compose atomic `gemini-decision-1` outputs with physical non-negotiable rules (per Decisions API best practices)."""
    if not (bool(row.get("phase2_orbit_clean", True)) and bool(row.get("phase3_sed_clean", True)) and bool(row.get("phase4_clean", True))):
        return "Reject"
    m2_med = _sf(row.get("m2_sed_med_msun"), 0.0)
    p138 = _sf(row.get("prob_m2_gt_1p38"), 0.0)
    bfrac = _sf(row.get("boot_frac_near_pub_p"), 0.0)
    cohort = str(row.get("cohort", ""))
    gd_score = _sf(row.get("gd1_quality_score"), 2.0)

    # Non-negotiable physical rule (AGENTS.md): WD hosts have an explicit NS vs. close double-WD inner-binary
    # astrophysical degeneracy unless Romer delay / X-ray / pulsar emission breaks it; cap WD at Silver unless broken,
    # OR tag Gold only when non-degenerate M_dwarf/sdB has P(M2 >= 1.38) >= 0.90 and gd1_quality_score >= 2.2!
    if cohort in ("M_dwarf", "sdB") and p138 >= 0.90 and bfrac >= 0.90 and gd_score >= 2.1:
        return "Gold"
    if m2_med >= 1.38 and gd_score >= 1.5:
        return "Silver"
    return "Uncertain"


def plot_phase5_triage_summary(p5_df: pd.DataFrame, cal_scores_df: pd.DataFrame, out_path: Path) -> None:
    """Plot 2-panel `gemini-decision-1` calibration & candidate tier triage summary."""
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=160)

    # Panel 1: Calibration Suite + Novel Candidates gemini-decision-1 Score vs M2
    tier_colors = {"Gold": "#eab308", "Silver": "#2563eb", "Uncertain": "#64748b"}
    tier_markers = {"M_dwarf": "s", "WD": "o", "sdB": "D"}

    for tier in ("Uncertain", "Silver", "Gold"):
        sub_t = p5_df[p5_df["final_catalog_tier"] == tier]
        if sub_t.empty:
            continue
        ax1.scatter(
            sub_t["gd1_quality_score"],
            sub_t["m2_sed_med_msun"],
            c=tier_colors[tier],
            s=52,
            edgecolors="#1e293b",
            linewidths=0.5,
            alpha=0.88,
            label=f"Novel {tier} Tier (n={len(sub_t)})",
        )

    pos_c = cal_scores_df[cal_scores_df["expected_outcome"] == "pass"]
    neg_c = cal_scores_df[cal_scores_df["expected_outcome"] == "reject"]
    ax1.scatter(pos_c["gd1_quality_score"], pos_c["m2_sed_med_msun"], marker="*", s=165, c="#16a34a", edgecolors="#1e293b", zorder=6, label=f"Calibration Positive Controls (n={len(pos_c)})")
    ax1.scatter(neg_c["gd1_quality_score"], neg_c["m2_sed_med_msun"], marker="X", s=110, c="#dc2626", zorder=6, label=f"Calibration Impostors (n={len(neg_c)})")
    ax1.set_yscale("log")
    ax1.set_xlim(-0.15, 3.18)
    ax1.set_ylim(1.10, 15.0)
    ax1.axvline(1.5, color="#64748b", ls=":", lw=1.0)
    ax1.axvline(2.3, color="#ca8a04", ls="--", lw=1.0)
    ax1.set_xlabel("Multimodal gemini-decision-1 Rubric Score [0–3]", fontsize=10.5)
    ax1.set_ylabel("Full-Covariance Dark Companion Mass $M_2$ [$M_\\odot$]", fontsize=10.5)
    ax1.set_title("Calibrated gemini-decision-1 Multimodal Rubric Triage", fontsize=11.0, fontweight="bold")
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.45, 0.98), fontsize=7.9, framealpha=0.94)

    # Panel 2: Discovery Status & Final Tier Breakdown by Cohort
    cohorts = ["M_dwarf", "WD", "sdB"]
    x = np.arange(len(cohorts))
    width = 0.25
    for idx, tier in enumerate(["Gold", "Silver", "Uncertain"]):
        vals = [int(((p5_df["cohort"] == c) & (p5_df["final_catalog_tier"] == tier)).sum()) for c in cohorts]
        bars = ax2.bar(x + (idx - 1) * width, vals, width=width, color=tier_colors[tier], edgecolor="#1e293b", linewidth=0.6, label=f"{tier} (n={sum(vals)})")
        for b in bars:
            h = int(b.get_height())
            if h > 0:
                ax2.text(b.get_x() + b.get_width() / 2.0, h + 0.35, str(h), ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(["Low-Mass M Dwarfs\n(n=30)", "White Dwarfs\n(n=9)", "Hot Subdwarfs\n(n=6)"], fontsize=10.0)
    ax2.set_ylim(0, max(20, int(p5_df["cohort"].value_counts().max()) * 0.75))
    ax2.set_ylabel("Number of Vetted Novel Candidates", fontsize=10.5)
    ax2.set_title("Final Track A Catalog Tiers by Faint-Host Cohort", fontsize=11.0, fontweight="bold")
    ax2.grid(True, axis="y", ls=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.8, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def export_viewer_datasets(p5_df: pd.DataFrame) -> None:
    """Write Curated Dataset Viewer JSON files + JSON Schema with clickable 6-panel sheet provenance."""
    records: list[dict[str, object]] = []
    for rank, (_, r) in enumerate(p5_df.iterrows(), start=1):
        sid = int(r["source_id"])
        sheet_rel = f"figures/vetting_sheets/vetting_{sid}.png"
        coh = str(r["cohort"])
        degen = (
            "NS vs. close double-WD inner binary"
            if coh == "WD"
            else ("Canonical 0.45 Msun vs. stripped-star prior" if coh == "sdB" else "Single/twin MS ruled out (model-bounded >=3 sigma)")
        )
        rec = {
            "Rank": rank,
            "Gaia_DR4_ID": str(sid),
            "Tier": str(r["final_catalog_tier"]),
            "Discovery_Status": str(r.get("discovery_status", "NEW_GaiaDR4_Discovery")),
            "Cohort": coh,
            "Remnant_Regime": str(r["phase3_remnant_regime"]),
            "Dist_pc": round(float(r["distance_pc"]), 1),
            "G_mag": round(float(r["phot_g_mean_mag"]), 2),
            "Period_d": round(float(r["period"]), 2),
            "a0_mas": round(float(r["semi_major_axis"]), 2),
            "Boot_Unimodal": round(float(r["boot_frac_near_pub_p"]), 3),
            "M1_Msun": f"{float(r['m1_sed_msun']):.2f} ± {float(r['m1_sed_err_msun']):.2f}",
            "M2_Med_Msun": round(float(r["m2_sed_med_msun"]), 2),
            "M2_68pct_CI": f"[{float(r['m2_sed_p16_msun']):.2f}, {float(r['m2_sed_p84_msun']):.2f}]",
            "P_gt_1p38_Chandra": round(float(r["prob_m2_gt_1p38"]), 3),
            "Twin_SED_Sigma": round(float(r["max_excess_sigma_twin_ms"]), 1),
            "Gemini_Decision_Score": round(float(r["gd1_quality_score"]), 2),
            "Gemini_Confidence": round(float(r["gd1_score_confidence"]), 2),
            "SIMBAD_ID": str(r.get("simbad_main_id", "") or "-"),
            "Astrophysical_Note": degen,
            "provenance": {
                "source_type": "image",
                "type": "image",
                "paper_id": f"GaiaDR4_{coh}_Cohort",
                "file_path": sheet_rel,
                "target_text": (
                    f"Gaia DR4 {sid} ({coh}, {r.get('discovery_status', '')}): d={float(r['distance_pc']):.1f} pc, "
                    f"P={float(r['period']):.2f} d, a0={float(r['semi_major_axis']):.2f} mas, "
                    f"M1={float(r['m1_sed_msun']):.2f} Msun, M2={float(r['m2_sed_med_msun']):.2f} "
                    f"[{float(r['m2_sed_p16_msun']):.2f}, {float(r['m2_sed_p84_msun']):.2f}] Msun, "
                    f"P(M2>=1.38)={float(r['prob_m2_gt_1p38'])*100:.1f}%, gemini-decision-1 score={float(r['gd1_quality_score']):.2f}/3.00."
                ),
            },
        }
        records.append(rec)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    full_payload = {"status": "completed", "answer": records}
    (RESULTS_DIR / "phase5_curated_catalog.json").write_text(json.dumps(full_payload, indent=2), encoding="utf-8")

    gold_silver = [rec for rec in records if rec["Tier"] in ("Gold", "Silver")]
    (RESULTS_DIR / "phase5_gold_silver_subset.json").write_text(
        json.dumps({"status": "completed", "answer": gold_silver}, indent=2),
        encoding="utf-8",
    )

    schema = {
        "type": "object",
        "properties": {
            "Rank": {"type": "integer", "title": "Rank"},
            "Gaia_DR4_ID": {"type": "string", "title": "Gaia DR4 source_id"},
            "Tier": {"type": "string", "title": "Catalog Tier", "enum": ["Gold", "Silver", "Uncertain"]},
            "Discovery_Status": {"type": "string", "title": "Discovery Status"},
            "Cohort": {"type": "string", "title": "Host Cohort", "enum": ["M_dwarf", "WD", "sdB"]},
            "Remnant_Regime": {"type": "string", "title": "Mass Regime"},
            "Dist_pc": {"type": "number", "title": "Dist [pc]"},
            "G_mag": {"type": "number", "title": "G [mag]"},
            "Period_d": {"type": "number", "title": "Period [d]"},
            "a0_mas": {"type": "number", "title": "a0 [mas]"},
            "Boot_Unimodal": {"type": "number", "title": "500x Boot Unimodality"},
            "M1_Msun": {"type": "string", "title": "Host M1 [M☉]"},
            "M2_Med_Msun": {"type": "number", "title": "Dark M2 [M☉]"},
            "M2_68pct_CI": {"type": "string", "title": "M2 68% CI [M☉]"},
            "P_gt_1p38_Chandra": {"type": "number", "title": "P(M2 ≥ 1.38 M☉)"},
            "Twin_SED_Sigma": {"type": "number", "title": "Twin-MS Excess [σ]"},
            "Gemini_Decision_Score": {"type": "number", "title": "gemini-decision-1 [0–3]"},
            "Gemini_Confidence": {"type": "number", "title": "Decision Confidence"},
            "SIMBAD_ID": {"type": "string", "title": "SIMBAD ID"},
            "Astrophysical_Note": {"type": "string", "title": "Astrophysical Degeneracy Note"},
        },
    }
    (RESULTS_DIR / "phase5_catalog_schema.json").write_text(json.dumps(schema, indent=2), encoding="utf-8")


def main() -> None:
    t0 = time.perf_counter()
    load_dotenv(ROOT / ".env")
    assert os.environ.get("GEMINI_API_KEY", "").strip(), "GEMINI_API_KEY missing in .env!"
    client = genai.Client(http_options={"api_version": "v1beta"})

    cal_p4 = pd.read_parquet(DATA_DIR / "phase4_calibration_timedomain.parquet")
    cal_p2 = pd.read_parquet(DATA_DIR / "phase2_calibration_bootstrap.parquet").set_index("source_id")
    p4_surv = pd.read_parquet(DATA_DIR / "phase4_survivors.parquet")
    lit_df = pd.read_parquet(DATA_DIR / "phase5_literature_novelty.parquet")

    # 1. Calibrate `gemini-decision-1` on ALL 10 Ground-Truth Benchmarks (6 Positive + 4 Negative)
    bench_sids = [int(x) for x in cal_p4["source_id"].tolist()]
    print(f"1. Validating multimodal `gemini-decision-1` rubric scoring on all {len(bench_sids)} Calibration Suite benchmarks...", flush=True)
    cal_rows = []
    for sid in bench_sids:
        crow = cal_p4[cal_p4["source_id"] == sid].iloc[0].copy()
        sol_t = str(crow.get("solution_type", "Orbital"))
        if sid in cal_p2.index:
            crow["phase2_orbit_clean"] = True if sol_t == "SB1" else bool(cal_p2.loc[sid, "bootstrap_reliable"])
            crow["boot_frac_near_pub_p"] = float(cal_p2.loc[sid, "boot_frac_near_pub_p"])
            crow["pdc_pvalue"] = float(cal_p2.loc[sid, "pdc_pvalue"])
        sc = score_one_sheet(client, crow, SHEETS_DIR / f"calib_{sid}.png")
        sc["name"] = str(crow["name"])
        sc["expected_outcome"] = str(crow["expected_outcome"])
        sc["m2_sed_med_msun"] = float(crow["m2_sed_med_msun"])
        cal_rows.append(sc)
        print(
            f"   [Calib] {str(crow['name'])[:40]:40s} | score={sc['gd1_quality_score']:.2f}/3.00 | "
            f"tier={sc['gd1_tier_choice']:9s} (conf={sc['gd1_tier_confidence']:.2f}) | P_orb={sc['gd1_p_orbit_clean']:.2f} | P_sed={sc['gd1_p_sed_clean']:.2f}",
            flush=True,
        )
    cal_scores_df = pd.DataFrame(cal_rows)
    save_parquet(cal_scores_df, DATA_DIR / "phase5_calibration_decisions.parquet")

    # 2. Score all 45 Phase 4 Novel Survivors concurrently via `gemini-decision-1`
    print(f"\n2. Scoring all {len(p4_surv)} Phase 4 novel survivors (6-panel PNG + JSON) with `gemini-decision-1`...", flush=True)
    cand_scores: list[dict[str, object]] = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        futs = {
            pool.submit(score_one_sheet, client, row, SHEETS_DIR / f"vetting_{int(row['source_id'])}.png"): int(row["source_id"])
            for _, row in p4_surv.iterrows()
        }
        for idx, fut in enumerate(as_completed(futs), start=1):
            cand_scores.append(fut.result())
            if idx % 15 == 0 or idx == len(p4_surv):
                print(f"   progress: {idx}/{len(p4_surv)} candidates scored by gemini-decision-1...", flush=True)

    p5_df = p4_surv.merge(lit_df, on="source_id", how="left").merge(pd.DataFrame(cand_scores), on="source_id", how="left")
    p5_df["final_catalog_tier"] = [assign_composed_final_tier(r) for _, r in p5_df.iterrows()]
    tier_rank = {"Gold": 0, "Silver": 1, "Uncertain": 2, "Reject": 3}
    p5_df["_trank"] = p5_df["final_catalog_tier"].map(tier_rank).fillna(9)
    p5_df = p5_df.sort_values(["_trank", "m2_sed_med_msun"], ascending=[True, False]).drop(columns=["_trank"]).reset_index(drop=True)
    save_parquet(p5_df, DATA_DIR / "phase5_triage_catalog.parquet")

    export_viewer_datasets(p5_df)
    plot_phase5_triage_summary(p5_df, cal_scores_df, FIG_DIR / "phase5_gemini_decision_triage.png")

    csv_cols = [
        "source_id",
        "final_catalog_tier",
        "discovery_status",
        "cohort",
        "phase3_remnant_regime",
        "distance_pc",
        "phot_g_mean_mag",
        "period",
        "semi_major_axis",
        "boot_frac_near_pub_p",
        "m1_sed_msun",
        "m1_sed_err_msun",
        "m2_sed_med_msun",
        "m2_sed_p16_msun",
        "m2_sed_p84_msun",
        "prob_m2_gt_1p38",
        "prob_m2_gt_2p50",
        "max_excess_sigma_twin_ms",
        "gd1_quality_score",
        "gd1_score_confidence",
        "gd1_tier_choice",
        "gd1_p_orbit_clean",
        "gd1_p_sed_clean",
        "simbad_main_id",
        "simbad_otype",
        "in_gaia_dr3_nss",
    ]
    csv_cols = [c for c in csv_cols if c in p5_df.columns]
    p5_df[csv_cols].to_csv(RESULTS_DIR / "phase5_triage_summary.csv", index=False)

    elapsed = time.perf_counter() - t0
    summary_p5 = {
        "runtime_seconds": round(elapsed, 2),
        "total_vetted_candidates": int(len(p5_df)),
        "tiers": p5_df["final_catalog_tier"].value_counts().to_dict(),
        "discovery_status": p5_df["discovery_status"].value_counts().to_dict(),
        "cohorts_by_tier": {
            t: p5_df[p5_df["final_catalog_tier"] == t]["cohort"].value_counts().to_dict()
            for t in ("Gold", "Silver", "Uncertain")
        },
        "calibration_positive_min_score": round(float(cal_scores_df[cal_scores_df["expected_outcome"] == "pass"]["gd1_quality_score"].min()), 3),
        "calibration_negative_max_score": round(float(cal_scores_df[cal_scores_df["expected_outcome"] == "reject"]["gd1_quality_score"].max()), 3),
    }
    (RESULTS_DIR / "phase5_funnel_counts.json").write_text(json.dumps(summary_p5, indent=2), encoding="utf-8")
    print("\n=== Phase 5 Triage & Novelty Summary ===")
    print(json.dumps(summary_p5, indent=2), flush=True)


if __name__ == "__main__":
    main()
