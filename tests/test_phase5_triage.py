"""Unit and integration tests for Phase 5 multimodal `gemini-decision-1` triage,
literature novelty cross-matching, and Curated Dataset Viewer JSON exports.
"""

from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
SHEETS_DIR = ROOT / "figures" / "vetting_sheets"


def test_phase5_vetting_sheets_exist_and_nonempty() -> None:
    p4_surv = pd.read_parquet(DATA_DIR / "phase4_survivors.parquet")
    assert len(p4_surv) == 54
    for sid in p4_surv["source_id"].astype("int64"):
        p = SHEETS_DIR / f"vetting_{sid}.png"
        assert p.exists(), f"Missing 6-panel diagnostic sheet for {sid}"
        assert p.stat().st_size > 40_000, f"Unexpectedly small PNG sheet for {sid}"


def test_phase5_calibration_decisions_discriminate_controls() -> None:
    """F08 regression: verify all 10/10 Calibration Suite controls (6 positive + 4 negative) are scored and cleanly separated."""
    cal_df = pd.read_parquet(DATA_DIR / "phase5_calibration_decisions.parquet")
    assert len(cal_df) == 10
    pos = cal_df[cal_df["expected_outcome"] == "pass"]
    neg = cal_df[cal_df["expected_outcome"] == "reject"]
    assert len(pos) == 6 and len(neg) == 4
    # Every positive benchmark control must outscore every negative impostor control
    assert float(pos["gd1_quality_score"].min()) > float(neg["gd1_quality_score"].max())
    assert (neg["gd1_tier_choice"] == "Reject").all()


def test_phase5_triage_catalog_and_viewer_json_integrity() -> None:
    p5_df = pd.read_parquet(DATA_DIR / "phase5_triage_catalog.parquet")
    assert len(p5_df) == 54
    assert set(p5_df["final_catalog_tier"].unique()) <= {"Gold", "Silver", "Uncertain"}

    # Physical non-negotiable rule: WD hosts must carry explicit double-WD inner-binary note
    # and never be promoted to Gold without breaking the inner-binary degeneracy
    wd_rows = p5_df[p5_df["cohort"] == "WD"]
    assert not (wd_rows["final_catalog_tier"] == "Gold").any()

    # Gold candidates must all have P(M2 >= 1.38 Msun) >= 0.90 and >=90% bootstrap unimodality
    gold_rows = p5_df[p5_df["final_catalog_tier"] == "Gold"]
    assert len(gold_rows) >= 1
    assert (gold_rows["prob_m2_gt_1p38"] >= 0.90).all()
    assert (gold_rows["boot_frac_near_pub_p"] >= 0.90).all()

    cat_json = json.loads((RESULTS_DIR / "phase5_curated_catalog.json").read_text(encoding="utf-8"))
    assert cat_json["status"] == "completed"
    assert len(cat_json["answer"]) == 54
    for rec in cat_json["answer"]:
        prov = rec["provenance"]
        assert prov["source_type"] == "image"
        assert (ROOT / prov["file_path"]).exists()

    schema_json = json.loads((RESULTS_DIR / "phase5_catalog_schema.json").read_text(encoding="utf-8"))
    assert schema_json["type"] == "object"
    assert "Gaia_DR4_ID" in schema_json["properties"]
