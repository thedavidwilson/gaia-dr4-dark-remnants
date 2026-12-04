"""Verification tests for Phase 1 live Gaia DR4 candidate mining and benchmark recovery."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
CAND_PARQUET = ROOT / "data" / "phase1_candidates.parquet"


@pytest.mark.skipif(not CAND_PARQUET.exists(), reason="Requires Phase 1 candidate Parquet cache")
def test_phase1_candidates_schema_and_uniqueness() -> None:
    """Ensure Phase 1 candidate table has unique source_ids and valid Track A cohorts."""
    df = pd.read_parquet(CAND_PARQUET)
    assert len(df) > 0
    assert df["source_id"].is_unique, "Phase 1 candidate table must be deduplicated by source_id"
    assert set(df["cohort"].unique()).issubset({"WD", "sdB", "M_dwarf"})
    assert ((df["m2_dark_msun"] >= 1.20) | (df["effective_fm_msun"] >= 0.45)).all()


@pytest.mark.skipif(not CAND_PARQUET.exists(), reason="Requires Phase 1 candidate Parquet cache")
def test_phase1_recovers_all_faint_host_positive_benchmarks() -> None:
    """Verify Phase 1 live ADQL mining recovers BH21 (WD), BH6 & BH10 (sdB), and 5476577876477650944 (M_dwarf)."""
    df = pd.read_parquet(CAND_PARQUET).set_index("source_id")

    expected_faint_positives = {
        4967649197068254080: "WD",       # Gaia BH21 (0.37 Msun WD + BH at 200 pc)
        482419939396318208: "sdB",       # Gaia BH6 (sdB + BH)
        2047645660063606144: "sdB",      # Gaia BH10 (sdB + BH)
        5476577876477650944: "M_dwarf",  # DR4 low-mass star + NS-regime dark companion
    }
    for sid, expected_cohort in expected_faint_positives.items():
        assert sid in df.index, f"Missing positive faint-host benchmark {sid} from Phase 1 output!"
        assert df.loc[sid, "cohort"] == expected_cohort

    # Confirm non-faint-host benchmarks (G-dwarfs, giants, luminous B/Be stars) were excluded
    excluded_luminous = [
        2078568806098099840,  # Gaia BH11 (G-dwarf MS)
        442992311418593664,   # HIP 15429 (luminous B/Be)
        4254464831022874240,  # Giant star RVS impostor
        5606657871648966016,  # Giant star eclipsing SB1 impostor
    ]
    for sid in excluded_luminous:
        assert sid not in df.index, f"Luminous host {sid} should not appear in Track A faint-host cohorts!"
