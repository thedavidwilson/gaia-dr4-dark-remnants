"""Unit tests for Phase 1 faint-host CMD cohort classification and mass priors."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from dark_remnants.cohorts import (
    classify_faint_host_cohort,
    classify_remnant_regime,
    compute_cmd_quantities,
    estimate_host_mass_prior,
)


def test_benchmark_cohort_assignments() -> None:
    """Verify BH21->WD, BH6/BH10->sdB, 5476577876477650944->M_dwarf, and MS/giants->other."""
    # Order: BH21 (WD), BH6 (sdB), BH10 (sdB), 5476577876477650944 (M_dwarf), BH11 (G-MS), HIP 15429 (B/Be)
    g_mag = np.array([18.299, 14.814, 16.439, 19.082, 15.709, 9.572])
    bp_rp = np.array([0.322, -0.080, 0.169, 3.471, 1.059, 0.867])
    plx_corr = np.array([5.019, 1.251, 0.439, 4.758, 0.876, 0.537])
    ag = np.array([-0.091, 0.416, 0.747, 0.586, 0.399, 2.231])
    ebprp = np.array([-0.047, 0.211, 0.378, 0.410, 0.199, 1.184])
    var_cls = pd.Series([None, None, "SDB", None, None, None])

    cmd = compute_cmd_quantities(g_mag, bp_rp, plx_corr, ag=ag, ebpminrp=ebprp)
    cohorts = classify_faint_host_cohort(cmd["abs_g_0"], cmd["bp_rp_0"], var_cls)
    assert cohorts.tolist() == ["WD", "sdB", "sdB", "M_dwarf", "other", "other"]

    m1, m1_err = estimate_host_mass_prior(cohorts, cmd["abs_g_0"], cmd["bp_rp_0"])
    # BH21 low-mass He-WD prior should sit below canonical 0.60 Msun
    assert 0.30 <= m1[0] <= 0.52
    assert m1[1] == pytest.approx(0.45)
    assert m1[2] == pytest.approx(0.45)
    # Mid-M dwarf M1 should sit near ~0.18-0.23 Msun from CMD alone
    assert 0.15 <= m1[3] <= 0.25
    assert np.isnan(m1[4]) and np.isnan(m1[5])


def test_remnant_regime_labels_respect_wd_degeneracy() -> None:
    """Confirm WD hosts explicitly flag the 1.38-2.50 Msun NS-vs-double-WD window."""
    m2 = np.array([1.28, 1.65, 1.65, 3.20, 8.50])
    coh = np.array(["WD", "WD", "M_dwarf", "sdB", "WD"])
    regimes = classify_remnant_regime(m2, coh)
    assert regimes.tolist() == [
        "massive_wd_or_ns_boundary",
        "neutron_star_or_double_wd_regime",
        "neutron_star_regime",
        "mass_gap_bh_regime",
        "stellar_bh_regime",
    ]
