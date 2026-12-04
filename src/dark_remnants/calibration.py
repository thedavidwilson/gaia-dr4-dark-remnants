"""Ground-Truth Calibration Suite for Gaia DR4 Dark Remnants (Track A).

Every star in this 10-object benchmark is documented in Gaia Collaboration,
Mazeh et al. (2026, arXiv:2612.04279v1) and exercises a specific pipeline
stage or impostor failure mode before unblinding new Track A candidates.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import pandas as pd


@dataclass(frozen=True)
class CalibrationTarget:
    """Single ground-truth benchmark binary from Gaia DR4."""

    source_id: int
    name: str
    expected_outcome: str  # "pass" or "reject"
    test_role: str
    host_type: str
    reference_section: str
    published_m1_msun: float | None = None
    published_m1_err_msun: float | None = None
    published_m2_msun: float | None = None


CALIBRATION_TARGETS: tuple[CalibrationTarget, ...] = (
    # --- POSITIVE CONTROLS (6 systems that MUST be recovered/validated) ---
    CalibrationTarget(
        source_id=4967649197068254080,
        name="Gaia BH21",
        expected_outcome="pass",
        test_role="wd_unmodeled_low_mass_he_wd",
        host_type="WD",
        reference_section="arXiv:2612.04279v1 Table 1 & Sect. 4.3 (0.37 Msun WD + 10.24 Msun BH at 200 pc; nss_masses assigns generic 0.65 Msun & null m2)",
        published_m1_msun=0.37,
        published_m1_err_msun=0.03,
        published_m2_msun=10.24,
    ),
    CalibrationTarget(
        source_id=482419939396318208,
        name="Gaia BH6",
        expected_outcome="pass",
        test_role="sdb_missing_nss_masses_recovery",
        host_type="sdB",
        reference_section="arXiv:2612.04279v1 Sect. 2.1, Table 1 & Sect. 4.3 (0.45 Msun sdB + 9.80 Msun BH; omitted by nss_masses)",
        published_m1_msun=0.45,
        published_m1_err_msun=0.10,
        published_m2_msun=9.80,
    ),
    CalibrationTarget(
        source_id=2047645660063606144,
        name="Gaia BH10",
        expected_outcome="pass",
        test_role="sdb_xray_counterpart_recovery",
        host_type="sdB",
        reference_section="arXiv:2612.04279v1 Sect. 2.1, Table 1 & Sect. 4.3 (0.45 Msun sdB + 8.88 Msun BH + Swift 2SXPS X-ray source)",
        published_m1_msun=0.45,
        published_m1_err_msun=0.10,
        published_m2_msun=8.88,
    ),
    CalibrationTarget(
        source_id=2078568806098099840,
        name="Gaia BH11",
        expected_outcome="pass",
        test_role="unimodal_bootstrap_gold_standard",
        host_type="MS",
        reference_section="arXiv:2612.04279v1 Table 1 & Appendix A Fig. A.3-A.4 (P=164.13 d unimodal 500x bootstrap reference)",
        published_m1_msun=0.94,
        published_m1_err_msun=0.04,
        published_m2_msun=7.87,
    ),
    CalibrationTarget(
        source_id=6081751760764752640,
        name="Gaia BH4",
        expected_outcome="pass",
        test_role="short_period_sb1_and_ellipsoidal",
        host_type="MS",
        reference_section="arXiv:2612.04279v1 Sect. 2.2, Table 1 & Sect. 4.1 (P=1.878 d SB1 + ellipsoidal/beaming modulation)",
        published_m1_msun=1.12,
        published_m1_err_msun=0.03,
        published_m2_msun=8.89,
    ),
    CalibrationTarget(
        source_id=5476577876477650944,
        name="Gaia DR4 5476577876477650944 (NS-Mass Benchmark)",
        expected_outcome="pass",
        test_role="low_mass_host_neutron_star_regime",
        host_type="Low-Mass MS",
        reference_section="arXiv:2612.04279v1 Sect. 2.1 p. 3 (low-mass star with f_Ma and M2 < 3 Msun; candidate neutron star)",
        published_m1_msun=None,
        published_m1_err_msun=None,
        published_m2_msun=None,
    ),
    # --- NEGATIVE CONTROLS (4 documented impostors that MUST be flagged/rejected) ---
    CalibrationTarget(
        source_id=2143673707068703744,
        name="Gaia DR4 2143673707068703744 (Multimodal Bootstrap Impostor)",
        expected_outcome="reject",
        test_role="reject_multimodal_bootstrap_orbit",
        host_type="Impostor",
        reference_section="arXiv:2612.04279v1 Appendix A Fig. A.1-A.2 (P=107.2 d catalog solution jumps to ~900 d under 500x bootstrap)",
    ),
    CalibrationTarget(
        source_id=4254464831022874240,
        name="Gaia DR4 4254464831022874240 (RVS Amplitude Mismatch)",
        expected_outcome="reject",
        test_role="reject_rvs_velocity_mismatch",
        host_type="Impostor",
        reference_section="arXiv:2612.04279v1 Sect. 2.1 & Appendix B Fig. B.1 (f_Ma=6.6 Msun orbit predicts K1=50.5 km/s, RVS shows ~6 km/s)",
    ),
    CalibrationTarget(
        source_id=442992311418593664,
        name="HIP 15429 (Stripped Star + Luminous Be Impostor)",
        expected_outcome="reject",
        test_role="reject_stripped_star_luminous_companion",
        host_type="Impostor",
        reference_section="arXiv:2612.04279v1 Sect. 2.1 p. 3 & Muller-Horn et al. 2025 (stripped star + luminous Be star masquerading as dark mass)",
    ),
    CalibrationTarget(
        source_id=5606657871648966016,
        name="Gaia DR4 5606657871648966016 (Eclipsing Binary Impostor)",
        expected_outcome="reject",
        test_role="reject_photometric_eclipse",
        host_type="Impostor",
        reference_section="arXiv:2612.04279v1 Sect. 2.2 p. 3 (high-mass-function SB1 ruled out by clear photometric eclipse)",
    ),
)


def calibration_targets_dataframe() -> pd.DataFrame:
    """Return the 10-star Calibration Suite metadata as a DataFrame."""
    return pd.DataFrame([asdict(t) for t in CALIBRATION_TARGETS])
