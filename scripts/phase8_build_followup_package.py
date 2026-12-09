"""Phase 8: Deterministic 2027A/2027B Collaborator Observing Follow-Up Package.

Computes for all 54 vetted Gaia DR4 faint-host dark-remnant candidates:
1. Exact ICRS J2000.0 and proper-motion-propagated J2027.5 coordinates (from Gaia DR4 J2017.5).
2. Exact 2027-2028 radial-velocity extrema (Quadrature A / B) and periastron UT dates
   on each star's fixed Gaia DR4 astrometric orbit, with propagated ephemeris uncertainty.
3. Rigorous Astropy 2027 night-sky visibility & minimum airmass across Northern
   (Maunakea: Keck / Gemini-N / Subaru) and Southern (Paranal: VLT; Las Campanas: Magellan)
   optical/NIR sites plus radio pulsar sky access (FAST, GBT, MeerKAT).
4. Cohort- and magnitude-scaled spectrograph & exposure-time recommendations.
5. Machine-readable CSV target lists (all 54, Northern, Southern) and a 9-panel
   2027-2028 RV Ephemeris & Visibility Timeline figure for top unobserved targets.
"""

from __future__ import annotations

from pathlib import Path
import warnings

import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from dark_remnants.archive.astro_clients import propagate_skycoord
from dark_remnants.timedomain.vetting import solve_kepler_numpy

warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

# Gaia DR4 reference epoch J2017.5 (TCB/BJD -> MJD = 57936.375)
MJD_REF_2017_5 = 57936.375
START_2027_MJD = Time("2027-01-01T00:00:00", scale="utc").mjd
END_2028_MJD = Time("2028-12-31T00:00:00", scale="utc").mjd

SITES = {
    "maunakea": EarthLocation(lat=19.8207 * u.deg, lon=-155.4681 * u.deg, height=4145 * u.m),
    "paranal": EarthLocation(lat=-24.6272 * u.deg, lon=-70.4042 * u.deg, height=2635 * u.m),
    "lco": EarthLocation(lat=-29.0146 * u.deg, lon=-70.6926 * u.deg, height=2380 * u.m),
}


def propagate_ra_dec(
    ra_deg: float, dec_deg: float, pmra_masyr: float, pmdec_masyr: float, dt_yr: float
) -> tuple[float, float]:
    """Propagate ICRS coordinates from Gaia DR4 J2017.5 by dt_yr years via Astropy/ERFA."""
    return propagate_skycoord(
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        pmra_masyr=pmra_masyr,
        pmdec_masyr=pmdec_masyr,
        epoch_from_yr=2017.5,
        epoch_to_yr=2017.5 + dt_yr,
    )


def true_anomaly_to_mean_anomaly(nu_rad: float, ecc: float) -> float:
    """Convert true anomaly nu [rad] to mean anomaly M [rad] in [0, 2*pi)."""
    e_anom = 2.0 * np.arctan2(
        np.sqrt(max(1.0 - ecc, 1e-12)) * np.sin(0.5 * nu_rad),
        np.sqrt(1.0 + ecc) * np.cos(0.5 * nu_rad),
    )
    m_anom = (e_anom - ecc * np.sin(e_anom)) % (2.0 * np.pi)
    return float(m_anom)


def next_event_mjd(
    t0_mjd: float, period_d: float, target_phase: float, start_mjd: float = START_2027_MJD
) -> float:
    """Return the first MJD >= start_mjd where orbital phase equals target_phase in [0, 1)."""
    first_event = t0_mjd + target_phase * period_d
    n_cycles = np.ceil((start_mjd - first_event) / period_d)
    return float(first_event + n_cycles * period_d)


def compute_orbit_ephemeris(
    p_d: float, p_err_d: float, t0_rel_d: float, t0_err_d: float, ecc: float, omega_deg: float
) -> dict[str, object]:
    """Compute next 2027+ periastron and RV extrema (+K1 / -K1 under Gaia omega) + uncertainty."""
    t0_mjd = MJD_REF_2017_5 + t0_rel_d
    om_rad = np.deg2rad(omega_deg)

    # RV extremum A: nu + omega = 0 => nu = -omega
    # RV extremum B: nu + omega = pi => nu = pi - omega
    ph_peri = 0.0
    ph_ext_a = true_anomaly_to_mean_anomaly(-om_rad, ecc) / (2.0 * np.pi)
    ph_ext_b = true_anomaly_to_mean_anomaly(np.pi - om_rad, ecc) / (2.0 * np.pi)

    mjd_peri = next_event_mjd(t0_mjd, p_d, ph_peri, START_2027_MJD)
    mjd_a = next_event_mjd(t0_mjd, p_d, ph_ext_a, START_2027_MJD)
    mjd_b = next_event_mjd(t0_mjd, p_d, ph_ext_b, START_2027_MJD)

    # Propagated timing uncertainty at mid-2027
    mid_2027_mjd = Time("2027-07-01T00:00:00", scale="utc").mjd
    n_cyc_2027 = abs(mid_2027_mjd - t0_mjd) / max(p_d, 1e-6)
    # Note: for low-e orbits, t_periastron_error inflates due to omega degeneracy;
    # quadrature-epoch phase uncertainty is dominated by N_cycles * sigma_P when e < 0.15.
    sigma_period_prop = n_cyc_2027 * p_err_d
    sigma_full = float(np.hypot(t0_err_d, sigma_period_prop))
    sigma_quad_eff = float(sigma_period_prop if ecc < 0.12 else sigma_full)

    return {
        "t0_mjd": t0_mjd,
        "phase_ext_a": round(ph_ext_a, 4),
        "phase_ext_b": round(ph_ext_b, 4),
        "next_periastron_mjd": round(mjd_peri, 2),
        "next_periastron_ut": Time(mjd_peri, format="mjd", scale="utc").iso[:10],
        "next_rv_ext_a_mjd": round(mjd_a, 2),
        "next_rv_ext_a_ut": Time(mjd_a, format="mjd", scale="utc").iso[:10],
        "next_rv_ext_b_mjd": round(mjd_b, 2),
        "next_rv_ext_b_ut": Time(mjd_b, format="mjd", scale="utc").iso[:10],
        "ephem_err_periastron_2027_d": round(sigma_full, 1),
        "ephem_err_quad_eff_2027_d": round(sigma_quad_eff, 1),
    }


def compute_2027_site_visibility(coords: SkyCoord) -> dict[str, dict[str, np.ndarray]]:
    """Evaluate 2027 astronomical-night observability across Maunakea, Paranal, and LCO.

    Samples every 6 days across 2027 (61 nights) at 30-min intervals during astronomical night
    (Sun altitude < -18 deg) for all 54 targets simultaneously (vectorized Astropy).
    """
    night_mjds = np.arange(START_2027_MJD, START_2027_MJD + 365.0, 6.0)
    month_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    # 48 half-hour slots per UTC day
    hour_offsets = np.linspace(0.0, 23.5, 48) / 24.0
    grid_mjds = (night_mjds[:, None] + hour_offsets[None, :]).ravel()
    times = Time(grid_mjds, format="mjd", scale="utc")
    sun_icrs = get_sun(times)

    n_nights = len(night_mjds)
    n_targets = len(coords)
    results: dict[str, dict[str, np.ndarray]] = {}

    for site_name, loc in SITES.items():
        frame = AltAz(obstime=times, location=loc)
        sun_alt = sun_icrs.transform_to(frame).alt.deg.reshape(n_nights, 48)
        is_dark = sun_alt < -18.0  # shape (n_nights, 48)

        # Evaluate target altitudes across all time grid points
        # Broadcast targets (n_targets, 1) against frame (1, n_times)
        tgt_alt = coords[:, None].transform_to(frame[None, :]).alt.deg.reshape(n_targets, n_nights, 48)

        # Mask to astronomical night
        alt_dark = np.where(is_dark[None, :, :], tgt_alt, -90.0)
        # Hours per night above alt = 33.75 deg (airmass <= 1.8) and alt = 41.8 deg (airmass <= 1.5)
        hrs_am18 = np.sum(alt_dark >= 33.75, axis=2) * 0.5  # (n_targets, n_nights)
        hrs_am15 = np.sum(alt_dark >= 41.81, axis=2) * 0.5  # (n_targets, n_nights)
        max_alt_night = np.max(alt_dark, axis=2)  # (n_targets, n_nights)
        max_alt_year = np.max(max_alt_night, axis=1)
        min_am_year = np.where(max_alt_year > 5.0, 1.0 / np.sin(np.deg2rad(np.maximum(max_alt_year, 5.0))), 99.9)

        # Identify best months (any night in that month with >= 2.0 hrs at airmass <= 1.8)
        night_months = np.array([int(Time(m, format="mjd").iso[5:7]) for m in night_mjds])
        best_months_list = []
        vis_2027a_list = []
        vis_2027b_list = []
        for i in range(n_targets):
            good_m = []
            for m_idx in range(1, 13):
                mask_m = night_months == m_idx
                if np.any(hrs_am18[i, mask_m] >= 2.0):
                    good_m.append(m_idx)
            if not good_m:
                best_months_list.append("Unobservable")
                vis_2027a_list.append(False)
                vis_2027b_list.append(False)
            else:
                # Format compact month list
                best_months_list.append(format_month_span(good_m, month_names))
                vis_2027a_list.append(any(m in (2, 3, 4, 5, 6, 7) for m in good_m))
                vis_2027b_list.append(any(m in (8, 9, 10, 11, 12, 1) for m in good_m))

        results[site_name] = {
            "night_mjds": night_mjds,
            "hrs_am18": hrs_am18,
            "hrs_am15": hrs_am15,
            "max_night_hrs_am18": np.max(hrs_am18, axis=1),
            "max_alt_deg": max_alt_year,
            "min_airmass": min_am_year,
            "best_months": np.array(best_months_list, dtype=object),
            "vis_2027a": np.array(vis_2027a_list, dtype=bool),
            "vis_2027b": np.array(vis_2027b_list, dtype=bool),
        }

    return results


def format_month_span(months: list[int], names: list[str]) -> str:
    """Compress sorted 1-based month numbers (wrapping Dec->Jan) into readable spans."""
    if len(months) == 12:
        return "Year-round"
    s = set(months)
    # Build contiguous runs on circular 1..12
    starts = [m for m in sorted(s) if ((m - 2) % 12 + 1) not in s]
    if not starts:
        return "Year-round"
    spans = []
    for st in starts:
        cur = st
        run = [cur]
        while ((cur % 12) + 1) in s and len(run) < 12:
            cur = (cur % 12) + 1
            run.append(cur)
        if len(run) == 1:
            spans.append(names[run[0] - 1])
        else:
            spans.append(f"{names[run[0] - 1]}-{names[run[-1] - 1]}")
    return ", ".join(spans)


def recommend_instrument_and_exposure(
    cohort: str, g_mag: float, dec_deg: float, k1_kms: float
) -> tuple[str, str, int]:
    """Return realistic 8-10m spectrograph recommendation, key RV lines, and exposure time [min/epoch]."""
    is_south = dec_deg < -10.0
    is_equatorial = -10.0 <= dec_deg <= 20.0

    if cohort == "M_dwarf":
        lines = "Ca II NIR triplet (8498-8662 A) + TiO / K I"
        if g_mag <= 16.0:
            inst = "VLT/ESPRESSO or Magellan/MIKE" if is_south else "Keck/HIRES or Gemini-N/MAROON-X"
            exp_min = 10
        elif g_mag <= 18.5:
            if is_south:
                inst = "VLT/X-shooter (VIS+NIR) or Magellan/MagE"
            elif is_equatorial:
                inst = "Keck/DEIMOS (1200G) or VLT/X-shooter"
            else:
                inst = "Keck/DEIMOS (1200G) or Keck/ESI"
            exp_min = int(round(10.0 * 10.0 ** (0.4 * (g_mag - 17.5))))
        else:
            inst = "VLT/X-shooter (VIS+NIR) or Gemini-S/GMOS" if is_south else "Keck/DEIMOS (1200G) or Keck/LRIS"
            exp_min = int(round(12.0 * 10.0 ** (0.4 * (g_mag - 17.5))))
    elif cohort == "WD":
        lines = "H-alpha (6563 A) & H-beta (4861 A) NLTE Balmer cores"
        if is_south:
            inst = "VLT/X-shooter (UVB+VIS) or VLT/FORS2 (1200R)"
        elif is_equatorial:
            inst = "Keck/LRIS (1200/7500) or VLT/X-shooter"
        else:
            inst = "Keck/LRIS (1200/7500) or Keck/ESI"
        exp_min = int(round(15.0 * 10.0 ** (0.4 * (g_mag - 18.2))))
    else:  # sdB
        lines = "Balmer (H-beta..H-delta) + He I (4471, 5876 A) + log g"
        if is_south:
            inst = "VLT/X-shooter (UVB+VIS) or Magellan/MagE"
        elif is_equatorial:
            inst = "Keck/ESI or VLT/X-shooter"
        else:
            inst = "Keck/ESI or Gemini-N/GMOS"
        exp_min = int(round(8.0 * 10.0 ** (0.4 * (g_mag - 15.2))))

    exp_min = int(np.clip(exp_min, 5, 90))
    return inst, lines, exp_min


def radio_facilities(dec_deg: float) -> str:
    """List major pulsar-timing radio telescopes covering dec_deg."""
    facs = []
    if dec_deg <= 15.0:
        facs.append("MeerKAT")
    elif dec_deg <= 40.0:
        facs.append("MeerKAT (low el.)")
    if -14.4 <= dec_deg <= 65.6:
        facs.append("FAST")
    if dec_deg >= -44.0:
        facs.append("GBT")
    return " / ".join(facs) if facs else "Parkes/Murriyang"


def plot_2027_ephemeris_timeline(
    df_all: pd.DataFrame, p5_idx: pd.DataFrame, vis: dict[str, dict[str, np.ndarray]]
) -> None:
    """Plot 9-panel 2027-2028 predicted RV curves + night-sky visibility windows for top priority targets."""
    # Top 9 unobserved/high-priority targets across all cohorts
    priority_sids = [
        3529448096281322368,  # Gold #1 M dwarf (2.71 Msun)
        5476577876477650944,  # Gold #2 M dwarf (Gaia-BHOI-099, 2.68 Msun)
        900892175138865280,   # Gold #3 M dwarf (e=0.78, 2.48 Msun)
        2820326936759269760,  # Gold #4 M dwarf (2.01 Msun)
        3953192181044704896,  # Gold #5 M dwarf (1.99 Msun)
        4431057530958213504,  # Silver #14 Bright 18-d sprint (G=15.19)
        6480059498710590208,  # Silver #6 Massive WD (1.90 Msun, e=0.52)
        3985781052856829440,  # Silver #7 Nearby DA WD (SDSS J1039+1739, 151 pc, 1.73 Msun)
        2909342818326298112,  # Silver #9 Nearby WD (GALEX J0600-2930, 83 pc, 1.57 Msun)
    ]

    sid_to_rowidx = {int(s): idx for idx, s in enumerate(df_all["source_id"].to_numpy())}
    df_idx = df_all.set_index("source_id")

    fig, axes = plt.subplots(3, 3, figsize=(15.5, 10.5), dpi=180)
    t_grid_mjd = np.linspace(START_2027_MJD, Time("2028-07-01T00:00:00", scale="utc").mjd, 550)
    t_grid_dt = Time(t_grid_mjd, format="mjd", scale="utc").to_datetime()

    # Build 18-month visibility dates by repeating 2027 yearly visibility into H1 2028
    vis_mjds_2027 = vis["maunakea"]["night_mjds"]
    vis_mjds_ext = np.concatenate([vis_mjds_2027, vis_mjds_2027[:31] + 365.25])
    vis_dt_ext = Time(vis_mjds_ext, format="mjd", scale="utc").to_datetime()

    for ax, sid in zip(axes.ravel(), priority_sids):
        row = df_idx.loc[sid]
        pr = p5_idx.loc[sid]
        ridx = sid_to_rowidx[sid]
        p_d = float(pr["period"])
        ecc = float(pr["eccentricity"])
        t0_mjd = MJD_REF_2017_5 + float(pr["t_periastron"])
        om_rad = np.deg2rad(float(pr["arg_periastron"]))
        k1 = float(row["k1_pred_kms"])

        # For the 18-day sprint target, zoom panel to 60 days in best 2027 window!
        if p_d < 30.0:
            t_start_loc = Time("2027-04-01T00:00:00", scale="utc").mjd
            t_loc_mjd = np.linspace(t_start_loc, t_start_loc + 60.0, 400)
            t_loc_dt = Time(t_loc_mjd, format="mjd", scale="utc").to_datetime()
        else:
            t_loc_mjd = t_grid_mjd
            t_loc_dt = t_grid_dt

        m_anom = 2.0 * np.pi * (t_loc_mjd - t0_mjd) / p_d
        e_anom = solve_kepler_numpy(m_anom, ecc)
        nu = 2.0 * np.arctan2(np.sqrt(1.0 + ecc) * np.sin(0.5 * e_anom), np.sqrt(1.0 - ecc) * np.cos(0.5 * e_anom))
        rv_plus = k1 * (np.cos(nu + om_rad) + ecc * np.cos(om_rad))
        rv_minus = -rv_plus

        # Shade primary-site dark visibility (>= 2 hrs at airmass <= 1.8)
        site_key = "paranal" if row["primary_hemisphere"] == "South" else "maunakea"
        site_lbl = "Paranal/LCO" if site_key == "paranal" else "Maunakea"
        hrs_2027 = vis[site_key]["hrs_am18"][ridx]
        hrs_ext = np.concatenate([hrs_2027, hrs_2027[:31]])
        good_vis = hrs_ext >= 2.0

        if p_d >= 30.0:
            # Shade contiguous visible blocks
            in_blk = False
            blk_start = None
            first_shade = True
            for dt_pt, ok in zip(vis_dt_ext, good_vis):
                if ok and not in_blk:
                    blk_start = dt_pt
                    in_blk = True
                elif not ok and in_blk:
                    ax.axvspan(
                        blk_start, dt_pt, color="#dcfce7", alpha=0.65,
                        label="Primary-site dark visibility (AM < 1.8)" if first_shade else None,
                    )
                    first_shade = False
                    in_blk = False
            if in_blk:
                ax.axvspan(
                    blk_start, vis_dt_ext[-1], color="#dcfce7", alpha=0.65,
                    label="Primary-site dark visibility (AM < 1.8)" if first_shade else None,
                )
        else:
            ax.axvspan(
                t_loc_dt[0], t_loc_dt[-1], color="#dcfce7", alpha=0.55,
                label="Primary-site dark visibility (AM < 1.8)",
            )

        ax.axhline(0.0, color="#94a3b8", ls=":", lw=0.9)
        ax.plot(t_loc_dt, rv_plus, "-", color="#1d4ed8", lw=1.9, label=r"$+K_1$ ($\omega_{\mathrm{Gaia}}$)")
        ax.plot(t_loc_dt, rv_minus, "--", color="#64748b", lw=1.2, alpha=0.75, label=r"$-K_1$ ($180^\circ$ node)")

        # Mark upcoming RV Extrema A & B (and Periastron if e >= 0.35)
        for mjd_ev, col_ev, mk_ev in [
            (float(row["next_rv_ext_a_mjd"]), "#dc2626", "v"),
            (float(row["next_rv_ext_b_mjd"]), "#ea580c", "^"),
        ]:
            if t_loc_mjd[0] <= mjd_ev <= t_loc_mjd[-1]:
                dt_ev = Time(mjd_ev, format="mjd", scale="utc").to_datetime()
                ax.axvline(dt_ev, color=col_ev, ls=":", lw=1.0, alpha=0.75)

        short_name = str(row["target_label"])
        tier_col = "#b45309" if row["final_catalog_tier"] == "Gold" else "#1e3a8a"
        title_str = (
            f"#{int(row['catalog_rank'])} {short_name} ({row['final_catalog_tier']} {row['cohort']})\n"
            f"$M_2={row['m2_med_msun']:.2f}\\,M_\\odot$, $P={p_d:.1f}$ d, $e={ecc:.2f}$, $K_1={k1:.1f}$ km/s"
        )
        ax.set_title(title_str, fontsize=8.8, fontweight="bold", color=tier_col)
        both_ns = (float(row["max_hrs_am18_maunakea"]) >= 2.0) and (float(row["max_hrs_am18_paranal"]) >= 2.0)
        badge = f"{site_lbl} (N+S)" if both_ns else f"{site_lbl} only"
        ax.text(
            0.02, 0.94, badge, transform=ax.transAxes, fontsize=7.2, fontweight="bold",
            color="#166534", va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.2", fc="#f0fdf4", ec="#86efac", alpha=0.9),
        )
        ax.set_ylabel(r"$\Delta\mathrm{RV}$ [km s$^{-1}$]", fontsize=8.5)
        ax.grid(True, ls=":", alpha=0.4)
        if p_d < 30.0:
            ax.xaxis.set_major_locator(mdates.DayLocator(interval=15))
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
            ax.set_xlabel("2027 Sprint Window (60 d zoom)", fontsize=8.2)
        else:
            ax.xaxis.set_major_locator(mdates.MonthLocator(interval=3))
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%b '%y"))
        ax.tick_params(axis="both", labelsize=7.8)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, fontsize=9.5, frameon=True, bbox_to_anchor=(0.5, 0.995))
    fig.suptitle(
        "2027–2028 Spectroscopic RV Ephemerides & Observatory Visibility Windows (Top 9 Priority Targets)",
        fontsize=12.5, fontweight="bold", y=1.025,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    out_path = FIG_DIR / "followup_2027_ephemeris_and_visibility.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    cat = pd.read_csv(RESULTS_DIR / "gaia_dr4_dark_remnants_catalog.csv")
    p5 = pd.read_parquet(DATA_DIR / "phase5_triage_catalog.parquet").set_index("source_id")
    arch = pd.read_csv(RESULTS_DIR / "phase7_archival_spectra_summary.csv").set_index("source_id")

    # Build J2027.5 & J2000.0 coordinates
    ra_2027_list, dec_2027_list = [], []
    ra_2000_list, dec_2000_list = [], []
    for sid in cat["source_id"].to_numpy():
        pr = p5.loc[sid]
        ra17, dec17 = float(pr["ra"]), float(pr["dec"])
        pmra, pmdec = float(pr["nss_pmra"]), float(pr["nss_pmdec"])
        ra27, dec27 = propagate_ra_dec(ra17, dec17, pmra, pmdec, +10.0)
        ra00, dec00 = propagate_ra_dec(ra17, dec17, pmra, pmdec, -17.5)
        ra_2027_list.append(ra27)
        dec_2027_list.append(dec27)
        ra_2000_list.append(ra00)
        dec_2000_list.append(dec00)

    coords_2027 = SkyCoord(ra=np.array(ra_2027_list) * u.deg, dec=np.array(dec_2027_list) * u.deg, frame="icrs")
    coords_2000 = SkyCoord(ra=np.array(ra_2000_list) * u.deg, dec=np.array(dec_2000_list) * u.deg, frame="icrs")

    print("Computing vectorized 2027 night-sky visibility across Maunakea, Paranal, and Las Campanas...")
    vis = compute_2027_site_visibility(coords_2027)

    rows = []
    for idx, crow in cat.iterrows():
        sid = int(crow["source_id"])
        pr = p5.loc[sid]
        ar = arch.loc[sid]

        eph = compute_orbit_ephemeris(
            p_d=float(pr["period"]),
            p_err_d=float(pr["period_error"]),
            t0_rel_d=float(pr["t_periastron"]),
            t0_err_d=float(pr["t_periastron_error"]),
            ecc=float(pr["eccentricity"]),
            omega_deg=float(pr["arg_periastron"]),
        )

        dec27 = float(dec_2027_list[idx])
        inst, lines, exp_min = recommend_instrument_and_exposure(
            cohort=str(crow["cohort"]),
            g_mag=float(crow["phot_g_mag"]),
            dec_deg=dec27,
            k1_kms=float(crow["k1_pred_kms"]),
        )

        min_am_n = float(vis["maunakea"]["min_airmass"][idx])
        min_am_s = float(min(vis["paranal"]["min_airmass"][idx], vis["lco"]["min_airmass"][idx]))
        prim_hemi = "South" if dec27 < -5.0 else ("Equatorial" if dec27 <= 15.0 else "North")

        simbad_id = str(crow["simbad_main_id"]) if pd.notna(crow["simbad_main_id"]) else ""
        if simbad_id and not simbad_id.startswith("Gaia DR"):
            tgt_label = simbad_id
        else:
            tgt_label = f"DR4 {sid}"

        n_arch = int(ar["n_archival_records"])
        if sid in (931348922106072704, 887357148346358656):
            arch_stat = "RV_Confirmed_Archival"
        elif sid == 4453059858143432960:
            arch_stat = "WD_2Epoch_Supportive"
        elif sid in (4480561186576873856, 3985781052856829440):
            arch_stat = "DA_WD_1Epoch_Confirmed"
        elif sid == 3649963989549165440:
            arch_stat = "Known_Geier23_Prototype"
        elif n_arch > 0:
            arch_stat = f"Archival_1Epoch (n={n_arch})"
        else:
            arch_stat = "Unobserved"

        c27 = coords_2027[idx]
        c00 = coords_2000[idx]
        rows.append(
            {
                "catalog_rank": int(crow["catalog_rank"]),
                "source_id": sid,
                "target_label": tgt_label,
                "final_catalog_tier": str(crow["final_catalog_tier"]),
                "cohort": str(crow["cohort"]),
                "discovery_status": str(crow["discovery_status"]),
                "archival_status": arch_stat,
                "n_archival_spectra": n_arch,
                "ra_j2000_hms": c00.ra.to_string(unit=u.hour, sep=":", precision=2, pad=True),
                "dec_j2000_dms": c00.dec.to_string(unit=u.deg, sep=":", precision=1, alwayssign=True, pad=True),
                "ra_j2027_5_deg": round(float(ra_2027_list[idx]), 6),
                "dec_j2027_5_deg": round(dec27, 6),
                "ra_j2027_5_hms": c27.ra.to_string(unit=u.hour, sep=":", precision=2, pad=True),
                "dec_j2027_5_dms": c27.dec.to_string(unit=u.deg, sep=":", precision=1, alwayssign=True, pad=True),
                "pmra_masyr": round(float(pr["nss_pmra"]), 2),
                "pmdec_masyr": round(float(pr["nss_pmdec"]), 2),
                "distance_pc": round(float(crow["distance_pc"]), 1),
                "phot_g_mag": round(float(crow["phot_g_mag"]), 2),
                "bp_rp_mag": round(float(pr["bp_rp"]), 2),
                "period_d": round(float(pr["period"]), 3),
                "period_err_d": round(float(pr["period_error"]), 3),
                "eccentricity": round(float(pr["eccentricity"]), 4),
                "inclination_deg": round(float(crow["inclination_deg"]), 1),
                "arg_periastron_deg": round(float(pr["arg_periastron"]), 1),
                "m1_sed_msun": round(float(crow["m1_sed_msun"]), 3),
                "m2_med_msun": round(float(crow["m2_med_msun"]), 3),
                "m2_p16_msun": round(float(crow["m2_p16_msun"]), 3),
                "m2_p84_msun": round(float(crow["m2_p84_msun"]), 3),
                "prob_m2_gt_1p38": round(float(crow["prob_m2_gt_1p38"]), 3),
                "k1_pred_kms": round(float(crow["k1_pred_kms"]), 2),
                "rv_peak_to_peak_kms": round(2.0 * float(crow["k1_pred_kms"]), 2),
                "romer_pulsar_proj_sec": round(float(crow["romer_pulsar_proj_sec"]), 1),
                "romer_pulsar_edgeon_sec": round(float(crow["romer_pulsar_edgeon_sec"]), 1),
                **eph,
                "primary_hemisphere": prim_hemi,
                "min_airmass_maunakea": round(min_am_n, 2),
                "max_hrs_am18_maunakea": round(float(vis["maunakea"]["max_night_hrs_am18"][idx]), 1),
                "best_months_maunakea": str(vis["maunakea"]["best_months"][idx]),
                "vis_2027a_maunakea": bool(vis["maunakea"]["vis_2027a"][idx]),
                "vis_2027b_maunakea": bool(vis["maunakea"]["vis_2027b"][idx]),
                "min_airmass_paranal": round(float(vis["paranal"]["min_airmass"][idx]), 2),
                "max_hrs_am18_paranal": round(float(vis["paranal"]["max_night_hrs_am18"][idx]), 1),
                "best_months_paranal": str(vis["paranal"]["best_months"][idx]),
                "vis_2027a_paranal": bool(vis["paranal"]["vis_2027a"][idx]),
                "vis_2027b_paranal": bool(vis["paranal"]["vis_2027b"][idx]),
                "min_airmass_lco": round(float(vis["lco"]["min_airmass"][idx]), 2),
                "recommended_instrument": inst,
                "rv_spectral_lines": lines,
                "est_exp_min_per_epoch": exp_min,
                "radio_pulsar_facilities": radio_facilities(dec27),
            }
        )

    df_all = pd.DataFrame(rows).sort_values("catalog_rank").reset_index(drop=True)
    all_csv = RESULTS_DIR / "followup_2027_ephemerides_all54.csv"
    df_all.to_csv(all_csv, index=False)

    # Hemisphere-specific target lists (accessible at airmass <= 1.8 for >= 2 hrs/night)
    df_north = df_all[df_all["max_hrs_am18_maunakea"] >= 2.0].copy()
    df_south = df_all[df_all["max_hrs_am18_paranal"] >= 2.0].copy()
    north_csv = RESULTS_DIR / "followup_2027_northern_targets.csv"
    south_csv = RESULTS_DIR / "followup_2027_southern_targets.csv"
    df_north.to_csv(north_csv, index=False)
    df_south.to_csv(south_csv, index=False)

    print(f"Exported {all_csv} ({len(df_all)} rows, {len(df_all.columns)} cols)")
    print(f"Exported {north_csv} ({len(df_north)} Northern/Equatorial targets)")
    print(f"Exported {south_csv} ({len(df_south)} Southern/Equatorial targets)")

    plot_2027_ephemeris_timeline(df_all, p5, vis)

    # Print summary table of top 15 for inspection
    cols_show = [
        "catalog_rank", "target_label", "final_catalog_tier", "cohort", "archival_status",
        "phot_g_mag", "k1_pred_kms", "next_rv_ext_a_ut", "next_rv_ext_b_ut", "next_periastron_ut",
        "ephem_err_quad_eff_2027_d", "primary_hemisphere", "best_months_maunakea", "best_months_paranal",
        "est_exp_min_per_epoch",
    ]
    print("\n=== TOP 15 PRIORITY TARGETS (2027 EPHEMERIDES) ===")
    print(df_all.head(15)[cols_show].to_string(index=False))


if __name__ == "__main__":
    main()
