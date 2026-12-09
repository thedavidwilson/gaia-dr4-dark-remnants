"""Shared Astropy & Astroquery helpers for coordinate transforms and archive I/O.

Reuses maintained, peer-reviewed astronomy libraries (astropy.coordinates,
astroquery.vizier, astroquery.simbad, astroquery.hips2fits) rather than
hand-rolling spherical geometry, TSV parsers, or raw archive URL builders.
"""

from __future__ import annotations

import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from astropy.wcs import WCS
from astroquery.hips2fits import hips2fits
from astroquery.simbad import Simbad
from astroquery.vizier import Vizier
from erfa import ErfaWarning
import numpy as np
import pandas as pd

CFA_VIZIER_MIRROR = "vizier.cfa.harvard.edu"


def propagate_skycoord(
    ra_deg: float,
    dec_deg: float,
    pmra_masyr: float = 0.0,
    pmdec_masyr: float = 0.0,
    epoch_from_yr: float = 2017.5,
    epoch_to_yr: float = 2027.5,
) -> tuple[float, float]:
    """Propagate ICRS coordinates between Julian epochs using Astropy/ERFA space motion."""
    pmra = 0.0 if not np.isfinite(pmra_masyr) else float(pmra_masyr)
    pmdec = 0.0 if not np.isfinite(pmdec_masyr) else float(pmdec_masyr)
    sc = SkyCoord(
        ra=float(ra_deg) * u.deg,
        dec=float(dec_deg) * u.deg,
        pm_ra_cosdec=pmra * u.mas / u.yr,
        pm_dec=pmdec * u.mas / u.yr,
        obstime=Time(f"J{epoch_from_yr:.4f}"),
        frame="icrs",
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ErfaWarning)
        sc_new = sc.apply_space_motion(new_obstime=Time(f"J{epoch_to_yr:.4f}"))
    return float(sc_new.ra.deg % 360.0), float(sc_new.dec.deg)


def angular_separation_arcsec(ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float) -> float:
    """Exact great-circle angular separation in arcseconds via Astropy SkyCoord."""
    c1 = SkyCoord(ra=float(ra1_deg) * u.deg, dec=float(dec1_deg) * u.deg, frame="icrs")
    c2 = SkyCoord(ra=float(ra2_deg) * u.deg, dec=float(dec2_deg) * u.deg, frame="icrs")
    return float(c1.separation(c2).arcsec)


def spherical_offset_arcsec(
    ra_from_deg: float, dec_from_deg: float, ra_to_deg: float, dec_to_deg: float
) -> tuple[float, float, float]:
    """Exact tangent-plane spherical offset (dRA_East, dDec_North, sep) in arcseconds."""
    c_from = SkyCoord(ra=float(ra_from_deg) * u.deg, dec=float(dec_from_deg) * u.deg, frame="icrs")
    c_to = SkyCoord(ra=float(ra_to_deg) * u.deg, dec=float(dec_to_deg) * u.deg, frame="icrs")
    dra, ddec = c_from.spherical_offsets_to(c_to)
    sep = c_from.separation(c_to)
    return float(dra.arcsec), float(ddec.arcsec), float(sep.arcsec)


def query_vizier_cone(
    catalog: str,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 4.0,
    columns: list[str] | None = None,
    column_filters: dict[str, str] | None = None,
    row_limit: int = 10,
    mirror: str = CFA_VIZIER_MIRROR,
) -> pd.DataFrame:
    """Execute a cone search on VizieR via maintained ``astroquery.vizier.Vizier``."""
    viz = Vizier(
        columns=columns if columns is not None else ["**"],
        column_filters=column_filters or {},
        row_limit=row_limit,
    )
    viz.VIZIER_SERVER = mirror
    coord = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    tables = viz.query_region(coord, radius=float(radius_arcsec) * u.arcsec, catalog=catalog)
    if not tables or len(tables) == 0:
        return pd.DataFrame()
    return tables[0].to_pandas().copy()


def query_simbad_cone(
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 4.0,
) -> tuple[str, str]:
    """Query SIMBAD main identifier and object type via ``astroquery.simbad.Simbad``."""
    sim = Simbad()
    sim.add_votable_fields("otype")
    coord = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    tbl = sim.query_region(coord, radius=float(radius_arcsec) * u.arcsec)
    if tbl is None or len(tbl) == 0:
        return "", ""
    cols = {c.lower(): c for c in tbl.colnames}
    main_col = cols.get("main_id")
    otype_col = cols.get("otype")
    main_id = str(tbl[main_col][0]).strip() if main_col else ""
    otype = str(tbl[otype_col][0]).strip() if otype_col else ""
    return main_id, otype


def fetch_hips2fits_cutout(
    hips_id: str,
    ra_deg: float,
    dec_deg: float,
    fov_arcmin: float = 2.0,
    pix: int = 240,
) -> tuple[np.ndarray, WCS]:
    """Fetch a calibrated FITS cutout via maintained ``astroquery.hips2fits.hips2fits``."""
    hdul: fits.HDUList = hips2fits.query(
        hips=hips_id,
        width=pix,
        height=pix,
        projection="TAN",
        coordsys="icrs",
        ra=float(ra_deg) * u.deg,
        dec=float(dec_deg) * u.deg,
        fov=float(fov_arcmin) * u.arcmin,
        format="fits",
    )
    data = np.asarray(hdul[0].data, dtype=float)
    if data.ndim == 3:
        data = data[0]
    wcs = WCS(hdul[0].header).celestial
    hdul.close()
    return data, wcs
