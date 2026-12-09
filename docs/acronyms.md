# Acronyms & Glossary

[← Back to Project Overview](../README.md) · [Science & Theory](SCIENCE-THEORY.md) · [Methodology](METHODOLOGY.md) · [Archival Spectra](ARCHIVAL_SPECTRA_REPORT.md) · [2027 Observing Package](OBSERVING_FOLLOWUP_PACKAGE.md) · [Catalog Schema](CATALOG_SCHEMA.md)

---

This page lists the astronomy, survey, instrumentation, statistical, and software acronyms used across this repository, its documentation, and associated papers, sorted alphabetically.

| Acronym | Spelled Out | Brief Description |
| :--- | :--- | :--- |
| **2MASS** | Two Micron All-Sky Survey | Near-infrared all-sky survey ($J$, $H$, $K_s$ bands) used here for 15-band SEDs and empirical M-dwarf host masses. |
| **2SXPS** | Second Swift-XRT Point Source Catalogue | X-ray point-source catalog from the *Neil Gehrels Swift Observatory*, searched in Phase 4 to check for accreting counterparts (recovering `Gaia BH10`). |
| **4XMM-DR14** | Fourth XMM-Newton Serendipitous Source Catalogue, Data Release 14 | ESA *XMM-Newton* X-ray source catalog cross-matched in Phase 4 to rule out X-ray-active binaries. |
| **AAS** | American Astronomical Society | Scientific society publishing *ApJ*, *AJ*, and *RNAAS*; this repository follows AAS Journals generative-AI disclosure rules. |
| **ADQL** | Astronomical Data Query Language | SQL-like query language used by Virtual Observatory TAP archives such as the ESA *Gaia* Archive. |
| **AGB** | Asymptotic Giant Branch | Late evolutionary stage of low- and intermediate-mass stars with extended convective envelopes, relevant to wide-binary common-envelope models. |
| **AL** | Along-Scan | Measurement direction parallel to *Gaia*'s spinning scan axis, where one-dimensional astrometric precision is highest. |
| **ALeRCE** | Automatic Learning for the Rapid Classification of Events | Real-time astronomical alert broker queried in Phase 4 for Northern-sky ZTF light curves. |
| **AllWISE / CatWISE2020** | All-Sky / Catalog *WISE* Mid-Infrared Catalogs | Mid-infrared photometric catalogs ($W1$, $W2$) from NASA's *WISE* mission used to detect or rule out cool stellar companions. |
| **AM** | Airmass | Optical path length through Earth's atmosphere relative to zenith (`AM = 1.0` overhead; observing windows here require `AM <= 1.8`). |
| **APOGEE** | Apache Point Observatory Galactic Evolution Experiment | High-resolution near-infrared spectroscopic survey (SDSS DR17) searched in Phases 4 and 7 for archival radial velocities. |
| **ATNF** | Australia Telescope National Facility | Operator of the ATNF Pulsar Catalogue, cross-matched in Phase 4 to test whether any candidate is a known radio pulsar. |
| **AU** | Astronomical Unit | Mean Earth–Sun distance ($\approx 1.496 \times 10^{11}\,\mathrm{m}$), used to express physical binary separations. |
| **BH** | Black Hole | Compact remnant formed when a massive star collapses past neutron degeneracy pressure, emitting no optical light on its own. |
| **BHOI** | Black Hole Object of Interest | *Gaia* DR4 catalog label for black-hole binary candidates in `gaiadr4.bh_two_body_orbit` (such as Level-2 candidate `Gaia-BHOI-099`). |
| **BJD** | Barycentric Julian Date | Julian Date corrected to the Solar System barycenter to remove Earth's orbital light-travel time in transit and radial-velocity timing. |
| **BOSS** | Baryon Oscillation Spectroscopic Survey | Optical multi-fiber spectrograph on the Sloan 2.5 m telescope (SDSS-III through SDSS-V MWM) providing archival spectra and $\log g$ for `PG 0812+482` and `4480561186576873856`. |
| **BP / RP** | Blue Photometer / Red Photometer | *Gaia*'s low-resolution blue ($330\text{--}680\,\mathrm{nm}$) and red ($640\text{--}1050\,\mathrm{nm}$) prism photometers providing $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ colors and XP spectra. |
| **CADC** | Canadian Astronomy Data Centre | Astronomical archive hosting Gemini and CFHT data; queried during the Phase 7 archival spectra sweep. |
| **CAOM** | Common Archive Observation Model | Metadata schema used by MAST to index space-telescope observations such as *TESS*, *HST*, and *JWST*. |
| **CCD** | Charge-Coupled Device | Solid-state light detector array; *Gaia* records up to nine along-scan astrometric CCD measurements per field-of-view transit. |
| **CDS** | Centre de Données astronomiques de Strasbourg | Astronomical data center operating VizieR, SIMBAD, and Aladin HiPS2FITS. |
| **CI** | Credible Interval | Posterior probability range (here the 16th–84th percentile 68% CI) summarizing parameter uncertainty from covariance Monte Carlo draws. |
| **CMD** | Color–Magnitude Diagram | Plot of dereddened stellar color versus absolute magnitude used in Phase 1 to isolate white dwarfs, hot subdwarfs, and low-mass M dwarfs. |
| **COS** | Cosmic Origins Spectrograph | Far-ultraviolet spectrograph aboard *HST* recommended for testing whether a dark companion hides a warm inner double white dwarf. |
| **CSC** | *Chandra* Source Catalog | High-resolution X-ray source catalog (`CSC 2.1`) from NASA's *Chandra* X-ray Observatory, searched in Phase 4. |
| **CSV** | Comma-Separated Values | Plain-text tabular file format used alongside FITS, VOTable, and Parquet for the released catalog and 2027 observing lists. |
| **CV** | Cataclysmic Variable | Accreting close white dwarf binary; `SDSS J103912.92+173913.4` carried an automated `STAR:CV` tag that direct FITS inspection resolved as a cool DA white dwarf. |
| **DA / DB / DC** | White Dwarf Spectral Types (Hydrogen / Helium / Featureless) | Standard white dwarf spectroscopic classes: hydrogen Balmer lines (`DA`), neutral helium lines (`DB`), or continuous spectra without strong lines (`DC`). |
| **DEIMOS** | Deep Imaging Multi-Object Spectrograph | Optical spectrograph on the 10 m Keck II telescope recommended for Northern and equatorial faint M-dwarf RV follow-up. |
| **DESI** | Dark Energy Spectroscopic Instrument | Wide-field optical multi-fiber spectroscopic survey on the Mayall 4 m telescope whose Early Data Release (EDR) was checked in Phase 7. |
| **DOI** | Digital Object Identifier | Persistent link identifier attached to every peer-reviewed paper in `paper/references.bib` and prepared for Zenodo catalog releases. |
| **DPAC** | Data Processing and Analysis Consortium | European consortium responsible for calibrating and releasing *Gaia* astrometric, photometric, and spectroscopic data products. |
| **DR3 / DR4** | Data Release 3 / Data Release 4 | Third (34-month) and fourth (66-month, including epoch astrometry) major public data releases of the ESA *Gaia* mission. |
| **DSS2** | Second Digitized Sky Survey | All-sky optical photographic plate archive used as a universal fallback survey for `2' × 2'` finder charts. |
| **EDR / EDR3** | Early Data Release / Early Data Release 3 | Preliminary public data releases (DESI EDR; *Gaia* EDR3) referenced in literature catalogs and archival checks. |
| **EDSD** | Exponentially Decreasing Space Density | Galactic distance prior used as a Phase 3 sensitivity check (`m2_edsd_med_msun`) against direct parallax inversion. |
| **ERFA** | Essential Routines for Fundamental Astronomy | Open-source astronomical reference-frame C library underlying `Astropy`'s exact spherical space-motion propagation. |
| **eROSITA** | extended ROentgen Survey with an Imaging Telescope Array | All-sky X-ray survey (`eRASS1`) cross-matched in Phase 4 to check for X-ray emission from accreting companions. |
| **ESA** | European Space Agency | Intergovernmental space agency operating the *Gaia* and *XMM-Newton* missions. |
| **ESI** | Echellette Spectrograph and Imager | Medium-resolution optical echellette spectrograph on Keck II used both in archival searches and recommended for Northern `sdB` and M-dwarf follow-up. |
| **ESO** | European Southern Observatory | Observatory organization operating the VLT at Paranal and La Silla telescopes, queried via ObsCore TAP in Phase 7. |
| **ESPRESSO** | Echelle Spectrograph for Rocky Exoplanets and Stable Spectroscopic Observations | High-resolution optical echelle spectrograph on the VLT recommended for bright short-period RV sprint targets. |
| **EW** | Equivalent Width | Integrated strength of an absorption (positive) or emission (negative) spectral line in Angstroms, measured on `SDSS J103912.92+173913.4`. |
| **FAST** | Five-hundred-meter Aperture Spherical radio Telescope | Single-dish radio telescope in Guizhou, China (`Dec ∈ [-14.4°, +65.6°]`) suited for deep pulsar searches on Northern and equatorial candidates. |
| **FEROS** | Fiber-fed Extended Range Optical Spectrograph | High-resolution optical spectrograph on the ESO/MPG 2.2 m telescope included in the Phase 7 ESO archival sweep. |
| **FITS** | Flexible Image Transport System | Standard astronomical file format used for our IVOA catalog table, SDSS spectra, and calibrated optical finder-chart cutouts. |
| **FORS2** | FOcal Reducer and low dispersion Spectrograph 2 | Optical spectrograph on VLT UT1 recommended for Southern faint white dwarf follow-up (including `6480059498710590208` at $G = 20.42$). |
| **FOV** | Field of View | Single passage of a star across *Gaia*'s focal plane; raw CCD measurements are binned into clean FOV transits in Phase 2. |
| **FUSE** | *Far Ultraviolet Spectroscopic Explorer* | NASA far-UV space telescope archive queried through MAST in Phase 7. |
| **FUV** | Far-Ultraviolet | Short-wavelength ultraviolet band ($\sim 135\text{--}175\,\mathrm{nm}$, *GALEX* FUV and *HST* UVIS/COS) sensitive to hot subdwarfs and warm white dwarfs. |
| **GALAH** | GALactic Archaeology with HERMES | Southern-sky high-resolution optical stellar survey (DR3) queried in Phase 7 for archival spectra. |
| **GALEX** | *Galaxy Evolution Explorer* | NASA ultraviolet all-sky space telescope providing FUV and NUV photometry for our 15-band SEDs. |
| **GAVO** | German Astrophysical Virtual Observatory | Heidelberg VO data center providing a fast TAP mirror of *Gaia* catalogs used as a PyVO fallback in Phase 8. |
| **GBT** | Green Bank Telescope | 100 m steerable radio telescope in West Virginia (`Dec > -44°`) suited for targeted pulsar timing searches. |
| **GD1** | `gemini-decision-1` | Google's calibrated non-generative rubric classifier used strictly for secondary visual triage in Phase 5 after calibration on all 10 benchmarks. |
| **GHOST** | Gemini High-resolution Optical SpecTrograph | High-resolution optical spectrograph on Gemini South recommended for precise Southern RV follow-up. |
| **GMOS** | Gemini Multi-Object Spectrograph | Optical spectrograph on Gemini North and South recommended for faint M-dwarf and `sdB` RV monitoring. |
| **GSPC** | *Gaia* Synthetic Photometry Catalogue | Synthetic SDSS `ugriz` photometry generated from *Gaia* XP spectra (`synthetic_photometry_gspc`) and included in our Phase 3 SEDs. |
| **HARPS** | High Accuracy Radial velocity Planet Searcher | Precision optical echelle spectrograph on the ESO 3.6 m telescope included in the Phase 7 ESO archival query. |
| **HEALPix** | Hierarchical Equal Area isoLatitude Pixelation | Spherical sky-tiling index (`nside=512`, `NESTED` `HEALPix9`) used to query Pitt-Google BigQuery Rubin LSST alerts efficiently. |
| **HIRES** | High Resolution Echelle Spectrometer | High-resolution optical spectrograph on Keck I recommended for bright Northern sprint target `4431057530958213504`. |
| **HST** | *Hubble Space Telescope* | Space telescope queried in Phase 7 (MAST) and recommended for far-UV imaging/spectroscopy (`WFC3`/`COS`) to test the inner double-WD alternative. |
| **ICRS** | International Celestial Reference System | Standard inertial astronomical sky coordinate frame used by *Gaia* DR4 (`J2017.5`) and our propagated `J2027.5` target coordinates. |
| **IQR** | Interquartile Range | Difference between the 75th and 25th percentiles; used in Phase 4 (`IQR(RV)/K1`) to reject noise-driven `SB1` radial-velocity solutions. |
| **IR** | Infrared | Wavelengths longer than visible red light ($\sim 0.8\text{--}5\,\mu\mathrm{m}$ here: 2MASS and *WISE*), where hidden cool stellar companions produce excess flux. |
| **IRSA** | Infrared Science Archive | Caltech/IPAC archive hosting 2MASS and *WISE* catalogs queried in Phase 3. |
| **IVOA** | International Virtual Observatory Alliance | International standards body defining VOTable, TAP, ADQL, and UCD conventions followed by our released catalog. |
| **JAX** | Google JAX | Python library providing 64-bit JIT-compiled, vectorized CPU/GPU array execution for our 500-draw blind astrometric transit bootstrap. |
| **JIT** | Just-In-Time Compilation | `JAX`/XLA compilation of numerical functions into native machine code so 500 bootstrap refits run rapidly across 22 CPU threads. |
| **JSON** | JavaScript Object Notation | Structured plain-text format used for cohort dossiers, audit reports, Zenodo metadata, and triage payloads. |
| **JWST** | *James Webb Space Telescope* | Infrared space observatory archive queried via MAST in Phase 7. |
| **KCWI** | Keck Cosmic Web Imager | Integral-field optical spectrograph on Keck II included in the Phase 7 Keck KOA archival search. |
| **KOA** | Keck Observatory Archive | Public data archive for W. M. Keck Observatory instruments, queried via TAP in Phase 7. |
| **LAMOST** | Large Sky Area Multi-Object Fiber Spectroscopic Telescope | Chinese 4 m wide-field spectroscopic survey (DR7) whose archival spectra confirmed `887357148346358656` and helped confirm `PG 0812+482`. |
| **LCO** | Las Campanas Observatory | Chilean observatory site hosting the twin 6.5 m Magellan telescopes, modeled in our Phase 8 visibility windows. |
| **LLM** | Large Language Model | Generative language model; under our project policy, no LLM computes any physical orbit, mass posterior, or statistical cut. |
| **LRIS** | Low Resolution Imaging Spectrometer | Dual-beam optical spectrograph on Keck I recommended for faint Northern and equatorial white dwarf RV monitoring. |
| **LRS / MRS** | Low-Resolution / Medium-Resolution Spectrograph | The two spectroscopic modes ($R \approx 1{,}800$ and $R \approx 7{,}500$) of the LAMOST DR7 survey queried in Phase 7. |
| **LSST** | Legacy Survey of Space and Time | Southern-sky wide-field time-domain survey at the *Vera C. Rubin Observatory*, queried via Pitt-Google BigQuery and Fink in Phase 4. |
| **MAD** | Median Absolute Deviation | Outlier-resistant measure of dispersion used in transit cleaning and finder-chart image scaling. |
| **MagE** | Magellan Echellette | Medium-resolution optical echellette spectrograph on Magellan Baade recommended for Southern M-dwarf and `sdB` RV follow-up. |
| **MAROON-X** | M-dwarf Advanced Radial velocity Observer Of Neighboring eXoplanets | Red-optical precision RV spectrograph on Gemini North recommended for bright Northern M-dwarf RV sprints. |
| **MAST** | Mikulski Archive for Space Telescopes | STScI archive hosting *GALEX*, *TESS*, *HST*, *JWST*, and *FUSE* data queried in Phases 3, 4, and 7. |
| **MIKE** | Magellan Inamori Kyocera Echelle | High-resolution optical echelle spectrograph on Magellan Clay recommended for bright Southern targets. |
| **MIR** | Mid-Infrared | Thermal infrared bands (*WISE* $W1$ at $3.4\,\mu\mathrm{m}$ and $W2$ at $4.6\,\mu\mathrm{m}$) used in Phase 3 SEDs. |
| **MJD** | Modified Julian Date | Continuous astronomical day count ($\mathrm{MJD} = \mathrm{JD} - 2{,}400{,}000.5$) used for transit epochs, archival spectra, and 2027 RV ephemerides. |
| **MOSFIRE** | Multi-Object Spectrometer For Infra-Red Exploration | Near-infrared spectrograph on Keck I included in the Phase 7 Keck KOA archival search. |
| **MS** | Main Sequence | Core hydrogen-burning stars; our Phase 3 SED gate tests and excludes both single and equal-mass twin MS companions. |
| **MUSE** | Multi Unit Spectroscopic Explorer | Integral-field optical spectrograph on the VLT included in the Phase 7 ESO archival sweep. |
| **MWM** | Milky Way Mapper | SDSS-V stellar spectroscopy program whose BOSS visits (`boss_net` and `corv`) confirmed `PG 0812+482` and `4480561186576873856`. |
| **NIR** | Near-Infrared | Wavelengths around $0.8\text{--}2.5\,\mu\mathrm{m}$ (*2MASS* $JHK_s$, Ca II triplet) where cool M dwarfs are brightest for RV spectroscopy. |
| **NIRES** | Near-Infrared Echellette Spectrometer | Near-infrared spectrograph on Keck II included in the Phase 7 KOA archival check. |
| **NIRSPEC** | Near-Infrared Spectrograph | High-resolution near-infrared spectrograph on Keck II included in the Phase 7 KOA archival check. |
| **NLTE** | Non-Local Thermodynamic Equilibrium | Atmospheric radiative-transfer regime producing sharp H$\alpha$ and H$\beta$ line cores used to measure white dwarf radial velocities. |
| **NOIRLab** | NSF's National Optical-Infrared Astronomy Research Laboratory | Operator of Gemini, CTIO, and the Astro Data Lab (checked during the Phase 7 DESI/Gemini archival sweep). |
| **NS** | Neutron Star | Ultra-dense stellar remnant ($1.38\text{--}2.50\,M_\odot$) left behind by a core-collapse supernova. |
| **NSS** | Non-Single Star | *Gaia* catalog tables (`gaiadr4.nss_two_body_orbit`) containing two-body astrometric, spectroscopic, and combined binary solutions. |
| **NUV** | Near-Ultraviolet | Ultraviolet band ($\sim 177\text{--}283\,\mathrm{nm}$, *GALEX* NUV) constraining white dwarf and hot subdwarf temperatures. |
| **OJAp** | *The Open Journal of Astrophysics* | Peer-reviewed diamond open-access astrophysics journal formatted as the primary target venue for our full LaTeX manuscript. |
| **ONeMg** | Oxygen–Neon–Magnesium | Composition of the heaviest white dwarfs ($1.1\text{--}1.38\,M_\odot$); candidates in $1.20\text{--}1.38\,M_\odot$ are placed in our Uncertain boundary tier. |
| **Pan-STARRS1** | Panoramic Survey Telescope and Rapid Response System 1 | Northern and equatorial optical survey ($grizy$) providing Phase 3 photometry and `2' × 2'` $i$-band finder charts. |
| **PDC** | Phase-Distance Correlation | Non-parametric circular periodogram statistic (Binnenfeld et al. 2024) adapted in Phase 2 to test for orbital-phase vs. scan-angle aliasing. |
| **PSF** | Point-Spread Function | Spatial brightness profile of a point source on a detector, used in survey photometry (`Pan-STARRS1`, `LSST`). |
| **PyVO** | Python Virtual Observatory | Maintained Python client library for IVOA TAP and DataLink services used in `src/dark_remnants/archive/` and Phase 8. |
| **RA / Dec** | Right Ascension / Declination | Equatorial sky coordinates (longitude and latitude on the celestial sphere), reported at `J2000.0`, `J2017.5`, and `J2027.5`. |
| **RNAAS** | *Research Notes of the AAS* | Concise, rapid-publication AAS journal (strictly $\le 150$ abstract words, $\le 1{,}500$ total words, 1 figure) targeted by `paper/rnaas_short_note.tex`. |
| **RUWE** | Renormalised Unit Weight Error | *Gaia* goodness-of-fit metric for a single-star astrometric model; values $> 1.4$ indicate significant orbital wobble or blending. |
| **RV** | Radial Velocity | Line-of-sight velocity of a star measured from optical or near-infrared Doppler shifts, used to confirm astrometric orbits. |
| **RVS** | Radial Velocity Spectrometer | *Gaia*'s medium-resolution near-infrared ($845\text{--}872\,\mathrm{nm}$) spectrograph providing single-epoch velocities checked in Phase 4. |
| **SB1 / SB2** | Single-Lined / Double-Lined Spectroscopic Binary | Spectroscopic binary showing absorption lines from one star (`SB1`) or both stars (`SB2`); `SB2` lines reveal a luminous stellar companion. |
| **sdB / sdO** | Subdwarf B / Subdwarf O Star | Hot, compact helium-burning subluminous stars ($\sim 0.45\,M_\odot$) stripped of most of their hydrogen envelopes; one of our three faint-host cohorts. |
| **SDSS** | Sloan Digital Sky Survey | Multi-generation optical and infrared imaging and spectroscopic survey (DR12 through DR19/MWM) providing spectra, $\log g$, and RVs in Phase 7. |
| **SED** | Spectral Energy Distribution | Brightness profile of a star across wavelength (here 15 UV-to-mid-IR bands) used to fit host properties and rule out luminous companions. |
| **SIMBAD** | Set of Identifications, Measurements and Bibliography for Astronomical Data | CDS astronomical object database queried via `astroquery.simbad` in Phase 5 to check known names and object types. |
| **SNR (S/N)** | Signal-to-Noise Ratio | Ratio of astronomical signal to measurement noise in a spectrum or light curve. |
| **STIS** | Space Telescope Imaging Spectrograph | Optical and ultraviolet spectrograph aboard *HST* recovered in archival spectra of prototype `BPS BS 16981-0016`. |
| **TAP** | Table Access Protocol | IVOA standard web protocol for executing ADQL queries against remote astronomy archives (*Gaia*, IRSA, ESO, KOA, GAVO). |
| **TCB** | Barycentric Coordinate Time | Relativistic time scale used for *Gaia* DR4 reference epochs (`J2017.5`) and epoch astrometry timestamps. |
| **TESS** | *Transiting Exoplanet Survey Satellite* | NASA all-sky space photometry mission queried via MAST in Phase 4 to check for eclipses or ellipsoidal modulation. |
| **TOPCAT** | Tool for OPerations on Catalogues And Tables | Widely used desktop astronomy table viewer directly compatible with our exported FITS and VOTable catalogs. |
| **TUWE** | Transit Unit Weight Error | *Gaia* DR4 goodness-of-fit statistic for an orbital solution; Phase 1 requires `TUWE < 2.5` to reject poor astrometric fits. |
| **UCD** | Unified Content Descriptor | Standardized IVOA semantic tag attached to every column in our VOTable catalog and `docs/CATALOG_SCHEMA.md`. |
| **UT / UTC** | Universal Time / Coordinated Universal Time | Standard civil time reference used for 2027–2028 observing ephemerides and observatory visibility schedules. |
| **UV** | Ultraviolet | Wavelengths shorter than visible violet light ($\sim 100\text{--}380\,\mathrm{nm}$), critical for characterizing WDs and `sdB` hosts. |
| **UVES** | Ultraviolet and Visual Echelle Spectrograph | High-resolution optical echelle spectrograph on VLT UT2 included in the Phase 7 ESO archival sweep. |
| **VLT** | Very Large Telescope | ESO's four 8.2 m optical/NIR telescopes at Cerro Paranal, Chile, recommended for Southern spectroscopic follow-up. |
| **VO / VOTable** | Virtual Observatory / Virtual Observatory Table | IVOA interoperability framework and its XML table format (`results/gaia_dr4_dark_remnants_catalog.vot`) carrying units and UCDs. |
| **WCS** | World Coordinate System | FITS header mapping between image pixels and sky coordinates (`RA`, `Dec`), used to place exact `J2027.5` crosshairs on finder charts. |
| **WD** | White Dwarf | Dense, Earth-sized cooling degenerate core left by a low- or intermediate-mass star; one of our three faint-host cohorts. |
| **WFC3** | Wide Field Camera 3 | UV/optical/IR camera (`UVIS` channel, `F225W`) aboard *HST* recommended for single-orbit far-UV double-WD tests. |
| **WISE** | *Wide-field Infrared Survey Explorer* | NASA all-sky mid-infrared space telescope providing $W1$ and $W2$ fluxes for infrared-excess vetting. |
| **XLA** | Accelerated Linear Algebra | Optimizing compiler backend powering `JAX` execution in our Phase 2 transit bootstrap. |
| **XMM** | *X-ray Multi-Mirror Mission* (*XMM-Newton*) | ESA X-ray space observatory whose `4XMM-DR14` catalog was searched in Phase 4. |
| **XP** | BP/RP Low-Resolution Spectra | *Gaia*'s prism spectrophotometry used to generate synthetic `ugriz` magnitudes (`GSPC`) for Phase 3 SED modeling. |
| **ZTF** | Zwicky Transient Facility | Northern-sky optical time-domain survey at Palomar Observatory queried via ALeRCE in Phase 4 for eclipse and flare vetting. |
