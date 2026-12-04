# Gaia DR4 Dark Remnants (Track A)

Hunting dormant neutron stars (`1.35–2.5 M☉`) and lower-mass-gap black holes (`2.5–5.0 M☉`) orbiting white dwarfs (WDs), hot subdwarfs (`sdB/sdO`), and low-mass M dwarfs in **ESA Gaia Data Release 4**.

## Quick Links
- **Research Plan:** `docs/RESEARCH-PLAN.md`
- **Project Rules:** `AGENTS.md`

## Laptop Hardware Target
- **CPU:** 22 logical threads (`x86_64` Windows) — vectorized CPU `JAX` execution
- **RAM:** 68 GB physical memory
- **Storage:** `< 2 GB` local Apache Parquet cache in `data/`
- **Python Manager:** `uv` (`Python 3.12`)

## Pipeline Status
- [ ] **Phase 0:** Environment & 10-Star Ground-Truth Calibration Suite (`BH21`, `BH6`, `BH10`, known NSs, and Appendix A/B impostors)
- [ ] **Phase 1:** Server-Side ESA Gaia DR4 ADQL Archive Mining (`WD`, `sdB`, and `M-dwarf` cohorts)
- [ ] **Phase 2:** Raw Transit Astrometry & 500x `JAX` Bootstrap Reliability Gate
- [ ] **Phase 3:** Host Mass (`M1`), Dark-Companion Mass (`M2`) & Multi-Wavelength SED Vetting
- [ ] **Phase 4:** Time-Domain Light Curves (`Gaia`, `TESS`, `ZTF`, `Rubin` brokers), RVS & X-Ray Vetting
- [ ] **Phase 5:** `gemini-decision-1` Rubric Triage, Parallel Literature Dossiers & Curated Dataset Viewer
- [ ] **Phase 6:** Machine-Readable Catalog, Research Note & `citation-checker` Audit
