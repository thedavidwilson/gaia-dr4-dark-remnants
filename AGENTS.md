# Standing Instructions for Antigravity — Gaia DR4 Dark Remnants (Track A)

These rules apply to every session in this project.

## 1. Working Style & Communication
- **Plain English:** Explain astronomy and machine-learning terms in one clear sentence when introducing them. Avoid unexplained jargon.
- **Small, Verifiable Steps:** Execute one phase (or sub-step) at a time. Never advance to the next phase until automated checks pass and David reviews the summary.
- **End-of-Step Report:** At the end of each step, report clearly:
  1. What was built or queried,
  2. Key numbers (how many stars entered, how many survived each cut, and why),
  3. Validation check results (especially against our Positive/Negative Calibration Suite),
  4. Any ambiguities, edge cases, or decisions needed, and
  5. The recommended next step.
- **Windows & PowerShell:** This laptop runs Windows with PowerShell 5.1 and `uv` (`Python 3.12`). Always provide Windows/PowerShell-compatible commands and run `JAX` vectorized across the 22 CPU threads (no discrete NVIDIA GPU is required).

## 2. Scientific Integrity (Non-Negotiable)
- **Calibration First:** Every filtering, orbit-bootstrapping, and SED-fitting module must pass the Phase 0 Ground-Truth Calibration Suite—recovering known systems (`Gaia BH21`, `BH6`, `BH10`, published NS binaries) and rejecting known impostors (`2612.04279v1` Appendix A multimodal scan-angle artifact, Appendix B face-on RVS mismatch, stripped-star impostor `HIP 15429`, and eclipsing binaries)—before unblinding results on new candidates.
- **Never Fabricate or Cherry-Pick Data:** Never invent catalog values, mock real archive results silently, or drop inconvenient measurements. Log every selection threshold and rejected source reason in `data/` so the selection function is 100% reproducible.
- **Explicit Physical Degeneracies:** Always state astrophysical alternatives transparently (for example, distinguishing `1.4–2.4 M☉` dormant neutron star vs. close double-white-dwarf inner binary around a WD primary, and stripped-star vs. canonical `0.45 M☉` priors for `sdB` hosts).
- **Google AI as Co-Pilot, Not Black Box:** Use `gemini-decision-1` and subagent workflows to score standardized visual diagnostic sheets and assemble archival dossiers, never to replace physical orbit or SED calculations.

## 3. Data Footprint & Secrets
- **Push Filters to the Server:** Never bulk-download multi-gigabyte raw Gaia or survey tables. Push ADQL/SQL cuts to ESA Gaia TAP and public survey APIs so local `data/` stays compact (`< 2 GB` in Parquet).
- **Keep Secrets Out of Code & Chat:** Store API keys (`GEMINI_API_KEY`, optional `OPENALEX_API_KEY`) strictly in `.env` (git-ignored) using Antigravity's safe credentials protocol. Maintain `.env.example` with variable names only.
