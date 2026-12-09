# Science & Astrophysics Theory: Hunting Dormant Compact Remnants Around Faint Stars

[← Back to Project Overview](../README.md) · [Methodology](METHODOLOGY.md) · [Archival Spectra](ARCHIVAL_SPECTRA_REPORT.md) · [2027 Observing Package](OBSERVING_FOLLOWUP_PACKAGE.md) · [Acronyms](acronyms.md)

This guide explains the astrophysics behind **Gaia DR4 Dark Remnants (Track A)** in plain language, alongside the equations and evolutionary arguments the pipeline relies on.

---

## 1. What Are Dormant Neutron Stars and the "Lower Mass Gap"?

When a star exhausts its nuclear fuel, its core collapses into a dense remnant. Which kind of remnant forms depends mainly on the star's initial mass:

- **White Dwarfs ($M \lesssim 1.38\,M_\odot$):** The cooling cores of stars that began with less than about $8\,M_\odot$, supported against gravity by electron degeneracy pressure. The **Chandrasekhar limit** ($\approx 1.38\text{--}1.40\,M_\odot$) is the largest mass a stable white dwarf can have.
- **Neutron Stars ($1.38 \lesssim M \lesssim 2.50\,M_\odot$):** City-sized balls of nuclear-density matter left by the core-collapse supernovae of stars above about $8\,M_\odot$. Nearly all of the few thousand neutron stars known before *Gaia* were found because they either beam radio pulses toward Earth (**pulsars**) or pull gas off a close companion and glow in X-rays (**X-ray binaries**).
- **The Lower Mass Gap ($2.50 \lesssim M \lesssim 5.00\,M_\odot$):** X-ray binaries have turned up few compact objects heavier than the heaviest neutron stars ($\sim 2.2\text{--}2.5\,M_\odot$) and lighter than the lightest known stellar-mass black holes ($\sim 5\,M_\odot$). It is still debated whether this gap reflects how supernovae explode (rapid vs. delayed core collapse) or a bias in how X-ray binaries are found.
- **Stellar-Mass Black Holes ($M \gtrsim 5.0\,M_\odot$):** Remnants too massive for neutron degeneracy pressure to stop the collapse.

Many neutron stars and black holes in binaries are expected to be **dormant** (detached): their companion is far enough away ($a \sim 0.1\text{--}5\,\mathrm{AU}$, periods $P \sim 10\text{--}2{,}000\,\mathrm{days}$) that little or no gas flows onto them, so they produce little or no X-ray emission and no visible light of their own.

---

## 2. How Space Astrometry Weighs an Invisible Companion

A dark remnant still pulls on its visible companion, which therefore traces a small ellipse on the sky once per orbital period $P$. Measuring these positions over several years is called **astrometry**; the ellipses of interest here are a few milliarcseconds across.

In ESA *Gaia* Data Release 4 (66 months of measurements), if the companion adds no light to the photocenter (so the observed photocenter semi-major axis $a_0$ equals the barycentric orbit $a_1$ of the luminous host), Kepler's third law gives the **astrometric mass function**:

$$
f(M) \equiv \left(\frac{a_0}{\varpi}\right)^3 \left(\frac{P}{\mathrm{yr}}\right)^{-2} = \frac{M_2^3}{(M_1 + M_2)^2}
$$

where:
- $a_0$ is the observed angular semi-major axis of the visible star's wobble (in milliarcseconds, `mas`),
- $\varpi$ is the star's trigonometric parallax (`mas`, where distance $d = 1000/\varpi$ parsecs),
- $P$ is the orbital period in years,
- $M_1$ is the mass of the visible host star ($M_\odot$), and
- $M_2$ is the mass of the unseen dark companion ($M_\odot$).

Astrometry has two advantages over radial velocities alone:
1. A Doppler semi-amplitude depends on $\sin i$, but astrometry maps the full 2D ellipse and so measures the **orbital inclination $i$** directly, removing the $\sin i$ ambiguity.
2. Once $M_1$ is estimated from the visible star's luminosity and spectrum, solving $M_2^3 / (M_1 + M_2)^2 = f(M)$ gives the **dynamical mass $M_2$** of the unseen companion, with an uncertainty set by the full covariance of $(a_0, \varpi, P)$ and $M_1(\varpi)$ (implemented in [`src/dark_remnants/physics.py`](../src/dark_remnants/physics.py) and [`src/dark_remnants/sed/stellar_models.py`](../src/dark_remnants/sed/stellar_models.py)).

---

## 3. The "Astrophysical Darkroom" Principle: Why Faint Hosts Win

Suppose the visible star is Sun-like ($M_1 = 1.0\,M_\odot$) and its astrometric companion has $M_2 = 1.50\,M_\odot$. That alone does **not** show a neutron star is present. An unresolved close binary of two ordinary main-sequence stars, say $0.75\,M_\odot + 0.75\,M_\odot$, has the same total mass, and each $0.75\,M_\odot$ star is roughly $3\text{--}4\times$ fainter than the $1.0\,M_\odot$ primary in optical light. Such a "twin main-sequence" pair can pass for a dark neutron star in the primary's glare.

**Track A avoids this problem** by targeting three kinds of host that are intrinsically faint or emit mostly in the ultraviolet:

![Why Faint Hosts Act as Astrophysical Darkrooms](../figures/readme_darkroom_concept.png)

| Faint-Host Cohort | Typical Host Mass $M_1$ | Why Luminous Impostors Cannot Hide | Why Standard *Gaia* Pipelines Miss Them |
|:---|:---|:---|:---|
| **Low-Mass M Dwarfs** | $0.15\text{--}0.60\,M_\odot$ | A $0.35\,M_\odot$ M dwarf has $L \sim 0.015\,L_\odot$. Even a $0.75 + 0.75\,M_\odot$ twin main-sequence pair outshines it by **$>30\times$** in optical bands, and a single $1.5\,M_\odot$ F star by **$>300\times$**. | Low-mass red stars are faint ($G \approx 15\text{--}19$) and fall below the bright magnitude limits of many spectroscopic follow-up samples. |
| **White Dwarfs (WDs)** | $0.33\text{--}1.23\,M_\odot$ | Earth-sized cooling cores ($M_G \approx 10\text{--}15\,\mathrm{mag}$). Any hydrogen-burning star or twin pair totaling $\ge 1.2\,M_\odot$ outshines a WD by **$100\times\text{--}100{,}000\times$** in optical and infrared light. | `gaiadr4.nss_masses` uses main-sequence relations; for inflated low-mass helium WDs (like `Gaia BH21`) it assigns a generic $0.65\,M_\odot$ mass and a `null` companion mass. |
| **Hot Subdwarfs (`sdB/sdO`)** | $\sim 0.45\,M_\odot$ (canonical He-burning core) | Very hot ($T_{\mathrm{eff}} \approx 25{,}000\text{--}40{,}000\,\mathrm{K}$) stars whose emission peaks in the far-UV and falls steeply into the near- and mid-infrared (`2MASS`/`WISE`), where a cool F/G/K/M companion would produce a clear infrared excess. | Hot subdwarfs have no entries in `gaiadr4.nss_masses`; this is why `Gaia BH6` and `Gaia BH10` are missing from it. |

The faint hosts also give a larger signal. Because the sky wobble scales as $a_0 \propto M_2 (M_1 + M_2)^{-2/3}$, replacing a $1.0\,M_\odot$ host with a $0.45\,M_\odot$ hot subdwarf or a $0.30\,M_\odot$ M dwarf increases the astrometric signal by about **$20\text{--}25\%$** for a $1.5\,M_\odot$ companion at the same distance and period (about $30\%$ for a $0.15\,M_\odot$ M dwarf).

---

## 4. Binary Evolution & Orbital Eccentricity Clues Across Our Three Cohorts

The three host classes differ sharply in **orbital eccentricity** ($e = 0$ is a circle; $e \to 1$ is highly elongated); see [`results/phase5_cohort_dossiers.json`](../results/phase5_cohort_dossiers.json). The interpretations below are possibilities to be tested, not conclusions.

1. **Low-Mass M Dwarfs ($n = 36$; median $e = 0.60$, up to $e = 0.88$):**
   - A wide ($P = 18\text{--}2{,}012\,\mathrm{d}$) binary of a $0.18\text{--}0.58\,M_\odot$ M dwarf and a $1.4\text{--}2.7\,M_\odot$ neutron star or mass-gap black hole is hard to produce with standard common-envelope evolution, which tends to give mergers or day-scale orbits when the progenitor is much more massive than the M dwarf ($q = M_{\mathrm{prog}}/M_1 \gg 1$).
   - The eccentricities resemble those of the solar-type *Gaia* DR3 neutron-star candidates of El-Badry et al. (2024). Natal supernova kicks and sudden mass loss (Blaauw kicks) can produce such eccentricities. Possible formation routes include common-envelope ejection late in the progenitor's evolution (Case C/AGB), orbital widening by stellar winds, or dynamical exchange in young star clusters.
2. **White Dwarfs ($n = 11$; median $e = 0.15$):**
   - Most fall into two groups. The first contains nearly circular wide systems ($e = 0.06\text{--}0.15$, $P = 681\text{--}2{,}037\,\mathrm{d}$; e.g., `GALEX J060042.6-293040` at $83.4\,\mathrm{pc}$ and `SDSS J103912.92+173913.4` at $151\,\mathrm{pc}$), which may have been circularized by tides during a giant phase (or may be hierarchical double-WD triples). The second contains eccentric ($e = 0.38\text{--}0.52$) massive-WD systems (`6480059498710590208` at $1{,}672\,\mathrm{d}$, `4480561186576873856` at $246\,\mathrm{d}$, and `2882030708973014016` at $272\,\mathrm{d}$). If their companions are neutron stars, one possibility is that the WD formed first and transferred enough mass to push its companion above the core-collapse threshold; the neutron star's natal kick would then have left the orbit eccentric.
3. **Hot Subdwarfs ($n = 7$; median $e = 0.11$, $P = 1{,}004\text{--}2{,}080\,\mathrm{d}$):**
   - Hot subdwarfs form when a red giant loses nearly all of its hydrogen envelope close to the tip of the red giant branch, leaving a bare $\sim 0.45\text{--}0.47\,M_\odot$ helium-burning core.
   - Stable Roche-lobe overflow is the channel usually invoked for wide `sdB` binaries. The seven systems here (the *Gaia* DR3 prototype `BPS BS 16981-0016` of Geier et al. 2023 plus 6 new DR4 systems, the most massive being `PG 0812+482` at $1.43\,M_\odot$) have the long periods and low eccentricities consistent with that channel.

---

## 5. Honest Astrophysical Degeneracies, Completeness Caveats & Follow-Up Tests

Faint hosts exclude luminous main-sequence impostors, but four physical and observational caveats remain:

1. **Close Double-White-Dwarf Inner Binary (Hierarchical Triple):**
   - Two cool, old white dwarfs in a tight inner orbit ($P_{\mathrm{in}} \lesssim \text{few days}$) emit almost no optical or infrared light, yet their combined mass ($0.75 + 0.75 = 1.50\,M_\odot$, or two rare ultra-massive WDs with $1.2 + 1.2 = 2.4\,M_\odot$) looks like a single neutron star or mass-gap black hole to *Gaia*.
   - **Our Policy:** No super-Chandrasekhar WD-host system is ranked above **Silver** until this possibility is tested. For the 5 **Gold** M-dwarf systems ($M_2 = 1.99\text{--}2.71\,M_\odot$), the same explanation would require two very rare ultra-massive WDs in a tight inner pair.
   - **Tests:** (a) far-ultraviolet spectroscopy or imaging (`HST/COS` or `WFC3`) to detect or exclude the extra UV emission of two warm WDs; (b) multi-epoch radial velocities (`VLT/X-shooter`, `ESPRESSO`, `Gemini/GHOST`, `MAROON-X`, `Keck/DEIMOS`) to look for non-Keplerian three-body perturbations; and (c) radio pulsar searches (`FAST`, `MeerKAT`, `GBT`) targeting projected pulsar Rømer delays $a_2 \sin i / c = 5.5\text{--}741.1\,\mathrm{s}$ (note that the pulsar's own barycentric orbit $a_2 = a_1 (M_1 / M_2)$ is smaller than the host's orbit $a_1$ whenever $M_2 > M_1$).
2. **Ultra-Massive Single ONeMg White Dwarf ($1.20 \le M_2 < 1.38\,M_\odot$):**
   - Oxygen-neon-magnesium white dwarfs can approach the $\sim 1.38\,M_\odot$ Chandrasekhar limit. Every candidate with a median mass of $1.20\text{--}1.38\,M_\odot$ is therefore placed in the **Uncertain / Boundary** tier ($21$ systems).
3. **Hot Subdwarf Mass Prior Sensitivity ($0.45\,M_\odot$ vs. $0.25\,M_\odot$):**
   - Canonical core-He-burning `sdB` stars cluster near $0.45\text{--}0.47\,M_\odot$, but a low-mass stripped pre-He-WD can be as light as $\sim 0.25 \pm 0.05\,M_\odot$. The pipeline computes both posteriors. For the most massive `sdB` candidate (`PG 0812+482`), 13 archival SDSS-V MWM BOSS spectra already measure $T_{\mathrm{eff}} = 26{,}423\,\mathrm{K}$ and $\log g = 5.59$, confirming a canonical core-He-burning `sdB` host and supporting $M_2 = 1.43\,M_\odot$ (alongside 17 archival RV epochs confirming its *Gaia* orbit at $\Delta\chi^2 = +72.9$; see [`docs/ARCHIVAL_SPECTRA_REPORT.md`](ARCHIVAL_SPECTRA_REPORT.md)). For the remaining six `sdB` stars without spectroscopic gravities, one medium-resolution optical spectrum giving $\log g$ and $T_{\mathrm{eff}}$ can distinguish the two cases.
4. **Near-Baseline Period Completeness ($P > 1{,}000\,\mathrm{d}$):**
   - Twenty-two of the 54 candidates (`40.7%`) have orbital periods $P > 1{,}000\,\mathrm{d}$ and eight (`14.8%`) have $P > 1{,}500\,\mathrm{d}$ (up to $2{,}080.1\,\mathrm{d}$ against *Gaia* DR4's $\sim 2{,}009\,\mathrm{d}$ baseline). Although every candidate comes from the main `gaiadr4.nss_two_body_orbit` table and passes 500× transit bootstrapping, orbits covering fewer than two full cycles have stronger period–eccentricity–parallax correlations and require spectroscopic RV monitoring for definitive confirmation.

---

*Next read: [Detailed Pipeline Methodology & Calibration (`docs/METHODOLOGY.md`)](METHODOLOGY.md) or the [Compiled Research Paper (`paper/gaia_dr4_dark_remnants_note.pdf`)](../paper/gaia_dr4_dark_remnants_note.pdf).*
