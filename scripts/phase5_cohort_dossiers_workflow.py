import json
from pathlib import Path

SCHEMA = {
    "type": "object",
    "properties": {
        "cohort": {"type": "string"},
        "literature_comparison": {"type": "string"},
        "evolutionary_pathway": {"type": "string"},
        "key_degeneracy_and_falsification": {"type": "string"},
        "top_followup_strategy": {"type": "string"},
    },
    "required": [
        "cohort",
        "literature_comparison",
        "evolutionary_pathway",
        "key_degeneracy_and_falsification",
        "top_followup_strategy",
    ],
}

cohorts = json.loads(Path("results/phase5_cohort_inputs.json").read_text(encoding="utf-8"))["cohorts"]
phase("Parallel Cohort Literature & Follow-Up Synthesis")


def run_cohort_agent(item):
    c_name = item["cohort"]
    summary_txt = json.dumps(item, indent=2)
    prompt = f"""Synthesize a concise, rigorous astrophysical dossier for the {c_name} faint-host cohort in our ESA Gaia DR4 Track A dark-remnant catalog.

Do NOT run shell commands or modify files; use `search_web` if helpful (at most 1-2 targeted queries) and analyze the exact vetted cohort summary below:
{summary_txt}

Return a structured object via `finish` covering:
1. `cohort`: "{c_name}"
2. `literature_comparison`: Compare our vetted Gaia DR4 {c_name} sample size, orbital period range, eccentricity distribution, and companion masses against published Gaia DR3 compact-object benchmarks (e.g., El-Badry et al. 2024 Open Journal of Astrophysics 21-NS sample, Shahaf et al. 2023 / Yamaguchi et al. 2024 massive WD/NS binaries, Geier/Pelisoli/Culpan et al. hot subdwarf binaries, and Gaia Collaboration, Mazeh et al. 2026 DR4 BH sample).
3. `evolutionary_pathway`: Explain in plain, physically accurate terms how wide-orbit ({item['period_range_d']} d) {c_name} + dormant neutron-star / massive-remnant binaries survive binary evolution and natal supernova kicks.
4. `key_degeneracy_and_falsification`: State the primary astrophysical degeneracy for {c_name} hosts (e.g., close double-WD inner binary for WD hosts; stripped ~0.25 Msun vs canonical ~0.47 Msun He-burning mass prior for sdB hosts; hierarchical dark twin-WD inner binary for M_dwarf hosts) and what observation breaks it.
5. `top_followup_strategy`: Specify the optimal spectroscopic / radio / X-ray follow-up instruments and expected radial-velocity semi-amplitude K1 [km/s] for the top {c_name} candidates."""
    return agent(
        prompt=prompt,
        schema=SCHEMA,
        role=f"{c_name} Cohort Dossier",
        type_name="research",
        model="flash",
    )


dossiers = await parallel(cohorts, run_cohort_agent)
out_path = Path("results/phase5_cohort_dossiers.json")
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps({"cohorts": dossiers}, indent=2), encoding="utf-8")
log(f"Saved {len(dossiers)} cohort dossiers to {out_path}")
print(json.dumps({"cohorts": dossiers}, indent=2))
