# 04_posthoc_robustness — post-hoc robustness analyses

All analyses here were requested after the main results and form separate test families ("post-hoc").

| Analysis | Script in [production/](production/README.md) | In short |
|---|---|---|
| Contaminant genera | `p14_contaminants.py`, `p18_core_genera_final.py` | Salter et al. 2014 Table 1 list ([configs/rules](../configs/rules/contaminant_genera_salter2014.tsv)); depth / study association; refit without contaminants; final 15 core genera (Acinetobacter and Bacillus removed) |
| Small-control studies | `p13_small_control_sensitivity.py` | drop studies with < 10 controls; minimum-10 support rule |
| Severity tiers | `p15_severity_tiers.py`, `p15a/b/c`, `p19_population_drinkers.py` | a population drinkers / b AUD without liver disease / c ALD or cirrhosis; tier-specific M1, alpha, beta |
| Metadata transplant and clinical models | `p01_metadata_enriched.py`, `p02_labels_membership.py`, `p03*`, `p05_shotgun_context.py` | clinical fields carried over from BioSample attributes; M2 and interaction gates |
| Function contributors, power, batch | `p06`, `p07`, `p08a/b` | KO contributors, double-arm power, MMUPHin batch diagnostics |
| Comparison with v1 | `p10_version_comparison.py` | sample-by-sample and effect comparison with the Biomni version (see [docs/CHANGES_FROM_V1.md](../docs/CHANGES_FROM_V1.md)) |
| Shared helpers | `plib.py`, `fnlabels.py`, `xlsx_util.py` | used by 04-08 production scripts |

**Run.** Production only (full cohort). The models are the same as [03_main_analysis](../03_main_analysis/README.md);
the contaminant and drop-set sensitivities are refits of M1 on a reduced feature or sample set.
