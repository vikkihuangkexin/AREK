# 04_posthoc_robustness/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [fnlabels.py](fnlabels.py) | Shared helpers for figures with long feature names (MetaCyc pathways, KEGG pathways / modules). |
| [p01_metadata_enriched.py](p01_metadata_enriched.py) |  |
| [p02_labels_membership.py](p02_labels_membership.py) | P02 (post-hoc): reconcile old Biomni AUD/ALD/cirrhosis labels with the current curated phenotypes; accept only labels |
| [p03_clinical_models.py](p03_clinical_models.py) | P03 (post-hoc, prompt section G): M2 (M1 + age + sex + BMI), Case x clinical interactions and within-case clinical |
| [p03b_ald_vs_nonald.py](p03b_ald_vs_nonald.py) | P03b (post-hoc): M1 for ALD vs non-ALD where the non-ALD reference is defined by the ALD study design (P02 |
| [p05_shotgun_context.py](p05_shotgun_context.py) | P05 (post-hoc): (1) gut shotgun Alcohol vs Health by context: PRJEB6337 (clinical alcoholic cirrhosis) alone vs the |
| [p06_function_contributors.py](p06_function_contributors.py) | P06 (post-hoc): contributing genera for selected KOs, from per-study stratified outputs (not in the frozen merge): |
| [p07_double_arm_power.py](p07_double_arm_power.py) | P07 (post-hoc): (1) the double-arm studies of every stratum (gut 16S highlighted): name, n per arm, disease context; |
| [p08a_batch_prep.py](p08a_batch_prep.py) | P08a (post-hoc): inputs for the MMUPHin batch-adjustment visualisation (one sample per independence unit, kept |
| [p08b_batch_mmuphin.R](p08b_batch_mmuphin.R) | P08b (post-hoc): MMUPHin adjust_batch (batch = Study, covariate = Case) for VISUALISATION ONLY. |
| [p10_version_comparison.py](p10_version_comparison.py) | P10 (post-hoc): old (Biomni/AREK, Alcohol_M1_Completed_FULL) vs new (COHORT_ANALYSIS_20261116T1708Z) comparison. |
| [p13_small_control_sensitivity.py](p13_small_control_sensitivity.py) | P13 (post-hoc): small-control-study sensitivity. PRJNA525701 (4 Health) and PRJDB4064 (3 Health) dropped singly |
| [p14_contaminants.py](p14_contaminants.py) | P14 (post-hoc): reagent / environmental contaminant genera. |
| [p15_severity_tiers.py](p15_severity_tiers.py) | P15 (post-hoc): Alcohol split by severity tier from recorded fields only, each tier vs Health with M1 |
| [p15a_inspect_tiers.py](p15a_inspect_tiers.py) | P15a (post-hoc, inspection only): evidence fields of main-comparison Alcohol samples by phenotype, to define the |
| [p15b_beta_tiers.R](p15b_beta_tiers.R) | P15b (post-hoc): PERMANOVA (adonis2 dist ~ Study + Case, 9999 permutations within Study blocks; single study -> dist ~ Case, |
| [p15c_tier_a_summary.py](p15c_tier_a_summary.py) | P15c (post-hoc): tier-a (population drinkers) q<0.20 genera vs main results, written to |
| [p18_core_genera_final.py](p18_core_genera_final.py) | P18 (post-hoc): final 'both-technology' core genera after the contaminant review. |
| [p19_population_drinkers.py](p19_population_drinkers.py) | P19 (post-hoc): tier a (population drinkers, gut shotgun) in detail. |
| [plib.py](plib.py) | Shared helpers for the post-hoc ("post-hoc") analyses. |
| [run_p08.sh](run_p08.sh) | tmux runner for P08b (MMUPHin batch visualisation), 12 cores, sequential panels |
| [run_p20b.sh](run_p20b.sh) | tmux runner for P20b (merged cohort MMUPHin + beta), 12 cores, sequential |
| [run_p21b.sh](run_p21b.sh) | tmux runner for P21b (MMUPHin with technical covariates + beta before/after): oral family, then gut genus and |
| [xlsx_util.py](xlsx_util.py) | Write several DataFrames to one formatted xlsx (bold header, frozen header row, auto column widths, wrapped names). |
