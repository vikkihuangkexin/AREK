# 03_main_analysis — main analysis per stratum

**Purpose.** Alcohol-related vs HEALTH per stratum (gut 16S, gut shotgun, oral 16S analysed separately), with the
plan written before any outcome statistic ([configs/analysis/analysis_plan.yaml](../configs/analysis/analysis_plan.yaml)).

**Method.** Domain restriction -> label-free filter (prevalence >= 0.10, mean TSS >= 1e-4) -> CLR (zeros -> 1e-6, re-closed)
-> **M1: CLR ~ Case + Study** per genus (OLS; CR1 robust SE by independent unit when >= 20 clusters, else HC3; BH per
family). Null-imposed wild cluster bootstrap-t as an independent sensitivity; within-study effects; leave-one-study-out
(LOSO); source-support rule (q < 0.20, >= 2 double-arm studies in the same direction, >= 80% of LOSO refits keep the
direction). Alpha diversity (Shannon, Gini-Simpson, rarefied Observed) with the M1 design; PERMANOVA (Study + Case,
permutations within Study) and dispersion on Bray-Curtis and Aitchison distances. Ten pre-specified sensitivity analyses
in production (two in the example). Shared code: [common/](../common/).

**Inputs (example).** `examples/data/metadata.tsv`, `16S_genus_counts.tsv.gz`, `shotgun_genus_counts.tsv.gz`.
**Outputs.** `m1_<stratum>.tsv`, `within_study_<stratum>.tsv`, `loso_<stratum>.tsv`, `alpha_*`, `beta_tests_<stratum>.tsv`,
`sensitivity_summary.tsv`, `summary.json`, `fig_m1_forest_<stratum>.png`.

**Run.** `python 03_main_analysis/run_example.py [--out outputs/03_main_analysis] [--boot 999]` (about 10 s).
Production scripts: [production/](production/README.md) (`s01` cohort freeze ... `s08` candidates; `lib.py` is the model library).
