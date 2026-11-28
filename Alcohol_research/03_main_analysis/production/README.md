# 03_main_analysis/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [lib.py](lib.py) | Shared functions for the Alcohol cohort analysis (config/analysis_plan.yaml). |
| [run_s03.sh](run_s03.sh) |  |
| [run_s04.sh](run_s04.sh) | tmux runner for step 4b: vegan PERMANOVA/betadisper + MMUPHin per beta directory, 12 cores each, sequential. |
| [run_s04_retry.sh](run_s04_retry.sh) |  |
| [run_s06.sh](run_s06.sh) |  |
| [run_s07.sh](run_s07.sh) |  |
| [s01_freeze_cohort.py](s01_freeze_cohort.py) | Step 1: freeze inputs, build sample master, comparison definitions/membership, double-arm tables, cohort flow. |
| [s03_m1_genus.py](s03_m1_genus.py) | Step 3: genus-level M1 families (main comparisons + preset sensitivities), M0, wild cluster bootstrap-t, LMM, |
| [s04a_beta_prep.py](s04a_beta_prep.py) | Step 4a: inputs for beta diversity (vegan) and MMUPHin (R), main panel of every estimable primary/secondary/ |
| [s04b_beta_mmuphin.R](s04b_beta_mmuphin.R) | Step 4b: PERMANOVA (adonis2, 9999 permutations within Study blocks, one sample per unit), betadisper (median, |
| [s05_alpha.py](s05_alpha.py) | Step 5: alpha diversity at genus level (main panel; domain-restricted table incl. genus-unassigned groups as categories). |
| [s06_function.py](s06_function.py) | Step 6: functional M1. 16S: PICRUSt2 v6 KO and MetaCyc pathway (predicted); shotgun: HUMAnN 3.9 KO_cpm and |
| [s07_prediction.py](s07_prediction.py) | Step 7 (extension after the main analysis): genus-panel classifiers with leave-one-study-out outer CV. |
| [s08_candidates.py](s08_candidates.py) | Step 8: candidate evidence tables (q < 0.20, main panel of every estimable comparison) and result registers. |
| [s08b_function_themes.py](s08b_function_themes.py) | Step 8b: function evidence by pre-specified theme (prompt H.7: SCFA, lactate, bile acids, nitrogen / sulfur, plus |
| [s11_candidate_table.py](s11_candidate_table.py) | Step 11: compact candidate evidence table requested by the user (reports/candidate_evidence_table.tsv): |
