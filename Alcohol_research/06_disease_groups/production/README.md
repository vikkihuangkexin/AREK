# 06_disease_groups/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [dg01_counts.py](dg01_counts.py) | DG01 (post-hoc, disease groups): sample / unit / study counts of every comparison in each stratum |
| [dg02_taxa_models.py](dg02_taxa_models.py) | DG02 (post-hoc, disease groups): genus / family differential models, alpha and robustness for every within-study |
| [dg03_mmuphin_beta.R](dg03_mmuphin_beta.R) | DG03 (post-hoc, disease groups): per comparison x level, MMUPHin adjust_batch on the panel counts of the comparison's |
| [dg04_bc_indirect_direct.py](dg04_bc_indirect_direct.py) | DG04 (post-hoc, disease groups): batch-corrected parallel version, and patients vs population drinkers. |
| [dg05a_picrust2_decontam.py](dg05a_picrust2_decontam.py) | DG05a (post-hoc, disease groups): PICRUSt2 MetaCyc pathway and KO tables with the contributions of contaminant |
| [dg05b_maaslin3.R](dg05b_maaslin3.R) | DG05b (post-hoc, disease groups): MaAsLin 3 for every row of function/jobs.tsv, same settings as function_deep FD04 |
| [dg05b_prepare.py](dg05b_prepare.py) | DG05b (post-hoc, disease groups): MaAsLin 3 job table for the function comparisons. |
| [dg05c_function_integrate.py](dg05c_function_integrate.py) | DG05c (post-hoc, disease groups): integrate the function MaAsLin 3 results. |
| [dg05d_function_testability.py](dg05d_function_testability.py) | DG05d (post-hoc, disease groups): testability rule of the taxa models (DG02: a feature is tested only if detected in |
| [dg05e_maaslin3_loso.R](dg05e_maaslin3_loso.R) | DG05e (post-hoc, disease groups): leave-one-double-arm-study-out sensitivity of HUMAnN pathway POP vs HEALTH (FE); same code as DG05b on function_sens/jobs.tsv, |
| [dg05f_extreme_fold_check.py](dg05f_extreme_fold_check.py) | DG05f (post-hoc, disease groups): check of significant pathways with extreme fold (< 0.2 or > 5; FE main models): |
| [dg06_summary.py](dg06_summary.py) | DG06 (post-hoc, disease groups): cross-group summary. |
| [dg10_pathway_tables.py](dg10_pathway_tables.py) | DG10 (post-hoc, disease groups): complete table of significant pathways (q < 0.20) with full MetaCyc names, for |
| [dglib.py](dglib.py) | Shared definitions for the disease-group analyses (post-hoc, "post-hoc"; separate test family). |
| [run_dg03.sh](run_dg03.sh) | tmux runner for DG03 (MMUPHin + beta per comparison x level); 4 jobs at a time x 3 workers (<= 12 cores). |
| [run_dg05b.sh](run_dg05b.sh) | tmux runner for DG05b MaAsLin 3 jobs: <ncores> <job regex>; log logs/dg05b.log |
