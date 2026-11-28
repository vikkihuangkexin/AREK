# 05_merged_cohort/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [p04_cross_platform.py](p04_cross_platform.py) | P04 (post-hoc): cross-platform (gut 16S + gut shotgun) integration on a de-duplicated common genus reference. |
| [p20a_merged_build.py](p20a_merged_build.py) | P20a (post-hoc, "post-hoc"): merged gut cohort (16S + shotgun analysed as ONE cohort) at genus and family level. |
| [p20b_merged_beta_mmuphin.R](p20b_merged_beta_mmuphin.R) | P20b (post-hoc, merged cohort): MMUPHin batch correction + beta diversity on the common panel of one level. |
| [p20c_merged_models.py](p20c_merged_models.py) | P20c (post-hoc, merged cohort): one-cohort models on the merged gut matrix (genus and family) + oral 16S. |
| [p21a_tech_covariates.py](p21a_tech_covariates.py) | P21a (post-hoc, merged cohort): per-sample technical variables, within-study variation, M1b covariates, rank check. |
| [p21b_batch_corrected_beta.R](p21b_batch_corrected_beta.R) | P21b (post-hoc, merged cohort): MMUPHin adjust_batch(batch = Study, covariates = Case + within-study technical |
| [p21c_models_v2.py](p21c_models_v2.py) | P21c (post-hoc, merged cohort, round 2): model-adjusted (M1b) vs batch-corrected (MMUPHin) analyses, genus and |
