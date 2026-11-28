# 05_merged_cohort — gut 16S + shotgun as one cohort (genus and family)

**Purpose.** Analyse gut 16S and shotgun samples together on common genus and family units (SILVA 138 <-> NCBI crosswalk).

**Method.** Common units only, per-sample re-closure, filter and CLR on the pooled set, then (each its own BH family):
M1 CLR ~ Case + Study; **M1b** adding study-specific within-study technical indicators (16S region, read length, layout,
platform; levels with >= 3 samples; collinear indicators dropped) — M1b met the pre-set stability rule and is the
merged-cohort main model in production; M0 CLR ~ Case (descriptive); **MMUPHin parallel version** (adjust_batch with
batch = Study, covariates = Case, then CLR ~ Case + Study); LOSO; alpha / beta diversity; genus <-> family concordance.

**Inputs (example).** `merged_{genus,family}_common_units_counts.tsv.gz`, `merged_{genus,family}_units.tsv`, `metadata.tsv`.
**Outputs.** `differential_{genus,family}.tsv` (M1, M1b, M0, MMUPHin columns), `loso_*`, `alpha_tests_*`, `beta_permanova_*`,
`genus_family_concordance.tsv`, `mmuphin_adjusted_*.tsv` (optional R step), `summary.json`, `fig_merged_genus_forest.png`.
The example studies have no within-study technical variation, so M1b equals M1 there (stated in `summary.json`).

**Run.**
```
Rscript 05_merged_cohort/mmuphin_example.R examples/data outputs/05_merged_cohort   # optional, needs MMUPHin
python 05_merged_cohort/run_example.py --out outputs/05_merged_cohort
```
Production: [production/](production/README.md) (`p20a` build and family crosswalk, `p20b` MMUPHin / vegan, `p20c` models,
`p21a-c` technical covariates and batch-corrected models, `p04` cross-platform genus panel).
