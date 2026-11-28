# 08_function_overlap — overlap of significant pathways between 16S (PICRUSt2) and shotgun (HUMAnN)

**Purpose.** Ask whether the two technologies point to the same functional changes.

**Method.** Same main model for both sides (MaAsLin 3 ~ Group + Study; PICRUSt2 decontaminated). Significant = q < 0.20
(q < 0.05 also reported), direction = sign of log2 fold. Pathways matched on the MetaCyc identifier; background = common
pathways. Per comparison: features per side, common, one-side only; classes both up / both down / opposite / one side /
neither; **hypergeometric test per direction** (expected = K n / N, one-sided P(X >= x)); Spearman correlation and sign
agreement of log2 folds (all common, significant on either side, on both sides, in the query); the table of pathways
significant on both sides in the same direction with folds, 95% CI, q, main contributing genera and functional category
([configs/rules/metacyc_category_rules.tsv](../configs/rules/metacyc_category_rules.tsv)); effective number of
independent features (correlated pathways and KOs are not independent evidence). Comparisons across different groups or
populations are labelled exploratory.

**Inputs.** `da_<job>.tsv` from [07_function](../07_function/README.md) (falls back to `examples/expected_outputs/07_function` when 07 was not run).
**Outputs.** `overlap_<cmp>.tsv` (all common pathways), `both_same_<cmp>.tsv`, `overlap_summary.tsv`, `overlap_hypergeometric.tsv`,
`overlap_effect_agreement.tsv`, `correlation_structure.tsv`, `fig_overlap_<cmp>.png` (class counts + effect scatter),
`fig_forest_both_same_<cmp>.png`.

**Run.** `python 08_function_overlap/run_example.py --function-dir outputs/07_function --out outputs/08_function_overlap`.
Production: [production/fo01_overlap.py](production/fo01_overlap.py) (pathway and KO level, six comparisons).
