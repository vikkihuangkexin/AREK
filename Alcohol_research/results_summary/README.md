# results_summary/ — main results (full data)

All tables and figures here come from the **full dataset** (4,603-sample roster, 3,667 samples in the main comparison),
not from the example data. q values are Benjamini-Hochberg within each family; q < 0.20 is the reporting threshold.

## Tables ([tables/](tables))

| File | Content |
|---|---|
| [sample_sizes.tsv](tables/sample_sizes.tsv) | samples and independent units per comparison and stratum (main analysis and disease groups), double-arm studies |
| [core_genera_15.tsv](tables/core_genera_15.tsv) | the 15 core genera: pooled CLR effect, q, studies with the same direction, contaminant check, refits without contaminants and without small-control studies |
| [disease_groups_q020_counts.tsv](tables/disease_groups_q020_counts.tsv) | number of q < 0.20 genera / families per disease-group comparison and panel (with reasons where not estimable) |
| [pathways_both_technologies_same_direction.tsv](tables/pathways_both_technologies_same_direction.tsv) | MetaCyc pathways significant in the same direction with 16S PICRUSt2 and shotgun HUMAnN (all alcohol-related vs HEALTH: 19; ALD vs HEALTH: 16), folds with 95% CI, q, main contributing genera |
| [function_overlap_hypergeometric.tsv](tables/function_overlap_hypergeometric.tsv) | hypergeometric tests of the overlap per direction (main and exploratory comparisons) |
| [methods_validation.tsv](tables/methods_validation.tsv) | checks of the processing: HUMAnN subsampling vs full depth, software versions, Bracken read length, 16S v5 vs v6, merge validation, PICRUSt2 decontamination |

## Figures ([figures/](figures))

| Figure | Content |
|---|---|
| [fig1_cohort_by_study.png](figures/fig1_cohort_by_study.png) | samples per study and group in the three strata |
| [fig2_alpha_beta_diversity.png](figures/fig2_alpha_beta_diversity.png) | Shannon difference (M1) and Aitchison PERMANOVA R² per stratum |
| [fig3_core_genera_by_technology.png](figures/fig3_core_genera_by_technology.png) | core genera: pooled M1 with 16S-only and shotgun-only estimates (left); clinical (orange) vs population (blue) study subgroups (right); † = suspected contaminant, removed from the final 15 |
| [fig4_disease_groups_genus_heatmap.png](figures/fig4_disease_groups_genus_heatmap.png) | CLR differences of key genera across disease-group comparisons (dot = q < 0.20) |
| [fig5_function_overlap_all_alcohol.png](figures/fig5_function_overlap_all_alcohol.png) | overlap of significant pathways between 16S and shotgun, all alcohol-related vs HEALTH (UpSet + effect scatter) |
| [fig6_pathways_both_technologies_forest.png](figures/fig6_pathways_both_technologies_forest.png) | pathways significant on both technologies in the same direction, folds with 95% CI |
