# 07_function — differential functional potential (MetaCyc pathways, KO)

**Purpose.** Shotgun HUMAnN and 16S PICRUSt2 analysed separately (two "lines"), same sample groups as the taxa analyses.

**Method.** Filter per job (prevalence >= 0.10, mean relative abundance >= 1e-4). **MaAsLin 3** main model ~ Case + Study
(study fixed effect; `normalization = NONE`, `transform = LOG`, abundance and prevalence models, median comparison for
abundance). Cross-validation with **ALDEx2** (aldex.glm, mc.samples 128) and **LinDA** (same formula). **fgsea**
preranked by (coef - median) / SE (production: KEGG pathways / modules / custom alcohol gene sets on KO; example:
MetaCyc functional categories, because KEGG membership is not redistributable). **Contributor decomposition**: per-sample
genus shares of the stratified output x pathway abundance; within double-arm studies the arm difference per genus,
weighted by 1/(1/n1 + 1/n0); top 3 genera in the pathway's direction. PICRUSt2 contributions of contaminant genera
(Salter core list, Bacillus, Acinetobacter, Taonella) are removed before modelling.
Fold = 2^coef = ratio of relative abundance in samples where the pathway is detected; a higher fold means higher
functional potential (gene abundance), not pathway activity.

**Inputs (example).** `{PICRUSt2,HUMAnN}_pathway_{relab,counts}.tsv.gz`, `*_pathway_genus_contrib.tsv.gz`, `MetaCyc_pathway_names.tsv`, `metadata.tsv`.
**Outputs.** `inputs/` (job tables), `r_results/` (MaAsLin 3, ALDEx2, LinDA, fgsea), `da_<job>.tsv`, `contrib_<job>_decomposition.tsv`,
`crossval_summary.tsv`, `summary.json`, `fig_HUMAnN_ALL_forest.png`.

**Run.**
```
python 07_function/prepare_example.py --out outputs/07_function
Rscript 07_function/function_example.R outputs/07_function 4      # about 10 min on 4 cores (ALDEx2 dominates)
python 07_function/integrate_example.py --out outputs/07_function
```
Production: [production/](production/README.md) (`fd01`-`fd07`, `fd11`; `install_*.R` set up the separate R library).
