# 07_function/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [fd01_prepare.py](fd01_prepare.py) | FD01 (post-hoc, function_deep): sample sets, filtered feature tables and descriptive statistics for the two |
| [fd01b_fe_main_decontam.py](fd01b_fe_main_decontam.py) | FD01b (post-hoc, function_deep; 2026-11-25 update, aligned with disease_groups): |
| [fd02_genesets.py](fd02_genesets.py) | FD02 (post-hoc, function_deep): gene sets for KO-level enrichment. |
| [fd03_contrib_extract.py](fd03_contrib_extract.py) | FD03 (post-hoc, function_deep): genus-level contributions to every filtered MetaCyc pathway (both lines), from |
| [fd04_maaslin3.R](fd04_maaslin3.R) | FD04 (post-hoc, function_deep): MaAsLin 3 for every line x table x estimable version (data/versions.tsv). |
| [fd04b_custom_supp.R](fd04b_custom_supp.R) | FD04b (post-hoc, function_deep; exploratory supplement): MaAsLin 3 main model (2026-11-25: ~ Case + Study, all samples, |
| [fd04b_custom_supp_prepare.py](fd04b_custom_supp_prepare.py) | FD04b (post-hoc, function_deep; exploratory supplement): custom alcohol gene sets lose most KOs to the main |
| [fd04c_custom_supp_table.py](fd04c_custom_supp_table.py) | FD04c (post-hoc, function_deep; exploratory): per-KO table of the custom alcohol gene sets from the supplementary |
| [fd05_crossval.R](fd05_crossval.R) | FD05 (post-hoc, function_deep): cross-validation of the main version ("all_FE", ~ Case + Study) with two other methods, same filtered |
| [fd06_enrichment.R](fd06_enrichment.R) | FD06 (post-hoc, function_deep): KO-level gene-set enrichment (fgsea 1.32, preranked, multilevel, eps = 0). |
| [fd07_integrate.py](fd07_integrate.py) | FD07 (post-hoc, function_deep): assemble results into tables. |
| [fd07b_change_tables.py](fd07b_change_tables.py) | FD07b (post-hoc, function_deep; 2026-11-25): what changed with the update. |
| [fd11_pathway_tables.py](fd11_pathway_tables.py) | FD11 (post-hoc, function_deep): complete table of significant results with full names (HTML entities converted): |
| [install_maaslin3.R](install_maaslin3.R) | MaAsLin 3 is not in Bioconductor 3.20 (R 4.4); install the Bioconductor 3.22 release branch (maaslin3 1.2.0, |
| [install_r_packages.R](install_r_packages.R) | Installs the differential-abundance packages for function_deep into a SEPARATE library |
| [run_fd_crossval.sh](run_fd_crossval.sh) | tmux runner (function_deep): ALDEx2 + LinDA cross-validation, 3 cores. |
| [run_fd_fe_crossval.sh](run_fd_fe_crossval.sh) | tmux runner (function_deep, 2026-11-25 FE-main update): LinDA ~ Case + Study for HUMAnN (ALDEx2 HUMAnN already |
| [run_fd_fe_humann.sh](run_fd_fe_humann.sh) | tmux runner (function_deep, 2026-11-25 FE-main update): MaAsLin 3 FE counterparts of the HUMAnN sensitivity versions, 8 cores. |
| [run_fd_fe_picrust2.sh](run_fd_fe_picrust2.sh) | tmux runner (function_deep, 2026-11-25 FE-main update): decontaminated PICRUSt2 MaAsLin 3 versions (6 cores), then the |
| [run_fd_models.sh](run_fd_models.sh) | tmux runner (function_deep): MaAsLin 3 jobs in priority order (12 cores), then KO enrichment; <= 12 cores here, |
