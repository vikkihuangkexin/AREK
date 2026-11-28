# Merge specification (summary)

1. **Roster.** Only samples of the frozen 4,603-sample roster enter. Two studies with author tables only
   (PMC12255058, PRJEB18041) stay outside the unified route.
2. **Run -> sample.** Technical runs of one sample are summed (e.g. PRJNA525701); duplicate uploads (identical read and
   base counts) are kept once; runs excluded by the run rules are dropped and listed.
3. **16S.** Main route v6. Genus tables are built per study and then merged on the SILVA lineage string; lineages
   unassigned at genus are kept (`...;g__`). Multi-region studies contribute the region in `region_used` only.
   PRJNA867698 forward and reverse subsets are combined by sample at genus level.
4. **Shotgun.** Bracken estimated reads per taxid at S, G, F, O, C, P; MetaPhlAn 4 relative abundances with phylum
   names harmonised to one naming scheme (no old/new names side by side; each rank sums to 100% per sample).
5. **HUMAnN.** Pathway and KO tables per sample are renormalised per sample (CPM and relative abundance) before merging;
   UNMAPPED / UNINTEGRATED and other special rows are written to separate `*_special_rows.tsv` files.
6. **PICRUSt2.** Per-dataset KO, EC and MetaCyc tables merged by sample; stratified contribution tables stay per dataset.
7. **Metadata.** `cohort_metadata_final.tsv` holds group labels (`merged_group`, `alcohol_phenotype`), evidence tiers,
   `in_main_comparison`, technical fields (platform, layout, 16S region, read counts) and QC flags.
8. **Crosswalk.** SILVA genus -> NCBI genus by name with a de-duplication rule (composite units such as
   Escherichia-Shigella kept as one unit); family crosswalk derived from genus composition (rules in
   `05_merged_cohort/production/p20a_merged_build.py`).
9. **Validation.** Sample sets vs metadata and manifest, sha256 of every source file, no duplicated IDs, no NaN or negative
   values, TSS sums equal 1, study-specific rules, spot checks against the per-study tables.
