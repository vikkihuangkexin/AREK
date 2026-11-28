# 02_cohort_merge/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [build_cohort_metadata_final.py](build_cohort_metadata_final.py) | B1-B3 (user 2026-11-15): formal merge metadata audit/cohort_merge/cohort_metadata_final.tsv (the draft is kept). |
| [build_genus_crosswalk.py](build_genus_crosswalk.py) | B5 (user 2026-11-15): SILVA 138 (16S) <-> NCBI (Kraken2 Standard-8 2022-12-09, shotgun) crosswalk built only from |
| [build_merge_inputs.py](build_merge_inputs.py) | B4 (user 2026-11-15): merge input manifest and 16S identifier map for the 4603 cohort merge (no merging here). |
| [cohort_merge.py](cohort_merge.py) | Formal cohort merge of the Alcohol 4603 reprocessing (user 2026-11-16). |
| [humann_merge.py](humann_merge.py) | Merge and normalise per-specimen HUMAnN outputs of one shotgun study. |
| [humann_merge_lib.py](humann_merge_lib.py) | Memory-bounded HUMAnN merge (2026-11-15, user request after humann_merge:AsnicarF_2021 was OOM-killed three times in |
| [metaphlan_harmonize_names.py](metaphlan_harmonize_names.py) | Harmonise MetaPhlAn 4 (mpa_vJun23) high-level names to the Bracken / Kraken2 Standard-8 2022-12-09 (NCBI) naming |
| [metaphlan_merge.py](metaphlan_merge.py) | Add MetaPhlAn 4 (mpa_vJun23_CHOCOPhlAnSGB_202307) taxonomic profiles to an existing cohort merge directory |
| [sample_sizes_final.py](sample_sizes_final.py) | Final merge sample sizes by stratum (gut 16S, gut shotgun, oral 16S) from audit/cohort_merge/cohort_metadata_final.tsv. |
| [update_protocol_lock.py](update_protocol_lock.py) | Stage C (user 2026-11-15): update config/protocol_lock.json without regenerating it from scratch. |
| [validate_cohort_merge.py](validate_cohort_merge.py) | Validation of Results/COHORT_MERGED_<date>/ (user 2026-11-16). Writes VALIDATION_zh.md and validation_checks.tsv |
