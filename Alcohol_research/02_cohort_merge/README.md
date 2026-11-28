# 02_cohort_merge — merging per-study outputs into cohort tables

**Purpose.** Build cohort-wide tables per stratum (gut 16S, oral 16S, gut shotgun) and the final metadata, with a
validation report. [MERGE_SPEC.md](MERGE_SPEC.md) gives the rules.

**Inputs.** Per-study outputs of [01_reprocessing](../01_reprocessing/README.md), the run roster and curated labels.
**Outputs.** `<stratum>/<route>/{taxonomy,function}/*_counts.tsv` (+ TSS), function descriptions, `cohort_metadata_final.tsv`,
`MERGE_LOG.json`, `validation_checks.tsv` (287 checks, all passed in production), genus/family crosswalks.

| Step | Script in [production/](production/README.md) |
|---|---|
| Merge inputs and metadata | `build_merge_inputs.py`, `build_cohort_metadata_final.py`, `sample_sizes_final.py` |
| Cohort merge (16S, Bracken) | `cohort_merge.py` |
| HUMAnN merge with per-sample renormalisation | `humann_merge.py`, `humann_merge_lib.py` |
| MetaPhlAn merge and phylum-name harmonisation | `metaphlan_merge.py`, `metaphlan_harmonize_names.py` |
| SILVA <-> NCBI genus crosswalk | `build_genus_crosswalk.py` (family crosswalk: [05_merged_cohort](../05_merged_cohort/README.md) `p20a_merged_build.py`) |
| Validation | `validate_cohort_merge.py` |
| Protocol lock update | `update_protocol_lock.py` |

**Run.** Production only. The example data in [examples/data](../examples/data) are subsets of the merged tables.
