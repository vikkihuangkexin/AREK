# Data availability

All sequencing data analysed here are public. This repository contains **code, configuration, a small example dataset and
summary results only**; the full processed data (per-study tables, merged cohort tables, model outputs) are not included.

- **Raw data.** Re-processed from the public archives (NCBI SRA / ENA / DDBJ) under the accessions below. Five shotgun
  studies are named by their curatedMetagenomicData study names; their raw reads were downloaded and re-processed with
  the same route as all other studies.
- **Author tables.** Two studies could not enter the unified route and are not part of the main analyses: PMC12255058
  (author ASV table only, no raw data) and PRJEB18041 (ABI SOLiD colour-space reads; author MetaPhlAn 2 table only).
- **Excluded from the main comparison** (but processed): samples with non-alcohol disease, alcohol-related samples with
  other diseases, oral studies usable only descriptively, and samples below the depth threshold. The counts per study
  are given below; the per-sample flags are in the cohort metadata (not distributed).
- **Example data.** [examples/data](../examples/data) holds count tables and minimal metadata for 145 samples of three
  of these studies (PRJNA690835, PRJEB6337, PRJEB36820); see [examples/README.md](../examples/README.md).
- **Not redistributed.** KEGG gene-set membership (KEGG licence), reference databases (Kraken2, SILVA, ChocoPhlAn,
  UniRef), individual-level clinical variables.

## Studies

| Study | Accession / source | Body site | Assay | Samples in roster | Samples in main analysis | Route |
|---|---|---|---|---|---|---|
| AsnicarF_2021 | PRJEB39223 (curatedMetagenomicData: AsnicarF_2021) | gut | shotgun | 1098 | 1098 | unified reprocessing |
| DeFilippisF_2019 | curatedMetagenomicData study DeFilippisF_2019 (raw reads re-processed) | gut | shotgun | 93 | 93 | unified reprocessing |
| DhakanDB_2019 | curatedMetagenomicData study DhakanDB_2019 (raw reads re-processed) | gut | shotgun | 88 | 88 | unified reprocessing |
| HMP_2012 | curatedMetagenomicData study HMP_2012 (raw reads re-processed) | gut | shotgun | 147 | 147 | unified reprocessing |
| PMC12255058 | no raw data; author ASV table (article PMC12255058) | gut | 16S | 30 | 0 | author ASV table only (not in the unified route) |
| PRJDB4064 | PRJDB4064 | gut | 16S | 9 | 9 | unified reprocessing |
| PRJEB18041 | PRJEB18041 | gut | shotgun | 99 | 0 | author MetaPhlAn 2 table only; raw reads SOLiD colour space (not in the unified route) |
| PRJEB36820 | PRJEB36820 | gut | shotgun | 117 | 117 | unified reprocessing |
| PRJEB6337 | PRJEB6337 | gut | shotgun | 237 | 148 | unified reprocessing |
| PRJEB76661 | PRJEB76661 | gut | shotgun | 155 | 155 | unified reprocessing |
| PRJEB9576 | PRJEB9576 | gut | shotgun | 242 | 169 | unified reprocessing |
| PRJNA1065830 | PRJNA1065830 | gut | 16S | 69 | 69 | unified reprocessing |
| PRJNA1104421 | PRJNA1104421 | gut | shotgun | 27 | 27 | unified reprocessing |
| PRJNA1172418 | PRJNA1172418 | gut | shotgun | 25 | 25 | unified reprocessing |
| PRJNA378267 | PRJNA378267 | oral | 16S | 41 | 0 | unified reprocessing |
| PRJNA434300 | PRJNA434300 | oral | 16S | 458 | 259 | unified reprocessing |
| PRJNA434312 | PRJNA434312 | oral | 16S | 586 | 340 | unified reprocessing |
| PRJNA525701 | PRJNA525701 | gut | 16S | 64 | 63 | unified reprocessing |
| PRJNA529415 | PRJNA529415 | gut | 16S | 21 | 21 | unified reprocessing |
| PRJNA529415 | PRJNA529415 | oral | 16S | 38 | 0 | unified reprocessing |
| PRJNA531203 | PRJNA531203 | gut | shotgun | 31 | 31 | unified reprocessing |
| PRJNA575744 | PRJNA575744 | gut | 16S | 145 | 145 | unified reprocessing |
| PRJNA613834 | PRJNA613834 | gut | shotgun | 76 | 76 | unified reprocessing |
| PRJNA634528 | PRJNA634528 | oral | 16S | 44 | 0 | unified reprocessing |
| PRJNA690835 | PRJNA690835 | gut | 16S | 65 | 65 | unified reprocessing |
| PRJNA698746 | PRJNA698746 | gut | 16S | 31 | 16 | unified reprocessing |
| PRJNA867698 | PRJNA867698 | gut | 16S | 41 | 41 | unified reprocessing |
| PRJNA895096 | PRJNA895096 | oral | 16S | 61 | 0 | unified reprocessing |
| SchirmerM_2016 | curatedMetagenomicData study SchirmerM_2016 (raw reads re-processed) | gut | shotgun | 465 | 465 | unified reprocessing |
| **Total** | | | | **4603** | **3667** | |

The total of 4,603 matches the frozen roster; 3,667 samples enter the main comparison. Per-comparison sample sizes:
[results_summary/tables/sample_sizes.tsv](../results_summary/tables/sample_sizes.tsv).
