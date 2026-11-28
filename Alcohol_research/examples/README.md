# examples/ — small example dataset

Enough data to run modules 03, 05, 06, 07 and 08 in about 10 minutes (most of it in the R function models).
No FASTQ files; count tables only. Drawn from the full processed cohort by [tools/make_examples.py](tools/make_examples.py)
(which needs the full, non-public processed data and is included only to document the sampling).

## Source studies and sampling (seed 20261128)

| Study (BioProject) | Assay | Groups in the example | Sampling |
|---|---|---|---|
| [PRJNA690835](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA690835) | gut 16S | HEALTH 27, ALD 38 | all main-analysis samples |
| [PRJEB6337](https://www.ebi.ac.uk/ena/browser/view/PRJEB6337) | gut shotgun | HEALTH 20, ALD 20 | random draw per group |
| [PRJEB36820](https://www.ebi.ac.uk/ena/browser/view/PRJEB36820) | gut shotgun | HEALTH 20, POP 20 | random draw per group |

145 samples in total; every study contains both of its groups. Group labels are the curated labels of the full analysis
(HEALTH = healthy reference, POP = population drinkers, ALD = alcohol-related liver disease / cirrhosis).
Sample IDs are `<study>__<BioSample accession>`.

## Files in [data/](data)

| File | Content |
|---|---|
| `metadata.tsv` | sample_id, study, assay, technology, body_site, group, case (no age, sex, BMI or other individual clinical variables) |
| `16S_{genus,family}_counts.tsv.gz` | SILVA 138 lineage x sample read counts (v6 route, OTU97) |
| `shotgun_{genus,family}_counts.tsv.gz` | Bracken estimated reads per taxid, with name and Kraken2 superkingdom |
| `merged_{genus,family}_common_units_counts.tsv.gz` | sample x common unit counts after the SILVA <-> NCBI crosswalk (16S and shotgun together) |
| `merged_{genus,family}_units.tsv` | members of each common unit and contaminant flag |
| `{PICRUSt2,HUMAnN}_pathway_relab.tsv.gz` / `_counts.tsv.gz` | MetaCyc pathway relative abundance and counts (PICRUSt2 with contaminant-genus contributions removed); pathways detected in >= 2 example samples |
| `{PICRUSt2,HUMAnN}_pathway_genus_contrib.tsv.gz` | per sample, pathway and genus: share of the stratified total and contribution to relative abundance; genera never reaching 5% of a pathway pooled as `other_genera` |
| `MetaCyc_pathway_names.tsv` | pathway identifier -> MetaCyc name |

## expected_outputs/

[expected_outputs/](expected_outputs) holds the outputs of `tests/run_examples.sh` produced with the versions in
[envs/](../envs). `tests/compare_outputs.py` compares new runs with them (numbers within a relative tolerance of 1e-5).
Results on 145 samples illustrate the workflow only (for instance, the top 16S hits of the example include known
reagent contaminants such as Ralstonia and Cupriavidus, the reason for the contaminant review in module 04); they are not the study results (see [results_summary/](../results_summary)).
