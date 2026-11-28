# AREK

Code for **AREK database construction** and **alcohol-related microbiome research**, maintained as separate areas of this repository.

| Area | Directory | Purpose |
| --- | --- | --- |
| Database construction | [AREK_database](AREK_database/README.md) | Reusable processing stages for building the AREK database |
| Alcohol research | [Alcohol_research](Alcohol_research/README.md) | Unified reprocessing of public 16S and shotgun data, merged-cohort and disease-group comparisons, source robustness, functional analyses, and figures |

## Database construction

The available [preprocessing module](AREK_database/01_preprocessing/README.md) covers FASTQ discovery and processing, taxonomic abundance, diversity, statistics, and figures. It supports amplicon OTU97, shotgun Kraken2/Bracken, and existing-matrix inputs with explicit sample mapping, input checks, content checkpoints, and output validation.

Start with the [database user guide](AREK_database/01_preprocessing/docs/user_guide.md), [processing steps](AREK_database/01_preprocessing/docs/steps.md), [parameters](AREK_database/01_preprocessing/docs/parameters.md), [reference databases](AREK_database/01_preprocessing/docs/databases.md), and [validation notes](AREK_database/01_preprocessing/validation/README.md).

## Alcohol microbiome research

The [Alcohol research package](Alcohol_research/README.md) contains eight analysis modules with shared Python, R, and shell implementations. All raw 16S and shotgun data of the 4,603-sample roster were re-processed through one pipeline and merged into one cohort; group effects are estimated with pre-specified models (CLR ~ Case + Study) and checked by leave-one-study-out, contaminant, and sensitivity analyses.

| Analysis | Modules | Main purpose |
| --- | --- | --- |
| Reprocessing and merge | 01–02 | Shotgun (Kraken2/Bracken, MetaPhlAn 4, HUMAnN 3.9) and 16S (OTU97, SILVA 138, PICRUSt2) reprocessing, run and region rules, HPC batch manager, and cohort merge |
| Main comparisons | 03 | Alpha/Beta diversity, Alcohol-versus-Health M1, within-Study and leave-one-study-out robustness, and pre-specified sensitivity analyses |
| Post-hoc robustness | 04 | Reagent-contaminant review, small-control studies, severity tiers, and metadata transfer |
| Merged cohort and disease groups | 05–06 | 16S + shotgun genus/family cohort with MMUPHin parallel version; population drinkers, AUD, and ALD versus Health with indirect comparisons |
| Functions | 07–08 | MaAsLin 3, ALDEx2, LinDA, fgsea, taxon contributions, and 16S-versus-shotgun pathway overlap |

Each module provides sanitised production scripts and a portable runner for the 145-sample example dataset (`bash Alcohol_research/tests/run_examples.sh`). Main results from the full data are summarised in [results_summary](Alcohol_research/results_summary/README.md). The first (Biomni) version is kept on the branch `archive/v1-biomni-20261101`.

Start with the [research quick start](Alcohol_research/README.md), [methods](Alcohol_research/docs/METHODS.md), [data availability](Alcohol_research/docs/DATA_AVAILABILITY.md), [example data](Alcohol_research/examples/README.md), and [changes from v1](Alcohol_research/docs/CHANGES_FROM_V1.md).

## Data and environments

Production cohorts, full metadata, raw reads, large reference databases, detailed run logs, and presentation assets are supplied outside the repository. Database preprocessing includes small public verification fixtures. Research code includes configuration, software versions, tests, a small public example dataset, and summaries of the main results; the full processed cohort is not included.

Each area has its own dependency records. Preserve units, taxonomic identities, sample mappings, host/body-site boundaries, and source provenance when moving data between them; the research package does not directly substitute arbitrary database outputs for its frozen inputs.

## License

[MIT](LICENSE). Bundled third-party BFAST source in the database area retains its own license.
