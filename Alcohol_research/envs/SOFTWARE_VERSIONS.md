# Software and database versions

The production values are frozen in [../configs/protocol_lock.json](../configs/protocol_lock.json) (`software`,
`databases`, `routes`); this page summarises them.

## Reprocessing (01) and merge (02)

| Step | Software | Version |
|---|---|---|
| Download | sra-tools (fasterq-dump) | 3.2.1 |
| Read QC (shotgun) | fastp | 1.3.3 |
| Host removal | bowtie2 / samtools | 2.5.5 (server) / 1.23; human reference hg38 |
| Shotgun taxonomy | Kraken2 / Bracken | 2.1.2 / 3.0.1; Kraken2 Standard-8 database 2022-12-09 |
| Shotgun taxonomy (sensitivity) | MetaPhlAn | 4.1.1, mpa_vJun23_CHOCOPhlAnSGB_202307 |
| Shotgun function | HUMAnN | 3.9 (ChocoPhlAn v201901_v31, UniRef90 201901b, DIAMOND 2.0.15, bowtie2 2.5.4 on the HPC) |
| 16S v6 (main) | cutadapt / VSEARCH / QIIME 2 | 4.9 / 2.31.0 / 2024.10; OTU97, SILVA 138-99 naive Bayes classifier |
| 16S v5 (sensitivity) | QIIME 2 + VSEARCH | as above, no primer trimming |
| 16S function | PICRUSt2 | 2.6.3 (stratified output) |

## Analysis (03-08)

| Part | Software |
|---|---|
| Models, diversity, overlap | Python 3.10/3.11, numpy 1.26.4, pandas 2.2, scipy 1.13-1.15, statsmodels 0.14 (cross-check), matplotlib 3.8-3.10 |
| PERMANOVA / dispersion, MMUPHin | R 4.3.3, vegan 2.7.1, permute, MMUPHin 1.16.0 |
| Function models | R 4.4.2, MaAsLin 3 1.2.0, ALDEx2 1.38.0, MicrobiomeStat 1.4 (LinDA), fgsea 1.32.2, data.table 1.17.8 |
| Gene sets | KEGG REST snapshot 2026-11-23 (not redistributed; KEGG licence) |

## Examples

[examples_python.yml](examples_python.yml) and [examples_r.yml](examples_r.yml) list the versions used to generate
`examples/expected_outputs/`.
