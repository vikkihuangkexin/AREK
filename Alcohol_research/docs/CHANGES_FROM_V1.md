# Changes from v1 (Biomni version)

The first version of this analysis (v1) was produced with the Biomni agent platform. It is kept in this repository under
the branch **`archive/v1-biomni-20261101`** and in a private backup repository. The current version replaces
`Alcohol_research/` completely. A sample-by-sample and effect-by-effect comparison was run on the server
(`04_posthoc_robustness/production/p10_version_comparison.py`).

## Samples and groups

- Same 4,603 sample IDs. No sample was added to the main comparison and no case/control label was swapped; every
  difference is "in v1, not in the current main comparison":
  - non-alcohol disease samples (mainly HBV and other cirrhosis in PRJEB6337) were a reference group in v1 and are now
    outside the main comparison (102 gut samples);
  - PRJEB18041 (author MetaPhlAn 2 table, 99) and PMC12255058 (author ASV table, 30) are not in the unified route;
  - alcohol-related samples with other diseases (75 gut, 336 oral) and descriptive-only oral samples (184) are outside
    the main comparison; one sample failed the depth threshold.
- AUD / ALD labels are traced to their source for every sample; health evidence is graded; oral analyses use cohort controls.

## Processing

| Item | v1 | Current |
|---|---|---|
| 16S taxonomy | author tables, GMrepo and server runs with mixed pipelines and RDP/SILVA versions | all raw 16S re-run: v6 (primer trimming, OTU97, SILVA 138); v5 as sensitivity |
| Shotgun taxonomy | curatedMetagenomicData MetaPhlAn 3 for most samples, some author MetaPhlAn 2/4 tables, Bracken for one study | all raw reads: host removal -> Kraken2 + Bracken (study-matched read length); MetaPhlAn 4 as sensitivity |
| Shotgun function | none (FAPROTAX traits only) | HUMAnN 3.9 on 10 M-read subsamples (full-depth check on 20 specimens) |
| 16S function | FAPROTAX; PICRUSt2 for some datasets | PICRUSt2 2.6.3 for all datasets; contaminant-genus contributions removed |
| Host removal | inherited from sources | uniform (bowtie2, hg38) |
| Panels | 16S and shotgun pooled in common panels | strata analysed separately; merged 16S + shotgun only on crosswalked common units (post-hoc) |
| Model | CLR ~ Case + Study + analysis set / assay / material / batch | CLR ~ Case + Study; CR1 by independent unit (HC3 < 20 clusters); wild cluster bootstrap; LOSO |
| Function model | - | MaAsLin 3 ~ Case + Study with ALDEx2 / LinDA cross-validation, fgsea, contributor decomposition |

## Results in brief

- Both versions find a small, significant gut difference and no oral difference (beta diversity).
- 31 of the 39 v1 candidate genera (q < 0.20) remain q < 0.20 in the current version; six v1-only genera were not
  tested (mostly known reagent / environmental contaminants such as Caballeronia, Cupriavidus, Herbaspirillum,
  Brevundimonas) and two kept the direction without reaching q < 0.20.
- Effects of shared genera agree well (Spearman about 0.75, about 90% same direction among genera significant in either version).
- New in the current version: contaminant handling (15 core genera), severity tiers and disease groups, merged-cohort
  analysis, functional analyses on both technologies and their overlap.
