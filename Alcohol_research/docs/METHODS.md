# Methods

This page summarises the methods of the alcohol microbiome re-analysis. The exact parameters are in
[configs/analysis/analysis_plan.yaml](../configs/analysis/analysis_plan.yaml) (main analysis, written before any outcome
statistic), [configs/analysis/posthoc_plan.yaml](../configs/analysis/posthoc_plan.yaml) (post-hoc rules) and
[configs/protocol_lock.json](../configs/protocol_lock.json) (reprocessing).

## 1. Cohort and reprocessing (modules 01, 02)

- **Roster.** 4,603 public samples (gut and oral; 16S rRNA amplicon and shotgun metagenomes) from the studies in
  [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md). Two studies have author tables only and stay outside the unified route.
- **Shotgun.** Count-verified download (SRA ODP or ENA FASTQ with md5) -> fastp (adapter detection, length >= 50) ->
  bowtie2 `--very-sensitive` against hg38 (unmapped pairs kept) -> Kraken2 (Standard-8, 2022-12-09) -> Bracken (t = 10,
  read length = available k-mer distribution nearest to the post-fastp median read length). MetaPhlAn 4.1.1
  (vJun23) as sensitivity. HUMAnN 3.9 on host-depleted reads subsampled to 10 M reads (seed 4603), run in batches on
  an HPC system; 20 specimens were re-run at full depth to check the subsampling (pathway Spearman median 0.98).
- **Run rules.** Technical runs of one sample are summed; duplicate uploads kept once; runs under the low-read threshold
  and unsupported platforms (SOLiD colour space) excluded and listed.
- **16S.** Main route v6: cutadapt primer trimming, maxEE 1, per-study truncation
  ([v6_study_params.json](../configs/reprocessing/v6_study_params.json)), `vsearch --orient`, de novo OTU97, chimera
  removal, SILVA 138-99 naive Bayes. v5 (no primer trimming) kept as sensitivity. Multi-region Ion Torrent studies:
  V4 primary; V3, then V6-7 when V4 < 5,000 QC reads; regions never clustered together (`region_used`).
- **PICRUSt2 2.6.3** on v6 OTUs (roster runs only; features with total count < 10 removed), stratified output.
- **Merge.** Per-stratum cohort tables with validation (287 checks); HUMAnN tables renormalised per sample; MetaPhlAn
  phylum names harmonised. Details: [02_cohort_merge/MERGE_SPEC.md](../02_cohort_merge/MERGE_SPEC.md).

## 2. Groups and comparisons

- Labels come only from the final cohort metadata (`merged_group`, `alcohol_phenotype`); no inference from other sources.
- Primary comparison: alcohol-related vs HEALTH; secondary: AUD vs HEALTH, ALD vs HEALTH. Oral reference = cohort controls.
- Disease groups (post-hoc): HEALTH, POP (population drinkers), AUD (no liver disease recorded), ALD/cirrhosis.
- Independent unit = subject (sample when the subject is unknown, flagged). Single-arm studies enter the model but are
  absorbed by the study fixed effect; group effects are identified by double-arm studies only.

## 3. Taxa (modules 03, 05, 06)

- **Panels.** Gut 16S, gut shotgun and oral 16S analysed separately (main); merged gut 16S + shotgun on common genus and
  family units (post-hoc, SILVA <-> NCBI crosswalk with pre-set mapping rules).
- **Preprocessing.** Domain restriction (Bacteria, Archaea; host organelles removed) -> label-free filter on the analysis
  set (prevalence >= 0.10, mean TSS >= 1e-4) -> CLR (zeros replaced by 1e-6 after TSS, re-closed, natural log, centred).
  No batch correction in the main models.
- **M1.** CLR ~ Case + Study per taxon by OLS. CR1 robust SE clustered by independent unit (>= 20 clusters; df = G - 1),
  HC3 otherwise. Estimable only with >= 5 units per arm, residual df >= 10 and >= 1 double-arm study. BH within each
  comparison x stratum x panel x level family.
- **Robustness.** Wild cluster bootstrap-t (null imposed, Rademacher weights by unit, 9,999 draws); within-study effects;
  LOSO; source-support rule (q < 0.20, >= 2 double-arm studies agreeing, >= 80% of LOSO refits keep the direction);
  LMM and MMUPHin meta-analysis as model sensitivities; ten pre-specified data sensitivities (health evidence tiers, v5,
  MetaPhlAn 4, depth flags, one sample per unit, double-arm studies only, ...).
- **Merged cohort (05).** M1b adds study-specific within-study technical indicators; MMUPHin `adjust_batch` (batch =
  Study, covariates = Case) as a parallel version; genus <-> family concordance.
- **Disease groups (06).** CLR ~ Group + Study; testable when detected in >= 3 samples of the double-arm studies; HC3
  when an identifying arm has < 20 units; patients vs population drinkers indirectly via HEALTH (main) and directly
  within studies holding both groups (exploratory).
- **Post-hoc robustness (04).** Contaminant genera (Salter et al. 2014 Table 1; final 15 core genera after removing
  Acinetobacter and Bacillus), small-control studies, severity tiers.
- **Diversity.** Shannon, Gini-Simpson, rarefied observed genera (10th percentile depth) with the M1 design; PERMANOVA
  (`adonis2(dist ~ Study + Case, by = "terms")`, permutations within Study) and dispersion (`betadisper`) on Bray-Curtis
  and Aitchison distances.

## 4. Function (modules 07, 08)

- HUMAnN (shotgun) and PICRUSt2 (16S) are separate lines; both MetaCyc pathways and KOs.
- PICRUSt2: contributions of contaminant genera (Salter core list, Bacillus, Acinetobacter, Taonella) removed from the
  stratified output before the unstratified tables are rebuilt.
- **MaAsLin 3** main model ~ Case + Study (study fixed effect), log2 on relative abundance, abundance (non-zero values,
  median comparison) and prevalence (logistic) models; q = BH within model. Random-intercept versions and subsets
  (one sample per subject, covariates, without the largest study) as sensitivities.
- **Cross-validation** with ALDEx2 (aldex.glm, 128 Monte Carlo instances) and LinDA; **fgsea** on KEGG pathways, modules
  and custom alcohol-related gene sets (ranking (coef - median) / SE).
- **Contributors.** Genus shares of the stratified output; within-study arm differences weighted by 1/(1/n1 + 1/n0).
- **Overlap (08).** Pathways and KOs matched by identifier; hypergeometric test per direction with common features as
  background; Spearman correlation and sign agreement of log2 folds; effective number of independent features
  (Li & Ji 2005) to show that correlated features are not independent evidence.
- Folds describe gene abundance (functional potential), not pathway activity.

## 5. Software

See [envs/SOFTWARE_VERSIONS.md](../envs/SOFTWARE_VERSIONS.md). Seeds are fixed (main analysis 20261116 + module offsets;
function 20261123; examples 20261117-20261128).

## 6. What is not estimable

M2 / clinical interactions (no age, sex, BMI, smoking or laboratory fields in the final metadata), dose trends (no
quantitative intake), AUD vs HEALTH in shotgun data (no double-arm study).
