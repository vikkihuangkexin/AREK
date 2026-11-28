# Alcohol_research — gut and oral microbiome in alcohol use and alcohol-related liver disease

Re-analysis of public 16S rRNA and shotgun metagenomic data on alcohol use, alcohol use disorder (AUD) and
alcohol-related liver disease (ALD). All raw data were re-processed through one pipeline (4,603-sample roster,
3,667 samples in the main comparison, 29 study x body-site x assay sets), then analysed with pre-specified models and
post-hoc robustness, disease-group and functional analyses.

This directory holds the code (organised by analysis module), configuration and versions, a small example dataset that
runs in about 10 minutes, and English summaries of the main results. The full processed data are not included
([docs/DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md)).

## Modules

| Module | Content | Example run |
|---|---|---|
| [01_reprocessing](01_reprocessing/README.md) | scheduler and workers, shotgun route, Bracken read-length rule, low-read / platform run rules, 16S v5 / v6, region_used rule, PICRUSt2, HUMAnN subsampling, HPC batch manager, memory guard | production only |
| [02_cohort_merge](02_cohort_merge/README.md) | cohort merge, HUMAnN per-sample renormalisation, MetaPhlAn name harmonisation, genus / family crosswalk, merge spec | production only |
| [03_main_analysis](03_main_analysis/README.md) | M1 CLR ~ Case + Study, wild cluster bootstrap, within-study, LOSO, diversity, sensitivity analyses | yes |
| [04_posthoc_robustness](04_posthoc_robustness/README.md) | contaminants (Salter 2014), small-control studies, severity tiers, metadata transplant | production only |
| [05_merged_cohort](05_merged_cohort/README.md) | 16S + shotgun as one cohort (genus, family), technical covariates (M1b), MMUPHin parallel version | yes |
| [06_disease_groups](06_disease_groups/README.md) | POP, AUD, ALD vs HEALTH; indirect and direct patient vs drinker comparisons | yes |
| [07_function](07_function/README.md) | MaAsLin 3, ALDEx2, LinDA, fgsea, contributor decomposition | yes (R) |
| [08_function_overlap](08_function_overlap/README.md) | 16S vs shotgun pathway overlap: hypergeometric tests, effect agreement, UpSet-style and forest figures | yes |
| [common](common/README.md) | CLR and filters, models, diversity, overlap statistics, plotting style | - |
| [configs](configs/README.md), [envs](envs/SOFTWARE_VERSIONS.md) | analysis plan, protocol lock, rule files, software and database versions | - |
| [examples](examples/README.md) | 145 samples from 3 public studies, expected outputs | - |
| [results_summary](results_summary/README.md) | main tables and figures from the full data | - |
| [docs](docs/) | [METHODS](docs/METHODS.md), [DATA_AVAILABILITY](docs/DATA_AVAILABILITY.md), [CHANGES_FROM_V1](docs/CHANGES_FROM_V1.md) | - |
| [tests](tests/) | unit tests, module smoke tests, [run_examples.sh](tests/run_examples.sh) | - |

Each module has `run_example.py` (portable, runs on the example data) and `production/` (sanitised copies of the scripts
that produced the full results; they need the full data and site paths, see [configs/paths.example.yaml](configs/paths.example.yaml)).

## Quick start

```bash
# Python 3.10+ with numpy, pandas, scipy, matplotlib (envs/examples_python.yml)
python 03_main_analysis/run_example.py          # outputs/03_main_analysis/
python 06_disease_groups/run_example.py

# everything, including the R function models (envs/examples_r.yml) and the comparison with the expected outputs
RSCRIPT=Rscript NCORES=4 bash tests/run_examples.sh

# unit and smoke tests
python -m unittest discover -s tests -v
```

R steps whose packages are missing are skipped and reported; module 08 then uses the reference function tables.

## Main results (full data)

- **Community.** Small but significant gut differences between alcohol-related and healthy samples (Aitchison
  PERMANOVA R² 1.65% in 16S, 0.19% in shotgun data; both P = 1e-4), no oral difference.
- **15 core genera** (q < 0.20 in the pooled analysis of both technologies, direction supported across studies, kept
  after the contaminant review; per-genus sensitivity results in the table): lower with alcohol — *Subdoligranulum, Alistipes, Oscillibacter, Odoribacter,
  Gordonibacter, Intestinimonas, Butyricicoccus*; higher — *Veillonella, Fusobacterium, Erysipelatoclostridium, Rothia,
  Streptococcus, Mogibacterium, Campylobacter, Selenomonas* ([table](results_summary/tables/core_genera_15.tsv)).
- **Disease groups** (merged 16S + shotgun genus panel, q < 0.20): ALD vs HEALTH 51 genera, ALD vs AUD 44,
  population drinkers vs HEALTH 28, AUD vs HEALTH 6 — the changes grow from AUD to ALD
  ([table](results_summary/tables/disease_groups_q020_counts.tsv)).
- **Function across technologies.** 19 MetaCyc pathways (all alcohol-related vs HEALTH) and 16 (ALD vs HEALTH) are
  significant in the same direction with both 16S PICRUSt2 and shotgun HUMAnN; the overlap of decreased pathways
  exceeds chance (hypergeometric P = 0.0011 and 0.0074). Lower L-ornithine / arginine biosynthesis and starch
  degradation are the most consistent signals ([table](results_summary/tables/pathways_both_technologies_same_direction.tsv)).

Effects are associations in observational, mostly single-arm studies; group effects are identified only by studies that
contain both groups. Functional folds describe gene abundance, not pathway activity.

## Citation

If you use this code, please cite the repository (https://github.com/vikkihuangkexin/AREK, directory `Alcohol_research`,
this release) and the original studies listed in [docs/DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md). A manuscript
is in preparation; this section will be updated with the article reference.
