# configs/

| File | Content |
|---|---|
| [paths.example.yaml](paths.example.yaml) | Placeholders that replace site-specific paths in the archived production scripts |
| [protocol_lock.json](protocol_lock.json) | Frozen reprocessing protocol: software and database versions, routes, parameters, code sha256 at lock time (paths replaced by placeholders) |
| [analysis/analysis_plan.yaml](analysis/analysis_plan.yaml) | Main-analysis plan, written before any outcome statistic (panels, filters, models, sensitivity analyses) |
| [analysis/posthoc_plan.yaml](analysis/posthoc_plan.yaml) | Pre-specified rules of the post-hoc analyses |
| [reprocessing/v6_study_params.json](reprocessing/v6_study_params.json) | 16S v6 per-study parameters (primers, truncation length, orientation) |
| [reprocessing/platform_run_exclusions.tsv](reprocessing/platform_run_exclusions.tsv) | Runs excluded by the platform rule (e.g. SOLiD colour space) |
| [reprocessing/aggregate_run_exclusions.tsv](reprocessing/aggregate_run_exclusions.tsv) | Runs excluded when aggregating runs to specimens (low-read rule and others) |
| [reprocessing/run_source_overrides.tsv](reprocessing/run_source_overrides.tsv) | Runs whose download source was set manually |
| [reprocessing/scheduler.example.json](reprocessing/scheduler.example.json) | Scheduler slots, threads and thresholds |
| [reprocessing/hpc_batches.example.json](reprocessing/hpc_batches.example.json) | HPC batch-manager parameters (account, user and paths removed) |
| [rules/contaminant_genera_salter2014.tsv](rules/contaminant_genera_salter2014.tsv) | Contaminant genus list (Salter et al. 2014, Table 1, plus derived names) |
| [rules/metacyc_category_rules.tsv](rules/metacyc_category_rules.tsv) | Keyword rules and manual overrides for MetaCyc functional categories |

Software and database versions: [../envs/](../envs/).
