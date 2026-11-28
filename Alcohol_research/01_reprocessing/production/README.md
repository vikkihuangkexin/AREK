# 01_reprocessing/production — archived production scripts

Sanitised copies of the scripts that produced the full-data results. Site-specific paths and account values are
replaced by placeholders (`${ALCOHOL_ROOT}`, `${CONDA_ROOT}`, `${HPC_SCRATCH}`, `<hpc_user>`, ...; see
[configs/paths.example.yaml](../../configs/paths.example.yaml)), so they document the exact procedure but do not run
without the full (non-public) processed data. Builders of internal slide decks and Chinese-language reports are not included.
Portable versions of the main steps run on the example data (see the module README).

| File | Purpose (first line of the script header) |
|---|---|
| [16S/analyze_orientation_867698.py](16S/analyze_orientation_867698.py) | PRJNA867698: per-run read orientation vs group, and the region shared by + and reverse-complemented - reads. |
| [16S/audit_16s_local.py](16S/audit_16s_local.py) | Per-specimen audit of existing local 16S (QIIME2/vsearch OTU97) outputs. |
| [16S/compare_v5_v6.py](16S/compare_v5_v6.py) | v5 vs v6 16S comparison (2026-11-08). Read-only on v5/v6 outputs; writes |
| [16S/run_qiime2_mate_aware_vsearch_prjna_v5.sh](16S/run_qiime2_mate_aware_vsearch_prjna_v5.sh) |  |
| [16S/run_v6_16s.py](16S/run_v6_16s.py) | 16S v6 route for one study (2026-11-15: params may set source_study + run_include to process a run subset as its own dataset) (parallel to v5; v5 outputs are ne |
| [16S/run_v6_all.sh](16S/run_v6_all.sh) | Run the 16S v6 route for all S01/S03 16S studies, one study at a time, at idle priority |
| [16S/run_v6_reruns_20261108.sh](16S/run_v6_reruns_20261108.sh) | One-off (2026-11-08): after the PRJNA895096 rerun, rerun PRJNA867698 and regenerate the v5/v6 comparison. Idle priority. |
| [16S_external_B01/b01_download.py](16S_external_B01/b01_download.py) | B01 16S studies moved to this server (user decision 2026-11-09), plus PRJNA634528. |
| [16S_external_B01/b01_picrust2_one.py](16S_external_B01/b01_picrust2_one.py) | Run the B01 PICRUSt2 step for one regional dataset outside the serial regional loop (user request 2026-11-13: run the |
| [16S_external_B01/b01_pipeline_v2.py](16S_external_B01/b01_pipeline_v2.py) | B01 16S pipeline on this server (user decision 2026-11-09), plus the PRJNA634528 multi-region rule. |
| [16S_external_B01/b01_region_assign.py](16S_external_B01/b01_region_assign.py) | Assign Ion 16S multi-region reads (PRJNA575744, PRJNA634528) to amplicons (user 2026-11-09, step 4a). |
| [16S_external_B01/b01_resume_634528.py](16S_external_B01/b01_resume_634528.py) | Resume the B01 regional flow for PRJNA634528 only (2026-11-10). |
| [16S_external_B01/pmc12255058_external.py](16S_external_B01/pmc12255058_external.py) | PMC12255058: study-level tables from the author ASV table (user decision 2026-11-09). |
| [bracken_readlen/apply_new_bracken.py](bracken_readlen/apply_new_bracken.py) | A1 apply (user approval 2026-11-15): install the recomputed Bracken outputs for runs whose read length changes |
| [bracken_readlen/measure_clean_median.py](bracken_readlen/measure_clean_median.py) | Estimate the post-fastp read-length median of shotgun runs (A1, 2026-11-15: Bracken read length = available k-mer |
| [bracken_readlen/recompute_bracken.py](bracken_readlen/recompute_bracken.py) | A1 (user 2026-11-15): Bracken read length = available k-mer distribution nearest to the post-fastp median |
| [hpc_batches/compare_humann_outputs.py](hpc_batches/compare_humann_outputs.py) | Compare two HUMAnN outputs of the same specimen (e.g. server vs Vista, or full depth vs subsample). |
| [hpc_batches/consistency_evidence.py](hpc_batches/consistency_evidence.py) | Evidence tables for audit/vista/CONSISTENCY_zh.md (read-only with respect to all HUMAnN outputs). |
| [hpc_batches/humann_batch.sbatch](hpc_batches/humann_batch.sbatch) | Alcohol 4603: one HUMAnN batch = one single-node Vista GG job (submitted from the server). |
| [hpc_batches/humann_batch_v2.sbatch](hpc_batches/humann_batch_v2.sbatch) | Alcohol 4603: one HUMAnN batch = one single-node Vista GG job (submitted from the server). |
| [hpc_batches/make_batch.py](hpc_batches/make_batch.py) | Assemble one Vista HUMAnN batch on the server (no remote action). |
| [hpc_batches/run_server_bt254_pilot.sh](hpc_batches/run_server_bt254_pilot.sh) | Option B (user decision 2026-11-08): the HUMAnN pilot specimen on the server with real bowtie2 2.5.4. |
| [hpc_batches/run_server_second_control.sh](hpc_batches/run_server_second_control.sh) | Second consistency control (user request 2026-11-08, item 3d): one batch_001 specimen of a different |
| [hpc_batches/sens_compare.py](hpc_batches/sens_compare.py) | A3 (user 2026-11-16): verify the 20 full-depth HUMAnN runs and compare them with the production 10M-read subsample. |
| [hpc_batches/sens_full_depth.py](hpc_batches/sens_full_depth.py) | A3 (user 2026-11-15): full-depth HUMAnN for the 20 depth-sensitivity specimens on TACC Vista. |
| [hpc_batches/three_way_compare.py](hpc_batches/three_way_compare.py) | Three-way bowtie2/architecture comparison on the HUMAnN pilot specimen (user decision 2026-11-08). |
| [hpc_batches/vista_env_setup.sbatch](hpc_batches/vista_env_setup.sbatch) | Alcohol 4603: build the HUMAnN stack on a Vista Grace (aarch64) compute node. |
| [hpc_batches/vista_job_helper.py](hpc_batches/vista_job_helper.py) | Compute-node helpers for the Vista HUMAnN batch jobs (run inside the Slurm job, never on a login node). |
| [hpc_batches/vista_manager.py](hpc_batches/vista_manager.py) | Server-side manager of the HUMAnN batches on TACC Vista (tmux alc4603_vista). |
| [hpc_batches/vssh.template](hpc_batches/vssh.template) | Serial access to the HPC login node over an existing SSH ControlMaster (one operation at a time, flock). |
| [memguard/memguard.py](memguard/memguard.py) | Memory sampler and guard for the 4603 run (2026-11-10, user request after available memory fell to ~144 GB). |
| [metadata_curation/audit_prjeb18041_colorspace.py](metadata_curation/audit_prjeb18041_colorspace.py) | Per-run read-space audit for PRJEB18041 (ABI SOLiD 5500xl). |
| [metadata_curation/build_group_labels.py](metadata_curation/build_group_labels.py) | Build per-study group label tables with two independent columns. |
| [metadata_curation/compare_old_new.py](metadata_curation/compare_old_new.py) | Compare new specimen-level genus profiles with previous results of the same specimens. |
| [metadata_curation/fetch_biosample_attributes.py](metadata_curation/fetch_biosample_attributes.py) | Fetch NCBI BioSample attributes for the planned specimens of each study. |
| [metadata_curation/fetch_ena_run_metadata.py](metadata_curation/fetch_ena_run_metadata.py) | Fetch ENA read_run metadata for an exact list of run accessions. |
| [metadata_curation/fetch_label_review_attributes.py](metadata_curation/fetch_label_review_attributes.py) | Read-only: ENA sample attributes of the 16S samples on the roster (shotgun studies already have audit/biosample_attributes). |
| [metadata_curation/fix_PRJNA529415_by_body.py](metadata_curation/fix_PRJNA529415_by_body.py) | PRJNA529415: PICRUSt2 and functional tables per body site (user 2026-11-10). |
| [metadata_curation/prjeb18041_analysis.py](metadata_curation/prjeb18041_analysis.py) | PRJEB18041 study-level analysis from the author tables (user decision 2026-11-10). |
| [metadata_curation/prjeb18041_external.py](metadata_curation/prjeb18041_external.py) | PRJEB18041: complete author composition tables from Dubinkina et al. 2017 (Microbiome 5:141, Additional files 1-6). |
| [metadata_curation/prjna659632_inventory.py](metadata_curation/prjna659632_inventory.py) | Read-only inventory of PRJNA659632 against PRJNA634528 (user request 2026-11-10, step 1). Uses ENA run reports and BioSample attributes |
| [metadata_curation/review_health_labels.py](metadata_curation/review_health_labels.py) | Read-only review of every sample labelled Health on the 4603 roster (scope drafted 2026-11-10; the roster is not changed). |
| [metadata_curation/review_labels_part2.py](metadata_curation/review_labels_part2.py) | Read-only source check of Health and phenotype labels (user decision 2026-11-10). The roster files are not changed. |
| [metadata_curation/review_labels_part3.py](metadata_curation/review_labels_part3.py) | Merge-group assignment, alcohol_intensity, source_design and subject_id for the cohort metadata draft (user decision 2026-11-10). |
| [picrust2/picrust2_split_pathways.py](picrust2/picrust2_split_pathways.py) | Run the PICRUSt2 pathway step in sample batches and merge the results. |
| [picrust2/picrust2_v5_v6_compare.py](picrust2/picrust2_v5_v6_compare.py) | A2 (user 2026-11-15): per-sample comparison of the v5 and v6 PICRUSt2 KO profiles (basis for using v5 as the |
| [picrust2/picrust2_v6.py](picrust2/picrust2_v6.py) | A2 (user 2026-11-15): PICRUSt2 on the v6 16S OTU tables; v5 outputs are never touched. |
| [picrust2/picrust2_v6_estimate.py](picrust2/picrust2_v6_estimate.py) | A2 (2026-11-15): estimate PICRUSt2 inputs for the v6 16S tables with the production rule |
| [run_rules/aggregate_run_exclusion.py](run_rules/aggregate_run_exclusion.py) | Low-read run exclusion rule for shotgun specimens (user decision 2026-11-09). |
| [run_rules/oneoff_ERR3957690_mixed_as_single.sh](run_rules/oneoff_ERR3957690_mixed_as_single.sh) | One-off (user decision 2026-11-08): PRJEB36820 run ERR3957690 is a "mixed" SRA |
| [run_rules/oneoff_constant_quality.sh](run_rules/oneoff_constant_quality.sh) | One-off (user decision 2026-11-08): shotgun runs whose FASTQ base qualities are |
| [run_rules/oneoff_constant_quality_prepare.py](run_rules/oneoff_constant_quality_prepare.py) | One-off (user decision 2026-11-08): prepare the constant-quality SchirmerM_2016 runs. |
| [run_rules/oneoff_specimen_qc_flags.py](run_rules/oneoff_specimen_qc_flags.py) | One-off helper (user decisions 2026-11-08) for specimen-level QC metadata. |
| [run_rules/platform_run_exclusion.py](run_rules/platform_run_exclusion.py) | Platform rule for shotgun specimens (user decision 2026-11-09): shotgun analysis uses Illumina runs only. |
| [run_rules/scan_constant_quality.py](run_rules/scan_constant_quality.py) | Read-only scan for shotgun runs whose FASTQ base qualities are constant (user request 2026-11-08). |
| [run_rules/short_read_flags.py](run_rules/short_read_flags.py) | Generate audit/cohort_merge/short_read_flags.tsv (one row per roster specimen, all 4603). |
| [scheduler/lock_after_pilot.sh](scheduler/lock_after_pilot.sh) | Wait for the HUMAnN one-specimen pilot report; only if every check passed, back up and |
| [scheduler/mark_preliminary_results.py](scheduler/mark_preliminary_results.py) | Mark the existing within-study analysis directories as not for final use (user decision 2026-11-10). Nothing is moved or deleted. |
| [scheduler/orchestrator.py](scheduler/orchestrator.py) | Alcohol 4603 server reprocessing orchestrator. |
| [scheduler/run_scheduler.sh](scheduler/run_scheduler.sh) | Start the scheduler loop (meant to run inside tmux session alc4603_sched). |
| [scheduler/stages/_common.py](scheduler/stages/_common.py) | Shared helpers for stage handlers (English-only logs). |
| [scheduler/stages/functional_analysis.py](scheduler/stages/functional_analysis.py) | Functional downstream analysis per study. |
| [scheduler/stages/humann.py](scheduler/stages/humann.py) | HUMAnN 3.9 (MetaPhlAn 4.1.1, ChocoPhlAn + UniRef90 diamond) for one shotgun specimen. |
| [scheduler/stages/humann_subsample.py](scheduler/stages/humann_subsample.py) | Per-specimen read subsampling for HUMAnN (user decision 2026-11-08). |
| [scheduler/stages/identity_review.py](scheduler/stages/identity_review.py) | PRJNA525701 identity reconciliation (S03, 64 specimens). |
| [scheduler/stages/picrust2.py](scheduler/stages/picrust2.py) | Run/repair PICRUSt2 for one 16S study through the existing project entry |
| [scheduler/stages/s16_reprocess.py](scheduler/stages/s16_reprocess.py) | Re-run the historical 16S route (Scripts/run_qiime2_mate_aware_vsearch_prjna_v5.sh, |
| [scheduler/stages/specimen_aggregate.py](scheduler/stages/specimen_aggregate.py) | Aggregate run-level Kraken2/Bracken outputs into one specimen. |
| [scheduler/stages/study_analysis.py](scheduler/stages/study_analysis.py) | Per-study taxonomy analysis through the existing project scripts. |
| [scheduler/stages/study_merge.py](scheduler/stages/study_merge.py) | Merge specimen-level Bracken outputs of one shotgun study. |
| [scheduler/standard_checklist.py](scheduler/standard_checklist.py) | Evaluate every server-side study against the standard result checklist. |
| [scheduler/write_protocol_lock.py](scheduler/write_protocol_lock.py) | Write config/protocol_lock.json: code hashes, tool versions, reference |
| [shotgun/humann_pilot.py](shotgun/humann_pilot.py) | One-specimen HUMAnN pilot watcher (added 2026-11-07). |
| [shotgun/humann_throughput_estimate.py](shotgun/humann_throughput_estimate.py) | HUMAnN throughput estimate from the one-specimen pilot (2026-11-08; report only, changes nothing). |
| [shotgun/setup_humann_env.sh](shotgun/setup_humann_env.sh) | Create an isolated conda env for HUMAnN 3.9 + MetaPhlAn 4 and download reference databases. |
| [shotgun/shotgun_run_worker.sh](shotgun/shotgun_run_worker.sh) | Per-run shotgun worker for the Alcohol 4603 server reprocessing task. |
| [shotgun/verify_humann_outputs.py](shotgun/verify_humann_outputs.py) | Verify one specimen's HUMAnN 3.9 outputs (same acceptance rule as stages/humann.py, plus regroup). |
