# 01_reprocessing — unified reprocessing of raw reads

**Purpose.** Re-process every public raw dataset of the cohort (4,603 samples, 16S and shotgun) through one pipeline,
with a checkpointed scheduler on a server and HUMAnN batches on an HPC system.

**Inputs.** Run roster with ENA/SRA accessions, per-study 16S parameters
([configs/reprocessing/v6_study_params.json](../configs/reprocessing/v6_study_params.json)), reference databases
(versions in [envs/SOFTWARE_VERSIONS.md](../envs/SOFTWARE_VERSIONS.md)).
**Outputs.** Per study: 16S OTU97 tables and SILVA genus/family tables (v6 main, v5 sensitivity), PICRUSt2 KO/EC/MetaCyc
tables; shotgun Bracken tables (S to P), MetaPhlAn 4 profiles, HUMAnN 3.9 pathway/KO tables; QC registers and audits.

| Component | Files in [production/](production/README.md) | Rule in short |
|---|---|---|
| Scheduler and workers | `scheduler/orchestrator.py`, `run_scheduler.sh`, `scheduler/stages/*` | SQLite task queue with slots per stage, checkpoints, retries (max 3), restart-safe; one scheduler at a time |
| Shotgun route | `shotgun/shotgun_run_worker.sh` | SRA ODP (count-verified) or ENA FASTQ (md5) -> fastp (length >= 50) -> bowtie2 --very-sensitive hg38 -> Kraken2 Standard-8 -> Bracken t=10 |
| Bracken read-length rule | `bracken_readlen/` | k-mer distribution nearest to the post-fastp median read length (50-300) |
| Low-read / platform run rules | `run_rules/` | runs below the study-specific read threshold or on unsupported platforms (SOLiD colour space) are excluded and listed |
| 16S v5 / v6 | `16S/run_qiime2_mate_aware_vsearch_prjna_v5.sh`, `16S/run_v6_16s.py` | v6 (main): cutadapt primer trimming, maxEE 1, per-study truncation, `vsearch --orient`, OTU97, SILVA 138-99; v5 kept as sensitivity |
| region_used rule (multi-region Ion Torrent) | `16S_external_B01/b01_region_assign.py` | V4 primary; V3, then V6-7 when V4 < 5,000 QC reads; regions never clustered together; `region_used` recorded |
| PICRUSt2 | `picrust2/`, `scheduler/stages/picrust2.py` | roster runs only, features with total count < 10 dropped, batched per dataset, stratified output |
| HUMAnN subsampling | `scheduler/stages/humann_subsample.py` | host-depleted reads subsampled to 10 M reads (5 M pairs), seqtk seed 4603 |
| HPC batch manager | `hpc_batches/vista_manager.py`, `*.sbatch`, `vssh.template` | batches of specimens per Slurm job, serial SSH over one ControlMaster, verification and checksums before results are pulled back |
| Memory guard | `memguard/memguard.py` | pauses pipeline processes when available memory is low; long-paused scheduler tasks are re-queued |
| Metadata curation | `metadata_curation/` | BioSample / ENA attributes, group-label review, study-specific fixes |

**Run.** Production only (needs raw data, databases and an HPC allocation): start `run_scheduler.sh` inside a terminal
multiplexer after filling the placeholders of [configs/paths.example.yaml](../configs/paths.example.yaml).
No example run: the examples start from processed count tables.
