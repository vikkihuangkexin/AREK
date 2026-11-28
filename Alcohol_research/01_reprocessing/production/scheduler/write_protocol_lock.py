#!/usr/bin/env python3
"""Write config/protocol_lock.json: code hashes, tool versions, reference
database fingerprints, per-assay route parameters and roster hashes.
Large databases are fingerprinted by size+mtime plus SHA-256 of small index files."""
import hashlib, json, subprocess
from datetime import datetime, timezone
from pathlib import Path

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
CODE = Path("${ALCOHOL_ROOT}/Scripts/reprocess_4603")
SCR = Path("${ALCOHOL_ROOT}/Scripts")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fp(p):
    p = Path(p); st = p.stat()
    return {"path": str(p), "bytes": st.st_size, "mtime": datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()}


def ver(env, cmd):
    r = subprocess.run(f"source ${CONDA_ROOT}/etc/profile.d/conda.sh && conda activate {env} && export PYTHONNOUSERSITE=1 && "
                       f"export PATH=${DB_ROOT}/KRAKEN2_DIR:$PATH && {cmd}", shell=True, executable="/bin/bash",
                       capture_output=True, text=True)
    return (r.stdout + r.stderr).strip().splitlines()[0] if (r.stdout + r.stderr).strip() else "NA"


def humann_db():
    """HUMAnN 3.9 database fingerprints (2026-11-08): explicit MetaPhlAn index used by stages/humann.py,
    ChocoPhlAn/UniRef/utility-mapping contents and completion flags (kept outside the database dirs)."""
    root = Path("${ALCOHOL_ROOT}/database/humann")
    idx = "mpa_vJun23_CHOCOPhlAnSGB_202307"
    cp = sorted((root / "chocophlan").iterdir())
    try:
        import glob
        cfg = Path(glob.glob("${CONDA_ROOT}/envs/humann39/lib/python3*/site-packages/humann/config.py")[0])
        pins = [l.strip() for l in cfg.read_text().splitlines() if l.startswith(("metaphlan_v4_db_version", "metaphlan_v3_db_matching_uniref", "matching_uniref"))]
    except Exception:
        pins = []
    return {"root": str(root),
            "metaphlan_index_used": idx, "metaphlan_index_selection": "explicit --index in stages/humann.py (mpa_latest would resolve to mpa_vJan26_CHOCOPhlAnSGB_202605, rejected by HUMAnN 3.9)",
            "metaphlan_files": {p.name: fp(p) for p in sorted((root / "metaphlan").glob(idx + "*"))},
            "metaphlan_pkl_sha256": sha(root / "metaphlan" / f"{idx}.pkl"),
            "metaphlan_other_index_present_unused": sorted({p.name.split(".")[0].split("_VINFO")[0].split("_VSG")[0] for p in (root / "metaphlan").glob("mpa_v*") if not p.name.startswith(idx)}),
            "chocophlan": {"version": "full_chocophlan.v201901_v31", "n_files": len(cp), "bytes": sum(p.stat().st_size for p in cp),
                           "all_names_contain_version": all("v201901_v31" in p.name for p in cp)},
            "uniref": {p.name: fp(p) for p in sorted((root / "uniref").iterdir())},
            "utility_mapping": {"version": "full_mapping_v201901b", "files": {p.name: fp(p)["bytes"] for p in sorted((root / "utility_mapping").iterdir())}},
            "completion_flags": {p.name: p.read_text().strip() for p in sorted((root / "_flags").glob("*.done"))},
            "humann_config_pins": pins,
            "setup_script": "Scripts/reprocess_4603/setup_humann_env.20261108.sh"}


lock = {"generated_utc": datetime.now(timezone.utc).isoformat(), "status": "FROZEN_AFTER_PILOT_SERVER_SIDE",
        "note": "Server-side lock. Biomni must use the same 16S route/classifier/PICRUSt2 version for B01 (not handled here).",
        "code": {str(p.relative_to(SCR)): sha(p) for p in sorted(list(CODE.rglob("*.py")) + list(CODE.rglob("*.sh")))
                 if "_backup" not in str(p) and "__pycache__" not in str(p)},
        "legacy_code": {n: sha(SCR / n) for n in ["run_qiime2_mate_aware_vsearch_prjna_v5.sh", "run_PRJNA613834_metagenome_taxonomy_v2.sh",
                                                   "analysis/02_run_taxonomy_analysis_from_standardized.py",
                                                   "analysis/02B_pairwise_metadata_interaction_regression.py",
                                                   "analysis/03A_run_picrust2_functional_16s_with_links.py",
                                                   "analysis/analysis_manifest.json", "analysis/special_dataset_sample_group_map.csv"]},
        "software": {"fastp": ver("alcohol", "fastp --version"), "bowtie2": ver("alcohol", "bowtie2 --version | head -1"),
                     "samtools": ver("alcohol", "samtools --version | head -1"), "kraken2": ver("alcohol", "kraken2 --version | head -1"),
                     "bracken": ver("alcohol", "bracken -v"), "qiime2": ver("alcohol", "qiime info | grep 'QIIME 2 release'"),
                     "vsearch": ver("alcohol", "vsearch --version 2>&1 | head -1"), "picrust2": ver("picrust2", "picrust2_pipeline.py --version"),
                     "humann_bowtie2_production": "bowtie2 2.5.4 (TACC Vista aarch64, bioconda; HUMAnN/MetaPhlAn production, all specimens)",
                     "humann_bowtie2_early_server_pilot_only": "bowtie2 2.2.3 (binary bundled in bioconda humann-3.9 in env humann39; conda list showed 2.5.4); early server runs of PRJNA1172418__SAMN44272032 and __SAMN44272035 only, both re-run on Vista",
                     "humann": ver("humann39", "humann --version"), "metaphlan": ver("humann39", "metaphlan --version"),
                     "sra_tools": ver("sra_new", "fasterq-dump --version | grep -i fasterq")},
        "databases": {"kraken2_standard_8gb_20221209": {"hash.k2d": fp("${DB_ROOT}/hash.k2d"),
                                                         "opts.k2d_sha256": sha("${DB_ROOT}/opts.k2d"),
                                                         "taxo.k2d_sha256": sha("${DB_ROOT}/taxo.k2d")},
                      "host_bowtie2_hg38": {p.name: fp(p) for p in sorted(Path("${ALCOHOL_ROOT}/database/human_bowtie2/hg38").glob("*.bt2"))},
                      "silva_138_99_nb_classifier": {"sha256": sha("${ALCOHOL_ROOT}/silva/silva-138-99-nb-classifier.qza"),
                                                     **fp("${ALCOHOL_ROOT}/silva/silva-138-99-nb-classifier.qza")},
                      "humann": humann_db()},
        "routes": {
            "16S": {"route": "QIIME2 import -> (vsearch merge-pairs if paired and median merge rate >= 0.5, else R1 single-end) -> vsearch dereplicate -> "
                             "de novo OTU clustering 97% -> uchime-denovo -> SILVA 138-99 naive Bayes", "feature_type": "OTU97 (not ASV)",
                    "primer_trimming": "none in historical route (no cutadapt step)", "quality_filter": "none beyond QIIME2 import; MIN_MEDIAN_LEN=100",
                    "functional": "PICRUSt2 2.6.3 full pipeline --stratified; input rule roster_subset_then_total_ge10_v20261108 (roster runs only, then drop features with total count < 10; zero-read runs dropped and listed; Functional/external_tools/picrust2_input_filtered/FILTER_REPORT.json)",
                    "exceptions": {"PRJNA634528": "Ion Torrent multi-region; PICRUSt2 blocked pending joint policy with Biomni PRJNA575744",
                                   "PRJNA378267": "old export was DADA2 forward ASV -> re-run with OTU97 route",
                                   "PRJNA698746": "old merge-pairs output 1-49 reads/sample -> re-run (merge-rate rule)"}},
            "shotgun": {"route": "NCBI SRA ODP object (spots == ENA read_count, or paired 2 x spots == ENA read_count; SRA base_count must equal ENA base_count when listed and is mandatory for the 2x rule) or ENA FASTQ (md5) when absent from SRA ODP, or local FASTQ -> fastp (detect_adapter_for_pe, length_required 50) -> "
                                 "bowtie2 --very-sensitive hg38 (keep both-unmapped pairs / unmapped SE) -> Kraken2 standard-8GB-20221209 -> "
                                 "Bracken t=10 at S,G,F,O,C,P (read length = nearest k-mer distribution to raw read length)",
                        "multi_run_rule": "identical read+base counts = duplicate upload (one kept); same BioSample or same subject alias differing only by _RunN = technical runs (Bracken estimates summed); otherwise blocked",
                        "retention": "host-depleted QC reads kept for HUMAnN; fastp-only reads, host BAM and raw downloads removed after verification",
                        "functional": "HUMAnN 3.9 per specimen on concatenated host-depleted reads",
                        "exceptions": {"PRJEB18041": "ABI SOLiD colour-space (99/99 runs verified) -> blocked; no conversion"}}},
        "inputs": {p.name: sha(p) for p in sorted((RUN / "inputs").glob("*.tsv")) + sorted((RUN / "inputs/queues").glob("*.tsv"))},
        "parameters": json.loads((RUN / "config/scheduler.json").read_text())}
(RUN / "config/protocol_lock.json").write_text(json.dumps(lock, indent=1))
print("protocol lock written")
