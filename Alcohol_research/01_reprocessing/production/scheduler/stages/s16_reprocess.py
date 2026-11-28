#!/usr/bin/env python3
"""Re-run the historical 16S route (Scripts/run_qiime2_mate_aware_vsearch_prjna_v5.sh,
QIIME2 vsearch OTU97 + SILVA 138-99 NB) for the planned runs of one study.

Used when the existing sequence-level output is incompatible or failed:
  PRJNA698746  old OTU table retains only 1-49 reads per sample after merge-pairs
  PRJNA378267  old export was produced by DADA2 forward-only (ASV), not OTU97
Steps: archive old outputs -> download exact planned runs from ENA (MD5 checked)
-> measure read-pair merge rate (vsearch defaults as used by qiime vsearch
merge-pairs, and with staggered merging) -> median >= 0.5 with defaults: pairs;
else >= 0.5 with staggering (amplicon shorter than reads): pairs +
MERGE_EXTRA_ARGS=--p-allowmergestagger; else R1 only -> run v5 -> validate.
"""
import hashlib, json, shutil, subprocess, urllib.request
import pandas as pd
from _common import *

a = args()
study = a.study
plan = pd.read_csv(RUN_DIR / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
ena = pd.read_csv(RUN_DIR / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str).set_index("run_accession")
runs = sorted({r for x in plan[(plan.Study == study) & (plan.planned_owner == "Server")].run_accessions.dropna() for r in x.split(";")})
res = RESULTS / study
raw_all = Path(f"${ALCOHOL_ROOT}/rawdata/human/{study}/fastq_reprocess_4603_download")
stage_dir = Path(f"${ALCOHOL_ROOT}/rawdata/human/{study}/fastq")
rec = {"study": study, "runs": len(runs), "started": now()}

# 1. archive previous outputs (kept, never deleted)
marker = res / "REPROCESS_4603_S16.json"
if not marker.exists():
    arch = res / f"_archive_pre_reprocess_{TS}"
    arch.mkdir(parents=True, exist_ok=True)
    for d in ["00_manifest", "01_import", "02_demux", "03_dada2", "03_vsearch_otu97", "04_export", "05_taxonomy"]:
        if (res / d).exists() and not (arch / d).exists():
            shutil.move(str(res / d), str(arch / d))
    log(f"archived old outputs -> {arch}")
    marker.write_text(json.dumps({"archived_to": str(arch), "ts": now()}))

# 2. download exact runs
raw_all.mkdir(parents=True, exist_ok=True)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


files = {}
for r in runs:
    urls = [u for u in str(ena.loc[r, "fastq_ftp"]).split(";") if u]
    sums = str(ena.loc[r, "fastq_md5"]).split(";")
    sel = [(u, m) for u, m in zip(urls, sums) if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))] or list(zip(urls, sums))
    files[r] = []
    for u, m in sel:
        dest = raw_all / Path(u).name
        if not (dest.exists() and md5(dest) == m):
            for att in range(4):
                try:
                    urllib.request.urlretrieve("https://" + u, dest)
                    if md5(dest) == m:
                        break
                except Exception as e:
                    log(f"download retry {Path(u).name}: {e}")
            else:
                print(f"REASON\tdownload\tMD5/download failed for {Path(u).name}"); sys.exit(1)
        files[r].append(dest)
log(f"downloaded/verified {sum(len(v) for v in files.values())} files")

# 3. merge-rate diagnosis on first 5000 pairs per run (default vs staggered merging)
paired = all(len(v) == 2 for v in files.values())
rates, rates_st = {}, {}


def merge_rate(s1, s2, extra=""):
    pr = subprocess.run(f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && vsearch --fastq_mergepairs {s1} --reverse {s2} "
                        f"--fastqout /dev/null --threads 2 {extra}", shell=True, executable="/bin/bash", capture_output=True, text=True)
    tot = mer = None
    for line in pr.stderr.splitlines():
        line = line.strip()
        if line.endswith("Pairs"):
            tot = int(line.split()[0])
        if " Merged (" in line:
            mer = int(line.split()[0])
    return (mer / tot) if tot and mer is not None else None


if paired:
    tmp = Path(f"${ALCOHOL_ROOT}/tmp/reprocess_4603/{study}_mergetest"); tmp.mkdir(parents=True, exist_ok=True)
    for r, (f1, f2) in files.items():
        s1, s2 = tmp / f"{r}_1.fq", tmp / f"{r}_2.fq"
        subprocess.run(f"zcat {f1} | head -n 20000 > {s1}; zcat {f2} | head -n 20000 > {s2}", shell=True, check=True)
        rates[r] = merge_rate(s1, s2)
        rates_st[r] = merge_rate(s1, s2, "--fastq_allowmergestagger")
    shutil.rmtree(tmp, ignore_errors=True)


def median(d):
    v = sorted(x for x in d.values() if x is not None)
    return v[len(v) // 2] if v else None


med, med_st = median(rates), median(rates_st)
merge_extra = ""
if paired and med is not None and med >= 0.5:
    mode = "paired_merge"
elif paired and med_st is not None and med_st >= 0.5:
    mode, merge_extra = "paired_merge_allow_stagger", "--p-allowmergestagger"  # amplicon shorter than read length
elif paired:
    mode = "R1_single_end"
else:
    mode = "single_end"
rec.update(merge_rate_median=med, merge_rate_stagger_median=med_st, merge_rates=rates, merge_rates_stagger=rates_st,
           route_mode=mode, merge_extra_args=merge_extra)
log(f"median merge rate default={med} stagger={med_st} -> mode={mode}")

# 4. stage and run v5
if stage_dir.exists() and all(x.is_symlink() for x in stage_dir.iterdir()):
    shutil.rmtree(stage_dir)  # staging area from an earlier attempt (symlinks only)
elif stage_dir.exists():
    dst = stage_dir.parent / f"fastq_previous_{TS}"
    k = 1
    while dst.exists():
        dst = stage_dir.parent / f"fastq_previous_{TS}_{k}"; k += 1
    shutil.move(str(stage_dir), str(dst))
stage_dir.mkdir(parents=True)
for r, fs in files.items():
    if mode.startswith("paired_merge"):
        for f in fs:
            (stage_dir / f.name).symlink_to(f)
    else:
        (stage_dir / f"{r}.fastq.gz").symlink_to(fs[0])
tmpd = Path(f"${ALCOHOL_ROOT}/tmp/{study}"); tmpd.mkdir(parents=True, exist_ok=True)
cmd = (f"source {CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && export TMPDIR={tmpd} TMP={tmpd} TEMP={tmpd} && "
       f"FORCE=1 CLASSIFIER=${ALCOHOL_ROOT}/silva/silva-138-99-nb-classifier.qza "
       f"RAW_ROOT=${ALCOHOL_ROOT}/rawdata/human RESULT_ROOT={RESULTS} THREADS={os.environ.get('STAGE_THREADS', '8')} "
       f"PERC_IDENTITY=0.97 MIN_MEDIAN_LEN=100 MERGE_EXTRA_ARGS='{merge_extra}' bash {SCRIPTS}/run_qiime2_mate_aware_vsearch_prjna_v5.sh {study}")
log("run: " + cmd)
rc = subprocess.call(cmd, shell=True, executable="/bin/bash")
if rc != 0:
    print(f"REASON\tv5\tv5 exited {rc}"); sys.exit(1)

# 5. validate
ft = pd.read_csv(res / "04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
miss = [r for r in runs if r not in ft.columns]
depth = ft.sum()
rec.update(finished=now(), missing_runs=miss, median_reads=float(depth.median()), min_reads=float(depth.min()), features=int(ft.shape[0]))
(res / "00_manifest/REPROCESS_4603_route_decision.json").write_text(json.dumps(rec, indent=1, default=str))
if miss or depth.median() < 1000:
    print(f"REASON\tvalidate\tmissing={len(miss)} median_reads={depth.median()}"); sys.exit(1)
finish("success", f"mode={mode}; median merge rate={med}; median reads/sample={depth.median():.0f}; features={ft.shape[0]}")
