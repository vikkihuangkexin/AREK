#!/usr/bin/env python3
"""HUMAnN 3.9 (MetaPhlAn 4.1.1, ChocoPhlAn + UniRef90 diamond) for one shotgun specimen.

Input: QC'd host-depleted reads listed in 00_manifest/specimen_info/<sample_id>.json
(all technical runs of the specimen; paired mates concatenated, the standard
HUMAnN practice). Output: Results/<Study>/06_humann/per_sample/<sample_id>_*.tsv
(genefamilies, pathabundance, pathcoverage) plus the MetaPhlAn profile and log.
Large temporary alignments are removed after a successful run.
"""
import json, shutil, subprocess
from _common import *

a = args()
t, p, deps = task(a.task_id)
study, sid = a.study, t["sample_id"]
agg = list(deps.values())[0] if deps else None
if agg is None or agg["status"] not in ("success", "reused"):
    st = agg["status"] if agg else "missing"
    if st == "blocked":
        block(f"preprocessing blocked: {str(agg['reason'])[:300]}")
    finish("failed" if st == "failed" else "blocked", f"preprocessing not successful ({st})")
info = json.loads((RESULTS / study / "00_manifest/specimen_info" / f"{sid}.json").read_text())
out = RESULTS / study / "06_humann/per_sample"
out.mkdir(parents=True, exist_ok=True)
need = [out / f"{sid}_{k}.tsv" for k in ("genefamilies", "pathabundance", "pathcoverage")]


def verify_outputs():
    """Each output must be non-empty, contain the specimen column and >1 data row."""
    for f in need:
        if not f.exists() or f.stat().st_size == 0:
            return False, f"missing {f.name}"
        with open(f) as h:
            head = h.readline()
            rows = sum(1 for _ in h)
        if sid not in head or rows < 1:
            return False, f"invalid {f.name} (header/rows)"
    return True, ""


def release_reads():
    """Disk policy (user-approved 2026-11-06): after verified HUMAnN, record checksums/stats
    and delete the specimen's host-depleted reads. Run accessions, raw source, SRA spot
    counts, fastp/bowtie2/Kraken2 statistics stay in run_info for exact regeneration."""
    import hashlib
    rec_dir = RESULTS / study / "00_manifest/read_retention"; rec_dir.mkdir(parents=True, exist_ok=True)
    rec = {"sample_id": sid, "released_utc": now(), "policy": "delete host-depleted reads after verified HUMAnN",
           "runs": info.get("runs", []), "files": []}
    for fpath in map(Path, info["nonhuman_fastq"]):
        if not fpath.exists():
            rec["files"].append({"path": str(fpath), "status": "already_absent"}); continue
        h = hashlib.md5()
        with open(fpath, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        rec["files"].append({"path": str(fpath), "bytes": fpath.stat().st_size, "md5": h.hexdigest()})
    for r in info.get("runs", []):
        rec.setdefault("run_info", {})[r] = read_kv(RESULTS / study / "00_manifest/run_info" / f"{r}.run_info.tsv")
    (rec_dir / f"{sid}.json").write_text(json.dumps(rec, indent=1))
    for x in rec["files"]:
        if x.get("md5"):
            Path(x["path"]).unlink()
    for r in info.get("runs", []):
        (RESULTS / study / "status" / f"{r}.reads_released.done").write_text(now() + "\n")
    return sum(x.get("bytes", 0) for x in rec["files"])


if all(f.exists() and f.stat().st_size > 0 for f in need):
    ok_, why = verify_outputs()
    if ok_:
        freed = release_reads() if any(Path(x).exists() for x in info["nonhuman_fastq"]) else 0
        finish("success", f"existing HUMAnN outputs verified; released {freed / 1e9:.2f} GB reads")
fq = [Path(x) for x in info["nonhuman_fastq"]]
missing = [str(x) for x in fq if not x.exists()]
if missing and (RESULTS / study / "00_manifest/read_retention" / f"{sid}.json").exists():
    finish("failed", "reads were released but HUMAnN outputs are invalid; regenerate reads (requeue shotgun runs after removing reads_released flags)")
if missing:
    finish("failed", f"host-depleted reads missing: {missing[:3]}")
work = Path(f"${ALCOHOL_ROOT}/tmp/reprocess_4603/humann/{study}/{sid}")
shutil.rmtree(work, ignore_errors=True)
work.mkdir(parents=True)
cat = work / f"{sid}.fastq.gz"
subprocess.run(f"cat {' '.join(map(str, fq))} > {cat}", shell=True, check=True)
thr = os.environ.get("STAGE_THREADS", "16")
db = "${ALCOHOL_ROOT}/database/humann"
cmd = (f"source {CONDA} && conda activate humann39 && export PYTHONNOUSERSITE=1 && humann --input {cat} --output {work} --output-basename {sid} "
       f"--threads {thr} --nucleotide-database {db}/chocophlan --protein-database {db}/uniref "
       f"--metaphlan-options '--bowtie2db {db}/metaphlan --index mpa_vJun23_CHOCOPhlAnSGB_202307 --nproc {thr}' "
       f"--o-log {work}/{sid}.humann.log")  # HUMAnN 3.9 requires MetaPhlAn DB vJun23 (not mpa_latest=vJan26)
log("run: " + cmd)
rc = subprocess.call(cmd, shell=True, executable="/bin/bash")
if rc != 0:
    print(f"REASON\thumann\thumann exited {rc}")
    sys.exit(1)
for k in ("genefamilies", "pathabundance", "pathcoverage"):
    src = work / f"{sid}_{k}.tsv"
    if not src.exists() or src.stat().st_size == 0:
        print(f"REASON\thumann\tmissing output {src.name}")
        sys.exit(1)
    shutil.move(str(src), str(out / src.name))
tmpd = work / f"{sid}_humann_temp"
for f in tmpd.glob("*metaphlan_bugs_list.tsv"):
    shutil.copy(f, out / f"{sid}_metaphlan_bugs_list.tsv")
shutil.copy(work / f"{sid}.humann.log", out / f"{sid}.humann.log")
shutil.rmtree(work, ignore_errors=True)
ok_, why = verify_outputs()
if not ok_:
    print(f"REASON\thumann\toutput verification failed: {why}"); sys.exit(1)
freed = release_reads()
finish("success", f"HUMAnN done and verified ({len(fq)} input FASTQ); released {freed / 1e9:.2f} GB host-depleted reads")
