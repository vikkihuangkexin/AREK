#!/usr/bin/env python3
"""Per-specimen read subsampling for HUMAnN (user decision 2026-11-08).

Position: after host depletion + Kraken2/Bracken (specimen_aggregate success), before HUMAnN.
Kraken2/Bracken keep using all host-depleted reads (unchanged).

Rule
  * target = 10,000,000 reads per specimen = 5,000,000 read pairs (paired) or 10,000,000 reads
    (single-end, incl. ERR3957690 mixed_as_single). All technical runs of the specimen are
    pooled (sorted by run accession) before sampling.
  * seqtk 1.4 `sample -s 4603 <in> <N>` (reservoir sampling, exact N; the same seed on R1 and R2
    keeps mates paired - verified read-name by read-name after sampling).
  * specimens at or below the target are kept unchanged (subsampled=false).
  * mixed PE+SE specimens: one fraction f = target/total_reads applied to pairs and singles.
Outputs: Results/<Study>/06_humann/input_subsampled/<sid>_{R1,R2}.fastq.gz | <sid>_SE.fastq.gz
         + <sid>.subsample.json (counts before/after, seed, tool versions, md5).
After a verified subsample the full-depth host-depleted reads are deleted (md5/bytes recorded in
00_manifest/read_retention/<sid>.json, status/<run>.reads_released.done written), except for the
specimens of audit/humann_sensitivity/sensitivity_specimens.tsv, whose full-depth reads are moved
to 06_humann/input_full_depth/ for the full-depth sensitivity HUMAnN run.
"""
import hashlib, json, shutil, subprocess
from _common import *

TARGET_READS = 10_000_000
SEED = 4603
SEQTK_ENV = "${CONDA_ROOT}/envs/seqtk/bin"
SENS = RUN_DIR / "audit/humann_sensitivity/sensitivity_specimens.tsv"

a = args()
t, p, deps = task(a.task_id)
study, sid = a.study, t["sample_id"]
agg = list(deps.values())[0] if deps else None
if agg is None or agg["status"] not in ("success", "reused"):
    st = agg["status"] if agg else "missing"
    if st == "blocked":
        block(f"preprocessing blocked: {str(agg['reason'])[:300]}")
    finish("failed" if st == "failed" else "blocked", f"preprocessing not successful ({st})")

root = RESULTS / study
info = json.loads((root / "00_manifest/specimen_info" / f"{sid}.json").read_text())
out = root / "06_humann/input_subsampled"; out.mkdir(parents=True, exist_ok=True)
rec_f = out / f"{sid}.subsample.json"
thr = int(os.environ.get("STAGE_THREADS", "4"))
sens = set()
if SENS.exists():
    sens = {l.split("\t")[0] for l in SENS.read_text().splitlines()[1:] if l.strip()}
keep_full = sid in sens


def sh(cmd):
    log("run: " + cmd)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def count_reads(path):
    r = subprocess.run(f"{SEQTK_ENV}/pigz -dc {path} | wc -l", shell=True, check=True, capture_output=True, text=True,
                       executable="/bin/bash")
    n = int(r.stdout.strip())
    if n % 4:
        raise SystemExit(f"REASON\tsubsample\t{path} line count {n} not a multiple of 4")
    return n // 4


def names_match(r1, r2):
    cmd = (f"paste <({SEQTK_ENV}/pigz -dc {r1} | awk 'NR%4==1{{print $1}}') <({SEQTK_ENV}/pigz -dc {r2} | awk 'NR%4==1{{print $1}}')"
           " | awk '$1!=$2{b++} END{print NR, b+0}'")
    r = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, executable="/bin/bash")
    n, bad = map(int, r.stdout.split())
    return n, bad


def release_full_depth(rec):
    """Delete (or, for sensitivity specimens, move) the full-depth host-depleted reads."""
    files = [Path(x) for x in info["nonhuman_fastq"]]
    if keep_full:
        fd = root / "06_humann/input_full_depth"; fd.mkdir(parents=True, exist_ok=True)
        moved = []
        for f in files:
            if f.exists():
                dst = fd / f.name
                os.replace(f, dst)
                moved.append(str(dst))
        rec["full_depth_kept"] = {"reason": "HUMAnN depth-sensitivity specimen (audit/humann_sensitivity)", "files": moved}
        return 0
    rr = root / "00_manifest/read_retention"; rr.mkdir(parents=True, exist_ok=True)
    ret = {"sample_id": sid, "released_utc": now(),
           "policy": "full-depth host-depleted reads deleted after Kraken2/Bracken and verified HUMAnN subsampling (user decision 2026-11-08)",
           "subsample_record": str(rec_f), "runs": info.get("runs", []), "files": [],
           "run_info": {r: read_kv(root / "00_manifest/run_info" / f"{r}.run_info.tsv") for r in info.get("runs", [])}}
    for f in files:
        if not f.exists():
            ret["files"].append({"path": str(f), "status": "already_absent"}); continue
        ret["files"].append({"path": str(f), "bytes": f.stat().st_size, "md5": md5(f)})
    (rr / f"{sid}.json").write_text(json.dumps(ret, indent=1))
    freed = 0
    for x in ret["files"]:
        if x.get("md5"):
            Path(x["path"]).unlink(); freed += x["bytes"]
    for r in info.get("runs", []):
        (root / "status" / f"{r}.reads_released.done").write_text(now() + "\n")
    rec["full_depth_kept"] = False
    return freed


# ---------------------------------------------------------------- resume
if rec_f.exists():
    rec = json.loads(rec_f.read_text())
    if rec.get("verified") and all(Path(x["path"]).exists() for x in rec["outputs"]):
        freed = release_full_depth(rec) if any(Path(x).exists() for x in info["nonhuman_fastq"]) else 0
        rec_f.write_text(json.dumps(rec, indent=1))
        finish("success", f"subsample already verified; freed {freed / 1e9:.2f} GB full-depth reads")

# ---------------------------------------------------------------- inputs
pe, se = [], []
for r in info["runs"]:
    lay = (root / "02_qc_host_removed/nonhuman_fastq" / f"{r}.layout").read_text().strip()
    ri = info["run_info"][r]
    n = int(ri["kraken_classified_fragments"]) + int(ri["kraken_unclassified_fragments"])
    if lay == "PE":
        pe.append((r, root / f"02_qc_host_removed/nonhuman_fastq/{r}_R1.nonhuman.fastq.gz",
                   root / f"02_qc_host_removed/nonhuman_fastq/{r}_R2.nonhuman.fastq.gz", n))
    else:
        se.append((r, root / f"02_qc_host_removed/nonhuman_fastq/{r}.nonhuman.fastq.gz", n))
missing = [str(x) for x in [y for r in pe for y in r[1:3]] + [r[1] for r in se] if not x.exists()]
if missing:
    if (root / "00_manifest/read_retention" / f"{sid}.json").exists():
        finish("failed", "full-depth reads were released before subsampling; regenerate reads (requeue shotgun runs) first")
    finish("failed", f"host-depleted reads missing: {missing[:3]}")
pairs = sum(x[3] for x in pe); singles = sum(x[2] for x in se)
total = 2 * pairs + singles
frac = min(1.0, TARGET_READS / total) if total else 1.0
do_sub = total > TARGET_READS
n_pairs = round(frac * pairs) if do_sub else pairs
n_single = round(frac * singles) if do_sub else singles
if do_sub and not se:
    n_pairs = TARGET_READS // 2
if do_sub and not pe:
    n_single = TARGET_READS

for f in out.glob(f"{sid}_*.part.gz"):
    f.unlink()
outputs = []
procs = []
pz = f"{SEQTK_ENV}/pigz"
zthr = max(1, thr // 2)
if pe:
    for k, idx in (("R1", 1), ("R2", 2)):
        src = " ".join(str(x[idx]) for x in pe)
        dst = out / f"{sid}_{k}.fastq.gz"
        if do_sub:
            cmd = f"cat {src} | {pz} -dc | {SEQTK_ENV}/seqtk sample -s {SEED} - {n_pairs} | {pz} -p {zthr} -6 > {dst}.part.gz"
        else:
            cmd = f"cat {src} > {dst}.part.gz"
        outputs.append((k, dst))
        log("run: " + cmd)
        procs.append(subprocess.Popen(cmd, shell=True, executable="/bin/bash"))
if se:
    src = " ".join(str(x[1]) for x in se)
    dst = out / f"{sid}_SE.fastq.gz"
    if do_sub:
        cmd = f"cat {src} | {pz} -dc | {SEQTK_ENV}/seqtk sample -s {SEED} - {n_single} | {pz} -p {zthr} -6 > {dst}.part.gz"
    else:
        cmd = f"cat {src} > {dst}.part.gz"
    outputs.append(("SE", dst))
    log("run: " + cmd)
    procs.append(subprocess.Popen(cmd, shell=True, executable="/bin/bash"))
rcs = [pr.wait() for pr in procs]
if any(rcs):
    print(f"REASON\tsubsample\tsampling pipeline exit codes {rcs}"); sys.exit(1)

# ---------------------------------------------------------------- verify
post = {}
for k, dst in outputs:
    post[k] = count_reads(f"{dst}.part.gz")
check = {}
if pe:
    exp = n_pairs
    if post["R1"] != exp or post["R2"] != exp:
        print(f"REASON\tsubsample\tpair counts R1={post['R1']} R2={post['R2']} expected {exp}"); sys.exit(1)
    n, bad = names_match(out / f"{sid}_R1.fastq.gz.part.gz", out / f"{sid}_R2.fastq.gz.part.gz")
    check["pair_name_check"] = {"records": n, "mismatches": bad}
    if bad or n != exp:
        print(f"REASON\tsubsample\tmate names differ after sampling ({bad} of {n})"); sys.exit(1)
if se and post["SE"] != n_single:
    print(f"REASON\tsubsample\tSE count {post['SE']} expected {n_single}"); sys.exit(1)
recs = []
for k, dst in outputs:
    os.replace(f"{dst}.part.gz", dst)
    recs.append({"mate": k, "path": str(dst), "bytes": dst.stat().st_size, "md5": md5(dst), "reads": post[k]})
ver = subprocess.run(f"{SEQTK_ENV}/seqtk 2>&1 | grep -i version; {pz} --version 2>&1", shell=True, capture_output=True,
                     text=True, executable="/bin/bash").stdout.split("\n")
rec = {"sample_id": sid, "study": study, "utc": now(), "runs": info["runs"],
       "layout": "PE" if pe and not se else ("SE" if se and not pe else "mixed"),
       "layout_override": info.get("layout_override"),
       "input_pairs": pairs, "input_single_reads": singles, "input_reads_total": total,
       "input_count_source": "Kraken2 classified+unclassified fragments of the same host-depleted files",
       "target_reads": TARGET_READS, "subsampled": bool(do_sub), "fraction": round(frac, 6) if do_sub else 1.0,
       "output_pairs": n_pairs if pe else 0, "output_single_reads": n_single if se else 0,
       "output_reads_total": 2 * (n_pairs if pe else 0) + (n_single if se else 0),
       "seed": SEED if do_sub else None, "tool": "seqtk sample (reservoir, exact N)" if do_sub else "none (kept unchanged)",
       "tool_versions": [v.strip() for v in ver if v.strip()], "outputs": recs, "verified": True, **check}
freed = release_full_depth(rec)
rec_f.write_text(json.dumps(rec, indent=1))
finish("success", f"{'subsampled' if do_sub else 'kept'} {total:,} -> {rec['output_reads_total']:,} reads; "
                  f"{'full depth kept (sensitivity)' if keep_full else f'freed {freed / 1e9:.2f} GB'}")
