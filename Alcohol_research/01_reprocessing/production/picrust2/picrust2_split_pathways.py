#!/usr/bin/env python3
"""Run the PICRUSt2 pathway step in sample batches and merge the results.

Why: pathway_pipeline.py crashes (SIGSEGV in pandas.read_csv) on the very large EC contrib table of
PRJNA434300 (195.6 million lines). The pathway calculation of each sample is independent of the other
samples; the only cross-sample operation is building the final tables. This script therefore splits the EC
contrib table by sample, calls the unmodified pathway_pipeline.py on each batch with the same options as
picrust2_pipeline.py, and merges the tables the way pathway_pipeline.py does: columns in sample order, rows
sorted by pathway, absent pathways = 0, contrib lines sorted by sample.

Usage: picrust2_split_pathways.py --picrust2-out DIR --dest DIR --workdir DIR [--batch-size 10] [--workers 4] [--proc 2]
The destination receives path_abun_unstrat.tsv.gz, path_abun_contrib.tsv.gz and SPLIT_PATHWAYS_PROVENANCE.json.
"""
import argparse, concurrent.futures as cf, gzip, json, shutil, subprocess, time
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

CONDA = "source $(conda info --base)/etc/profile.d/conda.sh && conda activate picrust2 && export PYTHONNOUSERSITE=1"
MAPS = "${CONDA_ROOT}/envs/picrust2/lib/python3.12/site-packages/picrust2/default_files/pathway_mapfiles"
MAP = f"{MAPS}/metacyc_pathways_structured_filtered_v24.txt"
REGROUP = f"{MAPS}/ec_level4_to_metacyc_rxn_new.tsv"


def sh(cmd):
    return subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True)


def split(contrib, samples, size, wd):
    """Write one gzipped contrib table per batch. Batches are consecutive in sorted sample order."""
    ordered = sorted(samples)
    batches = [ordered[i:i + size] for i in range(0, len(ordered), size)]
    mapf = wd / "sample_batch.tsv"
    mapf.write_text("".join(f"{s}\t{i}\n" for i, b in enumerate(batches) for s in b))
    (wd / "split").mkdir(parents=True, exist_ok=True)
    awk = (r"""awk -F'\t' -v dir='%s' 'FILENAME==ARGV[1]{b[$1]=$2; next} """
           r"""FNR==1{h=$0; next} {k=b[$1]; if(k==""){print "unmapped sample " $1 > "/dev/stderr"; exit 3} """
           r"""c="gzip -1 > " dir "/b" k ".tsv.gz"; if(!(k in w)){print h | c; w[k]=1} print | c} """
           r"""END{for(k in w) close("gzip -1 > " dir "/b" k ".tsv.gz")}' %s /dev/stdin""") % (wd / "split", mapf)
    r = sh(f"set -o pipefail; gzip -cd {contrib} | {awk}")
    if r.returncode:
        raise SystemExit(f"split failed: {r.stderr[-1000:]}")
    return batches


def run_batch(i, wd, proc):
    bdir = wd / "out" / f"b{i}"
    done = bdir / "BATCH_OK"
    if done.exists():
        return i, 0.0
    if bdir.exists():
        shutil.rmtree(bdir)
    bdir.parent.mkdir(parents=True, exist_ok=True)
    t = time.time()
    r = sh(f"{CONDA} && pathway_pipeline.py --input {wd}/split/b{i}.tsv.gz --out_dir {bdir} --map {MAP} "
           f"--intermediate {bdir}.intermediate --proc {proc} --regroup_map {REGROUP}")
    if r.returncode or not (bdir / "path_abun_unstrat.tsv.gz").exists():
        raise RuntimeError(f"batch {i} exit={r.returncode}: {r.stderr[-800:]}")
    shutil.rmtree(f"{bdir}.intermediate", ignore_errors=True)
    done.write_text("ok\n")
    return i, time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--picrust2-out", required=True, type=Path)
    ap.add_argument("--dest", required=True, type=Path)
    ap.add_argument("--workdir", required=True, type=Path)
    ap.add_argument("--batch-size", type=int, default=10)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--proc", type=int, default=2)
    a = ap.parse_args()
    contrib = a.picrust2_out / "EC_metagenome_out/pred_metagenome_contrib.tsv.gz"
    with gzip.open(a.picrust2_out / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", "rt") as f:
        samples = [c for c in f.readline().rstrip("\n").split("\t")[1:] if c != "description"]
    a.workdir.mkdir(parents=True, exist_ok=True)
    start = time.time()
    plan_f = a.workdir / "batches.json"
    if plan_f.exists():
        batches = json.loads(plan_f.read_text())
    else:
        batches = split(contrib, samples, a.batch_size, a.workdir)
        plan_f.write_text(json.dumps(batches))
    print(f"batches {len(batches)} samples {len(samples)} split_s {time.time() - start:.0f}", flush=True)
    secs = {}
    with cf.ThreadPoolExecutor(a.workers) as ex:
        for fut in cf.as_completed([ex.submit(run_batch, i, a.workdir, a.proc) for i in range(len(batches))]):
            i, s = fut.result()
            secs[i] = s
            print(f"batch {i} done in {s:.0f} s ({len(secs)}/{len(batches)})", flush=True)

    frames = [pd.read_csv(a.workdir / "out" / f"b{i}" / "path_abun_unstrat.tsv.gz", sep="\t", index_col=0) for i in range(len(batches))]
    got = [c for f in frames for c in f.columns]
    if sorted(got) != sorted(samples):
        raise SystemExit(f"samples differ after merge: expected {len(samples)}, got {len(got)}")
    merged = pd.concat(frames, axis=1, sort=True).fillna(0)
    merged = merged.loc[~(merged == 0).all(axis=1), samples].sort_index()
    merged.index.name = "pathway"
    a.dest.mkdir(parents=True, exist_ok=True)
    merged.to_csv(a.dest / "path_abun_unstrat.tsv.gz", sep="\t", compression="gzip")
    parts = " ".join(str(a.workdir / "out" / f"b{i}" / "path_abun_contrib.tsv.gz") for i in range(len(batches)))
    r = sh(f"set -o pipefail; for f in {parts}; do gzip -cd $f | awk -v f=$f 'NR>1 || !s' s=$( [ $f = {a.workdir}/out/b0/path_abun_contrib.tsv.gz ] && echo 0 || echo 1 ); done | gzip -6 > {a.dest}/path_abun_contrib.tsv.gz")
    if r.returncode:
        raise SystemExit(f"contrib merge failed: {r.stderr[-800:]}")
    prov = dict(utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), tool="picrust2_split_pathways.py", input=str(contrib), samples=len(samples),
                batches=len(batches), batch_size=a.batch_size, workers=a.workers, proc_per_batch=a.proc, map=MAP, regroup=REGROUP,
                pathways=int(merged.shape[0]), wall_seconds=round(time.time() - start), batch_seconds_max=round(max(secs.values())))
    (a.dest / "SPLIT_PATHWAYS_PROVENANCE.json").write_text(json.dumps(prov, indent=1))
    print(json.dumps(prov), flush=True)


if __name__ == "__main__":
    main()
