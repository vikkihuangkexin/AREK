#!/usr/bin/env python3
"""Estimate the post-fastp read-length median of shotgun runs (A1, 2026-11-15: Bracken read length = available k-mer
distribution nearest to the post-fastp median read length).

The production clean reads were released after HUMAnN, so for each run the first N spots are streamed again
(fastq-dump -X N from SRA, or the first 4N lines of a local FASTQ), cleaned with the production fastp options
(--length_required 50 --dont_eval_duplication, plus --detect_adapter_for_pe for PE), and the median length of all
output reads (R1 and R2 together) is reported.

Usage: measure_clean_median.py runs.tsv out.tsv [--spots 500000] [--workers 8]
runs.tsv columns: study, run, layout (PE/SE), source (run_info 'source' field)
"""
import argparse, gzip, os, shutil, statistics, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

FQD = "${CONDA_ROOT}/envs/sra_new/bin/fastq-dump"
FASTP = "${CONDA_ROOT}/envs/alcohol/bin/fastp"
K = [50, 75, 100, 150, 200, 250, 300]
ENV = dict(os.environ, PYTHONNOUSERSITE="1")


def nearest(x):
    return min(K, key=lambda k: (abs(k - x), k))  # ties -> shorter, as in shotgun_run_worker.sh


def lengths(fq):
    op = gzip.open if str(fq).endswith(".gz") else open
    with op(fq, "rt") as h:
        return [len(l.rstrip("\n")) for i, l in enumerate(h) if i % 4 == 1]


def head_local(src, dst, n):
    op = gzip.open if src.endswith(".gz") else open
    with op(src, "rt") as h, open(dst, "w") as o:
        for i, l in enumerate(h):
            if i >= 4 * n:
                break
            o.write(l)


def one(row, spots, scratch):
    study, run, layout, source = row
    d = Path(tempfile.mkdtemp(prefix=run + ".", dir=scratch))
    try:
        if source.startswith("local:"):
            files = source[6:].split(",")
            raw = []
            for i, f in enumerate(files, 1):
                raw.append(d / f"{run}_{i}.fastq"); head_local(f, raw[-1], spots)
        else:
            r = subprocess.run([FQD, "-X", str(spots), "--split-files", "-O", str(d), run], capture_output=True, text=True, env=ENV)
            if r.returncode != 0:
                return (study, run, layout, "NA", "NA", "NA", "NA", f"fastq-dump rc={r.returncode}: {r.stderr.strip()[-150:]}")
            raw = sorted(d.glob(f"{run}_*.fastq"))
        pe = layout == "PE" and len(raw) >= 2
        a = [FASTP, "--thread", "2", "--length_required", "50", "--dont_eval_duplication", "--compression", "1",
             "--json", str(d / "f.json"), "--html", str(d / "f.html")]
        if pe:
            a += ["--in1", str(raw[0]), "--in2", str(raw[1]), "--out1", str(d / "c1.fq"), "--out2", str(d / "c2.fq"), "--detect_adapter_for_pe"]
        else:
            a += ["--in1", str(raw[0]), "--out1", str(d / "c1.fq")]
        r = subprocess.run(a, capture_output=True, text=True, env=ENV)
        if r.returncode != 0:
            return (study, run, layout, "NA", "NA", "NA", "NA", f"fastp rc={r.returncode}")
        raw_l = [x for f in raw[:2 if pe else 1] for x in lengths(f)]
        cl = [x for f in ([d / "c1.fq", d / "c2.fq"] if pe else [d / "c1.fq"]) for x in lengths(f)]
        med = statistics.median(cl)
        return (study, run, "PE" if pe else "SE", len(raw_l), len(cl), statistics.median(raw_l), med, nearest(med))
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs"); ap.add_argument("out")
    ap.add_argument("--spots", type=int, default=500000); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--scratch", default="${ALCOHOL_ROOT}/tmp/reprocess_4603/bracken_readlen")
    a = ap.parse_args()
    os.makedirs(a.scratch, exist_ok=True)
    rows = [l.rstrip("\n").split("\t") for l in open(a.runs) if l.strip() and not l.startswith("study\t")]
    done = set()
    if os.path.exists(a.out):
        done = {l.split("\t")[1] for l in open(a.out) if not l.startswith("study\t")}
    else:
        open(a.out, "w").write("study\trun\tlayout_used\traw_reads_sampled\tclean_reads\traw_median\tclean_median\tk_nearest_clean_median\n")
    todo = [r for r in rows if r[1] not in done]
    print(f"{len(todo)} runs to measure ({len(done)} already done)", flush=True)
    with ThreadPoolExecutor(a.workers) as ex:
        for res in ex.map(lambda r: one(r, a.spots, a.scratch), todo):
            with open(a.out, "a") as o:
                o.write("\t".join(map(str, res)) + "\n")
            print("\t".join(map(str, res)), flush=True)


if __name__ == "__main__":
    main()
