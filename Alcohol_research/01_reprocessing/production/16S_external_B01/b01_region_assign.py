#!/usr/bin/env python3
"""Assign Ion 16S multi-region reads (PRJNA575744, PRJNA634528) to amplicons (user 2026-11-09, step 4a).

The Ion 16S Metagenomics kit primers are proprietary and are not used. Regions come from where the read starts on 16S.
Pilot alignments showed six amplicons with sharp ends in E. coli J01859.1 coordinates (AMP below); plus-strand reads
start at the amplicon start and minus-strand reads at the amplicon end.
  ref    align E. coli into the PICRUSt2 bacterial reference alignment (hmmalign --mapali) and build, for each reference
         sequence, the map from its own position to the E. coli position.
  run    take the first PREFIX nt of each read, dereplicate, align the unique prefixes with vsearch --usearch_global against
         the references clustered at 85% (bac_ref_c85.fasta; both strands, id >= 0.75) and convert to E. coli coordinates.
         A read belongs to the amplicon whose anchor is within TOL nt of its aligned start (plus) or end (minus).
Each read is written whole to rawdata/human/<Study>_<Region>/ (Region V6-7 is spelled V6_7):
  fastq/<run>.fastq.gz             minus-strand reads reverse complemented, one orientation per amplicon (v5 input)
  fastq_seq_orient/<run>.fastq.gz  as sequenced, so truncation and quality filters act on the true 3' end (v6 input)
Output: audit/B01/regions/per_run/<run>.json, per_sample_region_reads.tsv.

Usage: b01_region_assign.py ref | run <workers> <threads> [run ...] | summary
"""
import collections, concurrent.futures as cf, gzip, json, os, pickle, subprocess, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
OUT = RUN / "audit/B01/regions"; REF = OUT / "ref"; PER = OUT / "per_run"
RAW = Path("${ALCOHOL_ROOT}/rawdata/human")
ENV = "${CONDA_ROOT}/envs"
VS = f"{ENV}/alcohol/bin/vsearch"; HA = f"{ENV}/picrust2/bin/hmmalign"
DFILES = f"{ENV}/picrust2/lib/python3.12/site-packages/picrust2/default_files/bacteria/bac_ref"
DB = str(REF / "bac_ref_c85.fasta")
AMP = {"V2": (103, 354), "V3": (320, 535), "V4": (517, 805), "V6-7": (934, 1194), "V8": (1057, 1352), "V9": (1291, 1500)}
MAPS = None
PREFIX = 100; MIN_LEN = 50; TOL = 15; ECOLI = "J01859.1"


def fetch_ecoli():
    f = REF / "ecoli_J01859.fasta"
    if not f.exists():
        subprocess.run(["curl", "-sS", "-A", "alcohol-reprocess-curl", "-o", str(f), "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=J01859.1&rettype=fasta"], check=True)
    return f


def ref():
    REF.mkdir(parents=True, exist_ok=True)
    ecoli = fetch_ecoli(); ali = REF / "aligned.pfam"
    r = subprocess.run([HA, "--dna", "--outformat", "Pfam", "--mapali", f"{DFILES}/bac_ref.fna", "--informat", "FASTA", "-o", str(ali), f"{DFILES}/bac_ref.hmm", str(ecoli)], capture_output=True, text=True)
    if r.returncode:
        sys.exit("hmmalign failed: " + r.stderr[-500:])
    seqs = {}
    with open(ali) as f:
        for line in f:
            if line.startswith(("#", "//")) or not line.strip():
                continue
            k, v = line.split()
            seqs[k] = v
    if not any(k.startswith(ECOLI) for k in seqs):
        sys.exit("E. coli row not found")
    e = next(v for k, v in seqs.items() if k.startswith(ECOLI))
    e_arr = np.frombuffer(e.encode(), dtype=np.uint8)
    is_base = (e_arr != ord("-")) & (e_arr != ord("."))
    cum = np.cumsum(is_base)   # E. coli position at each column
    maps = {}
    for k, v in seqs.items():
        if k.startswith(ECOLI):
            continue
        a = np.frombuffer(v.encode(), dtype=np.uint8)
        cols = np.nonzero((a != ord("-")) & (a != ord(".")))[0]
        maps[k] = cum[cols].astype(np.uint16)
    with open(REF / "ref_to_ecoli.pkl", "wb") as f:
        pickle.dump(maps, f, protocol=4)
    probe = "GTGCCAGCAGCCGCGGTAA"
    plain = e.replace("-", "").replace(".", "").upper()
    print(json.dumps(dict(refs=len(maps), ecoli_length=len(plain), probe_515F_pos=plain.find(probe) + 1, columns=len(e))))


def fastq_of(study, run):
    d = RAW / study / "fastq_reprocess_4603_download"
    return d / f"{run}.fastq.gz"


def assign(lo, hi, strand):
    """Amplicon whose anchor matches the aligned read start, or None."""
    for name, (a, b) in AMP.items():
        if (strand == "+" and abs(lo - a) <= TOL) or (strand == "-" and abs(hi - b) <= TOL):
            return name
    return None


def classify(fq, threads, maps):
    """Return (prefix -> amplicon or None, per-amplicon start histogram, counts of prefixes without a hit)."""
    uniq = collections.Counter()
    opener = gzip.open if str(fq).endswith(".gz") else open
    with opener(fq, "rt", errors="replace") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                s = line.strip()
                if len(s) >= MIN_LEN:
                    uniq[s[:PREFIX]] += 1
    index = list(uniq)
    td = tempfile.mkdtemp(prefix="b01_", dir=str(OUT))
    fa, tsv = os.path.join(td, "q.fa"), os.path.join(td, "hits.tsv")
    try:
        with open(fa, "w") as h:
            for k, s in enumerate(index):
                h.write(f">{k}\n{s}\n")
        subprocess.run([VS, "--usearch_global", fa, "--db", DB, "--id", "0.75", "--strand", "both", "--maxaccepts", "1", "--maxrejects", "16", "--threads", str(threads),
                        "--userout", tsv, "--userfields", "query+target+tilo+tihi+qstrand", "--quiet"], check=True)
        region, strand, hist, aligned = {}, {}, {k: collections.Counter() for k in AMP}, set()
        with open(tsv) as h:
            for line in h:
                q, t_, tl, th, st = line.rstrip("\n").split("\t")
                m = maps[t_]
                tl, th = int(tl), int(th)
                x, y = int(m[tl - 1]), int(m[th - 1])
                lo, hi = min(x, y), max(x, y)
                seq = index[int(q)]
                aligned.add(seq)
                g = assign(lo, hi, st)
                region[seq] = g
                strand[seq] = st
                if g:
                    hist[g][(lo if st == "+" else hi)] += uniq[seq]
    finally:
        for x in (fa, tsv):
            if os.path.exists(x):
                os.unlink(x)
        os.rmdir(td)
    return uniq, region, strand, aligned, hist


def one(args):
    study, run, threads = args
    maps = MAPS
    out = PER / f"{run}.json"
    if out.exists():
        return run
    fq = fastq_of(study, run)
    uniq, region, strand, aligned, hist = classify(fq, threads, maps)
    total = short = 0
    regions, lens = collections.Counter(), {k: collections.Counter() for k in AMP}
    outs, seqo = {}, {}
    for k in AMP:
        base = RAW / f"{study}_{k.replace('-', '_')}"
        for sub, tgt in (("fastq", outs), ("fastq_seq_orient", seqo)):
            d = base / sub; d.mkdir(parents=True, exist_ok=True)
            tgt[k] = gzip.open(d / f"{run}.fastq.gz", "wt", compresslevel=1)
    trans = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    with gzip.open(fq, "rt", errors="replace") as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip(); plus = f.readline(); q = f.readline().strip()
            total += 1
            if len(s) < MIN_LEN:
                short += 1; continue
            key = s[:PREFIX]
            g = region.get(key)
            if g:
                regions[g] += 1; lens[g][len(s)] += 1
                seqo[g].write(f"{h}{s}\n+\n{q}\n")
                if strand[key] == "-":
                    s = s.translate(trans)[::-1]; q = q[::-1]
                outs[g].write(f"{h}{s}\n+\n{q}\n")
    for o in list(outs.values()) + list(seqo.values()):
        o.close()
    no_hit = sum(v for k, v in uniq.items() if k not in aligned)
    unanchored = sum(v for k, v in uniq.items() if k in aligned and not region.get(k))
    if short + no_hit + unanchored + sum(regions.values()) != total:
        raise RuntimeError(f"read accounting differs for {run}")
    def med(c):
        n, m = sum(c.values()), 0
        for v in sorted(c):
            m += c[v]
            if 2 * m >= n:
                return v
    rec = dict(study=study, run=run, reads_total=total, reads_short=short, unique_prefixes=len(uniq), reads_no_16s_hit=no_hit, reads_unanchored=unanchored, regions=dict(regions),
               median_read_len={k: med(v) for k, v in lens.items() if v}, anchor_hist={k: {str(a): b for a, b in v.most_common(6)} for k, v in hist.items()})
    tmp = out.with_suffix(".tmp"); tmp.write_text(json.dumps(rec)); tmp.replace(out)
    return run


def targets():
    d = pd.read_csv(RUN / "audit/B01/identity_run_level.tsv", sep="\t", dtype=str)
    return d[d.Study.isin(["PRJNA575744", "PRJNA634528"])]


def run(workers, threads, only):
    global MAPS
    PER.mkdir(parents=True, exist_ok=True)
    with open(REF / "ref_to_ecoli.pkl", "rb") as f:
        MAPS = pickle.load(f)
    t = targets()
    if only:
        t = t[t.run.isin(only)]
    with cf.ProcessPoolExecutor(workers) as ex:   # forked workers share MAPS; Python reading stays out of one GIL
        for n, r in enumerate(ex.map(one, [(s, x, threads) for s, x in zip(t.Study, t.run)]), 1):
            print(f"{n}/{len(t)} {r}", flush=True)


def summary():
    t = targets().set_index("run"); rows = []
    for f in sorted(PER.glob("*.json")):
        j = json.loads(f.read_text())
        un = j["reads_total"] - sum(j["regions"].values())
        rows.append(dict(sample_id=t.loc[j["run"], "sample_id"], Study=j["study"], run=j["run"], reads_total=j["reads_total"], **{k: j["regions"].get(k, 0) for k in AMP},
                         unassigned_reads=un, unassigned_pct=round(100 * un / max(j["reads_total"], 1), 2), reads_short=j["reads_short"], no_16s_hit=j["reads_no_16s_hit"], unanchored=j["reads_unanchored"]))
    d = pd.DataFrame(rows); d.to_csv(OUT / "per_sample_region_reads.tsv", sep="\t", index=False)
    print(d.groupby("Study")[["reads_total", "unassigned_pct"] + list(AMP)].median().to_string()); print(len(d))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "ref":
        ref()
    elif c == "run":
        run(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4:])
    else:
        summary()
