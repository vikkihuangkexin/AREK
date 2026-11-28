#!/usr/bin/env python3
"""One-off (user decision 2026-11-08): prepare the constant-quality SchirmerM_2016 runs.

For each listed run: hold its shotgun_run task (status 'remote', ignored by the scheduler), record the
ENA source with md5 in config/run_source_overrides.tsv, download and verify the FASTQ into the run's
scratch directory, then measure the read sequences: length, N content, adapter content, hg38 alignment
and Kraken2 classification on a subset. Two same-study runs with normal quality values are measured
the same way as a baseline. No reads are processed here; oneoff_constant_quality.sh does that after review.

Usage: oneoff_constant_quality_prepare.py   (writes audit/constant_quality/read_checks.tsv)
"""
import collections, csv, gzip, hashlib, json, os, sqlite3, subprocess, sys, tempfile, urllib.parse
from datetime import datetime, timezone
from pathlib import Path

R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
SCRATCH = Path("${ALCOHOL_ROOT}/tmp/reprocess_4603")
STUDY = "SchirmerM_2016"
RUNS = ["SRR5127838", "SRR5127745", "SRR5127518", "SRR5127527", "SRR5128696", "SRR5128835"]
BASE = ["SRR5127476", "SRR5127434"]
HOST = "${ALCOHOL_ROOT}/database/human_bowtie2/hg38/hg38"
KDB = "${DB_ROOT}"
BIN = "${CONDA_ROOT}/envs/alcohol/bin"
KBIN = "${DB_ROOT}/KRAKEN2_DIR"
OUT = R / "audit/constant_quality"
ADAPTERS = ("AGATCGGAAGAG", "CTGTCTCTTATA")
MAX_READS = 2_000_000
SUB_READS = 200_000


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def meta():
    with open(R / "audit/ena_run_metadata_server.tsv") as f:
        return {r["run_accession"]: r for r in csv.DictReader(f, delimiter="\t")}


def files(rec):
    urls, md5s = rec["fastq_ftp"].split(";"), rec["fastq_md5"].split(";")
    pair = [i for i, u in enumerate(urls) if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    idx = sorted(pair, key=lambda i: urls[i]) if len(pair) == 2 else [0]
    return [urls[i] for i in idx], [md5s[i] for i in idx]


def hold():
    c = sqlite3.connect(R / "state/state.sqlite", timeout=120)
    for r in RUNS:
        tid = f"shotgun_run:{STUDY}:{r}"
        n = c.execute("UPDATE tasks SET status='remote', reason=?, updated=? WHERE task_id=? AND status='pending'",
                      ("held for one-off constant-quality handling (user 2026-11-08)", now(), tid)).rowcount
        c.execute("INSERT INTO events VALUES(?,?,?,?)", (now(), tid, "remote", "held for one-off constant-quality handling"))
        print("hold", r, n, flush=True)
    c.commit()


def add_override(run, urls, md5s):
    p = R / "config/run_source_overrides.tsv"
    if any(l.split("\t")[0] == run for l in p.read_text().splitlines()):
        return
    with open(p, "a") as f:
        f.write(f"{run}\tena:{';'.join(urls)}|{';'.join(md5s)}\tconstant-quality ENA FASTQ; SRA object missing (2026-11-08)\n")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fetch(run, urls, md5s):
    d = SCRATCH / STUDY / run; d.mkdir(parents=True, exist_ok=True)
    out = []
    for u, m in zip(urls, md5s):
        dst = d / os.path.basename(u)
        if not (dst.exists() and md5(dst) == m):
            for attempt in range(3):
                subprocess.run(["wget", "-q", "-c", "--tries=3", "--timeout=120", "-O", str(dst), "https://" + u], check=False)
                if dst.exists() and md5(dst) == m:
                    break
                dst.unlink(missing_ok=True)
            else:
                raise RuntimeError(f"download/md5 failed: {u}")
        out.append(dst)
    return out


def head_baseline(run, urls):
    d = OUT / "baseline" / run; d.mkdir(parents=True, exist_ok=True)
    out = []
    for u in urls:
        dst = d / os.path.basename(u)
        subprocess.run(f"curl -sS --max-time 900 https://{u} 2>/dev/null | gzip -dc 2>/dev/null | head -n {SUB_READS * 4} | gzip -1 > {dst}", shell=True, executable="/bin/bash")
        out.append(dst)
    return out


def check(run, fs, kind):
    res = dict(run=run, kind=kind)
    tmp = Path(tempfile.mkdtemp(prefix=f"cq_{run}_", dir=str(OUT)))
    subs = [open(tmp / f"sub_{i}.fq", "w") for i in range(len(fs))]
    hs = [gzip.open(f, "rt", errors="replace") for f in fs]
    stats = [dict(n=0, bases=0, nb=0, gt5n=0, ad=0, lens=collections.Counter(), q=collections.Counter()) for _ in fs]
    names_ok = pairs = 0
    while pairs < MAX_READS:
        recs = [[h.readline() for _ in range(4)] for h in hs]
        if not recs[0][0] or any(not r[0] for r in recs):
            break
        if len(recs) == 2 and recs[0][0].split()[0] == recs[1][0].split()[0]:
            names_ok += 1
        for i, r in enumerate(recs):
            s, q = r[1].strip(), r[3].strip(); d = stats[i]
            d["n"] += 1; d["bases"] += len(s); d["lens"][len(s)] += 1; x = s.count("N"); d["nb"] += x; d["gt5n"] += x > 5
            d["ad"] += any(a in s for a in ADAPTERS); d["q"].update(set(q))
            if pairs < SUB_READS:
                subs[i].write("".join(r))
        pairs += 1
    for fh in subs + hs:
        fh.close()
    for i, d in enumerate(stats):
        t = f"R{i + 1}"
        res.update({f"{t}_reads": d["n"], f"{t}_len_top": ";".join(f"{k}:{v}" for k, v in d["lens"].most_common(3)),
                    f"{t}_N_frac": round(d["nb"] / max(d["bases"], 1), 7), f"{t}_gt5N": d["gt5n"],
                    f"{t}_adapter_frac": round(d["ad"] / max(d["n"], 1), 5), f"{t}_qual_chars": "".join(sorted(d["q"]))})
    res["pairs_name_match"] = f"{names_ok}/{pairs}" if len(fs) == 2 else "NA"
    sub = [str(tmp / f"sub_{i}.fq") for i in range(len(fs))]
    bt = [f"{BIN}/bowtie2", "-x", HOST, "--very-sensitive", "--threads", "8"] + (["-1", sub[0], "-2", sub[1]] if len(sub) == 2 else ["-U", sub[0]])
    p = subprocess.run(bt, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, env={**os.environ, "PATH": f"{BIN}:{os.environ['PATH']}"})
    res["hg38_overall_pct"] = next((l.split("%")[0] for l in p.stderr.splitlines() if "overall alignment rate" in l), "NA")
    rep = tmp / "k.report"
    k = [f"{KBIN}/kraken2", "--db", KDB, "--threads", "8", "--use-names", "--report", str(rep), "--output", "/dev/null"] + (["--paired"] + sub if len(sub) == 2 else sub)
    subprocess.run(k, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env={**os.environ, "PATH": f"{KBIN}:{BIN}:{os.environ['PATH']}"})
    un = cl = 0; top = []
    for line in open(rep):
        f = line.rstrip("\n").split("\t")
        if f[3] == "U": un = int(f[1])
        if f[3] == "R" and f[5].strip() == "root": cl = int(f[1])
        if f[3] == "S": top.append((int(f[1]), f[5].strip()))
    res["kraken_classified_pct"] = round(100 * cl / max(cl + un, 1), 2)
    res["kraken_top_species"] = "; ".join(n for _, n in sorted(top, reverse=True)[:3])
    subprocess.run(["rm", "-rf", str(tmp)])
    print(json.dumps(res), flush=True)
    return res


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    m = meta(); hold(); rows = []
    for r in BASE:
        urls, _ = files(m[r])
        rows.append(check(r, head_baseline(r, urls), "baseline_normal_quality"))
    for r in RUNS:
        urls, md5s = files(m[r]); add_override(r, urls, md5s)
        rows.append(check(r, fetch(r, urls, md5s), "constant_quality"))
    keys = sorted({k for x in rows for k in x}, key=lambda k: (k not in ("run", "kind"), k))
    with open(OUT / "read_checks.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
    print("PREPARE_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
