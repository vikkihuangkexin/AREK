#!/usr/bin/env python3
"""B01 16S studies moved to this server (user decision 2026-11-09), plus PRJNA634528.

Identity check (same rule as PRJNA525701): the ENA sample_accession of each planned run must equal the plan
BioSample; group labels are never changed. Writes audit/B01/identity_{run,specimen}_level.tsv.
Download: exact planned runs from ENA with MD5 check to rawdata/human/<Study>/fastq_reprocess_4603_download/.
Resumable: a file whose MD5 already matches is kept. Writes audit/B01/download_manifest.tsv.

Usage: b01_download.py identity | download [workers]
"""
import concurrent.futures as cf, hashlib, shutil, subprocess, sys, time
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
OUT = RUN / "audit/B01"
RAW = Path("${ALCOHOL_ROOT}/rawdata/human")
STUDIES = ["PRJNA575744", "PRJNA690835", "PRJDB4064", "PRJNA634528"]


def tables():
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    plan = plan[plan.Study.isin(STUDIES) & plan.run_accessions.notna()]
    ena = pd.concat([pd.read_csv(OUT / "ena_run_metadata_b01.tsv", sep="\t", dtype=str),
                     pd.read_csv(RUN / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str)]).drop_duplicates("run_accession")
    rows = [dict(sample_id=r.sample_id, Study=r.Study, group=r.group, body=r.body, plan_biosample=r.BioSample, run=x)
            for r in plan.itertuples() for x in r.run_accessions.split(";") if x]
    d = pd.DataFrame(rows).merge(ena, left_on="run", right_on="run_accession", how="left")
    return d


def identity():
    d = tables()
    d["bs_match"] = d.plan_biosample == d.sample_accession
    d["on_ena"] = d.fastq_ftp.notna()
    cols = ["sample_id", "Study", "group", "body", "plan_biosample", "run", "sample_accession", "secondary_sample_accession", "sample_alias", "study_accession",
            "instrument_platform", "instrument_model", "library_layout", "read_count", "base_count", "bs_match", "on_ena"]
    d[cols].to_csv(OUT / "identity_run_level.tsv", sep="\t", index=False, na_rep="NA")
    s = d.groupby(["sample_id", "Study", "group", "plan_biosample"]).agg(runs=("run", ";".join), n_runs=("run", "size"), biosample_consistent=("bs_match", "all"), on_ena=("on_ena", "all")).reset_index()
    s["identity_status"] = ["resolved" if a and b else "unresolved" for a, b in zip(s.biosample_consistent, s.on_ena)]
    s.to_csv(OUT / "identity_specimen_level.tsv", sep="\t", index=False, na_rep="NA")
    print(s.groupby("Study").identity_status.value_counts().to_string())
    return d


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fetch(job):
    study, run, url, want = job
    d = RAW / study / "fastq_reprocess_4603_download"; d.mkdir(parents=True, exist_ok=True)
    dest = d / Path(url).name
    if dest.exists() and md5(dest) == want:
        return dict(Study=study, run=run, file=str(dest), bytes=dest.stat().st_size, md5=want, status="ok_existing")
    tmp = dest.with_suffix(dest.suffix + ".part")
    last = ""
    for att in range(5):
        r = subprocess.run(["curl", "-sS", "-L", "--fail", "--retry", "3", "--connect-timeout", "60", "-A", "alcohol-reprocess-curl", "-C", "-", "-o", str(tmp), "https://" + url], capture_output=True, text=True)
        if r.returncode == 0 and md5(tmp) == want:
            shutil.move(str(tmp), str(dest))
            return dict(Study=study, run=run, file=str(dest), bytes=dest.stat().st_size, md5=want, status="ok")
        last = f"attempt {att + 1}: curl rc {r.returncode}; {r.stderr[-160:]}"
        tmp.unlink(missing_ok=True)
        time.sleep(20 * (att + 1))
    return dict(Study=study, run=run, file=str(dest), bytes=0, md5=want, status=f"FAILED {last}")


def download(workers):
    d = tables()
    bad = d[d.fastq_ftp.isna()]
    jobs = []
    for r in d[d.fastq_ftp.notna()].itertuples():
        urls = [u for u in r.fastq_ftp.split(";") if u]; sums = r.fastq_md5.split(";")
        sel = [(u, m) for u, m in zip(urls, sums) if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))] or list(zip(urls, sums))
        jobs += [(r.Study, r.run, u, m) for u, m in sel]
    print(f"files {len(jobs)}, runs without ENA FASTQ {len(bad)}", flush=True)
    rows = []
    with cf.ThreadPoolExecutor(workers) as ex:
        for i, x in enumerate(ex.map(fetch, jobs), 1):
            rows.append(x)
            if i % 20 == 0 or x["status"].startswith("FAILED"):
                print(f"{i}/{len(jobs)} {x['run']} {x['status']}", flush=True)
    m = pd.DataFrame(rows); m.to_csv(OUT / "download_manifest.tsv", sep="\t", index=False)
    print("DOWNLOAD_END", m.groupby(["Study", m.status.str.split().str[0]]).size().to_dict(), f"GB {m.bytes.sum() / 1e9:.1f}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "identity":
        identity()
    else:
        identity(); download(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
