#!/usr/bin/env python3
"""Per-run read-space audit for PRJEB18041 (ABI SOLiD 5500xl).

For every planned run: locate the locally downloaded submitted FASTQ (download
manifest, MD5 status), scan the first 10000 reads and classify base-space vs
colour-space (primer base + digits 0-3/.). Also records whether NCBI SRA holds
a base-space-convertible object. No conversion is performed.
"""
import gzip, sys, urllib.request
from pathlib import Path
import pandas as pd

RUN_DIR = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
q = pd.read_csv(RUN_DIR / "inputs/queues/S04_external_shotgun_2669.tsv", sep="\t", dtype=str)
q = q[q.Study == "PRJEB18041"]
dm = pd.read_csv("${ALCOHOL_ROOT}/rawdata/human/PRJEB18041/download_manifest.tsv", sep="\t", dtype=str)
dm = dm.sort_values("status").drop_duplicates("run_accession", keep="first").set_index("run_accession")
rows = []
for r in q.itertuples():
    run = r.run_accessions
    d = dm.loc[run] if run in dm.index else None
    path = Path(d.path) if d is not None else None
    rec = {"sample_id": r.sample_id, "run_accession": run, "local_path": str(path) if path else "NA",
           "download_status": d.status if d is not None else "NA", "md5_status": d.md5_status if d is not None else "NA"}
    if path and path.exists() and path.stat().st_size > 0:
        n = cs = bs = 0
        with gzip.open(path, "rt", errors="replace") as f:
            while n < 10000:
                h = f.readline()
                if not h:
                    break
                s = f.readline().strip(); f.readline(); f.readline()
                n += 1
                if s[:1] in "ACGTN" and len(s) > 1 and set(s[1:]) <= set("0123."):
                    cs += 1
                elif set(s) <= set("ACGTN"):
                    bs += 1
        rec.update(reads_scanned=n, colorspace_fraction=round(cs / n, 4) if n else None,
                   basespace_fraction=round(bs / n, 4) if n else None,
                   read_space="colour-space" if n and cs / n > 0.95 else ("base-space" if n and bs / n > 0.95 else "mixed/unknown"))
    else:
        rec.update(reads_scanned=0, read_space="file_missing")
    try:
        req = urllib.request.Request(f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}", method="HEAD")
        rec["ncbi_sra_object"] = urllib.request.urlopen(req, timeout=30).status == 200
    except Exception:
        rec["ncbi_sra_object"] = False
    rows.append(rec)
df = pd.DataFrame(rows)
out = RUN_DIR / "audit/PRJEB18041_colorspace/per_run_read_space.tsv"
df.to_csv(out, sep="\t", index=False, na_rep="NA")
print(df.read_space.value_counts().to_string()); print(df.download_status.value_counts().to_string()); print("SRA objects:", df.ncbi_sra_object.sum())
