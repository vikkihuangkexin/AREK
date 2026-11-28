#!/usr/bin/env python3
"""Fetch ENA read_run metadata for an exact list of run accessions.

Only the listed runs are queried; whole studies are never expanded.
Output: TSV with layout, platform, model, read counts, FASTQ URLs, bytes and MD5.
"""
import argparse, sys, time, io
import urllib.request, urllib.parse
import pandas as pd

FIELDS = ("run_accession,study_accession,secondary_study_accession,sample_accession,"
          "secondary_sample_accession,experiment_accession,sample_alias,library_layout,"
          "library_strategy,library_source,library_selection,instrument_platform,"
          "instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,"
          "submitted_ftp,submitted_format,first_public,nominal_length")

def fetch(chunk):
    data = urllib.parse.urlencode({"result": "read_run", "includeAccessions": ",".join(chunk),
                                   "fields": FIELDS, "format": "tsv", "limit": 0}).encode()
    for attempt in range(5):
        try:
            req = urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/search", data=data)
            with urllib.request.urlopen(req, timeout=300) as r:
                return pd.read_csv(io.StringIO(r.read().decode()), sep="\t", dtype=str)
        except Exception as e:  # retry transient network errors
            print(f"[WARN] attempt {attempt+1} failed: {e}", file=sys.stderr)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError("ENA query failed repeatedly")

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True, help="text file with one run accession per line")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunk", type=int, default=400)
    a = ap.parse_args()
    runs = [x.strip() for x in open(a.runs) if x.strip()]
    parts = []
    for i in range(0, len(runs), a.chunk):
        parts.append(fetch(runs[i:i + a.chunk]))
        print(f"[INFO] fetched {min(i + a.chunk, len(runs))}/{len(runs)}", file=sys.stderr)
    df = pd.concat(parts, ignore_index=True).drop_duplicates("run_accession")
    missing = sorted(set(runs) - set(df.run_accession))
    df.to_csv(a.out, sep="\t", index=False)
    print(f"[INFO] rows={len(df)} missing={len(missing)}")
    if missing:
        pd.Series(missing, name="run_accession").to_csv(a.out + ".missing.tsv", index=False)

if __name__ == "__main__":
    main()
