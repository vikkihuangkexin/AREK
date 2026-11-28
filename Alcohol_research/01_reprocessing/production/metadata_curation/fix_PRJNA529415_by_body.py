#!/usr/bin/env python3
"""PRJNA529415: PICRUSt2 and functional tables per body site (user 2026-11-10).

The earlier run pooled the 59 roster runs (21 gut, 38 oral): one filter over both sites and group tests on the mixed set. Here each site
(datasets PRJNA529415_feces and PRJNA529415_saliva, as for the taxonomy analysis) gets its own roster subset, total >= 10 filter and PICRUSt2 run
through 03A, from the same OTU97 table. The pooled output stays in place and is marked in a README. One site at a time, 8 threads.
"""
import hashlib, json, subprocess, sys, gzip
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

ROOT = Path("${ALCOHOL_ROOT}"); RUN = ROOT / "Results/RUN_Alcohol_4603_Server_20261106"; A3 = ROOT / "Analysis_v3"; RES = ROOT / "Results/PRJNA529415"
ENV = "${CONDA_ROOT}/envs"; CONDA = "${CONDA_ROOT}/etc/profile.d/conda.sh"; PY = f"{ENV}/alcohol/bin/python3"
OUT = RUN / "audit/PRJNA529415_by_body"; OUT.mkdir(parents=True, exist_ok=True)
RULE = "roster_subset_then_total_ge10_v20261108"; SITES = {"gut": "PRJNA529415_feces", "oral": "PRJNA529415_saliva"}
now = lambda: datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sh(cmd, lf):
    with open(lf, "a") as h:
        h.write(f"\n[{now()}] {cmd}\n"); h.flush()
        return subprocess.call(cmd, shell=True, executable="/bin/bash", stdout=h, stderr=subprocess.STDOUT)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str); plan = plan[plan.Study == "PRJNA529415"]
tab = pd.read_csv(RES / "04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
base = pd.read_csv(A3 / "00_run_manifest/AREK_STANDARDIZED_INPUTS_SUMMARY.tsv", sep="\t", dtype=str).fillna("")
dc = "dataset" if "dataset" in base.columns else base.columns[0]; parent = base[base[dc].eq("PRJNA529415")]
for body, ds in SITES.items():
    fdir = A3 / "01_results" / ds / "Functional"; out = fdir / "external_tools/picrust2_out"; fin = fdir / "external_tools/picrust2_input_filtered"; lf = OUT / f"{ds}.log"
    if (out / "REPROCESS_4603_INPUT_SIGNATURE.json").exists():
        continue
    runs = sorted(plan[plan.body == body].run_accessions)
    sub = tab[runs]; tot = sub.sum(axis=1); keep = tot >= 10; filt = sub.loc[keep]; zero = [c for c in filt.columns if filt[c].sum() == 0]; filt = filt.drop(columns=zero); kept = list(filt.columns)
    fin.mkdir(parents=True, exist_ok=True)
    tsv = fin / "feature-table.filtered.tsv"
    with open(tsv, "w") as h:
        h.write("#OTU ID\t" + "\t".join(kept) + "\n"); filt.astype(int).to_csv(h, sep="\t", header=False)
    fa = fin / "rep-seqs.filtered.fasta"; want = set(filt.index); n = 0; cur = False
    with open(RES / "04_export/rep-seqs.fasta") as src, open(fa, "w") as dst:
        for line in src:
            if line.startswith(">"):
                cur = line[1:].split()[0] in want; n += cur
            if cur:
                dst.write(line)
    if n != len(want):
        sys.exit(f"{ds}: rep-seqs lacks {len(want) - n}")
    biom = fin / "feature-table.filtered.biom"; biom.unlink(missing_ok=True)
    if sh(f"source {CONDA} && conda activate picrust2 && biom convert -i {tsv} -o {biom} --to-hdf5 --table-type='OTU table'", lf):
        sys.exit("biom convert failed")
    rep = dict(rule=RULE, body=body, runs=len(runs), runs_passed=len(kept), zero_after_filter=zero, features_nonzero=int((tot > 0).sum()), features_after_filter=int(keep.sum()), reads=int(tot.sum()), reads_after_filter=int(tot[keep].sum()),
               filtered_table_sha256=sha(tsv), filtered_fasta_sha256=sha(fa), created_utc=now())
    (fin / "FILTER_REPORT.json").write_text(json.dumps(rep, indent=1))
    row = parent.copy(); row[dc] = ds; row["feature_table_path"] = str(biom); row["repseq_path"] = str(fa)
    sm = pd.concat([base[~base[dc].eq(ds)], row], ignore_index=True); sf = fin / "03A_summary_override.tsv"; sm.to_csv(sf, sep="\t", index=False)
    rc = sh(f"source {CONDA} && conda activate alcohol && {PY} {ROOT}/Scripts/analysis/03A_run_picrust2_functional_16s_with_links.py --dataset {ds} --run-picrust2 --threads 8 --summary {sf}", lf)
    files = [out / "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz", out / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", out / "pathways_out/path_abun_unstrat.tsv.gz"]
    if rc or not all(f.exists() for f in files):
        sys.exit(f"{ds}: 03A exit {rc}; outputs {[f.exists() for f in files]}")
    for f in files:
        with gzip.open(f, "rt") as h:
            miss = set(kept) - set(h.readline().rstrip("\n").split("\t")[1:])
        if miss:
            sys.exit(f"{ds}: {len(miss)} runs absent from {f.name}")
    (out / "REPROCESS_4603_INPUT_SIGNATURE.json").write_text(json.dumps(dict(rule=RULE, filtered_table_sha256=rep["filtered_table_sha256"], filtered_fasta_sha256=rep["filtered_fasta_sha256"])))
    print(ds, json.dumps(rep), flush=True)
print("by_body_done", flush=True)
