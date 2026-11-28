#!/usr/bin/env python3
"""Read-only inventory of PRJNA659632 against PRJNA634528 (user request 2026-11-10, step 1). Uses ENA run reports and BioSample attributes
already saved in audit/PRJNA659632_inventory/. Writes sample_inventory.tsv and duplicate_candidates.tsv there. Downloads nothing."""
import re
from pathlib import Path
import pandas as pd
O = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/PRJNA659632_inventory")
s = pd.read_csv(O / "biosample_attributes_659632_634528.tsv", sep="\t", dtype=str).fillna("")
def label(r):
    t = " ".join([r.sample_title, r.env_broad_scale, r.env_local_scale, r.description]); m = re.search(r"O-(\d{3})-(\d{2})", t)
    return (m.group(1), m.group(2)) if m else (re.search(r"participant (\d{3})", t).group(1), re.search(r"timepoint (\d{2})", t).group(1))
s[["subject", "timepoint"]] = [label(r) for r in s.itertuples()]
def runs(p):
    d = pd.read_csv(O / f"ena_runs_{p}.tsv", sep="\t", dtype=str).merge(s[["BioSample", "subject", "timepoint", "description", "collection_date"]], left_on="sample_accession", right_on="BioSample")
    d[["ion_run", "barcode"]] = d.experiment_alias.str.extract(r"Run_(\d+)_S5XL_\d+_BC_(\d+)")
    return d
a, b = runs("PRJNA659632"), runs("PRJNA634528")
j = a.merge(b, on=["read_count", "base_count", "ion_run", "barcode"], suffixes=("_659632", "_634528"), how="inner")
j["label_659632"] = j.subject_659632 + "-" + j.timepoint_659632; j["label_634528"] = j.subject_634528 + "-" + j.timepoint_634528
j["label_agrees"] = j.label_659632 == j.label_634528; j["sequence_checked_first_4000_reads"] = j.run_accession_659632.isin(["SRR12531312", "SRR12531313", "SRR12531324", "SRR12531371"])
j[["run_accession_659632", "sample_accession_659632", "label_659632", "run_accession_634528", "sample_accession_634528", "label_634528", "ion_run", "barcode", "read_count", "base_count", "label_agrees", "sequence_checked_first_4000_reads"]].to_csv(O / "duplicate_candidates.tsv", sep="\t", index=False)
a["same_file_in_634528"] = a.run_accession.isin(j.run_accession_659632); a["same_label_in_634528"] = (a.subject + a.timepoint).isin(b.subject + b.timepoint)
a[["run_accession", "sample_accession", "subject", "timepoint", "description", "collection_date", "instrument_model", "read_count", "base_count", "ion_run", "barcode", "fastq_md5", "fastq_bytes", "same_file_in_634528", "same_label_in_634528"]].to_csv(O / "sample_inventory.tsv", sep="\t", index=False)
print(len(a), len(j), int(j.label_agrees.sum()), int(a.same_label_in_634528.sum()), round(a.fastq_bytes.astype(float).sum() / 1e9, 2), b[~b.run_accession.isin(j.run_accession_634528)][["run_accession", "subject", "timepoint", "read_count"]].to_dict("records"))
