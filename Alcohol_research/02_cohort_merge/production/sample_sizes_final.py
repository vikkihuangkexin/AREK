#!/usr/bin/env python3
"""Final merge sample sizes by stratum (gut 16S, gut shotgun, oral 16S) from audit/cohort_merge/cohort_metadata_final.tsv.
Writes audit/cohort_merge/stratified_sample_sizes_final.tsv and prints the main tables (taxonomy and function).
Usage: sample_sizes_final.py"""
from pathlib import Path
import pandas as pd

CM = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge")
m = pd.read_csv(CM / "cohort_metadata_final.tsv", sep="\t", dtype=str)
m["stratum"] = m.body + "_" + m.assay
rows = []
for kind, col in (("taxonomy", "in_main_comparison"), ("function", "in_main_comparison_function")):
    x = m[m[col] == "yes"]
    t = x.groupby(["stratum", "merged_group"]).size().rename("n").reset_index()
    t["analysis"] = kind
    rows.append(t)
    print(f"\n== main comparison, {kind}")
    print(x.groupby(["stratum", "merged_group"]).size().unstack(fill_value=0).to_string())
allg = m.groupby(["stratum", "merged_group", "in_main_comparison"]).size().rename("n").reset_index()
allg["analysis"] = "all_samples_by_main_flag"
out = pd.concat(rows + [allg], ignore_index=True)
out.to_csv(CM / "stratified_sample_sizes_final.tsv", sep="\t", index=False)
lowd = m[m.qc_flag.fillna("").str.contains("low_depth") & (m.in_main_comparison == "yes")]
print("\nlow-depth flagged among main (taxonomy):", lowd.groupby(["stratum", "merged_group"]).size().to_dict())
print(f"written {CM / 'stratified_sample_sizes_final.tsv'}")
