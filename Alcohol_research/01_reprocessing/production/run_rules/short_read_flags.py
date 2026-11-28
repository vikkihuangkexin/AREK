#!/usr/bin/env python3
"""Generate audit/cohort_merge/short_read_flags.tsv (one row per roster specimen, all 4603).

short_read_flag = 1 when the specimen's HUMAnN task was set not_applicable because its reads are
shorter than the MetaPhlAn minimum read length (70 nt) - user decision 2026-11-11 (taxonomy kept,
no HUMAnN). Source of truth: state.sqlite humann task reason starting with
'functional_not_applicable: read length < 70'. Evidence columns come from
audit/short_read_metaphlan/specimens_mate_len_le75_ena.tsv (ENA mean/max mate length) when present.
Everything else is 0. Merged into cohort_metadata_draft.tsv by review_labels_part3.py.
Usage: python3 short_read_flags.py [--check]   (--check compares with the current draft column)
"""
import sqlite3, sys
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
OUT = RUN / "audit/cohort_merge/short_read_flags.tsv"
RULE = "functional_not_applicable: read length < 70"


def build():
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str, usecols=["sample_id", "Study"])
    con = sqlite3.connect(f"file:{RUN / 'state/state.sqlite'}?mode=ro", uri=True, timeout=60)
    t = pd.read_sql("SELECT sample_id, reason FROM tasks WHERE stage='humann'", con)
    hit = t[t.reason.fillna("").str.startswith(RULE)]
    df = plan.copy()
    df["short_read_flag"] = df.sample_id.isin(set(hit.sample_id)).astype(int)
    df["short_read_reason"] = df.sample_id.map(hit.set_index("sample_id").reason).fillna("")
    ev = RUN / "audit/short_read_metaphlan/specimens_mate_len_le75_ena.tsv"
    if ev.exists():
        e = pd.read_csv(ev, sep="\t", dtype=str)[["sample_id", "mean_mate_len", "max_mate_len"]]
        df = df.merge(e.rename(columns={"mean_mate_len": "ena_mean_mate_len", "max_mate_len": "ena_max_mate_len"}), on="sample_id", how="left")
    if len(df) != 4603 or df.sample_id.nunique() != 4603:
        raise SystemExit("expected 4603 unique specimens")
    return df


def main():
    df = build()
    if "--check" in sys.argv:
        cur = pd.read_csv(RUN / "audit/cohort_merge/cohort_metadata_draft.tsv", sep="\t", dtype=str, usecols=["sample_id", "short_read_flag"])
        m = cur.merge(df[["sample_id", "short_read_flag"]], on="sample_id", suffixes=("_draft", "_generated"))
        diff = m[m.short_read_flag_draft.astype(int) != m.short_read_flag_generated]
        print(f"rows {len(m)}; flagged draft={int(m.short_read_flag_draft.astype(int).sum())} generated={int(m.short_read_flag_generated.sum())}; mismatches={len(diff)}")
        return
    df.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {OUT}: {int(df.short_read_flag.sum())} flagged")


if __name__ == "__main__":
    main()
