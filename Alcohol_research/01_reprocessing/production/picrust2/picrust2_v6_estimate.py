#!/usr/bin/env python3
"""A2 (2026-11-15): estimate PICRUSt2 inputs for the v6 16S tables with the production rule
(roster_subset_then_total_ge10_v20261108). Writes <out>/v6_filter_estimate.tsv. Read-only."""
import json, sys
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); A = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
RUN = R / "RUN_Alcohol_4603_Server_20261106"
out = Path(sys.argv[1])
B01 = {"PRJDB4064", "PRJNA690835", "PRJNA575744", "PRJNA634528"}  # roster owner Biomni in the plan; processed here (user 2026-11-09)
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)


def roster(study):
    m = R / study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
    if m.exists():
        return sorted({r for x in pd.read_csv(m, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r})
    return sorted({r for x in plan[(plan.Study == study) & (plan.planned_owner.isin(["Server", "Biomni"]) if study in B01 else (plan.planned_owner == "Server"))].run_accessions.dropna() for r in x.split(";")})


DS = [("PRJNA1065830",) * 2, ("PRJNA378267",) * 2, ("PRJNA434300",) * 2, ("PRJNA434312",) * 2, ("PRJNA525701",) * 2,
      ("PRJNA698746",) * 2, ("PRJNA867698",) * 2, ("PRJNA895096",) * 2, ("PRJDB4064",) * 2, ("PRJNA690835",) * 2,
      ("PRJNA529415_feces", "PRJNA529415"), ("PRJNA529415_saliva", "PRJNA529415"),
      ("PRJNA575744_V4", "PRJNA575744"), ("PRJNA634528_V4", "PRJNA634528"), ("PRJNA634528_V3", "PRJNA634528")]
rows = []
for ds, study in DS:
    src = ds if (R / ds / "16S_v6").exists() else study
    runs = roster(study)
    if ds.startswith("PRJNA529415_"):
        g = pd.read_csv(R / study / "00_manifest/group_labels_reprocess_4603.tsv", sep="\t", dtype=str)
        body = "gut" if ds.endswith("feces") else "oral"
        runs = sorted(g[g.body == body].run_accessions)
    t = pd.read_csv(R / src / "16S_v6/04_export/feature-table.tsv", sep="\t", skiprows=1, index_col=0)
    sub = t[[r for r in runs if r in t.columns]]
    keep = sub.sum(axis=1) >= 10
    f = sub.loc[keep]
    v5 = A / ds / "Functional/external_tools/picrust2_input_filtered/FILTER_REPORT.json"
    v5j = json.loads(v5.read_text()) if v5.exists() else {}
    rows.append(dict(dataset=ds, v6_source=str(R / src / "16S_v6/04_export/feature-table.tsv"), roster_runs=len(runs),
                     runs_in_v6_table=sub.shape[1], runs_with_reads_after_filter=int((f.sum() > 0).sum()),
                     v6_features_nonzero=int((sub.sum(axis=1) > 0).sum()), v6_features_after_filter=int(keep.sum()),
                     v6_reads_after_filter=int(f.values.sum()),
                     v5_runs=v5j.get("runs_passed", v5j.get("runs_kept")), v5_features_after_filter=v5j.get("features_after_filter")))
df = pd.DataFrame(rows)
df.to_csv(out / "v6_filter_estimate.tsv", sep="\t", index=False)
print(df.drop(columns=["v6_source"]).to_string(index=False))
