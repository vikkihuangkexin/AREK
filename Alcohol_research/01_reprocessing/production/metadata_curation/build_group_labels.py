#!/usr/bin/env python3
"""Build per-study group label tables with two independent columns.

  pooled_plan_label      : group from the 4603 plan (used ONLY by pooled M1)
  within_study_group     : the study's own original grouping (used by per-study analysis)
Plus label basis/evidence and whether the specimen enters the within-study comparison.
Never modifies the plan. Sources: plan, M1 sample_master_4603 (legacy_original__group_original,
group_basis, group_reason), project curated maps (special_dataset_sample_group_map.csv,
PRJNA867698_sample_group_map.csv), repository attributes.
Writes Results/<Study>/00_manifest/group_labels_reprocess_4603.tsv and
<run_dir>/audit/group_labels/ALL_group_labels.tsv
"""
import re
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")
SCR = Path("${ALCOHOL_ROOT}/Scripts/analysis")

plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
plan = plan[plan.planned_owner == "Server"]
mst = pd.read_csv(RUN / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources/sample_master_4603.tsv.gz",
                  sep="\t", dtype=str).set_index("sample_id")
special = pd.read_csv(SCR / "special_dataset_sample_group_map.csv", dtype=str, encoding="utf-8-sig")
p867 = SCR / "PRJNA867698_sample_group_map.csv"
special867 = pd.read_csv(p867, dtype=str, encoding="utf-8-sig") if p867.exists() else pd.DataFrame()


def etha(v):
    m = re.search(r"ETHA_GRAMS_PER_DAY=([-+]?\d*\.?\d+)", str(v))
    return float(m.group(1)) if m else None


rows = []
for r in plan.itertuples():
    ms = mst.loc[r.sample_id] if r.sample_id in mst.index else None
    orig = ms["legacy_original__group_original"] if ms is not None else None
    basis = ms["group_basis"] if ms is not None else None
    reason = ms["group_reason"] if ms is not None else None
    runs = str(r.run_accessions).split(";")
    wg, wbasis, use = None, None, None
    sp = special[(special.Project == r.Study) & special.Run.isin(runs)]
    if r.Study == "PRJNA867698" and len(special867):
        idc = next((c for c in special867.columns if c.lower() in ("run", "run_id")), None)
        sp = special867[special867[idc].isin(runs)] if idc else sp
    if len(sp):  # project-curated within-study grouping
        g = sp.iloc[0]
        wg = g.get("Clean group") or g.get("Group")
        wbasis = f"project curated map ({g.get('Analysis dataset ID', r.Study)}): raw={g.get('Raw group')}"
        use = str(g.get("Include", "Yes")) == "Yes" and wg not in ("Unresolved", None)
    elif r.Study in ("PRJNA434312", "PRJNA434300"):
        e = etha(orig)
        wg = None if e is None else ("Alcohol" if e > 0 else "Health")
        wbasis = f"per-sample SRA attribute host ETHA_GRAMS_PER_DAY={e} (>0 Alcohol, 0 Health)"
        use = e is not None
    elif isinstance(orig, str) and orig in ("alcohol=yes", "alcohol=no"):
        wg = "Alcohol" if orig == "alcohol=yes" else "Health"
        wbasis = f"explicit sample attribute ({orig})"
        use = True
    elif isinstance(orig, str) and orig:
        wg, wbasis, use = orig, f"original study label ({basis})", True
    else:
        wg = "single_group_" + ("healthy_reference" if r.group == "Health" else "alcohol_cohort")
        wbasis = "no within-study grouping available (single-group cohort/reference); descriptive only"
        use = False
    rows.append({"sample_id": r.sample_id, "Study": r.Study, "body": r.body, "run_accessions": r.run_accessions,
                 "pooled_plan_label": r.group, "pooled_label_basis": f"{basis}; {reason}" if ms is not None else "NA",
                 "within_study_group": wg, "within_study_group_basis": wbasis,
                 "in_within_study_comparison": "Yes" if use else "No",
                 "M1_original_group_field": orig if isinstance(orig, str) else "NA"})
df = pd.DataFrame(rows)
# a within-study comparison needs >=2 groups among eligible specimens
for s_, g_ in df.groupby("Study"):
    elig = g_[g_.in_within_study_comparison == "Yes"]
    if elig.within_study_group.nunique() < 2:
        df.loc[g_.index, "in_within_study_comparison"] = "No"
        df.loc[g_.index, "within_study_group_basis"] = df.loc[g_.index, "within_study_group_basis"] + " | single within-study group: descriptive/within-cohort association only"
m529 = (df.Study == "PRJNA529415")
df.loc[m529 & (df.within_study_group == "sens_hangover"), "within_study_group_basis"] += \
    " | existing PRJNA529415_feces/_saliva analyses compare these with sens_control specimens that are outside the 4603 roster"
df.loc[m529 & (df.within_study_group == "Unresolved"), "within_study_group_basis"] += \
    " | user decision 2026-11-06: keep abundance results, exclude from group comparisons"
(RUN / "audit/group_labels").mkdir(parents=True, exist_ok=True)
df.to_csv(RUN / "audit/group_labels/ALL_group_labels.tsv", sep="\t", index=False)
for s, g in df.groupby("Study"):
    d = RES / s / "00_manifest"
    d.mkdir(parents=True, exist_ok=True)
    g.to_csv(d / "group_labels_reprocess_4603.tsv", sep="\t", index=False)
summ = df.groupby(["Study", "pooled_plan_label", "within_study_group", "in_within_study_comparison"]).size().reset_index(name="n")
summ.to_csv(RUN / "audit/group_labels/SUMMARY.tsv", sep="\t", index=False)
print(summ.to_string(index=False))
