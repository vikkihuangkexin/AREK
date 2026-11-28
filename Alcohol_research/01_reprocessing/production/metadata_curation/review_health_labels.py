#!/usr/bin/env python3
"""Read-only review of every sample labelled Health on the 4603 roster (scope drafted 2026-11-10; the roster is not changed).

Evidence: M1 sample master (group basis, recorded drinking fields, disease flags) and the frozen healthy-reference metadata. Tiers:
  A_explicit_no_alcohol_no_disease   sample-level no-drinking evidence and no disease flag
  B_explicit_no_alcohol_with_disease sample-level no-drinking evidence but a disease or case flag
  C_study_design_control             control by study design, no sample-level drinking value
  D_healthy_reference_alcohol_unknown healthy reference cohort, alcohol use not recorded
Writes audit/label_review/health_label_review_per_sample.tsv and health_label_review_by_study.tsv.
"""
from pathlib import Path
import pandas as pd
R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"); OUT = R / "audit/label_review"; OUT.mkdir(exist_ok=True)
E = R / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources"
plan = pd.read_csv(R / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str); h = plan[plan.group == "Health"][["sample_id", "Study", "body", "assay", "group"]]
cols = ["sample_id", "group_basis", "group_reason", "direct_drinking_positive", "drinking_conflict", "legacy_original__group_original", "legacy_original__alcohol_status", "legacy_original__current_drinking", "legacy_original__strict_no_alcohol_control", "legacy_original__disease_flags", "legacy_original__alcohol_amount_original"]
m = pd.read_csv(E / "sample_master_4603.tsv.gz", sep="\t", dtype=str, usecols=cols)
ref = pd.read_csv(E / "frozen_evidence/new_reference_metadata_full.tsv", sep="\t", dtype=str, usecols=["sample_id", "study_condition", "disease", "health_evidence_source", "alcohol", "known_disease_override_required"])
d = h.merge(m, on="sample_id", how="left").merge(ref, on="sample_id", how="left")
flag = d.legacy_original__disease_flags.fillna("").str.strip()
dis = flag.ne("") & ~flag.str.lower().eq("control")
def tier(r, has_dis):
    if pd.notna(r.study_condition):
        return "D_healthy_reference_alcohol_unknown"
    if r.group_basis == "explicit_sample_attribute":
        return "B_explicit_no_alcohol_with_disease" if has_dis else "A_explicit_no_alcohol_no_disease"
    return "C_study_design_control"
d["review_tier"] = [tier(r, x) for r, x in zip(d.itertuples(), dis)]
d["disease_flag_recorded"] = flag.where(dis, "")
d["conflict"] = ["yes" if (r.drinking_conflict == "True" or r.direct_drinking_positive == "True") else "no" for r in d.itertuples()]
d.to_csv(OUT / "health_label_review_per_sample.tsv", sep="\t", index=False)
t = d.groupby(["Study", "assay", "review_tier"]).size().unstack(fill_value=0); t["total"] = t.sum(axis=1); t.to_csv(OUT / "health_label_review_by_study.tsv", sep="\t")
print(t.to_string()); print(d.review_tier.value_counts().to_dict(), "conflict", (d.conflict == "yes").sum())
print(d[d.disease_flag_recorded != ""].groupby(["Study", "disease_flag_recorded"]).size().to_string())
print(d.groupby(["Study", "legacy_original__group_original"], dropna=False).size().sort_values(ascending=False).head(14).to_string()[:1400])
