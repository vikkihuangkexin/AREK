#!/usr/bin/env python3
"""P02 (post-hoc): reconcile old Biomni AUD/ALD/cirrhosis labels with the current curated phenotypes; accept only labels
traceable to source metadata / publication; write membership tables for AUD vs Health, ALD vs Health and
ALD vs non-ALD (study-design reference) per stratum and for the pooled gut set.
Outputs: posthoc/metadata/label_reconciliation.tsv, label_reconciliation_summary.tsv,
         posthoc/metadata/membership_posthoc.tsv (comparison, stratum, sample_id, Study, unit_id, Case, ...)"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib

OUT = plib.PH / "metadata"
MS = plib.master()
P = pd.read_csv(plib.LEG / "phenotypes_4603.tsv.gz", sep="\t", dtype=str).set_index("sample_id")
SM = pd.read_csv(plib.LEG / "sample_master_4603.tsv.gz", sep="\t", dtype=str, low_memory=False).set_index("sample_id")
ALD_SET = {"alcoholic_cirrhosis", "alcoholic_fatty_liver", "alcoholic_hepatitis", "alcoholic_hepatitis_severe", "ALD_unspecified", "ALD_full_spectrum"}

D = MS[["Study", "stratum", "merged_group", "alcohol_phenotype", "alcohol_phenotype_detail", "in_main_comparison", "unit_id", "route",
        "unified_taxonomy_available", "qc_flag"]].join(P[["AUD", "ALD", "alcoholic_cirrhosis", "AH"]].add_prefix("old_"))
for c in ["group_basis", "group_reason", "legacy_original__workbook_AUD_disease", "repository_original__AUD", "legacy_original__AUD_flag", "legacy_original__ALD_flag"]:
    D["old_src__" + c] = SM[c].reindex(D.index)

new_aud = D.alcohol_phenotype == "AUD"
new_ald = D.alcohol_phenotype.isin(ALD_SET)
# AUD
D["AUD_final"] = np.where(new_aud, "positive", "unknown")
D["AUD_decision"] = np.select(
    [new_aud & (D.old_AUD == "positive"), new_aud & (D.old_AUD != "positive"), ~new_aud & (D.old_AUD == "positive")],
    ["accepted: old and current agree; evidence = current curation (" + D.alcohol_phenotype_detail.fillna("") + ")",
     "added: current curation only (" + D.alcohol_phenotype_detail.fillna("") + "); old label unknown",
     "not carried over: old AUD flag without an AUD diagnosis in the source (" + D["old_src__legacy_original__workbook_AUD_disease"].fillna("no source field") + ")"],
    default="")
# ALD
ald_neg_design = (D.old_ALD == "negative") & (D["old_src__group_reason"] == "normal_control_defined_by_study_design") & (D.merged_group == "Health")
D["ALD_final"] = np.where(new_ald, "positive", np.where(ald_neg_design, "negative_study_design", "unknown"))
D["ALD_decision"] = np.select(
    [new_ald & (D.old_ALD == "positive"), new_ald & (D.old_ALD != "positive"), ald_neg_design,
     (D.old_ALD == "negative") & ~ald_neg_design, ~new_ald & (D.old_ALD == "positive")],
    ["accepted: old and current agree (" + D.alcohol_phenotype_detail.fillna("") + ")", "added: current curation only",
     "accepted as non-ALD reference: normal control defined by the ALD study design (" + D.Study + ")",
     "not carried over: old ALD-negative derived from an AUD diagnosis without liver assessment",
     "not carried over: no ALD evidence in current curation"], default="")
# cirrhosis
D["cirrhosis_final"] = np.where(D.alcohol_phenotype == "alcoholic_cirrhosis", "positive", np.where(D.alcohol_phenotype == "alcoholic_fatty_liver", "negative_fatty_liver", "unknown"))
D["cirrhosis_decision"] = np.where((D.old_alcoholic_cirrhosis == "positive") != (D.cirrhosis_final == "positive"),
                                   "differs: old " + D.old_alcoholic_cirrhosis + " vs current " + D.cirrhosis_final, "")
D.to_csv(OUT / "label_reconciliation.tsv", sep="\t")

summ = []
for lab, fin in [("AUD", "AUD_final"), ("ALD", "ALD_final"), ("alcoholic_cirrhosis", "cirrhosis_final")]:
    t = D.groupby(["stratum", "Study", "old_" + lab, fin]).size().rename("n").reset_index().rename(columns={"old_" + lab: "old_label", fin: "final_label"})
    t.insert(0, "label", lab); summ.append(t)
S = pd.concat(summ); S.to_csv(OUT / "label_reconciliation_summary.tsv", sep="\t", index=False)

# membership (uses the same eligibility as the main analysis: in_main_comparison for Health; unified taxonomy for cases)
mem = plib.membership()
base = mem[mem.comparison == "alcohol_vs_health"]
health = base[base.Case == "0"]
elig_case = MS[(MS.route == "unified") & (MS.unified_taxonomy_available == "yes") & ~MS.qc_flag.fillna("").str.contains("excluded_low_depth_16S")]
rows = []
for st in plib.STRATA:
    H = health[health.stratum == st]
    for comp, cases in [("AUD_vs_Health", D.AUD_final == "positive"), ("ALD_vs_Health", D.ALD_final == "positive")]:
        c = D[cases & (D.stratum == st) & D.index.isin(elig_case.index)]
        rows += [dict(comparison=comp, stratum=st, sample_id=s, Study=D.at[s, "Study"], unit_id=D.at[s, "unit_id"], Case=1, label=D.at[s, "alcohol_phenotype"]) for s in c.index]
        rows += [dict(comparison=comp, stratum=st, sample_id=r.sample_id, Study=r.Study, unit_id=r.unit_id, Case=0, label="Health") for r in H.itertuples()]
    c = D[(D.ALD_final == "positive") & (D.stratum == st) & D.index.isin(elig_case.index)]
    r0 = D[(D.ALD_final == "negative_study_design") & (D.stratum == st) & D.index.isin(H.sample_id)]
    rows += [dict(comparison="ALD_vs_nonALD_studydesign", stratum=st, sample_id=s, Study=D.at[s, "Study"], unit_id=D.at[s, "unit_id"], Case=1, label=D.at[s, "alcohol_phenotype"]) for s in c.index]
    rows += [dict(comparison="ALD_vs_nonALD_studydesign", stratum=st, sample_id=s, Study=D.at[s, "Study"], unit_id=D.at[s, "unit_id"], Case=0, label="nonALD_study_design_control") for s in r0.index]
M = pd.DataFrame(rows)
M.to_csv(OUT / "membership_posthoc.tsv", sep="\t", index=False)
cnt = M.groupby(["comparison", "stratum"]).apply(lambda d: pd.Series(dict(
    n_case=int((d.Case == 1).sum()), n_ref=int((d.Case == 0).sum()), units_case=d[d.Case == 1].unit_id.nunique(), units_ref=d[d.Case == 0].unit_id.nunique(),
    double_arm=";".join(sorted(s for s, g in d.groupby("Study") if g.Case.nunique() == 2)))), include_groups=False)
# pooled gut (16S + shotgun) counts, comparable to the old 'gut' numbers
g = M[M.stratum.isin(["gut_16S", "gut_shotgun"])]
pooled = g.groupby("comparison").apply(lambda d: pd.Series(dict(n_case=int((d.Case == 1).sum()), n_ref=int((d.Case == 0).sum()),
                                                               units_case=d[d.Case == 1].unit_id.nunique(), units_ref=d[d.Case == 0].unit_id.nunique(),
                                                               double_arm=";".join(sorted(s for s, x in d.groupby("Study") if x.Case.nunique() == 2)))), include_groups=False)
pooled["stratum"] = "gut_pooled_16S+shotgun"
CNT = pd.concat([cnt.reset_index(), pooled.reset_index()])
CNT.to_csv(OUT / "membership_posthoc_counts.tsv", sep="\t", index=False)
print(CNT.to_string(index=False))
print(S[S.old_label != S.final_label.str.split("_").str[0]].to_string(index=False))
