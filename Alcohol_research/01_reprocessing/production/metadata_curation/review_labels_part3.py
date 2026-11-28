#!/usr/bin/env python3
"""Merge-group assignment, alcohol_intensity, source_design and subject_id for the cohort metadata draft (user decision 2026-11-10).

Read-only with respect to the roster and all analysis results. Input is the part-2 draft (cohort_metadata_draft.tsv.before_part3_20261110).
Unrelated-disease cases in the Alcohol arm become merged_group=Alcohol_OtherDisease. PRJEB6337 etiology comes per sample from Qin 2014 Table S1.
Outputs in audit/cohort_merge/: cohort_metadata_draft.tsv (incl. short_read_flag merged from short_read_flags.tsv), alcohol_otherdisease_list.tsv, item6_other_disease_for_confirmation.tsv,
PRJEB6337_alcohol_etiology.tsv, stratified_sample_sizes.tsv, alcohol_intensity_class_by_stratum.tsv, subject_id_summary.tsv.
"""
import re
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"); C = R / "audit/cohort_merge"; S = R / "audit/label_review/sources"
L = "legacy_original__"; RO = "repository_original__"
draft = pd.read_csv(C / "cohort_metadata_draft.tsv.before_part3_20261110", sep="\t", dtype=str).fillna("")
cols = ["sample_id", "subject_id", "original_sample_ids", L + "subject_id", L + "Participant id", L + "sample_original", L + "other_diseases", L + "alcohol_amount_original", L + "family_cluster_id", L + "timepoint",
        RO + "host_subject_id", RO + "Individual", "HepatAlc_public__Alcohol_Intake", "HepatAlc_public__Alcohol_Category"]
m = pd.read_csv(R / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources/sample_master_4603.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("").rename(columns={"subject_id": "cmd_subject"})
d = draft.merge(m, on="sample_id", how="left", validate="one_to_one")
if len(d) != len(draft):
    raise SystemExit("row count changed")

# PRJEB6337 etiology, Qin 2014 Supplementary Table 1
t = pd.read_excel(S / "qin2014/x/nature13568-s1/Table 1.xlsx", sheet_name="Table S1", dtype=str).fillna("")
t.columns = [re.sub(r"\s+", " ", c).strip() for c in t.columns]
t = t.rename(columns={"HBV related (Y or N)": "hbv", "Alcohol related (Y or N)": "alc", "Other causes related": "other"}).set_index("Sample ID")[["hbv", "alc", "other"]]
ETIO = {}


def assign_group(r):
    """Return (merged_group, alcohol_phenotype, phenotype detail, disease_note, qc_flag)."""
    g, p, det, note, qc = r.merged_group, r.alcohol_phenotype, r.alcohol_phenotype_detail, r.disease_note, ""
    if g != "Alcohol":
        return g, p, det, note, qc
    if r.Study in ("PRJNA434300", "PRJNA434312") and "disease status=Case" in det:
        cancer = "pancreatic cancer" if "type=PC" in det else "head and neck cancer"
        return "Alcohol_OtherDisease", p, det, f"{cancer} case (ENA disease status=Case); prospective mouthwash sample", qc
    if r.Study == "PRJNA698746":
        return "Alcohol_OtherDisease", p, det, "esophageal squamous cell carcinoma; ever drinker", qc
    if r.Study == "PRJEB9576" and "alcohol=yes;" in det:
        return "Alcohol_OtherDisease", p, det, det.split(";", 1)[1].strip() + " (cMD disease)", qc
    if r.Study == "PRJEB6337":
        e = t.loc[r.legacy_sid]
        ETIO[r.sample_id] = dict(sample_id=r.sample_id, qin_sample=r.legacy_sid, alcohol_related=e.alc, hbv_related=e.hbv, other_causes=e.other)
        src = f"Qin 2014 Table S1: Alcohol related={e.alc}; HBV related={e.hbv}; Other causes={e.other}"
        if e.alc == "Y":
            if e.hbv == "Y" or e.other != "N":
                qc = "mixed_etiology"
            return "Alcohol", "alcoholic_cirrhosis", src, note, qc
        return "Alcohol_OtherDisease", p, src, f"cirrhosis not related to alcohol; {src}", qc
    return g, p, det, note, qc


d["legacy_sid"] = d[L + "subject_id"]
res = [assign_group(r) for r in d.itertuples()]
d[["merged_group", "alcohol_phenotype", "alcohol_phenotype_detail", "disease_note", "qc_flag"]] = pd.DataFrame(res, index=d.index)

# Oral 16S main comparison (user decision 2026-11-10): PRJNA434300/434312 cancer-free participants only.
FAN = "Fan et al. 2018 Microbiome (PMC5914044; ACS CPS-II and PLCO cohorts): alcohol status from questionnaire; questionnaire non-drinker; free of this study's cancer"
ORAL_COHORT = ("PRJNA434300", "PRJNA434312")
unc = d.merged_group == "health_status_uncertain"
if int(unc.sum()) != 161 or not d[unc].Study.isin(ORAL_COHORT).all():
    raise SystemExit("unexpected health_status_uncertain samples")
d.loc[unc, "health_evidence"] = d.loc[unc, "health_evidence"] + "; " + FAN
d.loc[unc, "merged_group"] = "Health_cohort_control"

CLINICAL = {"AUD", "ALD_full_spectrum", "ALD_unspecified", "alcoholic_cirrhosis", "alcoholic_fatty_liver", "alcoholic_hepatitis", "alcoholic_hepatitis_severe"}


def intensity(r):
    """Return (alcohol_intensity, alcohol_intensity_class)."""
    st, amt = r.Study, r.amt
    if st in ("PRJNA434300", "PRJNA434312"):
        v = f"{amt} g/day"
        return v, ("reported_no_alcohol" if float(amt) == 0 else "population_reported_drinker")
    if st == "PRJNA698746":
        ev = "Ever" if r.original_group == "Alcohol" else "Never"
        return ev + " (ENA alcohol_drinking_status)", ("population_reported_drinker" if ev == "Ever" else "reported_no_alcohol")
    if st == "PRJNA529415":
        return "acute_heavy_drinking_experimental", "acute_heavy_drinking_experimental"
    if r.alcohol_phenotype == "social_drinker_control":
        return "population_reported_drinker (social drinker)", "population_reported_drinker"
    if r.alcohol_phenotype in CLINICAL:
        if r.hep:
            return f"{r.hep} (HepatAlc Alcohol_Intake, unit not stated in source)", "clinical_case"
        return "clinical_case", "clinical_case"
    if r.alcohol_phenotype == "reported_alcohol_use_general_population" or r.original_group == "Alcohol":
        return "population_reported_drinker", "population_reported_drinker"
    # Health arm
    if st == "PRJNA690835":
        return "<=40 g/day (study inclusion limit, not per-sample)", "unknown"
    if st == "PRJNA867698":
        return "reported_no_alcohol (paper: did not drink)", "reported_no_alcohol"
    if amt == "no":
        return "reported_no_alcohol (cMD alcohol=no)", "reported_no_alcohol"
    return "unknown", "unknown"


d["amt"] = d[L + "alcohol_amount_original"]; d["hep"] = d["HepatAlc_public__Alcohol_Intake"]
d[["alcohol_intensity", "alcohol_intensity_class"]] = pd.DataFrame([intensity(r) for r in d.itertuples()], index=d.index)

DESIGN = {"clinical_case_control": ["PRJDB4064", "PRJEB18041", "PRJEB6337", "PRJNA525701", "PRJNA613834", "PRJNA690835", "PRJNA698746", "PRJNA867698", "PRJEB76661", "PRJNA1065830", "PRJNA1104421", "PRJNA1172418", "PRJNA378267", "PRJNA575744", "PRJNA634528", "PRJNA895096", "PMC12255058"],
          "prospective_cohort": ["PRJNA434300", "PRJNA434312"],
          "population_reference": ["PRJEB36820", "PRJEB9576", "PRJNA531203", "AsnicarF_2021", "DeFilippisF_2019", "DhakanDB_2019", "HMP_2012", "SchirmerM_2016"],
          "other": ["PRJNA529415"]}
dmap = {s: k for k, v in DESIGN.items() for s in v}
d["source_design"] = d.Study.map(dmap)
if d.source_design.isna().any():
    raise SystemExit("study without source_design: " + str(d[d.source_design.isna()].Study.unique()))


def subject(r):
    """Return (subject_id, subject_id_status, note); status is source_id, parsed_from_sample_name or undetermined."""
    st = r.Study
    def src(v, note=""):
        return f"{st}:{v}", "source_id", note
    if st in ("HMP_2012", "AsnicarF_2021", "DeFilippisF_2019", "DhakanDB_2019", "SchirmerM_2016"):
        return src(r.cmd_subject.replace(st + "_", "", 1))
    if st in ("PRJEB6337", "PRJEB36820", "PRJNA531203", "PRJNA895096"):
        return src(r.legacy_sid)
    if st == "PRJEB9576":
        return src(r.legacy_sid, "twin study; family=" + r.fam.split(":")[-1])
    if st in ("PRJNA434300", "PRJNA434312", "PRJNA378267", "PRJEB18041", "PRJNA698746", "PRJNA867698"):
        return src(r.part)
    if st == "PRJNA1104421":
        return src(r.indiv)
    if st == "PRJNA529415":
        return f"{st}:{r.host_sid.split('.')[0]}", "parsed_from_sample_name", "host_subject_id letters are the person; suffix .2 saliva, .4 stool"
    if st == "PRJNA575744":
        return st + ":" + re.search(r"Stool_(\d+)-", r.orig).group(1), "parsed_from_sample_name", "possible_same_subjects: stool samples from the same NIH inpatient AUD cohort (22 participants, NCT02911077; Barb 2025 PMC12672516 reports oral and stool from these 22). Same 22 subject numbers as PRJNA634528, but no published per-person ID map; kept separate"
    if st == "PRJNA634528":
        return f"{st}:uncertain:{r.sample_id.split('__', 1)[-1]}", "label_conflict_with_PRJNA659632", "subject and timepoint uncertain: 41 FASTQ files are shared with PRJNA659632 (same Ion run, barcode, read and base counts; 4 pairs sequence-checked) and 40 of those carry a different subject or timepoint label; description only, no paired or longitudinal use"
    if st == "PMC12255058":
        return st + ":" + re.search(r"author_(AL\d+)B?$", r.sample_id).group(1), "parsed_from_sample_name", "suffix B is the after-treatment sample"
    notes = {"PRJNA525701": "D0/W1 timepoints recorded but every host_subject_id is distinct, so pairs cannot be linked", "PRJNA613834": "host_subject_id is a sequencing lane tag",
             "PRJNA1065830": "ID appears per sample; trial timepoint not recorded", "PRJEB76661": "no subject field in ENA", "PRJNA690835": "sample labels only", "PRJDB4064": "sample labels only", "PRJNA1172418": "sample labels only"}
    return f"{st}:sample:{r.sample_id.split('__', 1)[-1]}", "undetermined", notes[st]


d["fam"], d["part"], d["indiv"], d["host_sid"], d["orig"] = d[L + "family_cluster_id"], d[L + "Participant id"], d[RO + "Individual"], d[RO + "host_subject_id"], d[L + "sample_original"]
d[["subject_id", "subject_id_status", "subject_id_note"]] = pd.DataFrame([subject(r) for r in d.itertuples()], index=d.index)

grp = d.merged_group; desc = (grp == "Alcohol") & (d.body == "oral") & ~d.Study.isin(ORAL_COHORT)   # oral studies with no control arm: description only
d["in_main_comparison"] = "no_excluded"
d.loc[grp.isin(["Alcohol", "Health", "Health_cohort_control"]), "in_main_comparison"] = "yes"
d.loc[desc, "in_main_comparison"] = "no_oral_descriptive_only"
d["timepoint_status"] = "not_assessed"
d.loc[d.Study == "PRJNA634528", "timepoint_status"] = "uncertain (label_conflict_with_PRJNA659632)"
d["drinking_history"] = "not_assessed"
d.loc[d.Study.isin(ORAL_COHORT), "drinking_history"] = "unknown (no never/former drinker field in ENA metadata or Fan 2018; alcohol intake covers the past year)"
out_cols = list(draft.columns) + ["qc_flag", "alcohol_intensity", "alcohol_intensity_class", "source_design", "subject_id", "subject_id_status", "subject_id_note", "in_main_comparison", "drinking_history", "timepoint_status"]
o = d[out_cols].copy()
# short_read_flag (user decision 2026-11-11): regenerated from short_read_flags.py on every run so a rerun never drops it
import subprocess, sys as _sys
subprocess.run([_sys.executable, str(Path(__file__).resolve().parent / "short_read_flags.py")], check=True)
_srf = pd.read_csv(C / "short_read_flags.tsv", sep="\t", dtype=str)[["sample_id", "short_read_flag"]]
o = o.merge(_srf, on="sample_id", how="left")
o["short_read_flag"] = o["short_read_flag"].fillna("0")
if len(o) != 4603 or o.sample_id.nunique() != 4603:
    raise SystemExit("expected 4603 unique rows")
o.to_csv(C / "cohort_metadata_draft.tsv", sep="\t", index=False)

# Lists
o[o.merged_group == "Alcohol_OtherDisease"][["sample_id", "Study", "body", "assay", "disease_note", "alcohol_phenotype", "alcohol_intensity"]].to_csv(C / "alcohol_otherdisease_list.tsv", sep="\t", index=False)
e = pd.DataFrame(ETIO.values()).merge(o[["sample_id", "merged_group", "alcohol_phenotype", "qc_flag"]], on="sample_id"); e.to_csv(C / "PRJEB6337_alcohol_etiology.tsv", sep="\t", index=False)
a = o[(o.Study == "PRJEB9576") & (o.merged_group == "Alcohol_OtherDisease")][["sample_id", "Study", "disease_note"]].assign(action="moved to Alcohol_OtherDisease (same rule as the Health arm of this study); confirmed by user 2026-11-10")
b = d[(d.Study == "PRJEB18041") & (d[L + "other_diseases"] != "")][["sample_id", "Study", L + "other_diseases"]].rename(columns={L + "other_diseases": "disease_note"}).assign(action="kept in Alcohol (enrolled for AUD/alcoholic cirrhosis; comorbidity only); confirmed by user 2026-11-10")
pd.concat([a, b]).to_csv(C / "item6_other_disease_for_confirmation.tsv", sep="\t", index=False)

# Stratified sample sizes
A = (o.merged_group == "Alcohol") & (o.in_main_comparison == "yes"); H = o.merged_group.isin(["Health", "Health_cohort_control"]); T = o.health_evidence_tier; ALC = o.merged_group == "Alcohol"
ANALYSES = {"main": (A, H), "a_Health_tierA": (A, H & (T == "A")),
            "b_Health_tierA_plus_cohort_controls_plus_tierC": (A, H & T.isin(["A", "C"])),
            "c_add_back_disease": (A | (o.merged_group == "Alcohol_OtherDisease"), H | (o.merged_group == "NonAlcohol_Disease"))}
rows = []
for name, (ma, mh) in ANALYSES.items():
    for (bd, ay), idx in o.groupby(["body", "assay"]).groups.items():
        na, nh = int(ma.loc[idx].sum()), int(mh.loc[idx].sum())
        rows.append(dict(analysis=name, body=bd, assay=ay, Alcohol=na, Health=nh, flag_lt20=";".join(x for x, v in (("Alcohol<20", na), ("Health<20", nh)) if v < 20)))
    rows.append(dict(analysis=name, body="ALL", assay="ALL", Alcohol=int(ma.sum()), Health=int(mh.sum()), flag_lt20=""))
s = pd.DataFrame(rows); s.to_csv(C / "stratified_sample_sizes.tsv", sep="\t", index=False)

# Alcohol arm by intensity class
g = o[ALC].groupby(["Study", "body", "assay", "in_main_comparison", "alcohol_intensity_class"]).size().reset_index(name="n")
g["pct_within_study_stratum"] = (100 * g.n / g.groupby(["Study", "body", "assay"]).n.transform("sum")).round(1)
g.to_csv(C / "alcohol_intensity_class_by_stratum.tsv", sep="\t", index=False)
tot = o[ALC].groupby(["body", "assay", "in_main_comparison", "alcohol_intensity_class"]).size().reset_index(name="n")

# Subject summary
def smry(x):
    c = x.groupby("subject_id").agg(n=("sample_id", "size"), b=("body", "nunique"))
    return pd.Series(dict(samples=len(x), subjects=len(c), subjects_multi_sample=int((c.n > 1).sum()), samples_in_multi=int(c.n[c.n > 1].sum()), subjects_cross_body=int((c.b > 1).sum()), max_samples_per_subject=int(c.n.max()), status=x.subject_id_status.iloc[0], note=x.subject_id_note.iloc[0].split("; family=")[0] if x.Study.iloc[0] != "PRJEB9576" else "twin study; family recorded in subject_id_note"))
u = pd.DataFrame([dict(Study=st, **smry(x)) for st, x in o.groupby("Study")]); u.to_csv(C / "subject_id_summary.tsv", sep="\t", index=False)

pd.set_option("display.width", 240, "display.max_colwidth", 60, "display.max_rows", 200)
print(o.merged_group.value_counts().to_string()); print("A", int(A.sum()), "external only", int((A & o.Study.isin(["PRJEB18041", "PMC12255058"])).sum()))
print(o.groupby(["merged_group", "Study"]).size()[lambda s: s.index.get_level_values(0) == "Alcohol_OtherDisease"].to_string())
print(e.groupby(["merged_group", "alcohol_phenotype", "qc_flag"]).size().to_string())
print(pd.concat([a, b]).groupby(["Study", "action"]).size().to_string())
print(s.to_string(index=False)); print(tot.to_string(index=False)); print(g.to_string(index=False)); print(o[A].groupby("source_design").size().to_string()); print(o[A].groupby("alcohol_intensity_class").size().to_string())
print(u[u.status.ne("x")].to_string(index=False))
print(o[o.alcohol_intensity_class == "unknown"].groupby(["merged_group", "Study"]).size().to_string())
