#!/usr/bin/env python3
"""Read-only source check of Health and phenotype labels (user decision 2026-11-10). The roster files are not changed.

Writes audit/label_review/health_verification_per_sample.tsv, health_verification_by_study.tsv, alcohol_phenotype_by_study.tsv and
audit/cohort_merge/cohort_metadata_draft.tsv (draft of the sample metadata for the merge; not a merged result).
Health check per sample: cMD (curation repository) disease field for cMD studies, ENA sample attributes for the others, paper text at study level.
merged_group: Alcohol, Health, NonAlcohol_Disease or health_status_uncertain. Original label kept in original_group.
"""
import glob, os, re
from pathlib import Path
import pandas as pd
R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"); L = R / "audit/label_review"; S = L / "sources"; E = R / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources"
plan = pd.read_csv(R / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
tier = pd.read_csv(L / "health_label_review_per_sample.tsv", sep="\t", dtype=str)[["sample_id", "review_tier", "disease_flag_recorded"]]
m = pd.read_csv(E / "sample_master_4603.tsv.gz", sep="\t", dtype=str, usecols=["sample_id", "legacy_original__cmd_study_name", "legacy_original__cmd_sample_id", "legacy_original__alcohol_subtype", "legacy_original__disease_flags", "legacy_original__group_original"]).fillna("")
lab = pd.read_csv(R / "audit/group_labels/ALL_group_labels.tsv", sep="\t", dtype=str, usecols=["sample_id", "within_study_group"]).fillna("")
cmd = {}
for f in glob.glob(str(S / "*_sample.tsv")):
    d = pd.read_csv(f, sep="\t", dtype=str).fillna(""); d["src_study"] = os.path.basename(f)[:-len("_sample.tsv")]; cmd.update({(r.src_study, r.sample_id): r for r in d.itertuples()})
attr = pd.read_csv(S / "ena_attributes_16s_long.tsv", sep="\t", dtype=str).dropna(subset=["attribute"])
A = attr.pivot_table(index="BioSample", columns="attribute", values="value", aggfunc="first").reset_index()
A = A[[c for c in A.columns if c in ("BioSample", "_title", "_description", "disease status", "type", "host_disease", "alcohol_drinking_status", "host ETHA_GRAMS_PER_DAY")]]
d = plan[["sample_id", "Study", "body", "assay", "group", "queue_id", "BioSample"]].merge(m, on="sample_id", how="left").merge(lab, on="sample_id", how="left").merge(tier, on="sample_id", how="left").merge(A, on="BioSample", how="left").fillna("")
CMD_NAME = {"AsnicarF_2021": "AsnicarF_2021", "SchirmerM_2016": "SchirmerM_2016", "HMP_2012": "HMP_2012", "DeFilippisF_2019": "DeFilippisF_2019", "DhakanDB_2019": "DhakanDB_2019", "PRJEB6337": "QinN_2014", "PRJEB36820": "KeohaneDM_2020", "PRJEB9576": "XieH_2016", "PRJNA531203": "KaurK_2020"}
PAPER = {"AsnicarF_2021": "Asnicar 2021 Nat Med: generally healthy UK adults and healthy US adults; eligibility in Berry 2020", "SchirmerM_2016": "Schirmer 2016 Cell: 500FG healthy volunteers", "HMP_2012": "HMP: screened healthy adults (Aagaard 2013)",
         "DeFilippisF_2019": "paper not read; cohort listed as healthy omnivore/vegetarian/vegan volunteers (metalog)", "DhakanDB_2019": "Dhakan 2019 GigaScience: 110 healthy individuals"}


def cmd_row(r):
    st = CMD_NAME.get(r.Study)
    if not st:
        return None
    return cmd.get((st, r.legacy_original__cmd_sample_id or r.sample_id.split("__", 1)[-1]))


def check(r):
    """Return (health_verification, tier, disease note, evidence) for a Health sample."""
    t = r.review_tier[0]; st = r.Study; c = cmd_row(r)
    if st in CMD_NAME:
        if c is None:
            return "health_status_uncertain", t, "", "no matching cMD curation row"
        dis = getattr(c, "disease", ""); det = getattr(c, "disease_details", "")
        if dis == "Healthy":
            return "verified_healthy", t, "", f"cMD disease=Healthy ({CMD_NAME[st]}); " + PAPER.get(st, "ENA has no disease field")
        note = dis + (f"; {det}" if det and det != "Not applicable" else "")
        return "patient", "B", note, f"cMD disease field ({CMD_NAME[st]})"
    if st in ("PRJNA434300", "PRJNA434312"):
        cancer = {"PC": "pancreatic cancer", "HNC": "head and neck cancer"}.get(r.type, r.type); cohort = "ACS CPS-II" if st == "PRJNA434300" else "PLCO"
        if r.disease_status == "Case":
            return "patient", "B", f"{cancer} case in {cohort} nested case-control study (prospective mouthwash sample; ENA disease status=Case, ETHA=0)", "ENA disease status and type"
        return "health_status_uncertain", t, "", f"{cohort} nested case-control control: no cancer of this study, general health not assessed; ENA disease status=Control"
    if st == "PRJNA698746":
        return ("verified_healthy", t, "", "ENA host_disease=Healthy; alcohol_drinking_status=Never") if r.host_disease == "Healthy" else ("patient", "B", r.host_disease, "ENA host_disease")
    if st == "PRJNA867698":
        return "verified_healthy", t, "", "Paper PMC9814012: healthy controls free of digestive disorders and drug addiction; no drinking; ENA sample label"
    if st == "PRJNA525701":
        return ("verified_healthy", t, "", "ENA host_disease=healthy liver control") if "healthy" in r.host_disease.lower() else ("health_status_uncertain", t, "", "ENA host_disease: " + r.host_disease)
    if st == "PRJNA690835":
        return "verified_healthy", t, "", "ENA title Healthy control; Zhong 2021 (PMC8010180): physical examination centre, imaging normal; note that up to 40 g alcohol per day was allowed"
    if st == "PRJDB4064":
        return "verified_healthy", t, "", "ENA project: healthy Japanese subjects; Tsuruya 2016 (PMC4904738): non-alcoholic volunteers; individual clinical data not read"
    return "health_status_uncertain", t, "", "no source check available"


def phenotype(r):
    st, w, sub, flag = r.Study, r.within_study_group, r.legacy_original__alcohol_subtype, r.legacy_original__disease_flags
    if st in ("PRJNA378267", "PRJNA575744", "PRJNA634528", "PRJNA1065830", "PMC12255058", "PRJNA867698"):
        return "AUD", {"PRJNA575744": "AUD during 28-day detoxification (longitudinal)", "PRJNA634528": "AUD oral samples (longitudinal, abstinence and drinking quantity)", "PRJNA1065830": "AUD, zonisamide clinical trial", "PMC12255058": r.legacy_original__group_original, "PRJNA378267": "AUD respiratory microbiota", "PRJNA867698": "AUD (male)"}[st]
    if st == "PRJDB4064":
        return "AUD", "Japanese alcoholic patients (Tsuruya 2016)"
    if st == "PRJNA895096":
        return "AUD", "ENA host_disease: patients with alcohol dependence"
    if st == "PRJEB18041":
        return ("AUD", "ADS: ICD-10 F10.1-3") if w == "ADS" else ("alcoholic_cirrhosis", "ALC: ICD-10 K70.3")
    if st == "PRJNA525701":
        return {"alcohol use disorder": "AUD", "alcoholic hepatitis": "alcoholic_hepatitis", "alcoholic liver disease": "ALD_unspecified", "alcoholic cirrhosis": "alcoholic_cirrhosis"}[w], "ENA host_disease: " + w
    if st == "PRJNA690835":
        return ("alcoholic_fatty_liver", "AFL") if "fatty" in r.title_ena.lower() else ("alcoholic_cirrhosis", "ALC")
    if st == "PRJEB76661":
        return "ALD_full_spectrum", "biopsy-controlled ALD cohort, stage not available per sample in ENA"
    if st in ("PRJNA1104421", "PRJNA1172418"):
        return "alcoholic_hepatitis_severe", "severe alcohol-related hepatitis cohort"
    if st == "PRJNA613834":
        return ("AUD", "AUD, abstinence study") if w == "AUD" else ("social_drinker_control", "study Control group: social drinkers <20 g/day; pooled roster label Alcohol")
    if st == "PRJEB6337":
        c = cmd_row(r); det = getattr(c, "disease_details", "") if c is not None else ""
        return "cirrhosis_with_alcohol_use", f"cMD alcohol=yes; {flag}; {det}"
    if st in ("PRJEB36820", "PRJEB9576"):
        return "reported_alcohol_use_general_population", f"cMD alcohol=yes" + (f"; {flag}" if flag else "")
    if st == "PRJNA531203":
        return "reported_alcohol_use_general_population", "cMD alcohol=yes; healthy Indian cohort"
    if st in ("PRJNA434300", "PRJNA434312"):
        return "reported_alcohol_use_general_population", f"ETHA_GRAMS>0 per ENA; disease status={r.disease_status}; type={r.type}"
    if st == "PRJNA529415":
        return "alcohol_hangover_study_drinker", "within_study_group=" + w
    if st == "PRJNA698746":
        return "ESCC_ever_drinker", "ENA alcohol_drinking_status=Ever; host_disease=ESCC"
    return "unclassified", sub


d = d.rename(columns={"disease status": "disease_status", "_title": "title_ena", "host ETHA_GRAMS_PER_DAY": "etha"}).drop(columns=["_description"], errors="ignore")
out = []
for r in d.itertuples():
    row = dict(sample_id=r.sample_id, Study=r.Study, body=r.body, assay=r.assay, queue_id=r.queue_id, original_group=r.group)
    if r.group == "Health":
        v, t, note, ev = check(r)
        if r.review_tier.startswith("B") and v != "patient":
            v, t, note = "patient", "B", r.disease_flag_recorded
        if v == "patient" and not note:
            note = r.disease_flag_recorded
        row.update(merged_group={"verified_healthy": "Health", "patient": "NonAlcohol_Disease", "health_status_uncertain": "health_status_uncertain"}[v], health_verification=v, health_evidence_tier=t, initial_tier=r.review_tier[0], disease_note=note, health_evidence=ev, alcohol_phenotype="", alcohol_phenotype_detail="")
    else:
        p, det = phenotype(r)
        row.update(merged_group="Alcohol", health_verification="", health_evidence_tier="", initial_tier="", disease_note="", health_evidence="", alcohol_phenotype=p, alcohol_phenotype_detail=det)
    out.append(row)
o = pd.DataFrame(out)
(R / "audit/cohort_merge").mkdir(exist_ok=True)
o.to_csv(R / "audit/cohort_merge/cohort_metadata_draft.tsv", sep="\t", index=False)
h = o[o.original_group == "Health"]; h.to_csv(L / "health_verification_per_sample.tsv", sep="\t", index=False)
b = h.groupby("Study").agg(roster_health=("sample_id", "size"), verified_healthy=("health_verification", lambda s: (s == "verified_healthy").sum()), patient=("health_verification", lambda s: (s == "patient").sum()), uncertain=("health_verification", lambda s: (s == "health_status_uncertain").sum())).reset_index()
b["patient_diseases"] = b.Study.map(lambda st: "; ".join(f"{k} ({v})" for k, v in h[(h.Study == st) & (h.health_verification == "patient")].disease_note.str.slice(0, 70).value_counts().head(6).items()))
b.to_csv(L / "health_verification_by_study.tsv", sep="\t", index=False)
a = o[o.original_group == "Alcohol"].groupby(["Study", "alcohol_phenotype"]).size().reset_index(name="n"); a.to_csv(L / "alcohol_phenotype_by_study.tsv", sep="\t", index=False)
pd.set_option("display.width", 240, "display.max_colwidth", 90); print(b.to_string(index=False)); print(h.health_verification.value_counts().to_dict(), h.health_evidence_tier.value_counts().to_dict(), o.merged_group.value_counts().to_dict(), len(o), o.sample_id.nunique())
print(a.to_string(index=False)); print((o.alcohol_phenotype == "unclassified").sum())
