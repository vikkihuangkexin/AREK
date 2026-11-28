#!/usr/bin/env python3
"""Per-study taxonomy analysis through the existing project scripts.

Calls Scripts/analysis/02_run_taxonomy_analysis_from_standardized.py and
02B_pairwise_metadata_interaction_regression.py so outputs land in
Analysis_v3/01_results/<Study>/<Level>/ with the same STEP00-STEP04 names as
other studies.

16S studies
  * preprocessing unchanged -> verify the existing analysis covers the roster
    runs and reuse it (status 'reused');
  * preprocessing re-run (s16_reprocess) -> archive old analysis and
    standardized inputs, then re-run 02/02B with the project manifest.
Shotgun studies
  * standardized tables are written per rank directly from the rank-specific
    Bracken estimates (Results/<Study>/04_export/<rank>-feature-table.tsv);
  * a run-local manifest (project manifest + entries for these studies) and
    sample maps built from the plan (sample_id, BioSample, body, group) are
    passed with --manifest; the project manifest file itself is not modified;
  * analysis mode: both plan groups present (>=3 each) -> comparison
    (Alcohol vs Health); only Alcohol -> single_cohort (project convention);
    only Health -> other_association_only without group tests.
    PRJNA613834 keeps its curated within-study grouping (special map).
"""
import json, shutil, subprocess
import pandas as pd
from _common import *

LEVELS = {"Species": "", "Genus": "genus-", "Family": "family-", "Order": "order-", "Class": "class-", "Phylum": "phylum-"}
a = args()
t, p, deps = task(a.task_id)
study = a.study
assay = p.get("assay")
A3 = ANALYSIS
plan = pd.read_csv(RUN_DIR / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
roster = plan[(plan.Study == study) & (plan.planned_owner == "Server")]
cfgdir = RUN_DIR / "config/analysis"
cfgdir.mkdir(parents=True, exist_ok=True)
proj_manifest = SCRIPTS / "analysis/analysis_manifest.json"


def run(cmd):
    log("run: " + " ".join(map(str, cmd)))
    return subprocess.call(list(map(str, cmd)))


def archive_analysis():
    arch = A3 / f"_archive_reprocess_4603_{TS}"
    for sub in ("01_results", "00_standardized_inputs"):
        src = A3 / sub / study
        if src.exists():
            dst = arch / sub / study
            k = 1
            while dst.exists():
                dst = arch / sub / f"{study}__{k}"; k += 1
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dst))
            log(f"archived {src} -> {dst}")


def run_02(manifest, extra_levels=None):
    rc = run([sys.executable, SCRIPTS / "analysis/02_run_taxonomy_analysis_from_standardized.py", "--analysis-root", A3,
              "--manifest", manifest, "--dataset", study, "--n-perm", "999", "--boxplot-mode", "significant", "--force"])
    if rc != 0:
        print(f"REASON\tanalysis\t02 exited {rc}"); sys.exit(1)
    rc2 = run([sys.executable, SCRIPTS / "analysis/02B_pairwise_metadata_interaction_regression.py", "--analysis-root", A3, "--dataset", study])
    return rc2


def level_status():
    out = {}
    for L in LEVELS:
        d = A3 / "01_results" / study / L
        out[L] = "done" if (d / "STEP99_DONE.json").exists() else ("skipped" if any(d.glob("STEP99_SKIPPED*")) else "missing")
    return out


# ------------------------------------------------------------------ 16S
if assay == "16S":
    reproc = [v for k, v in deps.items() if k.startswith("s16_reprocess:")]
    if reproc and reproc[0]["status"] not in ("success", "reused"):
        block(f"16S re-processing not successful: {reproc[0]['status']}: {str(reproc[0]['reason'])[:200]}")
    if reproc:
        archive_analysis()
        rc = run([sys.executable, SCRIPTS / "analysis/01_discover_and_standardize_inputs.py", "--dataset", study, "--force",
                  "--materialize-standardized-taxonomy-tables"])
        log(f"01 exit={rc}")
        rc2 = run_02(proj_manifest)
        ls = level_status()
        finish("success" if ls.get("Genus") == "done" else "partial", f"re-analysed after 16S re-processing; levels={ls}; 02B exit={rc2}")
    if study in ("PRJNA434312",):
        # user decision 2026-11-06: per-sample basis (ETHA_GRAMS_PER_DAY) exists -> within-study Alcohol vs Health
        lab = pd.read_csv(RESULTS / study / "00_manifest/group_labels_reprocess_4603.tsv", sep="\t", dtype=str)
        lab["ETHA_grams_per_day"] = lab.M1_original_group_field.str.extract(r"=([-+]?\d*\.?\d+)")[0]
        mp_ = pd.DataFrame({"Project": study, "Analysis dataset ID": study, "Run": lab.run_accessions,
                            "Pooled plan group": lab.pooled_plan_label, "Within-study original group": lab.within_study_group,
                            "Within-study group basis": lab.within_study_group_basis, "Clean group": lab.within_study_group,
                            "ETHA_grams_per_day": lab.ETHA_grams_per_day, "Sample type": lab.body,
                            "Include": lab.in_within_study_comparison})
        map_name = f"{study}__reprocess_4603_sample_map.csv"
        mp_.to_csv(cfgdir / map_name, index=False)
        pm = json.loads(proj_manifest.read_text())
        mf = cfgdir / "analysis_manifest_reprocess_4603.json"
        cur = json.loads(mf.read_text()) if mf.exists() else pm
        base = next((e for e in pm["entries"] if e.get("analysis_dataset_id") == study), {})
        entry = dict(base)
        entry.update({"source_project": study, "analysis_dataset_id": study, "map_file": map_name, "map_filter_col": "Analysis dataset ID",
                      "map_filter_value": study, "group_col": "Clean group", "include_col": "Include", "include_values": ["Yes"],
                      "analysis_mode": "comparison", "reference_group": "Health", "group_resolver": "map_file",
                      "primary_group_col": "Primary_group", "id_column_candidates": ["Run"], "min_group_size": 3,
                      "run_qc": True, "run_descriptive_diversity": True, "run_comparative_diversity": True, "run_pairwise": True,
                      "run_alcohol_regression": True, "run_within_cohort_association": False, "run_other_association": True,
                      "planned_contrasts_text": "Alcohol (ETHA_GRAMS_PER_DAY>0) vs Health (=0)",
                      "notes": "reprocess_4603: within-study Alcohol vs Health from per-sample ETHA_GRAMS_PER_DAY (user decision 2026-11-06)"})
        cur["entries"] = [e for e in cur["entries"] if e.get("analysis_dataset_id") != study] + [entry]
        mf.write_text(json.dumps(cur, indent=1))
        archive_analysis()
        rc2 = run_02(mf)
        ls = level_status()
        finish("success" if ls.get("Genus") == "done" else "partial",
               f"within-study Alcohol vs Health re-analysis (ETHA>0 vs 0: {lab.within_study_group.value_counts().to_dict()}); levels={ls}; 02B exit={rc2}")
    # reuse check: every roster run must be a sample in the existing analysis
    runs = sorted({r for x in roster.run_accessions.dropna() for r in x.split(";")})
    mp = RESULTS / study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
    if mp.exists():
        runs = sorted({r for x in pd.read_csv(mp, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r})
    subsets = [study] + [d.name for d in (A3 / "01_results").glob(f"{study}_*") if d.is_dir()]
    if roster.body.nunique() > 1 and len(subsets) > 1:
        subsets = subsets[1:]  # gut/oral must be analysed separately; ignore the mixed parent dataset
    seen, detail = set(), {}
    for ds in subsets:
        f = A3 / "01_results" / ds / "Genus/tables" / f"STEP00_INPUT__{ds}__Genus__filtered_count_table.tsv"
        if f.exists():
            cols = set(pd.read_csv(f, sep="\t", nrows=0).columns)
            hit = cols & set(runs)
            seen |= hit
            detail[ds] = len(hit)
    miss = sorted(set(runs) - seen)
    rep = {"study": study, "roster_runs": len(runs), "covered": len(seen), "missing": miss[:50], "by_dataset": detail,
           "levels": level_status()}
    (RUN_DIR / "audit/analysis_reuse").mkdir(parents=True, exist_ok=True)
    (RUN_DIR / "audit/analysis_reuse" / f"{study}.json").write_text(json.dumps(rep, indent=1))
    if not seen:
        print(f"REASON\tanalysis\tno existing analysis covers roster runs; {rep}"); sys.exit(1)
    # complete missing routine outputs of the existing pipeline (02B interaction) without touching other files
    for ds in subsets:
        gd = A3 / "01_results" / ds / "Genus/tables"
        if gd.exists() and not any(gd.glob("STEP03_PAIRWISE_METADATA_INTERACTION__*")):
            rc = run([sys.executable, SCRIPTS / "analysis/02B_pairwise_metadata_interaction_regression.py", "--analysis-root", A3, "--dataset", ds])
            detail[f"{ds}_02B_exit"] = rc
    st = "reused" if not miss else "partial"
    if miss and study == "PRJNA529415":
        detail["note"] = ("missing roster runs are 'Unresolved' in the curated within-study map "
                          "(special_dataset_sample_group_map.csv, Include=No); adding them needs a within-study grouping decision")
    note = " (multi-region policy unresolved: provisional)" if study == "PRJNA634528" else ""
    finish(st, f"existing Analysis_v3 results cover {len(seen)}/{len(runs)} roster runs; by dataset {detail}{note}")

# ------------------------------------------------------------------ shotgun
mrg = [v for k, v in deps.items() if k.startswith("study_merge:")]
if not mrg or mrg[0]["status"] not in ("success", "partial"):
    st = mrg[0]["status"] if mrg else "missing"
    if st == "blocked":
        block(f"study merge blocked: {str(mrg[0]['reason'])[:200]}")
    finish("failed", f"study merge not available ({st})")
exp = RESULTS / study / "04_export"
status = pd.read_csv(RESULTS / study / "00_manifest/specimen_status.tsv", sep="\t", dtype=str)
ok_ids = set(status[status.preprocessing_status == "success"].sample_id)

# 1. standardized per-rank tables (taxon name keyed; duplicate names disambiguated by taxid)
archive_analysis()
sdir = A3 / "00_standardized_inputs" / study / "taxonomy_tables"
sdir.mkdir(parents=True, exist_ok=True)
for L, stem in LEVELS.items():
    ft = pd.read_csv(exp / f"{stem}feature-table.tsv", sep="\t", index_col=0)
    tx = pd.read_csv(RESULTS / study / "05_taxonomy" / (f"{stem}taxonomy.tsv" if stem else "taxonomy.tsv"), sep="\t", index_col=0)
    name = tx.loc[ft.index, "Taxon"].astype(str).str.split(";").str[-1].str.replace(r"^[a-z]__", "", regex=True)
    dup = name.duplicated(keep=False)
    name[dup] = name[dup] + "__" + ft.index[dup].str.replace("taxid_", "taxid")
    ft.index = name.values
    ft.index.name = "FeatureID"
    ft.to_csv(sdir / f"{L}.tsv", sep="\t")
(A3 / "00_standardized_inputs" / study / "INPUT_DISCOVERY.json").write_text(json.dumps(
    {"dataset": study, "source": "reprocess_4603 shotgun Bracken per-rank estimates", "export_dir": str(exp),
     "specimens": len(ok_ids), "generated": now()}, indent=1))

# 2. sample map + manifest entry
ena = pd.read_csv(RUN_DIR / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str)
man = pd.read_csv(RUN_DIR / "inputs/current_run_manifest.tsv", sep="\t", dtype=str).merge(ena, on="run_accession")
first_acc = man.drop_duplicates("sample_id").set_index("sample_id").sample_accession.to_dict()
labf = RESULTS / study / "00_manifest/group_labels_reprocess_4603.tsv"
labels = pd.read_csv(labf, sep="\t", dtype=str).set_index("sample_id").to_dict("index") if labf.exists() else {}
rows = []
special = pd.read_csv(SCRIPTS / "analysis/special_dataset_sample_group_map.csv", dtype=str, encoding="utf-8-sig")
for r in roster.itertuples():
    if r.sample_id not in ok_ids:
        continue
    bs = r.BioSample if isinstance(r.BioSample, str) and r.BioSample else first_acc.get(r.sample_id)
    lb = labels.get(r.sample_id, {})
    row = {"Project": study, "Analysis dataset ID": study, "Run": r.sample_id, "BioSample": bs,
           "Run accessions": r.run_accessions, "Sample type": r.body, "Pooled plan group": r.group,
           "Within-study original group": lb.get("within_study_group"), "Within-study group basis": lb.get("within_study_group_basis"),
           "In within-study comparison": lb.get("in_within_study_comparison"),
           "Clean group": lb.get("within_study_group") or r.group, "Include": "Yes"}
    if study == "PRJNA613834":
        m = special[(special["Analysis dataset ID"] == study) & (special.Run.isin(str(r.run_accessions).split(";")))]
        if len(m):
            row.update({"Clean group": m["Clean group"].iloc[0], "Raw group": m["Raw group"].iloc[0],
                        "Participant ID": m["Participant ID"].iloc[0], "Stratum/timepoint": m["Stratum/timepoint"].iloc[0]})
    rows.append(row)
mapdf = pd.DataFrame(rows)
attr_f = RUN_DIR / "audit/biosample_attributes" / f"{study}.tsv"
if attr_f.exists():  # repository BioSample attributes (age/sex/BMI ...) when available
    attr = pd.read_csv(attr_f, sep="\t", dtype=str)
    mapdf = mapdf.merge(attr, on="BioSample", how="left")
# frozen M1 sample master covariates (recorded values only; NA stays NA)
mst_f = RUN_DIR / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources/sample_master_4603.tsv.gz"
if mst_f.exists() and len(mapdf):
    cmap = {"legacy_original__age": "Age", "legacy_original__sex": "Sex", "legacy_original__BMI": "BMI",
            "legacy_original__smoking": "Smoking", "legacy_original__antibiotics": "Antibiotics",
            "legacy_original__ethnicity": "Ethnicity", "confirmed_subject_ids": "Subject_M1", "visit": "Visit_M1"}
    ms = pd.read_csv(mst_f, sep="\t", dtype=str, usecols=["sample_id"] + list(cmap))
    ms = ms[ms.sample_id.isin(mapdf.Run)].rename(columns=cmap).rename(columns={"sample_id": "Run"})
    ms = ms[[c for c in ms.columns if c == "Run" or ms[c].notna().any()]]
    mapdf = mapdf.merge(ms, on="Run", how="left")
# healthy-reference covariates (curatedMetagenomicData-style metadata frozen in M1)
ref_f = RUN_DIR / "inputs/M1/Alcohol_Independent_Comparisons_M1/provenance/evidence_sources/frozen_evidence/new_reference_metadata_full.tsv"
if ref_f.exists() and len(mapdf):
    rcols = {"age": "Age", "gender": "Sex", "BMI": "BMI", "smoker": "Smoking", "antibiotics_current_use": "Antibiotics",
             "country": "Country", "subject_id": "Subject_M1"}
    rf = pd.read_csv(ref_f, sep="\t", dtype=str, usecols=["sample_id"] + list(rcols)).rename(columns=rcols).rename(columns={"sample_id": "Run"})
    rf = rf[rf.Run.isin(mapdf.Run)]
    if len(rf):
        for c in rf.columns:
            if c == "Run":
                continue
            if c in mapdf.columns:
                mapdf[c] = mapdf[c].fillna(mapdf.Run.map(rf.set_index("Run")[c]))
            else:
                mapdf = mapdf.merge(rf[["Run", c]], on="Run", how="left")
long_f = RUN_DIR / "audit/biosample_attributes" / f"{study}_long.tsv"
if long_f.exists():
    Lg = pd.read_csv(long_f, sep="\t", dtype=str)
    skip = r"(date|lat_lon|accession|ena-|insdc|submission|biosamplemodel|sample.?name|alias|title|description|organism|host$|env_|geo_loc|checklist|broker|center|external|submitter|alternate|strain|isolate|collected_by|source_material)"
    Lg = Lg[~Lg.attribute.fillna("").str.lower().str.contains(skip)]
    W = Lg.pivot_table(index="BioSample", columns="attribute", values="value", aggfunc="first")
    keep = [c for c in W.columns if 2 <= W[c].nunique() <= 10 and W[c].notna().mean() >= 0.8 and c not in mapdf.columns]
    if keep:
        mapdf = mapdf.merge(W[keep].add_prefix("Repository_").reset_index(), on="BioSample", how="left")
map_name = f"{study}__reprocess_4603_sample_map.csv"
mapdf.to_csv(cfgdir / map_name, index=False)
elig = mapdf[mapdf["In within-study comparison"] == "Yes"]
g = elig["Clean group"].value_counts() if len(elig) else mapdf["Clean group"].value_counts()
if study == "PRJNA613834":
    mode, ref = "comparison", "Control"
elif len(elig) and (g >= 3).sum() >= 2:
    mode, ref = "comparison", ("Health" if "Health" in g.index else g.index[-1])
elif set(mapdf["Pooled plan group"]) == {"Alcohol"}:
    mode, ref = "single_cohort", ""
else:
    mode, ref = "other_association_only", ""
pm = json.loads(proj_manifest.read_text())
mf = cfgdir / "analysis_manifest_reprocess_4603.json"
cur = json.loads(mf.read_text()) if mf.exists() else pm
base = next((e for e in pm["entries"] if e.get("analysis_dataset_id") == study), None)
entry = dict(base) if base else {
    "source_project": study, "analysis_dataset_id": study, "decision_status": "reprocess_4603_plan_grouping",
    "study_title": study, "host_data_type": "Human", "primary_group_description": "Pooled-plan group (Alcohol/Health)",
    "expected_group_levels": "; ".join(f"{k} (n={v})" for k, v in g.items()), "planned_contrasts_text": "Alcohol vs Health" if mode == "comparison" else "",
    "group_resolver": "map_file", "primary_group_col": "Primary_group", "group_column_candidates": [], "value_map": {}, "regex_rules": [],
    "id_column_candidates": ["Run", "BioSample"], "min_group_size": 3}
entry.update({"map_file": map_name, "map_filter_col": "Analysis dataset ID", "map_filter_value": study, "group_col": "Clean group",
              "include_col": "Include", "include_values": ["Yes"], "analysis_mode": mode, "reference_group": ref,
              "run_qc": True, "run_descriptive_diversity": True, "run_comparative_diversity": mode == "comparison",
              "run_pairwise": mode == "comparison", "run_alcohol_regression": mode == "comparison",
              "run_within_cohort_association": mode == "single_cohort", "run_other_association": True,
              "notes": (entry.get("notes", "") + f" | reprocess_4603: specimen-level IDs; mode={mode}").strip(" |")})
if study == "PRJNA613834":
    entry["repeated_col"] = "Participant ID"; entry["strata_col"] = "Stratum/timepoint"
elif "Subject_M1" in mapdf and mapdf["Subject_M1"].notna().any() and mapdf["Subject_M1"].dropna().duplicated().any():
    entry["repeated_col"] = "Subject_M1"
    if "Visit_M1" in mapdf and mapdf["Visit_M1"].notna().any():
        entry["strata_col"] = "Visit_M1"
elif "Subject" in mapdf and mapdf["Subject"].notna().any() and mapdf["Subject"].duplicated().any():
    entry["repeated_col"] = "Subject"  # repeated visits of one participant (cluster-robust SE in existing code)
    if "Timepoint" in mapdf and mapdf["Timepoint"].notna().any():
        entry["strata_col"] = "Timepoint"
cur["entries"] = [e for e in cur["entries"] if e.get("analysis_dataset_id") != study] + [entry]
mf.write_text(json.dumps(cur, indent=1))
log(f"mode={mode} groups={g.to_dict()}")

rc2 = run_02(mf)
ls = level_status()
(RUN_DIR / "audit/analysis_reuse").mkdir(parents=True, exist_ok=True)
(RUN_DIR / "audit/analysis_reuse" / f"{study}.json").write_text(json.dumps({"study": study, "mode": mode, "groups": g.to_dict(),
                                                                             "levels": ls, "02B_exit": rc2}, indent=1))
done = sum(v == "done" for v in ls.values())
finish("success" if ls.get("Genus") == "done" and ls.get("Family") == "done" else "partial",
       f"mode={mode}; groups={g.to_dict()}; levels={ls}; 02B exit={rc2}")
