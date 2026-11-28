#!/usr/bin/env python3
"""B1-B3 (user 2026-11-15): formal merge metadata audit/cohort_merge/cohort_metadata_final.tsv (the draft is kept).

B1  draft columns + the 14 columns required by MERGE_PLAN section 5: platform, instrument_model, library_layout,
    16S_region, region_used, within_study_group, in_within_study_comparison, n_runs_total, n_runs_used,
    excluded_runs, reads_raw, reads_qc, reads_dehost, reads_subsampled; qc_flag = union of every sample-level flag
    (draft, status table, specimen_qc_flags, low Kraken classification, short reads, constant quality, external
    tables, partial run use) plus the B3 depth flags.
B2  route (unified / external_author_table / external_asv_table_only), unified_taxonomy_available,
    unified_function_available; in_main_comparison = group eligibility (draft 'yes') AND unified route AND data
    available (taxonomy for in_main_comparison, function for in_main_comparison_function); reasons recorded.
B3  shotgun: all kept, reads_dehost < 5,000,000 -> low_depth_shotgun. 16S (v6 table after run selection):
    < 1,000 reads -> excluded from the main analysis (excluded_low_depth_16S, reason recorded); 1,000-5,000 ->
    low_depth_16S; PRJDB4064 keeps the approved handling (all kept, low_depth_16S, sensitivity exclusion candidate).
16S function availability: v6 PICRUSt2 output when present (A2), otherwise the v5 output (function_source says
which; final values after the v6 rerun).
Usage: build_cohort_metadata_final.py
"""
import json
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); AN = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
RUN = R / "RUN_Alcohol_4603_Server_20261106"; CM = RUN / "audit/cohort_merge"
EXTERNAL = {"PMC12255058": "external_asv_table_only", "PRJEB18041": "external_author_table"}
LOW_SHOT, EXCL_16S, LOW_16S = 5_000_000, 1_000, 5_000

d = pd.read_csv(CM / "cohort_metadata_draft.tsv", sep="\t", dtype=str)
st = pd.read_csv(RUN / "status/SAMPLE_STATUS_LATEST.tsv", sep="\t", dtype=str).set_index("sample_id")
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str).set_index("sample_id")
assert len(d) == 4603 and set(d.sample_id) == set(st.index) == set(plan.index)

# ---- run lists actually used
used = {}
for f in R.glob("*/00_manifest/specimen_info/*.json"):
    j = json.loads(f.read_text()); used[j["sample_id"]] = j["runs"]
idm = pd.read_csv(CM / "merge_id_map_16S.tsv", sep="\t", dtype=str)
for sid, g in idm.groupby("sample_id"):
    used[sid] = [r for r, inv6 in zip(g.run, g.run_in_v6) if inv6 == "True"] or list(g.run)
ena = pd.concat([pd.read_csv(RUN / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str),
                 pd.read_csv(RUN / "audit/B01/ena_run_metadata_b01.tsv", sep="\t", dtype=str)]).drop_duplicates("run_accession").set_index("run_accession")


def ena_field(sid, col):
    runs = used.get(sid) or [r for r in str(plan.loc[sid, "run_accessions"]).split(";") if r and r != "nan"]
    v = sorted({ena.loc[r, col] for r in runs if r in ena.index and pd.notna(ena.loc[r, col])})
    return ";".join(v) if v else ("not_available_external_table" if plan.loc[sid, "Study"] in EXTERNAL and not runs else "NA")


# ---- 16S region
v6p = json.loads((Path("${ALCOHOL_ROOT}/Scripts/reprocess_4603/v6_16s/v6_study_params.json")).read_text())


def region16(sid, study, ru):
    if plan.loc[sid, "assay"] != "16S":
        return "not_applicable"
    if study == "PMC12255058":
        return "not_reported_in_author_table"
    k = f"{study}_{ru}" if study in ("PRJNA575744", "PRJNA634528") and ru else study
    return (v6p.get(k) or {}).get("region", "NA")


# ---- within-study groups (per-study files are the latest; central file for the rest; B01 derived)
wg = pd.read_csv(RUN / "audit/group_labels/ALL_group_labels.tsv", sep="\t", dtype=str).set_index("sample_id")
for f in R.glob("*/00_manifest/group_labels_reprocess_4603.tsv"):
    g = pd.read_csv(f, sep="\t", dtype=str).set_index("sample_id")
    wg = pd.concat([wg[~wg.index.isin(g.index)], g[[c for c in wg.columns if c in g.columns]]])
b01 = plan[~plan.index.isin(wg.index)]
for study, g in b01.groupby("Study"):
    two = {"Alcohol", "Health"} <= set(g.group)
    for sid, r in g.iterrows():
        wg.loc[sid, ["Study", "within_study_group", "within_study_group_basis", "in_within_study_comparison"]] = [
            study, r.group, "derived from the roster group (B01 study without a curated within-study map)", "Yes" if two else "No"]

# ---- QC flag sources
sq = pd.read_csv(RUN / "audit/specimen_qc_flags.tsv", sep="\t", dtype=str).set_index("sample_id")
lk = pd.read_csv(RUN / "audit/low_kraken_classification.tsv", sep="\t", dtype=str).set_index("sample_id")
r16 = pd.read_csv(CM / "reads_16S_by_sample.tsv", sep="\t", dtype={"sample_id": str}).set_index("sample_id")
# Codex review 2026-11-16: reads_qc of the 11 PRJNA867698 V3V4_fwd samples comes from the forward-subset v6 QC
# (Results/PRJNA867698_fwd/16S_v6/02_qc/per_sample_stats.tsv, final_reads = reads passing primer/maxEE/orientation),
# not from the status table (0 there: the reverse-orientation v6 run discarded them).
_fq = pd.read_csv(R / "PRJNA867698_fwd/16S_v6/02_qc/per_sample_stats.tsv", sep="\t", dtype={"sample_id": str}).set_index("sample_id")
QC_FWD = {}
for sid, g in idm[idm.subregion_16S == "V3V4_fwd"].groupby("sample_id"):
    assert all(r in _fq.index for r in g.run), sid
    QC_FWD[sid] = int(_fq.loc[list(g.run), "final_reads"].astype(int).sum())
assert len(QC_FWD) == 11, len(QC_FWD)

# ---- availability
tax_cols, fun_cols, fun_src, _pcols = set(), set(), {}, {}
for s in plan[plan.assay == "shotgun"].Study.unique():
    f = R / s / "04_export/genus-feature-table.tsv"
    if f.exists():
        t = pd.read_csv(f, sep="\t", index_col=0)
        tax_cols |= set(t.columns[t.sum() > 0])
    f = R / s / f"06_humann/merged/{s}_pathabundance_cpm_unstratified.tsv"
    if f.exists():
        fun_cols |= {c.rsplit("_Abundance", 1)[0] for c in open(f).readline().rstrip("\n").split("\t")[1:]}
for sid, g in idm.groupby("sample_id"):   # v6 PICRUSt2 (A2) first, v5 as fallback (function_source records which)
    for ver, dcol, suf in (("v6", "function_dataset_v6", "_16Sv6"), ("v5", "function_dataset_v5", "")):
        hit = False
        for fd in g[dcol].unique():
            f = AN / f"{fd}{suf}" / "Functional/external_tools/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz"
            if f.exists():
                if f not in _pcols:
                    _pcols[f] = set(pd.read_csv(f, sep="\t", nrows=0, index_col=0).columns)
                if set(g[g[dcol] == fd].run) & _pcols[f]:
                    hit = True
        if hit:
            fun_src[sid] = f"picrust2_{ver}"
            break

_sub = {sid: v for sid, v in idm.groupby("sample_id").subregion_16S.first().dropna().items() if str(v) not in ("", "nan")}
out = []
for r in d.itertuples(index=False):
    sid, study = r.sample_id, r.Study
    s = st.loc[sid]; assay = plan.loc[sid, "assay"]
    flags = []
    for src in (r.qc_flag, s.qc_flag, sq.loc[sid, "qc_flag"] if sid in sq.index else None):
        if isinstance(src, str) and src.strip():
            flags += [x.strip() for x in src.split(";") if x.strip()]
    if sid in lk.index and lk.loc[sid, "flagged"] == "yes":
        flags.append("low_kraken_classification")
    if str(r.short_read_flag) == "1":
        flags.append("short_read_flag")
    route = EXTERNAL.get(study, "unified")
    if route != "unified":
        flags.append(route)
    reads_v6 = r16.loc[sid, "reads_v6"] if sid in r16.index else None
    reads_v5 = r16.loc[sid, "reads_v5"] if sid in r16.index else None
    depth_excl = False
    if assay == "shotgun" and route == "unified":
        rd = pd.to_numeric(s.reads_dehost, errors="coerce")
        if pd.notna(rd) and rd < LOW_SHOT:
            flags.append("low_depth_shotgun")
    if assay == "16S" and route == "unified" and pd.notna(reads_v6):
        if study == "PRJDB4064":
            flags.append("low_depth_16S")
        elif reads_v6 < EXCL_16S:
            flags.append("excluded_low_depth_16S"); depth_excl = True
        elif reads_v6 < LOW_16S:
            flags.append("low_depth_16S")
    flags = list(dict.fromkeys(flags))
    if route != "unified":
        tax_ok = fun_ok = False
    elif assay == "shotgun":
        tax_ok, fun_ok = sid in tax_cols, sid in fun_cols
    else:
        tax_ok = pd.notna(reads_v6) and reads_v6 > 0
        fun_ok = sid in fun_src
    elig = r.in_main_comparison == "yes"

    def decide(ok, kind):
        if not elig:
            return "no", f"group: {r.in_main_comparison}"
        if route != "unified":
            return "no", f"route: {route}"
        if depth_excl:
            return "no", f"16S v6 reads {int(reads_v6)} < {EXCL_16S}"
        if not ok:
            why = {"taxonomy": "no unified taxonomy (" + ("v6: forward-orientation run excluded" if study == "PRJNA867698" and pd.isna(reads_v6) else "missing") + ")",
                   "function": "no unified function (" + ("read length < 70 nt, functional_not_applicable" if "short_read_flag" in flags else "missing") + ")"}[kind]
            return "no", why
        return "yes", ""
    imt, imt_r = decide(tax_ok, "taxonomy"); imf, imf_r = decide(fun_ok, "function")
    w = wg.loc[sid] if sid in wg.index else None
    row = r._asdict()
    row.update({
        "platform": ena_field(sid, "instrument_platform"), "instrument_model": ena_field(sid, "instrument_model"),
        "library_layout": ena_field(sid, "library_layout"), "16S_region": region16(sid, study, s.region_used if isinstance(s.region_used, str) else ""),
        "16S_subregion": (_sub.get(sid) or "whole_amplicon") if assay == "16S" else "not_applicable",
        "region_used": s.region_used if isinstance(s.region_used, str) else ("not_applicable" if assay == "shotgun" else ""),
        "within_study_group": w.within_study_group if w is not None else "NA",
        "in_within_study_comparison": w.in_within_study_comparison if w is not None else "NA",
        "n_runs_total": s.n_runs_total, "n_runs_used": s.n_runs_used, "excluded_runs": s.excluded_runs,
        "reads_raw": s.reads_raw, "reads_qc": QC_FWD.get(sid, s.reads_qc), "reads_dehost": s.reads_dehost, "reads_subsampled": s.reads_subsampled,
        "reads_16S_v6_final": int(reads_v6) if pd.notna(reads_v6) else "", "reads_16S_v5": int(reads_v5) if pd.notna(reads_v5) else "",
        "qc_flag": ";".join(flags), "route": route,
        "unified_taxonomy_available": "yes" if tax_ok else "no", "unified_function_available": "yes" if fun_ok else "no",
        "function_source": ("humann3.9_subsampled_10M" if assay == "shotgun" and fun_ok else fun_src.get(sid, "")),
        "group_eligible_main": r.in_main_comparison,
        "in_main_comparison": imt, "in_main_comparison_reason": imt_r,
        "in_main_comparison_function": imf, "in_main_comparison_function_reason": imf_r})
    out.append(row)
o = pd.DataFrame(out)
first = list(d.columns)
o = o[[c for c in first if c != "in_main_comparison"] + [c for c in o.columns if c not in first or c == "in_main_comparison"]]
o.to_csv(CM / "cohort_metadata_final.tsv", sep="\t", index=False)
print(f"written {CM / 'cohort_metadata_final.tsv'}: {o.shape}")
print(o.groupby(["assay", "route", "in_main_comparison"]).size().to_string())
print(o.qc_flag.str.split(";").explode().value_counts().to_string())
