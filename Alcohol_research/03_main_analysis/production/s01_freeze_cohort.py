#!/usr/bin/env python3
"""Step 1: freeze inputs, build sample master, comparison definitions/membership, double-arm tables, cohort flow.

Formal input (user 2026-11-16): Results/COHORT_MERGED_20261116 (MD5SUMS.txt verified, read-only).
Writes inputs/*.tsv, reports/cohort_flow_zh.md, status/step1_done.json. The analysis plan (config/analysis_plan.yaml)
is written separately before any outcome-related statistic is computed.
"""
import hashlib, json, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RR = Path(__file__).resolve().parents[1]
MERGED = Path("${ALCOHOL_ROOT}/Results/COHORT_MERGED_20261116")
CM = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge")
INP = RR / "inputs"; REP = RR / "reports"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- freeze
r = subprocess.run(["md5sum", "-c", "--quiet", "MD5SUMS.txt"], cwd=MERGED, capture_output=True, text=True)
assert r.returncode == 0, r.stdout + r.stderr
log = json.loads((MERGED / "MERGE_LOG.json").read_text())
rows = []
for t in log["tables"]:
    for rel in (t["table"], t["tss_table"]):
        p = MERGED / rel
        rows.append(dict(path=str(p), kind=t["kind"], n_features=t["n_features"], n_samples=t["n_samples"], sha256=sha256(p),
                         units=("counts" if t.get("integer_counts") else "native") if rel == t["table"] else "TSS", note=t.get("note", "")))
for rel in ("metadata/cohort_metadata_final.tsv", "metadata/cohort_metadata_final_COLUMNS_zh.md", "metadata/MERGE_SPEC_zh.md", "README_zh.md",
            "metadata/merge_id_map_16S.tsv", "crosswalk/genus_crosswalk.tsv", "crosswalk/phylum_crosswalk.tsv", "MD5SUMS.txt"):
    rows.append(dict(path=str(MERGED / rel), kind="metadata_or_doc", sha256=sha256(MERGED / rel)))
man = pd.DataFrame(rows); man.to_csv(INP / "input_manifest.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- sample master
m = pd.read_csv(MERGED / "metadata/cohort_metadata_final.tsv", sep="\t", dtype=str)
m["stratum"] = m.body + "_" + m.assay
m["unit_id"] = m.subject_id.where(m.subject_id.notna() & (m.subject_id != ""), m.sample_id)   # independence unit
m["unit_id_basis"] = m.subject_id_status.fillna("missing").where(m.subject_id.notna(), "sample_id_fallback")
si = pd.read_csv(MERGED / "metadata/sample_index.tsv", sep="\t", dtype=str).set_index("sample_id")
m["merged_tables"] = m.sample_id.map(si.tables)
m.to_csv(INP / "sample_master.tsv", sep="\t", index=False)
idm = pd.read_csv(MERGED / "metadata/merge_id_map_16S.tsv", sep="\t", dtype=str)
cw = m[["sample_id", "Study", "stratum", "unit_id", "unit_id_basis", "subject_id", "subject_id_status"]].merge(
    idm.groupby("sample_id").run.apply(";".join).rename("runs_16S"), on="sample_id", how="left")
cw.to_csv(INP / "specimen_run_subject_crosswalk.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- module availability (per sample)
mods = {"genus_16S_v6": "16S_v6/taxonomy", "genus_16S_v5": "16S_v5/taxonomy", "picrust2_v6": "16S_v6/function_picrust2",
        "bracken": "gut_shotgun/bracken", "humann": "gut_shotgun/humann", "metaphlan4": "gut_shotgun/metaphlan4"}
ma = m[["sample_id", "stratum", "route"]].copy()
for k, pat in mods.items():
    ma[k] = m.merged_tables.fillna("").str.contains(pat, regex=False).map({True: "yes", False: "no"})
ma["faprotax"] = "not_available_tool_not_installed"; ma["micom"] = "not_available_no_completed_run_in_frozen_input"
ma.to_csv(INP / "module_availability.tsv", sep="\t", index=False)
src = pd.DataFrame([dict(source="COHORT_MERGED_20261116", role="sole formal input (frozen, MD5 verified)", path=str(MERGED)),
                    dict(source="AREK_VUE/AREK_data", role="historical reference only, not an input", path="${ALCOHOL_ROOT}/AREK_VUE/AREK_data"),
                    dict(source="Analysis_v3/01_results", role="historical within-study results only, not an input", path="${ALCOHOL_ROOT}/Analysis_v3/01_results")])
src.to_csv(INP / "source_inventory.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- comparisons
ALD = {"ALD_full_spectrum", "alcoholic_cirrhosis", "alcoholic_hepatitis", "alcoholic_hepatitis_severe", "alcoholic_fatty_liver", "ALD_unspecified"}
main = m[m.in_main_comparison == "yes"]
ctrl = main.merged_group.isin(["Health", "Health_cohort_control"])
alc = main.merged_group == "Alcohol"
ph = main.alcohol_phenotype.fillna("")
COMP = [
    ("alcohol_vs_health", "Alcohol vs Health (oral: Health_cohort_control); approved broad clinical/reported alcohol-related status", alc, ctrl, "primary"),
    ("AUD_vs_health", "AUD (alcohol_phenotype=AUD) vs Health", alc & (ph == "AUD"), ctrl, "secondary"),
    ("ALD_vs_health", "ALD (alcohol_phenotype in ALD set) vs Health", alc & ph.isin(ALD), ctrl, "secondary"),
    ("AUD_or_ALD_vs_health", "AUD or ALD vs Health", alc & (ph.isin(ALD) | (ph == "AUD")), ctrl, "supplementary"),
    ("cirrhosis_vs_fatty_liver_ALD", "alcoholic cirrhosis vs alcoholic fatty liver (only phenotype that is non-cirrhotic by definition)",
     alc & (ph == "alcoholic_cirrhosis"), alc & (ph == "alcoholic_fatty_liver"), "supplementary"),
]
NOT_COMPARABLE = [
    ("ALD_vs_nonALD", "no reference group with documented absence of ALD in cohort_metadata_final.tsv (AUD without reported ALD is not ALD-negative; Health is not a non-ALD alcohol reference)"),
    ("cirrhosis_vs_noncirrhotic_ALD_incl_hepatitis", "alcoholic hepatitis / ALD_full_spectrum / ALD_unspecified have no per-sample cirrhosis status; only fatty liver is non-cirrhotic by definition (used above)"),
    ("strict_nondrinker_or_dose_trend", "no drinking amount with units/time window in cohort_metadata_final.tsv (alcohol_intensity is categorical; drinking_history not assessed)"),
    ("AGP", "AGP not in this cohort"),
]
defs, mem, arms = [], [], []
for cid, desc, case, ref, tier in COMP:
    for st in ["gut_16S", "gut_shotgun", "oral_16S"]:
        s = main[(main.stratum == st) & (case | ref)].copy()
        s["Case"] = case[s.index].astype(int)
        t = s.groupby(["Study", "Case"]).agg(n_samples=("sample_id", "size"), n_units=("unit_id", "nunique")).reset_index()
        piv = t.pivot(index="Study", columns="Case", values="n_units").reindex(columns=[0, 1]).fillna(0).astype(int)
        pivs = t.pivot(index="Study", columns="Case", values="n_samples").reindex(columns=[0, 1]).fillna(0).astype(int)
        da = piv[(piv[0] > 0) & (piv[1] > 0)]
        for study in piv.index:
            arms.append(dict(comparison=cid, stratum=st, Study=study, ref_samples=pivs.loc[study, 0], case_samples=pivs.loc[study, 1],
                             ref_units=piv.loc[study, 0], case_units=piv.loc[study, 1], double_arm=study in da.index))
        n_case_u, n_ref_u = s[s.Case == 1].unit_id.nunique(), s[s.Case == 0].unit_id.nunique()
        estimable = len(da) >= 1 and n_case_u >= 5 and n_ref_u >= 5
        defs.append(dict(comparison=cid, tier=tier, stratum=st, description=desc, n_case=int((s.Case == 1).sum()), n_ref=int((s.Case == 0).sum()),
                         n_case_units=n_case_u, n_ref_units=n_ref_u, n_studies=s.Study.nunique(), n_double_arm_studies=len(da),
                         double_arm_studies=";".join(da.index), single_arm_studies=";".join(sorted(set(piv.index) - set(da.index))),
                         samples_in_double_arm=int(s[s.Study.isin(da.index)].shape[0]),
                         M1_status="estimable" if estimable else ("not_estimable: no double-arm study" if len(da) == 0 else "not_estimable: <5 units in an arm"),
                         reference_label="Health_cohort_control" if st == "oral_16S" and cid != "cirrhosis_vs_fatty_liver_ALD" else ("alcoholic_fatty_liver" if cid.startswith("cirrhosis") else "Health")))
        if len(s):
            mem.append(s.assign(comparison=cid)[["comparison", "stratum", "sample_id", "Study", "unit_id", "Case", "merged_group", "alcohol_phenotype", "health_evidence_tier"]])
for cid, why in NOT_COMPARABLE:
    defs.append(dict(comparison=cid, tier="not_comparable", stratum="all", description=why, M1_status="not_comparable"))
D = pd.DataFrame(defs); D.to_csv(INP / "comparison_definitions.tsv", sep="\t", index=False)
M = pd.concat(mem); M.to_csv(INP / "comparison_membership.tsv", sep="\t", index=False)
A = pd.DataFrame(arms); A.to_csv(INP / "double_arm_studies.tsv", sep="\t", index=False)

# membership changes vs previous approved draft (in_main_comparison)
dr = pd.read_csv(CM / "cohort_metadata_draft.tsv", sep="\t", dtype=str).set_index("sample_id")
chg = m.set_index("sample_id")[["Study", "merged_group", "in_main_comparison", "in_main_comparison_reason"]].join(dr[["in_main_comparison"]].rename(columns={"in_main_comparison": "draft_in_main_comparison"}))
chg = chg[chg.in_main_comparison != chg.draft_in_main_comparison.replace({"yes": "yes"})]
chg = chg[~((chg.draft_in_main_comparison != "yes") & (chg.in_main_comparison == "no"))]
chg.reset_index().to_csv(INP / "membership_changes_vs_previous.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- cohort flow report
u = m[m.route == "unified"]
L = ["# Cohort flow and comparison definitions (step 1)", "", f"Input: `{MERGED}` (MD5SUMS verified, frozen read-only). Generated by `code/s01_freeze_cohort.py`, {datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC.", "",
     "## 1. Cohort flow", "", "| Step | Samples |", "|---|---|", f"| Roster | {len(m)} |", f"| Unified route (2 author-table-only studies excluded) | {len(u)} |",
     f"| Unified route with taxonomy available | {(u.unified_taxonomy_available == 'yes').sum()} |", f"| Main analysis (in_main_comparison=yes) | {(m.in_main_comparison == 'yes').sum()} |", "",
     "Unified-route samples outside the main analysis, by reason:", ""]
for k, v in u[u.in_main_comparison != "yes"].in_main_comparison_reason.value_counts().items():
    L.append(f"- {k}: {v}")
L += ["", "## 2. Samples and double-arm studies per comparison and stratum", "", "| Comparison | Stratum | Case samples (independent units) | Reference samples (independent units) | Studies | Double-arm studies | Double-arm study list | M1 |", "|---|---|---|---|---|---|---|---|"]
for r in D[D.tier != "not_comparable"].itertuples():
    if r.n_case + r.n_ref == 0:
        continue
    L.append(f"| {r.comparison} | {r.stratum} | {r.n_case} ({r.n_case_units}) | {r.n_ref} ({r.n_ref_units}) | {r.n_studies} | {r.n_double_arm_studies} | {r.double_arm_studies or '—'} | {r.M1_status} |")
L += ["", "## 3. Samples per arm in each study (primary comparison alcohol_vs_health)", "", "| Stratum | Study | Reference | Case | Double-arm |", "|---|---|---|---|---|"]
for r in A[A.comparison == "alcohol_vs_health"].itertuples():
    L.append(f"| {r.stratum} | {r.Study} | {r.ref_samples} | {r.case_samples} | {'yes' if r.double_arm else 'no (single arm)'} |")
L += ["", "Single-arm studies are absorbed by the study fixed effect in M1 (CLR ~ Case + Study) and carry no between-group information; the group effect is identified by double-arm studies only.", "", "## 4. Comparisons that cannot be made", ""]
for cid, why in NOT_COMPARABLE:
    L.append(f"- **{cid}**: {why}")
L += ["- **M2 / clinical interactions / within-case clinical associations**: cohort_metadata_final.tsv has no age, sex, BMI, smoking or laboratory fields; by the data-entry rule they are not imported from other sources, so all are not estimable.",
      "", "## 5. Independent units", "", "Independent unit = subject_id; sample_id is used when subject_id is missing (independence cannot be confirmed; flagged in unit_id_basis).",
      f"Subjects with several samples in the main analysis:" + "; ".join(f"{st} {int((g.unit_id.value_counts() > 1).sum())} subjects" for st, g in main.groupby("stratum")), ""]
(REP / "cohort_flow_zh.md").write_text("\n".join(L))
(RR / "status/step1_done.json").write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "merged_md5_ok": True}, indent=1))
print(D[D.tier != "not_comparable"][["comparison", "stratum", "n_case", "n_ref", "n_case_units", "n_ref_units", "n_double_arm_studies", "double_arm_studies", "M1_status"]].to_string(index=False))
print("membership changes vs draft:", len(chg))
