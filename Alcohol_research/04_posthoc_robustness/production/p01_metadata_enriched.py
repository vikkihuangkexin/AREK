#!/usr/bin/env python3
import warnings; warnings.simplefilter("ignore", FutureWarning)
"""P01 (post-hoc): transfer per-sample clinical metadata from the old Biomni/AREK delivery to the 4,603 roster by exact
sample_id, keep source file / source column / raw value / unit, then fill gaps from BioSample attributes (exact-ID
records archived in the same delivery) and from curatedMetagenomicData fields (frozen copies in the same delivery).

Outputs (posthoc/metadata/):
  metadata_enriched.tsv            wide: <field>, <field>__raw, <field>__unit, <field>__source, <field>__n_sources, <field>__conflict
  metadata_enriched_long.tsv       one row per sample x field x source candidate (all candidates kept, chosen flagged)
  metadata_field_dictionary.tsv    field definitions, units, priority order, exclusions
  metadata_coverage_by_stratum_group.tsv  coverage per stratum x merged_group (all roster samples and in_main_comparison)
  fields_not_found.tsv             requested fields with no per-sample source
  legacy_sources/                  verbatim copies of the old source tables used (+ sha256)
Study-level averages (e.g. 'Average Age (Year)') are never used as per-sample values."""
import re, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib

OUT = plib.PH / "metadata"; OUT.mkdir(parents=True, exist_ok=True); plib.LEG.mkdir(parents=True, exist_ok=True)
MEMBERS = {
    "sample_master_4603.tsv.gz": "provenance/evidence_sources/sample_master_4603.tsv.gz",
    "phenotypes_4603.tsv.gz": "reproducibility/inputs/phenotypes_4603.tsv.gz",
    "comparison_membership_4603.tsv.gz": "reproducibility/inputs/comparison_membership_4603.tsv.gz",
    "metadata_4603.tsv.gz": "reproducibility/inputs/metadata_4603.tsv.gz",
    "exact_ID_raw_attributes.tsv.gz": "evidence_supplemented/exact_ID_raw_attributes.tsv.gz",
    "metadata_evidence_supplemented.tsv.gz": "evidence_supplemented/metadata_evidence_supplemented.tsv.gz",
    "comparison_definitions.tsv": "comparison_definitions.tsv",
}
zi, names = plib.biomni_members()
prov = []
for local, mem in MEMBERS.items():
    data = zi.read(plib.BIOMNI_ROOT + mem); (plib.LEG / local).write_bytes(data)
    prov.append(dict(local_copy=str(plib.LEG / local), origin=f"{plib.BIOMNI_ZIP}::{plib.BIOMNI_INNER}::{plib.BIOMNI_ROOT}{mem}", sha256=plib.sha256(plib.LEG / local)))
pd.DataFrame(prov).to_csv(plib.LEG / "SOURCES_sha256.tsv", sep="\t", index=False)

SM = pd.read_csv(plib.LEG / "sample_master_4603.tsv.gz", sep="\t", dtype=str, low_memory=False).set_index("sample_id")
RAW = pd.read_csv(plib.LEG / "exact_ID_raw_attributes.tsv.gz", sep="\t", dtype=str, low_memory=False)
MS = plib.master()
assert set(SM.index) == set(MS.index), "old and new rosters differ in sample_id"
SMF = "legacy:sample_master_4603.tsv.gz"; RAWF = "BioSample:exact_ID_raw_attributes.tsv.gz"
NA_TOK = {"", "na", "nan", "none", "missing", "not applicable", "not collected", "not provided", "unknown", "-", "n/a", "not_applicable"}


def num(lo, hi):
    def f(v):
        try:
            x = float(str(v).strip())
        except ValueError:
            return None
        return x if lo <= x <= hi else None
    return f


def sex(v):
    v = str(v).strip().lower()
    return {"male": "male", "m": "male", "man": "male", "female": "female", "f": "female", "woman": "female"}.get(v)


def smoke(v):
    v = str(v).strip().lower()
    return {"never": "never", "no": "never", "non-smoker": "never", "nonsmoker": "never", "current": "current", "yes": "ever", "ever": "ever",
            "former": "former", "ex-smoker": "former", "past": "former"}.get(v)


def ident(v):
    v = str(v).strip(); return v or None


# field -> (unit, standardiser, [(source_tier, source_file, column)] in priority order, note)
SPEC = {
    "age_years": ("years", num(0, 110), [
        ("workbook", SMF, "legacy_original__wb_original__Age"), ("workbook", SMF, "legacy_original__wb_Age"),
        ("repository", SMF, "repository_original__age"), ("repository", SMF, "repository_original__host_age"), ("repository", SMF, "repository_original__host age"),
        ("legacy_curated", SMF, "legacy_original__age"), ("legacy_curated", SMF, "legacy_original__server_original__Age"),
        ("curatedMetagenomicData", SMF, "age"), ("BioSample", RAWF, "host age|host_age|age"), ("HepatAlc_public", SMF, "HepatAlc_public__Age")],
        "per-sample only; study averages excluded; HepatAlc public age/sex were randomly perturbed by the authors (flag)"),
    "sex": ("male/female", sex, [
        ("workbook", SMF, "legacy_original__wb_original__Sex"), ("workbook", SMF, "legacy_original__wb_Sex"),
        ("repository", SMF, "repository_original__gender"), ("repository", SMF, "repository_original__host_sex"), ("repository", SMF, "repository_original__hostgender"),
        ("repository", SMF, "repository_original__Sex"), ("legacy_curated", SMF, "legacy_original__sex"),
        ("curatedMetagenomicData", SMF, "gender"), ("BioSample", RAWF, "hostgender|host_sex|gender|sex|Sex"), ("HepatAlc_public", SMF, "HepatAlc_public__Sexe")], ""),
    "BMI": ("kg/m2", num(10, 80), [
        ("workbook", SMF, "legacy_original__wb_original__BMI (kg/m2)"), ("workbook", SMF, "legacy_original__wb_BMI (kg/m2)"),
        ("repository", SMF, "repository_original__BMI"), ("repository", SMF, "repository_original__host_BMI"), ("repository", SMF, "repository_original__host BMI"),
        ("legacy_curated", SMF, "legacy_original__BMI"), ("curatedMetagenomicData", SMF, "BMI"),
        ("BioSample", RAWF, "host BMI|host_BMI|host_body_mass_index|BMI"), ("HepatAlc_public", SMF, "HepatAlc_public__BMI")], "study averages excluded"),
    "smoking": ("never/former/current/ever", smoke, [
        ("workbook", SMF, "legacy_original__wb_original__Smoking status"), ("repository", SMF, "repository_original__host smoke"),
        ("repository", SMF, "repository_original__smoking_status"), ("repository", SMF, "repository_original__smoker"),
        ("legacy_curated", SMF, "legacy_original__smoking"), ("curatedMetagenomicData", SMF, "smoker"),
        ("BioSample", RAWF, "host smoke|smoking_status|Tobacco")], "'ever' = smoker without current/former split"),
    "albumin_g_L": ("g/L", num(5, 70), [("repository", SMF, "repository_original__albumine"), ("HepatAlc_public", SMF, "HepatAlc_public__Albumin")],
                    "cMD QinN_2014 'albumine' and HepatAlc 'Albumin' both g/L"),
    "creatinine_umol_L": ("umol/L", num(10, 2000), [("repository", SMF, "repository_original__creatine"), ("HepatAlc_public", SMF, "HepatAlc_public__Creatinin")],
                          "cMD QinN_2014 field is named 'creatine' but holds serum creatinine (umol/L)"),
    "INR": ("ratio", num(0.5, 10), [("repository", SMF, "repository_original__inr")], ""),
    "bilirubin_raw": ("unit not verified", num(0, 2000), [("repository", SMF, "repository_original__bilirubin"), ("HepatAlc_public", SMF, "HepatAlc_public__Bilirubin")],
                      "PRJEB6337 values 0.89-3.37 in both healthy and cirrhosis (scale not verified; descriptive only); HepatAlc umol/L"),
    "MELD": ("score", num(0, 60), [("HepatAlc_public", SMF, "HepatAlc_public__MELD")], ""),
    "Child_Pugh": ("score", num(5, 15), [("legacy_curated", SMF, "legacy_original__Child_Pugh")], ""),
    "systolic_BP_mmHg": ("mmHg", num(60, 260), [("repository", SMF, "repository_original__systolic_p")], ""),
    "diastolic_BP_mmHg": ("mmHg", num(30, 160), [("repository", SMF, "repository_original__dyastolic_p")], "cMD field 'dyastolic_p'"),
    "alcohol_g_per_day": ("g/day", num(0, 1000), [("BioSample", RAWF, "host ETHA_GRAMS_PER_DAY"), ("HepatAlc_public", SMF, "HepatAlc_public__Alcohol_Intake")],
                          "time window as reported by each study (not harmonised)"),
    "twin_family_id": ("id", ident, [("repository", SMF, "repository_original__family")], "cMD XieH_2016 (TwinsUK) family id"),
    "twin_age_started_live_apart": ("years", num(0, 110), [("repository", SMF, "repository_original__age_twins_started_to_live_apart")], ""),
}
NOT_FOUND = {
    "WHO5_wellbeing": "no per-sample WHO-5 field in sample_master_4603 (1,099 columns), BioSample exact-ID attributes, AREK sample_metadata.tsv or Public_Metadata_Complete_06_17_26.xlsx",
    "number_of_siblings": "no sibling-count field in any of the same sources",
    "twin_zygosity": "TwinsUK family id present (cMD 'family'), zygosity not present",
}

raw_by = {}
for f in RAW.field.unique():
    raw_by[f] = RAW[RAW.field == f].drop_duplicates("sample_id").set_index("sample_id")

rows = []
for field, (unit, fn, srcs, note) in SPEC.items():
    for rank, (tier, sfile, col) in enumerate(srcs):
        if sfile == SMF:
            if col not in SM.columns:
                continue
            ser = SM[col]; loc = pd.Series(col, index=SM.index)
        else:
            parts = []
            for c in col.split("|"):
                if c in raw_by:
                    t = raw_by[c]; parts.append(pd.DataFrame({"v": t.raw_value, "loc": t.locator + " | " + t.source_file}))
            if not parts:
                continue
            t = pd.concat(parts); t = t[~t.index.duplicated()]
            ser = t.v; loc = t["loc"]
        ser = ser.dropna(); ser = ser[~ser.str.strip().str.lower().isin(NA_TOK)]
        for sid, v in ser.items():
            std = fn(v)
            rows.append(dict(sample_id=sid, field=field, priority=rank, source_tier=tier, source_file=sfile, source_column=col if sfile == SMF else str(loc.get(sid)),
                             raw_value=v, value=std, unit=unit, parsed=std is not None))
L = pd.DataFrame(rows)
L = L[L.sample_id.isin(MS.index)]
L["chosen"] = False
ok = L[L.parsed].sort_values(["sample_id", "field", "priority"])
first = ok.groupby(["sample_id", "field"]).head(1).index
L.loc[first, "chosen"] = True
# conflicts: distinct standardised values among parsed candidates (numeric tolerance 1%)


def conflict(g):
    v = g.value.dropna().tolist()
    if len(v) < 2:
        return False
    if isinstance(v[0], float):
        a = np.array(v, float); return bool(np.nanmax(np.abs(a - a[0]) / np.maximum(np.abs(a[0]), 1e-9)) > 0.01)
    return len(set(v)) > 1


cf = ok.groupby(["sample_id", "field"]).apply(conflict).rename("conflict")
ns = ok.groupby(["sample_id", "field"]).size().rename("n_sources")
L.to_csv(OUT / "metadata_enriched_long.tsv", sep="\t", index=False)

W = pd.DataFrame(index=MS.index.rename("sample_id"))
for c in ["Study", "body", "assay", "stratum", "merged_group", "alcohol_phenotype", "in_main_comparison", "unit_id"]:
    W[c] = MS[c]
C = L[L.chosen].set_index(["sample_id", "field"])
for field, (unit, *_r) in SPEC.items():
    sub = C.xs(field, level="field") if field in C.index.get_level_values(1) else pd.DataFrame(columns=C.columns)
    W[field] = sub.value.reindex(W.index)
    W[f"{field}__raw"] = sub.raw_value.reindex(W.index)
    W[f"{field}__unit"] = np.where(W[field].notna(), unit, "")
    W[f"{field}__source"] = (sub.source_tier + "|" + sub.source_file + "|" + sub.source_column).reindex(W.index)
    try:
        W[f"{field}__n_sources"] = ns.xs(field, level="field").reindex(W.index).fillna(0).astype(int)
        W[f"{field}__conflict"] = cf.xs(field, level="field").reindex(W.index).fillna(False).astype(bool)
    except KeyError:
        W[f"{field}__n_sources"] = 0; W[f"{field}__conflict"] = False
hep = SM.get("HepatAlc_public_age_sex_randomly_perturbed").reindex(W.index).fillna("") == "True"
W["age_sex_perturbed_by_authors"] = hep
W["smoking_ever"] = W.smoking.map({"never": 0, "former": 1, "current": 1, "ever": 1})
W.to_csv(OUT / "metadata_enriched.tsv", sep="\t")

dic = [dict(field=f, unit=u, priority_order=" > ".join(f"{t}:{c}" for t, _s, c in s), note=n) for f, (u, _fn, s, n) in SPEC.items()]
pd.DataFrame(dic).to_csv(OUT / "metadata_field_dictionary.tsv", sep="\t", index=False)
pd.DataFrame([dict(field=k, status="not_found", searched=v) for k, v in NOT_FOUND.items()]).to_csv(OUT / "fields_not_found.tsv", sep="\t", index=False)

cov = []
fields = list(SPEC)
for scope, D in [("all_roster", W), ("in_main_comparison", W[W.in_main_comparison == "yes"])]:
    for (st, g), d in D.groupby([D.stratum.fillna("none"), D.merged_group.fillna("NA")]):
        r = dict(scope=scope, stratum=st, merged_group=g, n=len(d))
        for f in fields:
            r[f] = int(d[f].notna().sum()); r[f + "_pct"] = round(100 * d[f].notna().mean(), 1)
        r["age_sex_BMI_complete"] = int(d[["age_years", "sex", "BMI"]].notna().all(axis=1).sum())
        r["age_sex_BMI_complete_pct"] = round(100 * d[["age_years", "sex", "BMI"]].notna().all(axis=1).mean(), 1)
        r["studies_with_any_clinical"] = ";".join(sorted(d[d[["age_years", "sex", "BMI"]].notna().any(axis=1)].Study.unique()))
        cov.append(r)
COV = pd.DataFrame(cov); COV.to_csv(OUT / "metadata_coverage_by_stratum_group.tsv", sep="\t", index=False)
bys = W.groupby(["stratum", "Study", "merged_group"])[fields].agg(lambda c: int(c.notna().sum()))
bys.insert(0, "n", W.groupby(["stratum", "Study", "merged_group"]).size()); bys.to_csv(OUT / "metadata_coverage_by_study_group.tsv", sep="\t")
print(COV[COV.scope == "in_main_comparison"][["stratum", "merged_group", "n", "age_years_pct", "sex_pct", "BMI_pct", "smoking_pct", "albumin_g_L", "creatinine_umol_L", "INR",
                                               "systolic_BP_mmHg", "alcohol_g_per_day", "twin_family_id", "age_sex_BMI_complete"]].to_string(index=False))
print("conflicts:", {f: int(W[f + "__conflict"].sum()) for f in fields})
