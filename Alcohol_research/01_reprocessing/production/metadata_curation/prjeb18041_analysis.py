#!/usr/bin/env python3
"""PRJEB18041 study-level analysis from the author tables (user decision 2026-11-10).

ADS vs ALC within the alcohol-related disease cohort, using the same 02 and 02B scripts as the other studies. Main: MetaPhlAn2 genus and species tables
(Dubinkina 2017 Tables S5, S6). Supplement: reference-mapping tables (S3, S4). Values are the author percentages, unchanged. Not part of the sample-level
Alcohol vs Health pooled analysis. Label: external_author_pipeline. Results: Analysis_v3/01_results/PRJEB18041/ (supplement in Supplement_reference_mapping/).
"""
import json, shutil, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

ROOT = Path("${ALCOHOL_ROOT}"); RUN = ROOT / "Results/RUN_Alcohol_4603_Server_20261106"; A3 = ROOT / "Analysis_v3"; SRC = ROOT / "Results/PRJEB18041/04_export_external_author_full"; SCR = ROOT / "Scripts/analysis"
PY = "${CONDA_ROOT}/envs/alcohol/bin/python3"; CFG = RUN / "config/analysis"; LOG = RUN / "audit/PRJEB18041_author_search/analysis.log"; ARCH = A3 / "_archive_reprocess_4603_20261110"
STAGE = RUN / "audit/PRJEB18041_author_search/stage_root"
now = lambda: datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
meta = pd.read_csv(SRC / "sample_metadata.tsv", sep="\t", dtype=str)
S2R = dict(zip(meta.sample_id, meta.run_accession))   # the project workbook keys this study by run accession


def sh(cmd):
    with open(LOG, "a") as h:
        h.write(f"\n[{now()}] {' '.join(map(str, cmd))}\n"); h.flush()
        return subprocess.call(list(map(str, cmd)), stdout=h, stderr=subprocess.STDOUT)


for sub in ("01_results", "00_standardized_inputs"):
    p = A3 / sub / "PRJEB18041"
    if p.exists() and not (p / "EXTERNAL_SOURCE.json").exists():
        d = ARCH / sub / "PRJEB18041"
        if not d.exists():   # a rerun finds the original already archived and only its own tables in place
            d.parent.mkdir(parents=True, exist_ok=True); shutil.move(str(p), str(d))


def run(ds, method, title):
    td = A3 / "00_standardized_inputs" / ds / "taxonomy_tables"; td.mkdir(parents=True, exist_ok=True)
    for lv in ("Genus", "Species"):
        t = pd.read_csv(SRC / f"{lv}__{method}__percent.tsv", sep="\t", index_col=0).rename(columns=S2R); t.index.name = "FeatureID"; t.to_csv(td / f"{lv}.tsv", sep="\t")
    (td.parent / "INPUT_DISCOVERY.json").write_text(json.dumps(dict(dataset=ds, source=f"external_author_pipeline: {method}", values="author relative abundance (percent), unchanged", generated=now()), indent=1))
    m = pd.DataFrame({"Project": "PRJEB18041", "Analysis dataset ID": ds, "Run": meta.run_accession, "Sample ID": meta.sample_id, "BioSample": meta.BioSample, "Sample type": meta.body, "Pooled plan group": meta.group, "Clean group": meta.Group,
                      "Raw group": meta.Group, "Include": "Yes", "Age": meta["Age, years"], "Sex": meta.Gender, "BMI": meta.BMI, "Clinical center": meta["Clinical center"]})
    name = f"{ds}__reprocess_4603_sample_map.csv"; m.to_csv(CFG / name, index=False)
    g = m["Clean group"].value_counts().to_dict()
    entry = {"source_project": "PRJEB18041", "analysis_dataset_id": ds, "decision_status": "external_author_pipeline", "study_title": title, "host_data_type": "Human", "primary_group_description": "ADS (alcohol dependence syndrome) vs ALC (alcoholic liver cirrhosis)",
             "expected_group_levels": "; ".join(f"{k} (n={v})" for k, v in g.items()), "planned_contrasts_text": "ALC vs ADS", "group_resolver": "map_file", "primary_group_col": "Primary_group", "group_column_candidates": [], "value_map": {}, "regex_rules": [],
             "id_column_candidates": ["Run", "BioSample"], "min_group_size": 3, "map_file": name, "map_filter_col": "Analysis dataset ID", "map_filter_value": ds, "group_col": "Clean group", "include_col": "Include", "include_values": ["Yes"], "analysis_mode": "comparison",
             "reference_group": "ADS", "run_qc": True, "run_descriptive_diversity": True, "run_comparative_diversity": True, "run_pairwise": True, "run_alcohol_regression": True, "run_within_cohort_association": False, "run_other_association": True,
             "notes": "external_author_pipeline; author MetaPhlAn2/reference-mapping relative abundance; disease-internal comparison; not in sample-level Alcohol vs Health pooled analysis"}
    pm = json.loads((SCR / "analysis_manifest.json").read_text()); pm["entries"] = [e for e in pm["entries"] if e.get("analysis_dataset_id") != ds] + [entry]
    mf = CFG / f"analysis_manifest_{ds}.json"; mf.write_text(json.dumps(pm, indent=1))
    # the project summary marks PRJEB18041 do_not_analyze (SOLiD reads), which 02 honours: run it in a staging root without that summary
    root = STAGE if ds == "PRJEB18041" else A3
    if root != A3:
        shutil.rmtree(STAGE, ignore_errors=True); shutil.copytree(td, STAGE / "00_standardized_inputs" / ds / "taxonomy_tables")
    rc = sh([PY, SCR / "02_run_taxonomy_analysis_from_standardized.py", "--analysis-root", root, "--manifest", mf, "--dataset", ds, "--levels", "Species,Genus", "--n-perm", "999", "--boxplot-mode", "significant", "--force"])
    if root != A3:
        for lv in ("Genus", "Species"):
            shutil.rmtree(A3 / "01_results" / ds / lv, ignore_errors=True); shutil.move(str(STAGE / "01_results" / ds / lv), str(A3 / "01_results" / ds / lv))
    rc2 = sh([PY, SCR / "02B_pairwise_metadata_interaction_regression.py", "--analysis-root", A3, "--dataset", ds]) if ds == "PRJEB18041" else None   # 02B needs a workbook sheet named like the dataset
    ok = {L: (A3 / "01_results" / ds / L / "STEP99_DONE.json").exists() for L in ("Genus", "Species")}
    return dict(dataset=ds, groups=g, exit_02=rc, exit_02B=rc2, levels_done=ok)


res = [run("PRJEB18041", "MetaPhlAn2", "PRJEB18041 external author MetaPhlAn2 (ADS vs ALC)"), run("PRJEB18041_refmap", "reference_mapping_353_genomes", "PRJEB18041 external author reference mapping (ADS vs ALC)")]
top = A3 / "01_results/PRJEB18041"; sup = A3 / "01_results/PRJEB18041_refmap"; dst = top / "Supplement_reference_mapping"
if sup.exists():
    if dst.exists():
        shutil.rmtree(dst)
    shutil.move(str(sup), str(dst))
info = dict(label="external_author_pipeline", source="Dubinkina et al. 2017 Microbiome 5:141, Tables S3-S6; not reprocessed (SOLiD colour-space)", main="MetaPhlAn2 genus and species (S5, S6)", supplement="reference mapping to 353 gut genomes (S3, S4), in Supplement_reference_mapping/",
            comparison="ALC vs ADS (reference ADS), disease-internal", groups_definition="ADS: alcohol dependence syndrome, ICD-10 F10.(1-3), alcohol abuse history at least 8 years, no signs of severe liver dysfunction. ALC: alcoholic liver cirrhosis, ICD-10 K70.3(0-1), alcohol abuse history, portal hypertension in all patients.",
            not_in="sample-level Alcohol vs Health pooled analysis", future_use="direction consistency check of full-cohort key taxa (external validation)", runs=res, created_utc=now())
(top / "EXTERNAL_SOURCE.json").write_text(json.dumps(info, indent=1))
print(json.dumps(res))
