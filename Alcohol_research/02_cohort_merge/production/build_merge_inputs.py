#!/usr/bin/env python3
"""B4 (user 2026-11-15): merge input manifest and 16S identifier map for the 4603 cohort merge (no merging here).

Writes (audit/cohort_merge/):
  merge_id_map_16S.tsv       one row per (16S sample, run): dataset/region, v5 and v6 source tables, rule
                             (single_run / technical_runs_summed / region_used), run reads in v5 and v6 tables
  reads_16S_by_sample.tsv    per 16S sample: reads in the v5 and v6 tables after run selection and technical-run sum
  merge_input_manifest.tsv   per study x data type: source table, identifier type and mapping, columns to drop,
                             transformation rules, sha256 (computed for existing files), status
Read-only for Results/ and Analysis_v3/. Usage: build_merge_inputs.py
"""
import hashlib, json, os, sys
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); AN = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
RUN = R / "RUN_Alcohol_4603_Server_20261106"; OUT = RUN / "audit/cohort_merge"
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
REGION_STUDIES = {"PRJNA575744", "PRJNA634528"}
EXTERNAL = {"PMC12255058": "external_asv_table_only", "PRJEB18041": "external_author_table"}
V6_SUFFIX = "_16Sv6"   # v6 PICRUSt2 (A2): Analysis_v3/01_results/<dataset>_16Sv6/Functional/external_tools/picrust2_out


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


_colsum = {}


def colsums(f):
    if f not in _colsum:
        _colsum[f] = pd.read_csv(f, sep="\t", skiprows=1, index_col=0).sum() if Path(f).exists() else pd.Series(dtype=float)
    return _colsum[f]


def body_dataset(study, body):
    if study == "PRJNA529415":
        return f"{study}_{'feces' if body == 'gut' else 'saliva'}"
    return study


# ------------------------------------------------------------------ 16S identifier map
rows = []
x16 = plan[(plan.assay == "16S") & (~plan.Study.isin(EXTERNAL))]
rmap = {s: pd.read_csv(R / s / "00_manifest/region_used.tsv", sep="\t", dtype=str).set_index("sample_id") for s in REGION_STUDIES}
idm = pd.read_csv(R / "PRJNA525701/00_manifest/specimen_run_map_reprocess_4603.tsv", sep="\t", dtype=str).set_index("sample_id")
excl867 = set(pd.read_csv(RUN / "audit/v6_16s/orientation_867698/excluded_plus_runs.tsv", sep="\t", dtype=str).run)
for p in x16.itertuples():
    s = p.Study
    if s == "PRJNA525701":
        runs = idm.loc[p.sample_id, "run_accessions"].split(";"); rule = "technical_runs_summed" if len(runs) > 1 else "single_run"
    else:
        runs = [r for r in str(p.run_accessions).split(";") if r and r != "nan"]; rule = "single_run" if len(runs) == 1 else "multiple_runs_summed"
    region = ""
    if s in REGION_STUDIES:
        region = rmap[s].loc[p.sample_id, "region_used"]
        src = f"{s}_{region}"; rule = f"region_used={region}" + ("" if len(runs) == 1 else "; runs summed")
    else:
        src = s
    fd5 = body_dataset(s, p.body) if s not in REGION_STUDIES else src
    for r in runs:
        src6, fd6, sub_region, note = src, fd5, "", ""
        if s == "PRJNA867698":
            fwd = r in excl867
            sub_region = "V3V4_fwd" if fwd else "V3V4_rev"
            if fwd:  # A2 option a (user 2026-11-15): forward runs processed as their own v6 dataset
                src6, fd6 = "PRJNA867698_fwd", "PRJNA867698_fwd"
                note = "v6 forward subset PRJNA867698_fwd (A2 option a): own clustering and PICRUSt2; combine after aggregation"
        v5 = R / src / "04_export/feature-table.tsv"; v6 = R / src6 / "16S_v6/04_export/feature-table.tsv"
        c5, c6 = colsums(str(v5)), colsums(str(v6))
        rows.append(dict(sample_id=p.sample_id, Study=s, body=p.body, dataset_v5=src, dataset_v6=src6, function_dataset_v5=fd5, function_dataset_v6=fd6,
                         dataset_function=fd6, region_used=region, subregion_16S=sub_region, run=r, rule=rule, v5_table=str(v5), v6_table=str(v6),
                         run_reads_v5=int(c5[r]) if r in c5.index else None, run_in_v5=r in c5.index,
                         run_reads_v6=int(c6[r]) if r in c6.index else None, run_in_v6=r in c6.index, note=note))
m = pd.DataFrame(rows)
m.to_csv(OUT / "merge_id_map_16S.tsv", sep="\t", index=False)
agg = m.groupby(["sample_id", "Study", "body", "region_used", "subregion_16S"], dropna=False).agg(
    n_runs=("run", "size"), runs=("run", ";".join), reads_v5=("run_reads_v5", lambda v: v.sum(min_count=1)),
    reads_v6=("run_reads_v6", lambda v: v.sum(min_count=1)), all_runs_in_v6=("run_in_v6", "all"), note=("note", lambda v: "; ".join(sorted(set(x for x in v if x))))).reset_index()
agg.to_csv(OUT / "reads_16S_by_sample.tsv", sep="\t", index=False)
print(f"16S id map: {len(m)} rows, {agg.shape[0]} samples; samples without v6 reads: {int(agg.reads_v6.isna().sum())}")

# ------------------------------------------------------------------ manifest
man = []


def add(study, dataset, assay, dtype, path, id_type, id_map="", drop="", transform="", status="ready", note=""):
    pth = Path(path) if path else None
    ex = bool(pth and pth.exists())
    man.append(dict(study=study, dataset=dataset, assay=assay, data_type=dtype, source_path=str(path), exists=ex,
                    sha256=sha256(pth) if ex and pth.stat().st_size < 5e9 else ("" if not ex else "skipped_large"),
                    column_id_type=id_type, id_map=id_map, drop_columns=drop, transform=transform,
                    status=status if ex or status != "ready" else "missing", note=note))


ID16 = str(OUT / "merge_id_map_16S.tsv")
for s in sorted(x16.Study.unique()):
    sub = m[m.Study == s]
    for ver, dcol in (("v6", "dataset_v6"), ("v5", "dataset_v5")):
        for ds, selr in sub.groupby(dcol):
            base = R / ds / ("16S_v6" if ver == "v6" else "")
            tbl, tax = base / "04_export/feature-table.tsv", base / "05_taxonomy/taxonomy.tsv"
            cols = set(pd.read_csv(tbl, sep="\t", skiprows=1, nrows=0, index_col=0).columns) if tbl.exists() else set()
            drop = sorted(cols - set(selr.run))
            tr = ("OTU97 counts -> keep mapped runs (" + (f"region_used={selr.region_used.iloc[0]}" if s in REGION_STUDIES else "roster runs") + ")"
                  + ("; sum technical runs of the same specimen on raw counts, then normalise" if (selr.rule.str.contains("summed")).any() else "")
                  + "; rename run -> sample_id; aggregate to taxonomic level with this table's taxonomy.tsv (SILVA 138) before merging"
                  + ("; PRJNA867698 v6 is two subsets (V3V4_rev 30 runs, V3V4_fwd 11 runs): aggregate each to taxonomic level, then combine by sample" if s == "PRJNA867698" and ver == "v6" else ""))
            add(s, ds, "16S", f"taxonomy_16S_{ver}_OTU_counts", tbl, "run_accession", ID16, f"{len(drop)} columns not mapped" + (f" (e.g. {','.join(drop[:3])})" if drop else ""), tr,
                note=("main" if ver == "v6" else "sensitivity (v5)") + f"; {len(selr)} mapped runs")
            add(s, ds, "16S", f"taxonomy_16S_{ver}_SILVA", tax, "feature_id", "", "", "feature -> SILVA 138 lineage", note="main" if ver == "v6" else "sensitivity (v5)")
    for ver, dcol in (("v6", "function_dataset_v6"), ("v5", "function_dataset_v5")):
        for fd, sel in sub.groupby(dcol):
            d = AN / (fd + V6_SUFFIX if ver == "v6" else fd) / "Functional/external_tools/picrust2_out"
            for dt, f in (("KO", "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz"), ("EC", "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz"),
                          ("MetaCyc_pathway", "pathways_out/path_abun_unstrat.tsv.gz")):
                # Codex review 2026-11-16: drop list computed from the actual output columns (PRJNA634528 V4/V3 outputs hold all
                # 44 roster runs; only the runs whose region_used matches the dataset are kept: V4 42, V3 2)
                pf = d / f
                pcols = set(pd.read_csv(pf, sep="\t", nrows=0, index_col=0).columns) if pf.exists() else set()
                pdrop = sorted(pcols - set(sel.run))
                add(s, fd + (V6_SUFFIX if ver == "v6" else ""), "16S", f"function_picrust2_{ver}_{dt}", pf, "run_accession", ID16,
                    (f"{len(pdrop)} columns not mapped" + (f" (region_used != {sel.region_used.iloc[0]}: {','.join(pdrop)})" if s in REGION_STUDIES else f" (e.g. {','.join(pdrop[:3])})")) if pdrop else "none",
                    ("keep only the runs mapped to this dataset in merge_id_map_16S.tsv (region_used=" + sel.region_used.iloc[0] + ") -> " if s in REGION_STUDIES else "")
                    + "predicted abundance -> sum technical runs -> rename run -> sample_id; TSS per sample for the cross-study table"
                    + ("; KO ids ko:K00001 -> K00001" if dt == "KO" else "") + ("; MetaCyc id only (descriptions in a separate column)" if dt == "MetaCyc_pathway" else "")
                    + ("; PRJNA867698 v6: the two subsets are predicted separately; combine the per-sample tables by sample" if s == "PRJNA867698" and ver == "v6" else ""),
                    note=("main" if ver == "v6" else "sensitivity (v5)") + f"; {sel.sample_id.nunique()} samples"
                    + ("; PRJNA529415 by body site" if s == "PRJNA529415" else "") + ("; region dataset (region_used)" if s in REGION_STUDIES else ""))
for s, lab in EXTERNAL.items():
    base = R / s / ("04_export_external_author_ASV" if s == "PMC12255058" else "04_export_external_author_full")
    for f in sorted(base.glob("*.tsv")) if base.exists() else []:
        add(s, s, "16S" if s == "PMC12255058" else "shotgun", f"external_{f.stem}", f, "author_sample_id", str(base / "PROVENANCE.json") if (base / "PROVENANCE.json").exists() else "",
            "", "copy to external/ unchanged with PROVENANCE; not in the sample-level merged tables", status="external", note=lab)
shot = plan[(plan.assay == "shotgun") & (~plan.Study.isin(EXTERNAL))]
for s in sorted(shot.Study.unique()):
    for rank in ("species", "genus", "family", "order", "class", "phylum"):
        add(s, s, "shotgun", f"taxonomy_bracken_{rank}_counts", R / s / ("04_export/feature-table.tsv" if rank == "species" else f"04_export/{rank}-feature-table.tsv"), "sample_id", "", "none (roster only)",
            "Bracken estimated reads (NCBI taxid rows) -> merge by taxid; names from 05_taxonomy", note="Kraken2 Standard-8 2022-12-09 + Bracken t=10; A1 read-length rule applied 2026-11-15")
        add(s, s, "shotgun", f"taxonomy_bracken_{rank}_taxonomy", R / s / f"05_taxonomy/{rank}-taxonomy.tsv" if rank != "species" else R / s / "05_taxonomy/taxonomy.tsv",
            "taxid", "", "", "taxid -> NCBI lineage")
    hm = R / s / "06_humann/merged"
    for dt, f in (("pathabundance_cpm", f"{s}_pathabundance_cpm_unstratified.tsv"), ("KO_cpm", f"{s}_KO_cpm_unstratified.tsv"),
                  ("EC_cpm", f"{s}_EC_cpm_unstratified.tsv"), ("pathabundance_rpk", f"{s}_pathabundance.tsv"), ("KO_rpk", f"{s}_KO.tsv"),
                  ("EC_rpk", f"{s}_EC.tsv"), ("pathcoverage", f"{s}_pathcoverage_unstratified.tsv"),
                  ("genefamilies_cpm", f"{s}_genefamilies_cpm_unstratified.tsv"), ("metaphlan", f"{s}_metaphlan_merged.tsv")):
        add(s, s, "shotgun", f"function_humann_{dt}" if dt != "metaphlan" else "taxonomy_metaphlan4", hm / f,
            "sample_id + HUMAnN suffix" if dt != "metaphlan" else "sample_id + _metaphlan_bugs_list",
            "", "none (roster only)", "strip suffix (_Abundance-CPM / _Coverage / _metaphlan_bugs_list) -> sample_id"
            + ("; KO ids KO:K00001 -> K00001" if dt.startswith("KO") else "") + ("; split MetaCyc id: description" if dt.startswith("path") else "")
            + ("; stratified + unstratified in one file: keep rows without '|' (unstratified, RPK-based abundance = count set)" if dt.endswith("_rpk") else ""),
            note="HUMAnN 3.9 on 10M-read subsample" + ("; PRJEB6337 232/237 (5 short-read specimens missing, not 0)" if s == "PRJEB6337" else ""))
mf = pd.DataFrame(man)
mf.to_csv(OUT / "merge_input_manifest.tsv", sep="\t", index=False)
print(mf.groupby(["assay", "status"]).size().to_string())
print(f"manifest: {OUT / 'merge_input_manifest.tsv'} ({len(mf)} rows)")
