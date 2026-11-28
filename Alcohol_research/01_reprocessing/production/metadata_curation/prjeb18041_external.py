#!/usr/bin/env python3
"""PRJEB18041: complete author composition tables from Dubinkina et al. 2017 (Microbiome 5:141, Additional files 1-6).

The server only held a 13-genus TSS subset. The paper's supplement has genus and species relative abundance for all 99 samples:
Table S3/S4 (reference mapping to 353 gut genomes) and Table S5/S6 (MetaPhlAn2, the source named in the plan, includes viruses).
Sample IDs (ADS_1, ALC_1 ...) equal the ENA sample_alias, which links them to the 4603 roster. Writes per-table files with roster sample_id
to Results/PRJEB18041/04_export_external_author_full/ and copies the originals to Results/PRJEB18041/_archive_external/. Values are unchanged.
"""
import hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106"); P = RUN / "audit/PRJEB18041_author_search/paper"; RES = Path("${ALCOHOL_ROOT}/Results/PRJEB18041")
OUT = RES / "04_export_external_author_full"; ARC = RES / "_archive_external"; OUT.mkdir(exist_ok=True); ARC.mkdir(exist_ok=True)
TAB = {3: ("Genus", "reference_mapping_353_genomes"), 4: ("Species", "reference_mapping_353_genomes"), 5: ("Genus", "MetaPhlAn2"), 6: ("Species", "MetaPhlAn2")}
ena = pd.read_csv(RUN / "audit/ena_run_metadata_server.tsv", sep="\t", dtype=str); ena = ena[ena.study_accession == "PRJEB18041"]
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str); plan = plan[plan.Study == "PRJEB18041"]
m = ena.merge(plan, left_on="sample_accession", right_on="BioSample", how="inner")[["sample_alias", "sample_id", "run_accession", "BioSample", "group", "body"]]
if len(m) != 99 or m.sample_alias.nunique() != 99:
    raise SystemExit(f"roster link incomplete: {len(m)}")
a2s = dict(zip(m.sample_alias, m.sample_id)); out = {}
for n, (rank, method) in TAB.items():
    d = pd.read_excel(P / f"MOESM{n}.xlsx", header=1, index_col=0)
    d = d[d.index.notna()]; d.index = d.index.astype(str).str.strip()
    miss = sorted(set(a2s) - set(d.index)); extra = sorted(set(d.index) - set(a2s))
    if miss or extra:
        raise SystemExit(f"Table S{n}: missing {miss[:5]} extra {extra[:5]}")
    d = d.apply(pd.to_numeric, errors="raise"); d.index = [a2s[x] for x in d.index]; d.index.name = "sample_id"
    f = OUT / f"{rank}__{method}__percent.tsv"; d.T.rename_axis("taxon").to_csv(f, sep="\t")
    s = d.sum(axis=1)
    out[f"S{n}"] = dict(file=f.name, rank=rank, method=method, taxa=int(d.shape[1]), samples=int(d.shape[0]), sum_percent_min=round(float(s.min()), 3), sum_percent_max=round(float(s.max()), 3))
meta = pd.read_excel(P / "MOESM1.xlsx", header=1); meta = meta[meta.iloc[:, 0].notna()].rename(columns={meta.columns[0]: "sample_alias"})
meta.sample_alias = meta.sample_alias.astype(str).str.strip()
stats = pd.read_excel(P / "MOESM2.xlsx", header=1); stats = stats[stats.iloc[:, 0].notna()].rename(columns={stats.columns[0]: "sample_alias"}); stats.sample_alias = stats.sample_alias.astype(str).str.strip()
sm = m.merge(meta, on="sample_alias", how="left").merge(stats, on="sample_alias", how="left"); sm["data_status"] = "external_author_table"
sm.to_csv(OUT / "sample_metadata.tsv", sep="\t", index=False)
for n in (1, 2, 3, 4, 5, 6):
    shutil.copy(P / f"MOESM{n}.xlsx", ARC / f"40168_2017_359_MOESM{n}_ESM.xlsx")
shutil.copy(P / "fulltext.xml", ARC / "PMC5645934_fulltext.xml")
old = pd.read_csv(RES / "04_export_external_author_MP2/gut__stool__shotgun_author_MP2__PRJEB18041.tsv.gz", sep="\t", index_col=0)
g = pd.read_csv(OUT / "Genus__MetaPhlAn2__percent.tsv", sep="\t", index_col=0).T; cmp = {}
for c in old.columns:
    name = c.split("g__")[-1]
    if name in g.columns:
        x = old[c].astype(float); y = g.loc[x.index, name] / g.loc[x.index].sum(axis=1)
        cmp[name] = round(float(x.corr(y, method="spearman")), 4) if x.std() and y.std() else None
prov = dict(study="PRJEB18041", status="external_author_table", use="study-level or sensitivity analysis; SOLiD colour-space reads are not reprocessed", paper=dict(doi="10.1186/s40168-017-0359-2", pmcid="PMC5645934", title="Links of gut microbiota composition with alcohol dependence syndrome and alcoholic liver disease"),
            data_in_brief_doi="10.1016/j.dib.2017.01.008", tables=out, roster_link="ENA sample_alias = Sample ID in Tables S1-S6; 99/99", groups=sm.Group.value_counts().to_dict() if "Group" in sm else {},
            compare_with_13_genus_subset_spearman=cmp, sha256={f"MOESM{n}": hashlib.sha256((P / f"MOESM{n}.xlsx").read_bytes()).hexdigest() for n in TAB}, curatedMetagenomicData="study not in waldronlab/curatedMetagenomicDataCuration inst/curated (checked 2026-11-10)",
            created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
(OUT / "PROVENANCE.json").write_text(json.dumps(prov, indent=1))
print(json.dumps({k: prov[k] for k in ("tables", "groups", "compare_with_13_genus_subset_spearman")}))
