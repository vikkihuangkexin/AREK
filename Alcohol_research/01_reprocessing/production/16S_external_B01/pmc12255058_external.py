#!/usr/bin/env python3
"""PMC12255058: study-level tables from the author ASV table (user decision 2026-11-09).

No raw sequences or run accessions exist, so this study does not enter the unified route. MOESM1 of the paper
has ASV counts, taxonomy to genus and sample metadata. Writes Results/PMC12255058/04_export_external_author_ASV/:
ASV counts, taxonomy, per-rank counts (Phylum..Genus), sample metadata and PROVENANCE.json.
Status: external_asv_table_only; for study-level or sensitivity analysis only, like PRJEB18041 author MetaPhlAn2.
Column HC-1 of the author table is not on the 4603 roster and is dropped.
"""
import hashlib, json
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RES = Path("${ALCOHOL_ROOT}/Results/PMC12255058")
RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
SRC = RES / "_archive_external/moesm1.xlsx"; OUT = RES / "04_export_external_author_ASV"; OUT.mkdir(parents=True, exist_ok=True)
RANKS = ["Phylum", "Class", "Order", "Family", "Genus"]
PRE = "PMC12255058__author_"

x = pd.ExcelFile(SRC)
c = x.parse("ASV COUNTS", dtype=str).rename(columns={"#NAME": "ASV"}).set_index("ASV")
t = x.parse("TAXONOMY", dtype=str).rename(columns={"#Taxonomy": "ASV"}).set_index("ASV")
m = x.parse("METADATA", dtype=str).rename(columns={"#NAME": "author_sample"})
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
roster = plan[plan.Study == "PMC12255058"]
want = [s[len(PRE):] for s in roster.sample_id]
miss = sorted(set(want) - set(c.columns))
if miss or len(want) != 30:
    raise SystemExit(f"roster and author table differ: {miss}")
extra = sorted(set(c.columns) - set(want))
c = c[want].astype(float)
if (c.values % 1 != 0).any():
    raise SystemExit("author table has non-integer counts")
c = c.astype(int); c = c.loc[c.sum(axis=1) > 0]
if set(c.index) - set(t.index):
    raise SystemExit("ASVs without taxonomy")
t = t.loc[c.index]
c.columns = [PRE + s for s in c.columns]
c.to_csv(OUT / "asv-feature-table.tsv", sep="\t")
t.to_csv(OUT / "asv-taxonomy.tsv", sep="\t")
stats = {}
for r in RANKS:
    k = t[r].fillna(f"Unclassified_{r}")
    g = c.groupby(k.values).sum(); g.index.name = "FeatureID"
    g.to_csv(OUT / f"{r}-feature-table.tsv", sep="\t")
    stats[r] = dict(features=int(g.shape[0]), reads_classified_fraction=round(float(c.loc[t[r].notna()].values.sum() / c.values.sum()), 4))
meta = roster[["sample_id", "Study", "body", "group"]].copy()
meta["author_sample"] = [s[len(PRE):] for s in meta.sample_id]
meta = meta.merge(m, on="author_sample", how="left")
meta["data_status"] = "external_asv_table_only"
meta["reads_in_author_table"] = meta.sample_id.map(c.sum())
meta.to_csv(OUT / "sample_metadata.tsv", sep="\t", index=False)
prov = dict(study="PMC12255058", status="external_asv_table_only", use="study-level or sensitivity analysis only; not merged with the unified route",
            source=dict(doi="10.1186/s40246-025-00793-y", pmid="40646629", pmcid="PMC12255058", file=str(SRC), sha256=hashlib.sha256(SRC.read_bytes()).hexdigest()),
            samples=c.shape[1], asvs_nonzero=int(c.shape[0]), total_reads=int(c.values.sum()), reads_per_sample=dict(min=int(c.sum().min()), median=float(c.sum().median()), max=int(c.sum().max())),
            species_annotated=False, author_columns_dropped=extra, group_columns=["Response", "Treatment", "Combo"], metadata_missing_samples=int(meta.Response.isna().sum()), ranks=stats,
            method_per_paper="Eurofins Illumina MiSeq 2x300 V3-V4; ASV method as reported by authors; not reprocessed", created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
(OUT / "PROVENANCE.json").write_text(json.dumps(prov, indent=1))
print(json.dumps({k: prov[k] for k in ("samples", "asvs_nonzero", "total_reads", "reads_per_sample", "metadata_missing_samples", "ranks", "author_columns_dropped")}))
