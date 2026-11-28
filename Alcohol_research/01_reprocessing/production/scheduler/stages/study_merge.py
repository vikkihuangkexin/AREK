#!/usr/bin/env python3
"""Merge specimen-level Bracken outputs of one shotgun study.

Extends the historical merge (Results/PRJNA613834/scripts/merge_bracken_to_16s_like_tables.py)
to ranks S/G/F/O/C/P and to multiple Kraken2 reports per specimen (lineage
lookup). Output file names follow the historical 04_export/05_taxonomy layout.
Columns are the plan sample_id. Additional outputs:
  00_manifest/specimen_status.tsv     every planned specimen incl. failed/blocked (NA, never 0)
  00_manifest/specimen_run_map.tsv    specimen -> runs, relation, duplicates
  04_export/denominators.tsv          read accounting per specimen
Existing tables not produced by this pipeline are archived first.
"""
import json, re, shutil
import pandas as pd
from _common import *

RANK_NAME = {"S": "species", "G": "genus", "F": "family", "O": "order", "C": "class", "P": "phylum"}
RANK_PREFIX = {"D": "d__", "K": "k__", "P": "p__", "C": "c__", "O": "o__", "F": "f__", "G": "g__", "S": "s__"}
MAIN = ["D", "K", "P", "C", "O", "F", "G", "S"]
MARK = "REPROCESS_4603_MERGE.json"


def clean(x):
    return re.sub(r"\s+", "_", str(x).strip())


def lineage(path, out):
    stack = []
    for line in open(path, errors="replace"):
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            continue
        rank, taxid, raw = parts[3].strip(), parts[4].strip(), parts[5]
        depth = (len(raw) - len(raw.lstrip(" "))) // 2
        while stack and stack[-1][0] >= depth:
            stack.pop()
        stack.append((depth, rank[:1] if rank else "", raw.strip()))
        seen = {r: clean(n) for _, r, n in stack if r in RANK_PREFIX}
        lin = [RANK_PREFIX[r] + seen[r] for r in MAIN if r in seen]
        if lin and taxid not in out:
            out[taxid] = ";".join(lin)


a = args()
t, p, deps = task(a.task_id)
study = a.study
root = RESULTS / study
exp, tax, man = root / "04_export", root / "05_taxonomy", root / "00_manifest"
ok = [v["sample_id"] for v in deps.values() if v["status"] == "success"]
if not ok:
    block("no specimen of this study completed preprocessing")
# archive non-pipeline tables
for d in (exp, tax):
    if d.exists() and any(d.iterdir()) and not (d / MARK).exists():
        arch = root / f"_archive_pre_reprocess_{TS}" / d.name
        arch.parent.mkdir(parents=True, exist_ok=True)
        if not arch.exists():
            shutil.move(str(d), str(arch))
            log(f"archived {d} -> {arch}")
for d in (exp, tax, man):
    d.mkdir(parents=True, exist_ok=True)

infos = {s: json.loads((man / "specimen_info" / f"{s}.json").read_text()) for s in ok}
lin = {}
for s in ok:
    for k in infos[s]["kreports"]:
        lineage(k, lin)
for L, rn in RANK_NAME.items():
    counts, rel, taxrec, longs = {}, {}, {}, []
    for s in ok:
        df = pd.read_csv(root / "03_kraken2_bracken/specimen" / L / f"{s}.bracken.tsv", sep="\t")
        df["taxonomy_id"] = df["taxonomy_id"].astype(str)
        df["Feature ID"] = "taxid_" + df["taxonomy_id"]
        counts[s] = df.set_index("Feature ID")["new_est_reads"]
        rel[s] = df.set_index("Feature ID")["fraction_total_reads"]
        for x in df.itertuples():
            taxrec["taxid_" + x.taxonomy_id] = (lin.get(x.taxonomy_id) or RANK_PREFIX[L] + clean(x.name), x.taxonomy_id, x.name)
        df["SampleID"] = s
        df["Taxon"] = df["taxonomy_id"].map(lin)
        longs.append(df)
    taxdf = pd.DataFrame([(k, *v) for k, v in taxrec.items()], columns=["Feature ID", "Taxon", "TaxID", "Name"]).sort_values(["Taxon", "Feature ID"])
    order = taxdf["Feature ID"].tolist()
    C = pd.DataFrame(counts).reindex(order).fillna(0)
    R = pd.DataFrame(rel).reindex(order).fillna(0)
    stem = "" if L == "S" else f"{rn}-"
    C.rename_axis("#OTU ID").to_csv(exp / f"{stem}feature-table.tsv", sep="\t")
    R.rename_axis("#OTU ID").to_csv(exp / f"{stem}feature-table-relative.tsv", sep="\t")
    # TSS from estimated counts (explicit denominator = sum of Bracken estimates at this rank)
    (C / C.sum(axis=0)).rename_axis("#OTU ID").to_csv(exp / f"{stem}feature-table-TSS.tsv", sep="\t")
    C.T.rename_axis("SampleID").to_csv(exp / f"{stem}sample-by-feature-table.tsv", sep="\t")
    R.T.rename_axis("SampleID").to_csv(exp / f"{stem}sample-by-feature-table-relative.tsv", sep="\t")
    pd.concat(longs).to_csv(exp / f"{stem}long-table.tsv", sep="\t", index=False)
    taxdf.assign(Confidence="")[["Feature ID", "Taxon", "Confidence"]].to_csv(
        tax / ("taxonomy.tsv" if L == "S" else f"{rn}-taxonomy.tsv"), sep="\t", index=False)
    taxdf[["Feature ID", "Taxon"]].to_csv(tax / ("taxonomy_qiime_import.tsv" if L == "S" else f"{rn}-taxonomy_qiime_import.tsv"),
                                          sep="\t", index=False, header=False)
    log(f"{rn}: {len(order)} features x {C.shape[1]} specimens")

rows, maps = [], []
for d in deps.values():
    s = d["sample_id"]
    i = infos.get(s, {})
    rows.append({"sample_id": s, "Study": study, "preprocessing_status": d["status"],
                 "reason": d["reason"] if d["status"] != "success" else "",
                 "runs": ";".join(i.get("runs", [])) or "NA", "relation": i.get("relation", "NA"),
                 "fastp_reads_before": i.get("fastp_reads_before"), "fastp_reads_after": i.get("fastp_reads_after"),
                 "kraken_classified_fragments": i.get("kraken_classified_fragments"),
                 "kraken_unclassified_fragments": i.get("kraken_unclassified_fragments"),
                 **{f"bracken_est_reads_{L}": i.get("levels", {}).get(L, {}).get("est_reads_total") for L in RANK_NAME},
                 "bracken_read_len": ";".join(map(str, i.get("bracken_read_len", []))) or "NA",
                 "upstream_length_evidence": ";".join(i.get("upstream_length_evidence", [])) or "NA"})
    for r in i.get("runs", []):
        ri = i["run_info"].get(r, {})
        maps.append({"sample_id": s, "run_accession": r, "relation": i.get("relation"), "layout": ri.get("layout"),
                     "host_overall_alignment_rate": ri.get("host_overall_alignment_rate"),
                     "raw_source": ri.get("raw_source_url", ri.get("source")), "sra_spots_read": ri.get("sra_spots_read"),
                     "ena_read_count": ri.get("ena_read_count")})
    for r, dup in (i.get("duplicates_skipped") or {}).items():
        maps.append({"sample_id": s, "run_accession": r, "relation": f"duplicate_upload_of_{dup}_skipped"})
st = pd.DataFrame(rows)
st.to_csv(man / "specimen_status.tsv", sep="\t", index=False, na_rep="NA")
st[st.preprocessing_status == "success"].to_csv(exp / "denominators.tsv", sep="\t", index=False, na_rep="NA")
pd.DataFrame(maps).to_csv(man / "specimen_run_map.tsv", sep="\t", index=False, na_rep="NA")
for d in (exp, tax):
    (d / MARK).write_text(json.dumps({"ts": now(), "specimens": len(ok), "task": a.task_id}))
if study in ("PRJNA613834", "PRJEB76661"):  # new-vs-old check on the same specimens (non-fatal)
    import subprocess
    subprocess.call([sys.executable, str(Path(__file__).resolve().parent.parent / "compare_old_new.py"), study])
n_all = len(deps)
finish("success" if len(ok) == n_all else "partial", f"merged {len(ok)}/{n_all} specimens")
