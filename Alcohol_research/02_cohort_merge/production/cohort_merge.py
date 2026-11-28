#!/usr/bin/env python3
"""Formal cohort merge of the Alcohol 4603 reprocessing (user 2026-11-16).

Rules (user 2026-11-16, MERGE_SPEC_zh.md):
- merged separately per stratum (gut_16S, gut_shotgun, oral_16S) and per data type; 16S and shotgun never merged together
- every unified-route sample with data available is included (not only main-comparison samples); selection is done
  downstream with cohort_metadata_final.tsv (in_main_comparison, low-depth flags, 16S_subregion, short_read_flag, ...)
- 16S: v6 main set and v5 sensitivity set. Per source dataset: keep the runs mapped in merge_id_map_16S.tsv (region_used
  for PRJNA575744/PRJNA634528, roster runs for PRJNA529415, PRJNA867698 forward/reverse subsets), sum runs of the same
  specimen on raw counts (PRJNA525701 technical runs), aggregate OTU97 counts to phylum..genus with that dataset's own
  SILVA 138 taxonomy, then merge across datasets by lineage name. PICRUSt2 KO / EC / MetaCyc unstratified tables per
  dataset (two PRJNA867698 subsets predicted separately) combined by sample.
- shotgun: Bracken counts at six ranks (species..phylum) merged by NCBI taxid; HUMAnN pathway / KO / EC unstratified,
  CPM and RPK-based abundance ("count" set); UNMAPPED / UNINTEGRATED / UNGROUPED kept in separate QC tables and left
  out of the feature tables and of the TSS denominator. UniRef90 gene families and stratified tables are not merged.
- feature ids: KO K00001 (no ko: prefix), MetaCyc id without description (descriptions in function_descriptions/),
  HUMAnN sample suffixes removed; columns are roster sample_id.
- every table also written as TSS relative abundance; original counts / CPM / predicted abundances kept.
- sources are read from audit/cohort_merge/merge_input_manifest.tsv and their sha256 is checked against it.
Output: Results/COHORT_MERGED_<date>/ (refuses to overwrite an existing directory).
Usage: cohort_merge.py [--out DIR]
"""
import argparse, gzip, hashlib, json, re, shutil, sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); RUN = R / "RUN_Alcohol_4603_Server_20261106"; CM = RUN / "audit/cohort_merge"
PIC_MAP = Path("${CONDA_ROOT}/envs/picrust2/lib/python3.12/site-packages/picrust2/default_files/description_mapfiles")
LEVELS = [("phylum", "p"), ("class", "c"), ("order", "o"), ("family", "f"), ("genus", "g")]
PREFIX = ["d", "p", "c", "o", "f", "g"]
RANKS = ["species", "genus", "family", "order", "class", "phylum"]
SPECIAL = ["UNMAPPED", "UNINTEGRATED", "UNGROUPED"]
HSUF = re.compile(r"_(Abundance-CPM|Abundance-RPKs|Abundance|Coverage)$")

ap = argparse.ArgumentParser(); ap.add_argument("--out", default=str(R / f"COHORT_MERGED_{datetime.now(timezone.utc):%Y%m%d}"))
a = ap.parse_args(); OUT = Path(a.out)
if OUT.exists():
    sys.exit(f"{OUT} exists; refusing to overwrite (archive it first)")
OUT.mkdir(parents=True)
LOG = {"started_utc": datetime.now(timezone.utc).isoformat(), "script": str(Path(__file__).resolve()), "sources": [], "tables": []}


def log(msg):
    print(f"[{datetime.now(timezone.utc):%H:%M:%S}] {msg}", flush=True)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


meta = pd.read_csv(CM / "cohort_metadata_final.tsv", sep="\t", dtype=str).set_index("sample_id")
idm = pd.read_csv(CM / "merge_id_map_16S.tsv", sep="\t", dtype=str)
man = pd.read_csv(CM / "merge_input_manifest.tsv", sep="\t", dtype=str)
meta["stratum"] = meta.body + "_" + meta.assay
uni = meta[meta.route == "unified"]


def source(dataset, dtype):
    """Manifest row -> path; verifies status and sha256 (recorded in MERGE_LOG.json)."""
    r = man[(man.dataset == dataset) & (man.data_type == dtype)]
    assert len(r) == 1, (dataset, dtype, len(r))
    r = r.iloc[0]
    assert r.status == "ready", (dataset, dtype, r.status)
    p = Path(r.source_path)
    if r.sha256 not in ("skipped_large", "") and isinstance(r.sha256, str):
        s = sha256(p); assert s == r.sha256, f"sha256 mismatch {p}"
    LOG["sources"].append({"dataset": dataset, "data_type": dtype, "path": str(p), "sha256": r.sha256})
    return p


def write(df, rel, kind, note=""):
    """Write a features x samples table (first column feature_id) and its TSS version."""
    df = df.loc[(df != 0).any(axis=1)]                          # drop features absent from every sample of this table
    df = df.sort_index(); df = df[sorted(df.columns)]
    df.index.name = "feature_id"
    p = OUT / rel; p.parent.mkdir(parents=True, exist_ok=True)
    integral = bool(np.all(np.mod(df.values, 1) == 0))
    (df.astype("int64") if integral else df).to_csv(p, sep="\t")
    tot = df.sum()
    tss = df / tot.replace(0, np.nan)
    tss.to_csv(p.with_name(p.name.replace(".tsv", "_TSS.tsv")), sep="\t", float_format="%.10g")
    LOG["tables"].append({"table": rel, "tss_table": rel.replace(".tsv", "_TSS.tsv"), "kind": kind, "n_features": df.shape[0],
                          "n_samples": df.shape[1], "integer_counts": integral, "zero_total_samples": list(tot.index[tot == 0]), "note": note})
    log(f"{rel}: {df.shape[0]} features x {df.shape[1]} samples")


# ------------------------------------------------------------------ 16S
def lineage(tax, level_idx):
    """SILVA lineage truncated at the level; missing ranks filled with an empty '<p>__' (QIIME collapse style)."""
    t = str(tax).replace("; ", ";").strip()
    if t in ("Unassigned", "", "nan"):
        return "Unassigned"
    parts = {x.split("__", 1)[0]: x for x in t.split(";") if "__" in x}
    return ";".join(parts.get(p, f"{p}__") for p in PREFIX[:level_idx + 2])


def runs_to_samples(t, sel):
    """t: features x runs; sel: id-map rows (run, sample_id). Keep mapped runs, sum per sample."""
    sel = sel[sel.run.isin(t.columns)]
    x = t[list(sel.run)]
    x.columns = list(sel.sample_id)
    return x.T.groupby(level=0).sum().T


def merge_16S(ver):
    dcol, fcol, inflag = (("dataset_v6", "function_dataset_v6", "run_in_v6") if ver == "v6" else ("dataset_v5", "function_dataset_v5", "run_in_v5"))
    sel16 = idm[idm.sample_id.isin(uni.index) & (idm[inflag] == "True")].copy()
    sel16["stratum"] = sel16.sample_id.map(meta.stratum)
    tax = {st: {lv: [] for lv, _ in LEVELS} for st in ("gut_16S", "oral_16S")}
    finfo = {lv: {} for lv, _ in LEVELS}
    for ds, sel in sel16.groupby(dcol):
        t = pd.read_csv(source(ds, f"taxonomy_16S_{ver}_OTU_counts"), sep="\t", skiprows=1, index_col=0)
        tx = pd.read_csv(source(ds, f"taxonomy_16S_{ver}_SILVA"), sep="\t", index_col=0)["Taxon"]
        assert set(t.index) <= set(tx.index), ds
        s = runs_to_samples(t, sel)
        for i, (lv, _) in enumerate(LEVELS):
            lab = t.index.map(lambda f: lineage(tx[f], i))
            g = s.groupby(lab).sum()
            for st, ss in sel.groupby("stratum"):
                tax[st][lv].append(g[sorted(ss.sample_id.unique())])
            for L in g.index:
                finfo[lv][L] = L
    for st in tax:
        for lv, _ in LEVELS:
            if not tax[st][lv]:
                continue
            df = pd.concat(tax[st][lv], axis=1).fillna(0)
            assert not df.columns.duplicated().any(), (st, lv)
            write(df, f"{st}/16S_{ver}/taxonomy/{lv}_counts.tsv", f"16S_{ver}_taxonomy_counts",
                  "OTU97 counts aggregated within each dataset to SILVA 138 lineage at this level, then merged by lineage")
            info = pd.DataFrame({"feature_id": sorted(df.index)})
            for p, nm in zip(PREFIX, ["domain", "phylum", "class", "order", "family", "genus"]):
                info[nm] = info.feature_id.map(lambda L: next((x.split("__", 1)[1] for x in L.split(";") if x.startswith(p + "__")), ""))
            info["name_at_level"] = info[lv]
            info.to_csv(OUT / f"{st}/16S_{ver}/taxonomy/{lv}_feature_info.tsv", sep="\t", index=False)
    fun = {st: {k: [] for k in ("KO", "EC", "MetaCyc_pathway")} for st in ("gut_16S", "oral_16S")}
    for fd, sel in sel16.groupby(fcol):
        dsname = fd + ("_16Sv6" if ver == "v6" else "")
        for k in ("KO", "EC", "MetaCyc_pathway"):
            t = pd.read_csv(source(dsname, f"function_picrust2_{ver}_{k}"), sep="\t", index_col=0)
            if k == "KO":
                t.index = t.index.str.replace(r"^ko:", "", regex=True)
            s = runs_to_samples(t, sel)
            for st, ss in sel.groupby("stratum"):
                keep = sorted(set(ss.sample_id) & set(s.columns))
                fun[st][k].append(s[keep])
    for st in fun:
        for k in fun[st]:
            if fun[st][k]:
                df = pd.concat(fun[st][k], axis=1).fillna(0)
                assert not df.columns.duplicated().any(), (st, k)
                write(df, f"{st}/16S_{ver}/function_picrust2/{k}_abundance.tsv", f"16S_{ver}_picrust2_{k}",
                      "PICRUSt2 2.6.3 predicted abundance (unstratified), per dataset, combined by sample")


# ------------------------------------------------------------------ shotgun
def merge_shotgun():
    sh = uni[uni.assay == "shotgun"]
    lin = {r: {} for r in RANKS}; conflicts = {r: 0 for r in RANKS}
    for rank in RANKS:
        parts = []
        for study, g in sh[sh.unified_taxonomy_available == "yes"].groupby("Study"):
            t = pd.read_csv(source(study, f"taxonomy_bracken_{rank}_counts"), sep="\t", skiprows=0, index_col=0, comment=None)
            if t.index.name and t.index.name.startswith("#"):
                pass
            miss = set(g.index) - set(t.columns); assert not miss, (study, rank, sorted(miss)[:3])
            parts.append(t[sorted(g.index)])
            tx = pd.read_csv(source(study, f"taxonomy_bracken_{rank}_taxonomy"), sep="\t", index_col=0)["Taxon"]
            for k, v in tx.items():
                if k in lin[rank] and lin[rank][k] != v:
                    conflicts[rank] += 1
                lin[rank].setdefault(k, v)
        for st in sorted(sh.stratum.unique()):
            df = pd.concat(parts, axis=1).fillna(0)
            df = df[[c for c in df.columns if meta.loc[c, "stratum"] == st]]
            assert not df.columns.duplicated().any()
            write(df, f"{st}/bracken/{rank}_counts.tsv", "bracken_counts", "Bracken estimated reads (Kraken2 Standard-8 2022-12-09, t=10), merged by NCBI taxid")
            lt = pd.DataFrame({"feature_id": sorted(df.loc[(df != 0).any(axis=1)].index)})
            lt["lineage"] = lt.feature_id.map(lin[rank])
            for p, nm in zip(PREFIX + ["s"], ["domain", "phylum", "class", "order", "family", "genus", "species"]):
                lt[nm] = lt.lineage.map(lambda L: next((x.split("__", 1)[1] for x in str(L).split(";") if x.startswith(p + "__")), ""))
            lt.to_csv(OUT / f"{st}/bracken/{rank}_taxonomy.tsv", sep="\t", index=False)
    LOG["bracken_lineage_conflicts_across_studies"] = conflicts
    desc = {"MetaCyc_pathway": {}, "KO": {}, "EC": {}}
    for dt, unit, kind in (("pathabundance", "cpm", "MetaCyc_pathway"), ("pathabundance", "rpk", "MetaCyc_pathway"), ("KO", "cpm", "KO"),
                           ("KO", "rpk", "KO"), ("EC", "cpm", "EC"), ("EC", "rpk", "EC")):
        parts, qc = [], []
        for study, g in sh[sh.unified_function_available == "yes"].groupby("Study"):
            p = source(study, f"function_humann_{dt}_{unit}")
            t = pd.read_csv(p, sep="\t", index_col=0)
            t = t[~t.index.astype(str).str.contains("|", regex=False)]
            t.columns = [HSUF.sub("", c) for c in t.columns]
            assert not t.columns.duplicated().any(), p
            miss = set(g.index) - set(t.columns); assert not miss, (study, dt, sorted(miss)[:3])
            t = t[sorted(g.index)]
            ids = t.index.astype(str)
            if kind == "MetaCyc_pathway":
                sp = ids.str.split(": ", n=1)
                for x in sp:
                    if len(x) == 2:
                        desc[kind].setdefault(x[0], x[1])
                t.index = [x[0] for x in sp]
            if kind == "KO":
                t.index = ids.str.replace(r"^(ko|KO):", "", regex=True)
            assert not t.index.duplicated().any(), p
            qc.append(t.reindex(SPECIAL)); parts.append(t.drop(index=[s for s in SPECIAL if s in t.index]))
        for st in sorted(sh.stratum.unique()):
            df = pd.concat(parts, axis=1).fillna(0)
            df = df[[c for c in df.columns if meta.loc[c, "stratum"] == st]]
            name = {"pathabundance": "MetaCyc_pathway", "KO": "KO", "EC": "EC"}[dt]
            write(df, f"{st}/humann/{name}_{unit}.tsv", f"humann_{name}_{unit}",
                  ("CPM as produced by HUMAnN renorm (denominator includes UNMAPPED/UNINTEGRATED/UNGROUPED)" if unit == "cpm"
                   else "RPK-based abundance (HUMAnN native unit before renorm), used as the count set")
                  + "; TSS denominator excludes the special rows")
            q = pd.concat(qc, axis=1)
            q = q[[c for c in q.columns if meta.loc[c, "stratum"] == st]].T
            q.index.name = "sample_id"
            q.to_csv(OUT / f"{st}/humann/{name}_{unit}_special_rows.tsv", sep="\t")
    # descriptions: HUMAnN named tables first, PICRUSt2 map files as fallback
    for study in sh.Study.unique():
        for kind, f in (("KO", f"{study}_KO_cpm_named.tsv"), ("EC", f"{study}_EC_cpm_named.tsv")):
            p = R / study / "06_humann/merged" / f
            if p.exists():
                for line in open(p):
                    k = line.split("\t", 1)[0]
                    if ": " in k and "|" not in k:
                        i, n = k.split(": ", 1); desc[kind].setdefault(i, n)
    pic = {"MetaCyc_pathway": "metacyc_pathways_info.txt.gz", "KO": "ko_info.tsv.gz", "EC": "ec_level4_info.tsv.gz"}
    rows = {}
    for kind, f in pic.items():
        src = {k: "humann3.9" for k in desc[kind]}
        with gzip.open(PIC_MAP / f, "rt") as fh:
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) >= 2:
                    i = x[0].replace("ko:", "").replace("EC:", "")
                    if i not in desc[kind]:
                        desc[kind][i] = x[1]; src[i] = "picrust2_mapfile"
        d = pd.DataFrame({"feature_id": sorted(desc[kind])}); d["name"] = d.feature_id.map(desc[kind]); d["name_source"] = d.feature_id.map(src)
        (OUT / "function_descriptions").mkdir(exist_ok=True)
        d.to_csv(OUT / f"function_descriptions/{kind}_descriptions.tsv", sep="\t", index=False)
        rows[kind] = len(d)
    LOG["descriptions"] = rows


# ------------------------------------------------------------------ run
log(f"output {OUT}")
merge_16S("v6"); merge_16S("v5"); merge_shotgun()
md = OUT / "metadata"; md.mkdir()
for f in ("cohort_metadata_final.tsv", "cohort_metadata_final_COLUMNS_zh.md", "merge_id_map_16S.tsv", "merge_input_manifest.tsv", "MERGE_SPEC_zh.md"):
    shutil.copy2(CM / f, md / f)
shutil.copytree(CM / "crosswalk", OUT / "crosswalk")
ext = man[man.status == "external"]
for r in ext.itertuples():
    d = OUT / "external" / r.study; d.mkdir(parents=True, exist_ok=True)
    shutil.copy2(r.source_path, d / Path(r.source_path).name)
    if isinstance(r.id_map, str) and r.id_map and Path(r.id_map).exists():
        shutil.copy2(r.id_map, d / "PROVENANCE.json")
# sample index: which merged tables contain each sample
idx = {}
for t in LOG["tables"]:
    cols = pd.read_csv(OUT / t["table"], sep="\t", nrows=0, index_col=0).columns
    key = t["table"].rsplit("/", 1)[0] if "taxonomy" in t["table"] or "bracken" in t["table"] else t["table"].replace(".tsv", "")
    for c in cols:
        idx.setdefault(c, set()).add(key)
si = pd.DataFrame({"sample_id": sorted(idx)}); si["stratum"] = si.sample_id.map(meta.stratum); si["tables"] = si.sample_id.map(lambda s: ";".join(sorted(idx[s])))
si.to_csv(md / "sample_index.tsv", sep="\t", index=False)
LOG["finished_utc"] = datetime.now(timezone.utc).isoformat(); LOG["script_sha256"] = sha256(Path(__file__).resolve())
(OUT / "MERGE_LOG.json").write_text(json.dumps(LOG, indent=1))
log("done")
