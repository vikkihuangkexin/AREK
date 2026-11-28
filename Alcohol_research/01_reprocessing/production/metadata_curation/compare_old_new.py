#!/usr/bin/env python3
"""Compare new specimen-level genus profiles with previous results of the same specimens.

PRJNA613834: previous run-level tables archived in Results/PRJNA613834/_archive_pre_reprocess_*/04_export.
PRJEB76661: previous per-run Bracken G files inside Results/PRJEB76661_155.zip (origin unresolved).
Metrics per specimen on genus relative abundance (shared genus names): Spearman rho,
Bray-Curtis dissimilarity, number of genera. Output: <run_dir>/audit/old_new_comparison/<Study>.tsv
"""
import sys, tarfile, zipfile, io
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
RES = Path("${ALCOHOL_ROOT}/Results")


def new_genus(study):
    ft = pd.read_csv(RES / study / "04_export/genus-feature-table.tsv", sep="\t", index_col=0)
    tx = pd.read_csv(RES / study / "05_taxonomy/genus-taxonomy.tsv", sep="\t", index_col=0)
    ft.index = tx.loc[ft.index, "Taxon"].str.split(";").str[-1].str.replace("g__", "", regex=False)
    ft = ft.groupby(level=0).sum()
    return ft / ft.sum()


def compare(old, new, pairs):
    rows = []
    for sid, old_cols in pairs.items():
        if sid not in new.columns or not all(c in old.columns for c in old_cols):
            rows.append({"sample_id": sid, "status": "not_comparable"}); continue
        o = old[old_cols].sum(axis=1); o = o / o.sum() if o.sum() else o
        n = new[sid]
        idx = o.index.union(n.index)
        o, n = o.reindex(idx, fill_value=0), n.reindex(idx, fill_value=0)
        rho = spearmanr(o, n).correlation
        bc = float(np.abs(o - n).sum() / (o + n).sum()) if (o + n).sum() else np.nan
        rows.append({"sample_id": sid, "old_columns": ";".join(old_cols), "status": "ok", "spearman_rho": rho,
                     "bray_curtis": bc, "old_genera": int((o > 0).sum()), "new_genera": int((n > 0).sum())})
    return pd.DataFrame(rows)


def main(study):
    out = RUN / "audit/old_new_comparison"; out.mkdir(parents=True, exist_ok=True)
    new = new_genus(study)
    rm = pd.read_csv(RES / study / "00_manifest/specimen_run_map.tsv", sep="\t", dtype=str)
    rm = rm[~rm.relation.fillna("").str.startswith("duplicate")]
    pairs = rm.groupby("sample_id").run_accession.apply(list).to_dict()
    if study == "PRJNA613834":
        arch = sorted(RES.glob(f"{study}/_archive_pre_reprocess_*/04_export/genus-feature-table.tsv"))
        if not arch:
            print("no archived previous table"); return
        o = pd.read_csv(arch[-1], sep="\t", index_col=0)
        tx = pd.read_csv(arch[-1].parent.parent / "05_taxonomy/genus-taxonomy.tsv", sep="\t", index_col=0)
        o.index = tx.loc[o.index, "Taxon"].str.split(";").str[-1].str.replace("g__", "", regex=False)
        old = o.groupby(level=0).sum()
        source = str(arch[-1])
    elif study == "PRJEB76661":
        z = zipfile.ZipFile(RES / "PRJEB76661_155.zip")
        tb = tarfile.open(fileobj=io.BytesIO(z.read("prjeb76661_155runs_per_sample_outputs.tar.gz")))
        cols = {}
        for m in tb.getmembers():
            if m.name.endswith(".bracken.tsv") and m.isfile():
                run = Path(m.name).parent.name
                df = pd.read_csv(tb.extractfile(m), sep="\t")
                if "taxonomy_lvl" in df and (df.taxonomy_lvl == "G").all():
                    cols[run] = df.set_index("name")["new_est_reads"]
        old = pd.DataFrame(cols).fillna(0)
        source = "Results/PRJEB76661_155.zip (per-run Bracken G; processing origin unresolved)"
        pairs = {k: [r for r in v if r in old.columns] or v for k, v in pairs.items()}
    else:
        return
    res = compare(old, new, pairs)
    res.insert(0, "Study", study); res["previous_source"] = source
    res.to_csv(out / f"{study}.tsv", sep="\t", index=False, na_rep="NA")
    ok = res[res.status == "ok"]
    print(study, "compared", len(ok), "median rho", ok.spearman_rho.median() if len(ok) else "NA", "median BC", ok.bray_curtis.median() if len(ok) else "NA")


if __name__ == "__main__":
    main(sys.argv[1])
