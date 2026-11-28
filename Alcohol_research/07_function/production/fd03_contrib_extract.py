#!/usr/bin/env python3
"""FD03 (post-hoc, function_deep): genus-level contributions to every filtered MetaCyc pathway (both lines), from
per-study stratified outputs that are not part of the frozen merge:
  HUMAnN 3.9: Results/<Study>/06_humann/merged/<Study>_pathabundance_cpm_stratified.tsv (rows 'PWY: name|g__G.s__S' or
              '|unclassified'); genus = g__ part, species-unresolved rows -> 'unclassified'.
  PICRUSt2 2.6: Analysis_v3/01_results/<dataset>_16Sv6/Functional/external_tools/picrust2_out/pathways_out/
              path_abun_contrib.tsv.gz (taxon_function_abun per OTU); OTU -> genus via the dataset's SILVA 138
              Results/<Study>/16S_v6/05_taxonomy/taxonomy.tsv; run -> sample_id via audit/cohort_merge/merge_id_map_16S.tsv
              (runs of one sample summed). Unassigned genus -> 'unassigned_genus'.
Per sample and pathway, each genus's share of the stratified total is multiplied by the sample's unstratified relative
abundance of the pathway (data/<line>_pathway_relab.tsv.gz), so genus contributions add up exactly to the relative
abundance that was modelled. Output: data/contrib_<line>_pathway_genus.tsv.gz (pathway, genus, sample_id, share, contrib_relab)."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd

FD = Path(__file__).resolve().parents[1]; DD = FD / "data"; ROOT = Path("${ALCOHOL_ROOT}")


def humann_study(args):
    study, paths, samples = args
    p = ROOT / f"Results/{study}/06_humann/merged/{study}_pathabundance_cpm_stratified.tsv"
    D = pd.read_csv(p, sep="\t", index_col=0)
    D.columns = [c.replace("_Abundance-CPM", "").replace("_Abundance", "") for c in D.columns]
    D = D[[c for c in D.columns if c in samples]]
    idx = D.index.to_series()
    pw = idx.str.split("|").str[0].str.split(":").str[0]; tax = idx.str.split("|").str[1]
    keep = pw.isin(paths) & tax.notna()
    D = D[keep.values]; pw = pw[keep]; tax = tax[keep]
    D["pathway"] = pw.values; D["genus"] = [t.split(".s__")[0][3:] if t.startswith("g__") else "unclassified" for t in tax]
    L = D.groupby(["pathway", "genus"]).sum().stack().rename("abun").reset_index().rename(columns={"level_2": "sample_id"})
    return L[L.abun > 0]


def picrust_ds(args):
    ds, paths, r2s = args
    p = ROOT / f"Analysis_v3/01_results/{ds}_16Sv6/Functional/external_tools/picrust2_out/pathways_out/path_abun_contrib.tsv.gz"
    taxds = ds.replace("_feces", "").replace("_saliva", "")   # region / primer datasets keep their own taxonomy folder
    tx = pd.read_csv(ROOT / f"Results/{taxds}/16S_v6/05_taxonomy/taxonomy.tsv", sep="\t", dtype=str).set_index("Feature ID").Taxon
    gen = tx.map(lambda t: next((x.strip()[3:] for x in t.split(";") if x.strip().startswith("g__")), "") or "unassigned_genus")
    out = []
    for ch in pd.read_csv(p, sep="\t", usecols=["sample", "function", "taxon", "taxon_function_abun"], chunksize=5_000_000):
        ch = ch[ch.function.isin(paths) & ch["sample"].isin(r2s.index)]
        ch["sample_id"] = ch["sample"].map(r2s); ch["genus"] = ch.taxon.map(gen).fillna("unassigned_genus")
        out.append(ch.groupby(["function", "genus", "sample_id"]).taxon_function_abun.sum())
    L = pd.concat(out).groupby(level=[0, 1, 2]).sum().rename("abun").reset_index().rename(columns={"function": "pathway"})
    return L[L.abun > 0]


def finish(L, rel):
    L = L.groupby(["pathway", "genus", "sample_id"]).abun.sum().reset_index()
    L["share"] = L.abun / L.groupby(["pathway", "sample_id"]).abun.transform("sum")
    r = rel.stack().rename("relab"); r.index.names = ["sample_id", "pathway"]
    L = L.join(r, on=["sample_id", "pathway"]); L["contrib_relab"] = L.share * L.relab
    return L[["pathway", "genus", "sample_id", "share", "contrib_relab"]]


if __name__ == "__main__":
    for line in ["HUMAnN", "PICRUSt2"]:
        rel = pd.read_csv(DD / f"{line}_pathway_relab.tsv.gz", sep="\t", index_col=0); meta = pd.read_csv(DD / f"meta_{line}.tsv", sep="\t", index_col=0)
        paths = set(rel.columns)
        if line == "HUMAnN":
            jobs = [(s, paths, set(meta.index)) for s in sorted(meta.Study.unique())]
            with ProcessPoolExecutor(8) as ex:
                L = pd.concat(list(ex.map(humann_study, jobs)), ignore_index=True)
        else:
            idm = pd.read_csv(ROOT / "Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge/merge_id_map_16S.tsv", sep="\t", dtype=str)
            idm = idm[idm.sample_id.isin(meta.index)]
            jobs = [(ds, paths, g.set_index("run").sample_id) for ds, g in idm.groupby("dataset_function")]
            with ProcessPoolExecutor(6) as ex:
                L = pd.concat(list(ex.map(picrust_ds, jobs)), ignore_index=True)
        L = finish(L, rel)
        cov = L.groupby(["pathway", "sample_id"]).share.sum()
        print(line, "rows", len(L), "pathways", L.pathway.nunique(), "samples", L.sample_id.nunique(), "of", len(meta),
              "share sums ok", bool(np.allclose(cov, 1)))
        L.to_csv(DD / f"contrib_{line}_pathway_genus.tsv.gz", sep="\t", index=False, compression="gzip")
