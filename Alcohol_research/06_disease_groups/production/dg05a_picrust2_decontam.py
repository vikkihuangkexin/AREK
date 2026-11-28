#!/usr/bin/env python3
"""DG05a (post-hoc, disease groups): PICRUSt2 MetaCyc pathway and KO tables with the contributions of contaminant
genera removed, and the HUMAnN / PICRUSt2 function data for the disease-group comparisons.

Contaminant genera (fixed before any function model): Salter 2014 core list (posthoc/contaminants/contaminant_genus_list.tsv,
tier core) + genera removed by the contaminant-pattern check (Bacillus, Acinetobacter) + suspected environmental genus
Taonella (user-named; contributes only in PRJNA690835). A SILVA genus is removed when any component of its composite
name (split on '-', e.g. Burkholderia-Caballeronia-Paraburkholderia) is in that set.
Per sample and function: contaminant fraction = contaminant-genus share of the stratified contribution total
(pathways_out/path_abun_contrib.tsv.gz, KO_metagenome_out/pred_metagenome_contrib.tsv.gz; OTU -> genus via the
dataset's SILVA 138 taxonomy; runs of one sample summed); decontaminated abundance = unstratified abundance x (1 - fraction),
re-closed over all functions (TSS), then the function_deep filter (prevalence >= 0.10, mean >= 1e-4) on the PICRUSt2
sample set. HUMAnN tables are those of function_deep (no stratified contaminant removal for shotgun; reported).
Also writes the decontaminated genus contributions to the filtered pathways (for contributor decomposition) and a
screen of other single-study genera with a mean pathway contribution >= 0.1 % (listed, not removed).
Outputs: disease_groups/function/data/*"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import dglib as D

ROOT = Path("${ALCOHOL_ROOT}"); FDD = D.PH / "function_deep/data"
OD = D.DG / "function/data"; OD.mkdir(parents=True, exist_ok=True)
L = pd.read_csv(D.PH / "contaminants/contaminant_genus_list.tsv", sep="\t"); P = pd.read_csv(D.PH / "contaminants/contaminant_pattern_check.tsv", sep="\t", index_col=0)
CONT = set(L[L.tier == "core"].genus) | set(P.index[P.decision.str.startswith("remove")]) | {"Taonella"}
SRC = {"pathway": ("gut_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance_TSS.tsv", "pathways_out/path_abun_contrib.tsv.gz"),
       "KO": ("gut_16S/16S_v6/function_picrust2/KO_abundance_TSS.tsv", "KO_metagenome_out/pred_metagenome_contrib.tsv.gz")}


def is_cont(g):
    return any(x in CONT for x in str(g).split("-"))


def one_ds(args):
    ds, sub, r2s, keep_paths = args
    p = ROOT / f"Analysis_v3/01_results/{ds}_16Sv6/Functional/external_tools/picrust2_out/{sub}"
    taxds = ds.replace("_feces", "").replace("_saliva", "")
    tx = pd.read_csv(ROOT / f"Results/{taxds}/16S_v6/05_taxonomy/taxonomy.tsv", sep="\t", dtype=str).set_index("Feature ID").Taxon
    gen = tx.map(lambda t: next((x.strip()[3:] for x in t.split(";") if x.strip().startswith("g__")), "") or "unassigned_genus")
    tot, con, gl = [], [], []
    for ch in pd.read_csv(p, sep="\t", usecols=["sample", "function", "taxon", "taxon_function_abun"], chunksize=5_000_000):
        ch = ch[ch["sample"].isin(r2s.index)]
        ch["sample_id"] = ch["sample"].map(r2s); ch["genus"] = ch.taxon.map(gen).fillna("unassigned_genus")
        ch["function"] = ch.function.str.replace(r"^ko:", "", regex=True)          # KO contrib uses 'ko:K00001'
        ch["cont"] = ch.genus.map(is_cont)
        tot.append(ch.groupby(["sample_id", "function"]).taxon_function_abun.sum())
        con.append(ch[ch.cont].groupby(["sample_id", "function"]).taxon_function_abun.sum())
        if keep_paths is not None:
            c2 = ch[ch.function.isin(keep_paths)]
            gl.append(c2.groupby(["function", "genus", "sample_id"]).taxon_function_abun.sum())
    T = pd.concat(tot).groupby(level=[0, 1]).sum(); C = pd.concat(con).groupby(level=[0, 1]).sum() if con else pd.Series(dtype=float)
    G = pd.concat(gl).groupby(level=[0, 1, 2]).sum() if gl else None
    return T, C, G


if __name__ == "__main__":
    meta = pd.read_csv(FDD / "meta_PICRUSt2.tsv", sep="\t", index_col=0)
    idm = pd.read_csv(ROOT / "Results/RUN_Alcohol_4603_Server_20261106/audit/cohort_merge/merge_id_map_16S.tsv", sep="\t", dtype=str)
    idm = idm[idm.sample_id.isin(meta.index)]
    summ = {}
    for tb, (src, sub) in SRC.items():
        rel = pd.read_csv(D.plib.MERGED / src, sep="\t", index_col=0)[meta.index].T
        rel = rel.loc[:, ~rel.columns.isin(["UNMAPPED", "UNINTEGRATED", "UNGROUPED"])]
        jobs = [(ds, sub, g.set_index("run").sample_id, None) for ds, g in idm.groupby("dataset_function")]
        with ProcessPoolExecutor(3) as ex:
            R = list(ex.map(one_ds, jobs))
        T = pd.concat([r[0] for r in R]).groupby(level=[0, 1]).sum(); C = pd.concat([r[1] for r in R]).groupby(level=[0, 1]).sum()
        frac = (C / T).reindex(T.index).fillna(0).unstack().reindex(index=rel.index, columns=rel.columns).fillna(0)
        dec = rel * (1 - frac)
        dec = dec.div(dec.sum(axis=1), axis=0)
        prev, mean = (dec > 0).mean(), dec.mean()
        F = pd.DataFrame(dict(prevalence=prev, mean_relab=mean, mean_contaminant_fraction=frac.mean(),
                              max_study_contaminant_fraction=frac.groupby(meta.Study).mean().max()))
        F["kept"] = (F.prevalence >= 0.10) & (F.mean_relab >= 1e-4)
        F.to_csv(OD / f"filter_PICRUSt2decon_{tb}.tsv", sep="\t")
        dec.loc[:, F.kept].to_csv(OD / f"PICRUSt2decon_{tb}_relab.tsv.gz", sep="\t", compression="gzip")
        frac.groupby(meta.Study).mean().T.to_csv(OD / f"PICRUSt2_{tb}_contaminant_fraction_by_study.tsv", sep="\t")
        summ[tb] = dict(features_kept=int(F.kept.sum()), mean_contaminant_fraction=float(frac.values.mean()),
                        by_study=frac.mean(axis=1).groupby(meta.Study).mean().round(4).to_dict())
        print(tb, summ[tb])
    # decontaminated genus contributions to the kept pathways (shares re-normalised without contaminant genera)
    keep = set(pd.read_csv(OD / "PICRUSt2decon_pathway_relab.tsv.gz", sep="\t", index_col=0, nrows=1).columns)
    jobs = [(ds, SRC["pathway"][1], g.set_index("run").sample_id, keep) for ds, g in idm.groupby("dataset_function")]
    with ProcessPoolExecutor(3) as ex:
        R = list(ex.map(one_ds, jobs))
    G = pd.concat([r[2] for r in R]).groupby(level=[0, 1, 2]).sum().rename("abun").reset_index().rename(columns={"function": "pathway"})
    scr = G.copy(); scr["Study"] = scr.sample_id.map(meta.Study)
    tot = scr.groupby("genus").abun.sum() / scr.abun.sum(); nst = scr[scr.abun > 0].groupby("genus").Study.nunique()
    S1 = pd.DataFrame({"share_of_all_contributions": tot, "n_studies": nst})
    S1["removed"] = S1.index.map(is_cont)
    S1[(S1.share_of_all_contributions >= 1e-3)].sort_values("share_of_all_contributions", ascending=False).to_csv(OD / "picrust2_genus_contribution_screen.tsv", sep="\t")
    print("single-study genera with >= 0.1% of contributions:\n", S1[(S1.n_studies == 1) & (S1.share_of_all_contributions >= 1e-3)].round(4).to_string())
    G = G[~G.genus.map(is_cont)]
    G["share"] = G.abun / G.groupby(["pathway", "sample_id"]).abun.transform("sum")
    rel = pd.read_csv(OD / "PICRUSt2decon_pathway_relab.tsv.gz", sep="\t", index_col=0)
    r = rel.stack().rename("relab"); r.index.names = ["sample_id", "pathway"]
    G = G.join(r, on=["sample_id", "pathway"]); G["contrib_relab"] = G.share * G.relab
    G[["pathway", "genus", "sample_id", "share", "contrib_relab"]].to_csv(OD / "contrib_PICRUSt2decon_pathway_genus.tsv.gz", sep="\t", index=False, compression="gzip")
    D.plib.write_json(OD / "picrust2_decontam_summary.json", dict(contaminant_genera=sorted(CONT), **summ))
