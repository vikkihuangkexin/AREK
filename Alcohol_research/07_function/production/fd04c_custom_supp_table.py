#!/usr/bin/env python3
"""FD04c (post-hoc, function_deep; exploratory): per-KO table of the custom alcohol gene sets from the supplementary
MaAsLin 3 run (FD04b) plus the set-level fgsea results. Output: tables/custom_genesets_supp_KO_results.tsv,
tables/custom_genesets_supp_enrichment.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
FD = Path(__file__).resolve().parents[1]; RS, TD = FD / "results/supp_custom", FD / "tables"
G = pd.read_csv(FD / "data/genesets_long.tsv", sep="\t"); C = G[G.collection == "custom_alcohol"][["set_id", "set_name", "KO"]]
L = pd.read_csv(TD / "custom_genesets_KO_list.tsv", sep="\t")
rows, enr = [], []
for line in ["HUMAnN", "PICRUSt2"]:
    R = pd.read_csv(RS / f"{line}_KO_all_supp.tsv", sep="\t")
    F = pd.read_csv(FD / f"data/filter_{line}_KO.tsv", sep="\t", index_col=0)
    ab = R[R.model == "abundance"].set_index("feature"); pr = R[R.model == "prevalence"].set_index("feature")
    for r in C.itertuples():
        d = dict(line=line, set_id=r.set_id, set_name=r.set_name, KO=r.KO,
                 in_table=r.KO in F.index, prevalence=F.prevalence.get(r.KO, np.nan), mean_relab=F.mean_relab.get(r.KO, np.nan),
                 in_main_filter=bool(F.kept.get(r.KO, False)), tested_supp=r.KO in ab.index)
        if r.KO in ab.index:
            a = ab.loc[r.KO]; d.update(ab_coef=a.coef, fold=2 ** a.coef, fold_ci_low=2 ** (a.coef - 1.96 * a.stderr), fold_ci_high=2 ** (a.coef + 1.96 * a.stderr),
                                     ab_q=a.qval_individual, pr_logodds=pr.coef.get(r.KO, np.nan), pr_q=pr.qval_individual.get(r.KO, np.nan))
        rows.append(d)
    enr.append(pd.read_csv(RS / f"{line}_custom_alcohol_supp.tsv", sep="\t"))
T = pd.DataFrame(rows).merge(L.drop_duplicates(["set", "KO"]).rename(columns={"set": "set_id"}), on=["set_id", "KO"], how="left")
T.to_csv(TD / "custom_genesets_supp_KO_results.tsv", sep="\t", index=False)
pd.concat(enr).to_csv(TD / "custom_genesets_supp_enrichment.tsv", sep="\t", index=False)
print(T.groupby(["line", "set_id"]).agg(n=("KO", "size"), tested=("tested_supp", "sum"), sig=("ab_q", lambda x: int((x < 0.2).sum()))))
s = T[T.ab_q < 0.2]; print(s[["line", "set_id", "KO", "fold", "ab_q"]].to_string())
