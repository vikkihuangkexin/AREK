#!/usr/bin/env python3
"""DG05f (post-hoc, disease groups): check of significant pathways with extreme fold (< 0.2 or > 5; FE main models):
is the effect produced by one arm being (almost) all zero in the identifying studies? Reports detection and mean
relative abundance per arm inside the double-arm studies, the MaAsLin 3 raw p (0 = below double precision), and the
share of the within-study difference contributed by unassigned genera (PICRUSt2) / unclassified (HUMAnN).
Output: disease_groups/function/tables/extreme_fold_check.tsv"""
import pandas as pd, numpy as np
import dglib as D
FN = D.DG / "function"; J = pd.read_csv(FN / "jobs.tsv", sep="\t"); J = J[(J.model == "FE") & (J.table == "pathway")]
rows = []
for j in J.itertuples():
    T = pd.read_csv(FN / f"tables/da_{j.line}_pathway_{j.comparison}.tsv", sep="\t", index_col=0)
    S = T[T.sig_abundance & ((T.fold < 0.2) | (T.fold > 5))]
    if not len(S):
        continue
    m = pd.read_csv(FN / f"meta/{j.job}.tsv", sep="\t", index_col=0); X = pd.read_csv(j.data, sep="\t", index_col=0).loc[m.index]
    da = [s for s in m.Study.unique() if m[m.Study == s].Group.nunique() == 2]; I = m[m.Study.isin(da)]
    R = pd.read_csv(FN / f"maaslin3/{j.job}.tsv", sep="\t"); R = R[R.model == "abundance"].set_index("feature")
    cf = FN / f"tables/contrib_{j.line}_pathway_{j.comparison}_FE.tsv"
    C = pd.read_csv(cf, sep="\t") if cf.exists() else None
    for pw, r in S.iterrows():
        g1 = I.index[I.Group == 1]; g0 = I.index[I.Group == 0]
        un = np.nan
        if C is not None:
            c = C[C.pathway == pw]
            un = c[c.genus.isin(["unassigned_genus", "unclassified"])].pct_of_delta_within.sum() if len(c) else np.nan
        rows.append(dict(line=j.line, comparison=j.comparison, pathway=pw, name=r["name"], fold=r.fold, q=r.ab_q, maaslin3_raw_p=R.pval_individual.get(pw),
                         double_arm=";".join(da), n_group1=len(g1), n_group2=len(g0),
                         detected_group1=int((X.loc[g1, pw] > 0).sum()), detected_group2=int((X.loc[g0, pw] > 0).sum()),
                         mean_relab_group1=X.loc[g1, pw].mean(), mean_relab_group2=X.loc[g0, pw].mean(),
                         one_arm_mostly_zero=bool(min((X.loc[g1, pw] > 0).mean(), (X.loc[g0, pw] > 0).mean()) < 0.5),
                         pct_delta_from_unassigned=un))
O = pd.DataFrame(rows).sort_values(["comparison", "fold"]); O.to_csv(FN / "tables/extreme_fold_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(O.drop(columns=["name", "double_arm"]).to_string(index=False))
