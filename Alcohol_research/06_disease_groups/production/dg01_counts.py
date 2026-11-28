#!/usr/bin/env python3
"""DG01 (post-hoc, disease groups): sample / unit / study counts of every comparison in each stratum
(gut 16S, gut shotgun, gut 16S + shotgun merged panel, oral 16S), the double-arm studies (both groups present) and the
studies holding both AUD and ALD. Also the counts for the HUMAnN / PICRUSt2 function sample sets.
Output: disease_groups/tables/sample_counts.tsv, group_by_study.tsv, estimability.tsv"""
import dglib as D
import pandas as pd

TD = D.DG / "tables"; TD.mkdir(parents=True, exist_ok=True)
G = D.gut_meta(); O = D.oral_meta()
strata = {"gut_16S": G[G.technology == "16S"], "gut_shotgun": G[G.technology == "shotgun"], "gut_merged": G, "oral_16S": O}
# group composition per study
rows = []
for st, S in strata.items():
    if st == "gut_merged":
        continue
    ct = pd.crosstab(S.Study, S.dgroup.fillna("unclassified"))
    for study, r in ct.iterrows():
        rows.append(dict(stratum=st, Study=study, **{g: int(r.get(g, 0)) for g in ["HEALTH", "POP", "AUD", "ALD", "unclassified"]}))
GS = pd.DataFrame(rows); GS.to_csv(TD / "group_by_study.tsv", sep="\t", index=False)
both = GS[(GS.AUD > 0) & (GS.ALD > 0)]
print("studies with both AUD and ALD:\n", both.to_string(index=False))

rows = []
for g1, g2 in D.COMP_A + D.COMP_B:
    for st, S in strata.items():
        T = D.subset(S, g1, g2); da = D.double_arm(T)
        n1, n2 = int((T.Case == 1).sum()), int((T.Case == 0).sum())
        rows.append(dict(comparison=D.cname(g1, g2), family="A_within_study" if (g1, g2) in D.COMP_A else "B_patients_vs_population",
                         stratum=st, n_group1=n1, n_group2=n2, units_group1=int(T[T.Case == 1].unit_id.nunique()), units_group2=int(T[T.Case == 0].unit_id.nunique()),
                         studies_group1=";".join(f"{k}:{v}" for k, v in T[T.Case == 1].Study.value_counts().items()),
                         studies_group2=";".join(f"{k}:{v}" for k, v in T[T.Case == 0].Study.value_counts().items()),
                         n_double_arm=len(da), double_arm_studies=";".join(da),
                         double_arm_detail=";".join(f"{s}({int(((T.Study == s) & (T.Case == 1)).sum())}/{int(((T.Study == s) & (T.Case == 0)).sum())})" for s in da),
                         within_study_estimable=len(da) > 0 and n1 > 0 and n2 > 0))
C = pd.DataFrame(rows); C.to_csv(TD / "sample_counts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(C[["comparison", "stratum", "n_group1", "n_group2", "n_double_arm", "double_arm_detail"]].to_string(index=False))

# function sample sets (same membership as function_deep)
FD = D.PH / "function_deep/data"
fr = []
for line in ["HUMAnN", "PICRUSt2"]:
    m = pd.read_csv(FD / f"meta_{line}.tsv", sep="\t", index_col=0)
    m["dgroup"] = G.dgroup.reindex(m.index)
    for g1, g2 in D.COMP_A + D.COMP_B:
        T = D.subset(m.assign(unit_id=m.unit_id), g1, g2); da = D.double_arm(T)
        fr.append(dict(line=line, comparison=D.cname(g1, g2), n_group1=int((T.Case == 1).sum()), n_group2=int((T.Case == 0).sum()),
                       n_double_arm=len(da), double_arm_studies=";".join(da)))
FR = pd.DataFrame(fr); FR.to_csv(TD / "sample_counts_function.tsv", sep="\t", index=False); print(FR.to_string(index=False))
