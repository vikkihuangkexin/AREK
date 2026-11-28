#!/usr/bin/env python3
"""P05 (post-hoc): (1) gut shotgun Alcohol vs Health by context: PRJEB6337 (clinical alcoholic cirrhosis) alone vs the
3 population-drinking double-arm studies (same feature set and CLR as the main shotgun panel);
(2) PRJEB6337 etiology: alcoholic cirrhosis (AC) vs non-alcoholic cirrhosis (NAC), AC vs Health, NAC vs Health; genera
classed alcohol_specific / cirrhosis_shared / uncertain (rules in posthoc_plan.yaml). Sensitivity: AC restricted to
alcohol-only etiology (Qin 2014 Table S1: HBV related=N, other causes=N; descriptive, small n).
Outputs: posthoc/shotgun_context/..."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

OUT = plib.PH / "shotgun_context"; OUT.mkdir(exist_ok=True)
MS = plib.master()
d = lib.RR / "results/gut_shotgun/alcohol_vs_health/bracken/M1/tables"
clr = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0); ft = pd.read_csv(d / "filter_table.tsv", sep="\t", index_col=0)
S = pd.read_csv(d / "sample_set.tsv", sep="\t", index_col=0); main = pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0)
Y = clr[[f for f in clr.columns if ft.loc[f, "tested"]]]; lab = ft.label.reindex(Y.columns)


def fit(Sx, Yx):
    X = lib.design(Sx)
    r = plib.ols_named(Yx.loc[Sx.index].values, X, Sx.unit_id.values, ["Case"])["Case"]; r.index = Yx.columns; r["q"] = lib.bh(r.p).values
    return r


POP = ["PRJEB36820", "PRJEB9576", "PRJNA531203"]
r_clin = fit(S[S.Study == "PRJEB6337"], Y)
r_pop = fit(S[S.Study.isin(POP)], Y)
T = pd.DataFrame({"label": lab, "main_beta": main.beta, "main_q": main.q})
T = T.join(r_clin[["beta", "ci_low", "ci_high", "p", "q", "method"]].add_prefix("PRJEB6337_")).join(r_pop[["beta", "ci_low", "ci_high", "p", "q", "method"]].add_prefix("population3_"))
T["same_direction"] = np.sign(T.PRJEB6337_beta) == np.sign(T.population3_beta)


def cls(x):
    a, b = x.PRJEB6337_q < .2, x.population3_q < .2
    if a and b:
        return "both_contexts_same_direction" if x.same_direction else "both_contexts_opposite"
    return "clinical_cirrhosis_only" if a else "population_only" if b else "neither"


T["context_pattern"] = T.apply(cls, axis=1)
n = {"PRJEB6337": S[S.Study == "PRJEB6337"].Case.astype(int).value_counts().to_dict(), "population3": {f"{a}|Case={b}": int(v) for (a, b), v in S[S.Study.isin(POP)].groupby(["Study", "Case"]).size().items()}}
T.sort_values("main_q").to_csv(OUT / "shotgun_by_context.tsv", sep="\t")
pat = T.context_pattern.value_counts().to_dict()
mq = T[T.main_q < .2]
summary = dict(n=n, patterns_all=pat, main_q020=int(len(mq)), main_q020_patterns=mq.context_pattern.value_counts().to_dict(),
               main_q020_same_direction_in_population=int((np.sign(mq.population3_beta) == np.sign(mq.main_beta)).sum()),
               main_q020_same_direction_in_PRJEB6337=int((np.sign(mq.PRJEB6337_beta) == np.sign(mq.main_beta)).sum()))
plib.write_json(OUT / "shotgun_by_context_summary.json", summary); print(summary)

# ---------------------------------------------------------------- PRJEB6337 etiology
X, info, _ = lib.load_panel("gut_shotgun", "bracken")
P = MS[(MS.Study == "PRJEB6337") & (MS.route == "unified") & (MS.unified_taxonomy_available == "yes")].copy()
P["grp"] = np.select([P.alcohol_phenotype == "alcoholic_cirrhosis", P.merged_group == "NonAlcohol_Disease", P.merged_group == "Health"], ["AC", "NAC", "H"], "other")
P = P[P.grp != "other"]
P["alcohol_only"] = P.alcohol_phenotype_detail.fillna("").str.contains("HBV related=N; Other causes=N")
c2, f2 = lib.filter_and_clr(X.loc[P.index], info)
Y2 = c2[[f for f in c2.columns if f2.loc[f, "tested"]]]; lab2 = f2.label.reindex(Y2.columns)
res = {}
for name, a, b, sel in [("AC_vs_NAC", "AC", "NAC", None), ("AC_vs_H", "AC", "H", None), ("NAC_vs_H", "NAC", "H", None),
                        ("ACpure_vs_NAC", "AC", "NAC", "pure"), ("ACpure_vs_H", "AC", "H", "pure")]:
    Q = P[P.grp.isin([a, b])]
    if sel == "pure":
        Q = Q[(Q.grp != "AC") | Q.alcohol_only]
    Sx = pd.DataFrame({"Study": "PRJEB6337", "unit_id": Q.unit_id, "Case": (Q.grp == a).astype(int)}, index=Q.index)
    Xd = pd.DataFrame({"Intercept": 1.0, "Case": Sx.Case.astype(float)}, index=Sx.index)
    r = plib.ols_named(Y2.loc[Sx.index].values, Xd, Sx.unit_id.values, ["Case"])["Case"]; r.index = Y2.columns; r["q"] = lib.bh(r.p).values
    r["n_case"] = int(Sx.Case.sum()); r["n_ref"] = int((Sx.Case == 0).sum())
    res[name] = r
E = pd.DataFrame({"label": lab2, "prevalence": f2.prevalence.reindex(Y2.columns)})
for k, r in res.items():
    E = E.join(r[["beta", "ci_low", "ci_high", "p", "q", "n_case", "n_ref"]].add_prefix(k + "__"))


def ecls(x):
    acn, ach, nach = x["AC_vs_NAC__q"] < .2, x["AC_vs_H__q"] < .2, x["NAC_vs_H__q"] < .2
    s_ach, s_nach, s_acn = np.sign(x["AC_vs_H__beta"]), np.sign(x["NAC_vs_H__beta"]), np.sign(x["AC_vs_NAC__beta"])
    if acn and ach and s_acn == s_ach:
        return "alcohol_specific"
    if ach and nach and s_ach == s_nach and not acn:
        return "cirrhosis_shared"
    if acn or ach or nach:
        return "uncertain"
    return "none"


E["etiology_class"] = E.apply(ecls, axis=1)
E["shotgun_main_alcohol_vs_health_beta"] = main.beta.reindex(E.index); E["shotgun_main_q"] = main.q.reindex(E.index)
E.sort_values("AC_vs_H__p").to_csv(OUT / "PRJEB6337_etiology.tsv", sep="\t")
es = dict(n=P.grp.value_counts().to_dict(), n_AC_alcohol_only=int((P.alcohol_only & (P.grp == "AC")).sum()),
          classes=E.etiology_class.value_counts().to_dict(),
          alcohol_specific=E[E.etiology_class == "alcohol_specific"].label.tolist(), cirrhosis_shared=E[E.etiology_class == "cirrhosis_shared"].label.tolist(),
          q020_counts={k: int((r.q < .2).sum()) for k, r in res.items()})
plib.write_json(OUT / "PRJEB6337_etiology_summary.json", es); print(es)
