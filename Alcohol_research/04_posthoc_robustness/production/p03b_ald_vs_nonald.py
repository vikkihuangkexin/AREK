#!/usr/bin/env python3
"""P03b (post-hoc): M1 for ALD vs non-ALD where the non-ALD reference is defined by the ALD study design (P02
membership_posthoc.tsv). Only gut_16S has such a reference (PRJNA525701, PRJNA690835 normal controls). Same panel,
filter, CLR and CR1/HC3 rules as the main analysis; within-study and LOSO. Separate post-hoc family.
Outputs: posthoc/aud_ald/ALD_vs_nonALD_studydesign/gut_16S/*"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib

M = pd.read_csv(plib.PH / "metadata/membership_posthoc.tsv", sep="\t", dtype=str)
summ = []
for (comp, st), d in M.groupby(["comparison", "stratum"]):
    S = d.set_index("sample_id")[["Study", "unit_id", "Case"]]; S["Case"] = S.Case.astype(int)
    out = plib.PH / "aud_ald" / comp / st; out.mkdir(parents=True, exist_ok=True)
    S.to_csv(out / "sample_set.tsv", sep="\t")
    if comp != "ALD_vs_nonALD_studydesign":
        main = lib.RR / "results" / st / comp.replace("Health", "health") / lib.MAIN_PANEL[st] / "M1/tables/m1_results.tsv"
        summ.append(dict(comparison=comp, stratum=st, n_case=int((S.Case == 1).sum()), n_ref=int((S.Case == 0).sum()),
                         status="same membership as the main secondary comparison; results in " + (str(main) if main.exists() else "not estimable in main analysis (no double-arm study)")))
        continue
    if S.Case.nunique() < 2:
        summ.append(dict(comparison=comp, stratum=st, n_case=int((S.Case == 1).sum()), n_ref=0, status="not estimable: no study-design non-ALD reference")); continue
    X, info, _ = lib.load_panel(st, lib.MAIN_PANEL[st]); S = S[S.index.isin(X.index)]
    clr, ft = lib.filter_and_clr(X.loc[S.index], info)
    Y = clr[[f for f in clr.columns if ft.loc[f, "tested"]]]
    r, diag = lib.ols_case(Y, S); r["q"] = lib.bh(r.p); r["label"] = ft.label.reindex(r.index)
    W = lib.within_study(Y, S); L = lib.loso(Y, S)
    sg = np.sign(r.beta)
    We = W[W.method != "not_estimable"]; Le = L[L.method != "not_estimable"]
    r["within_same_direction"] = We.assign(s=np.sign(We.beta) == We.feature_id.map(sg)).groupby("feature_id").s.sum().reindex(r.index)
    r["loso_kept"] = Le.assign(s=np.sign(Le.beta) == Le.feature_id.map(sg)).groupby("feature_id").s.mean().reindex(r.index)
    ald_h = pd.read_csv(lib.RR / "results/gut_16S/ALD_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
    r["ALD_vs_health_beta"] = ald_h.beta.reindex(r.index); r["ALD_vs_health_q"] = ald_h.q.reindex(r.index)
    r.sort_values("p").to_csv(out / "m1_results.tsv", sep="\t"); W.to_csv(out / "within_study.tsv", sep="\t", index=False); L.to_csv(out / "loso.tsv", sep="\t", index=False)
    plib.write_json(out / "family_diag.json", diag)
    summ.append(dict(comparison=comp, stratum=st, n_case=diag["n_case"], n_ref=diag["n_ref"], status=diag["reason"] or "estimable",
                     double_arm=diag["double_arm_studies"], n_tested=len(r), n_q020=int((r.q < .2).sum()),
                     same_direction_as_ALD_vs_health_among_q020=int((np.sign(r.beta) == np.sign(r.ALD_vs_health_beta))[r.q < .2].sum())))
S = pd.DataFrame(summ); S.to_csv(plib.PH / "aud_ald/summary.tsv", sep="\t", index=False); print(S.to_string(index=False))
