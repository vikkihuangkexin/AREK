#!/usr/bin/env python3
"""Step 5: alpha diversity at genus level (main panel; domain-restricted table incl. genus-unassigned groups as categories).
Shannon (ln) and Simpson (1 - sum p^2) on TSS; Observed genera after rarefying to the 10th percentile of sample totals
of the stratum's primary analysis set (seed + 2; samples below the depth get NA for Observed only).
Model per metric: metric ~ Case + Study, CR1 by unit (same gates as M1); BH over the 3 metrics per comparison x stratum.
Writes results/<stratum>/<comparison>/<panel>/alpha/tables/{alpha_values,alpha_m1,alpha_within_study}.tsv"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

RR = lib.RR
mem = pd.read_csv(RR / "inputs/comparison_membership.tsv", sep="\t", dtype=str)
defs = pd.read_csv(RR / "inputs/comparison_definitions.tsv", sep="\t", dtype=str)
rng = np.random.default_rng(lib.SEED + 2)
depth = {}
for st in ["gut_16S", "gut_shotgun", "oral_16S"]:
    X, info, src = lib.load_panel(st, lib.MAIN_PANEL[st])
    prim = mem[(mem.comparison == "alcohol_vs_health") & (mem.stratum == st)].sample_id
    tot = X.loc[prim].sum(1)
    D = int(np.floor(tot.quantile(0.10))); depth[st] = D
    vals = {}
    allsamples = sorted(set(mem[mem.stratum == st].sample_id))
    C = X.loc[allsamples]
    P = lib.tss(C)
    shannon = -(P * np.log(P.where(P > 0))).sum(1)
    simpson = 1 - (P ** 2).sum(1)
    obs = {}
    for s in allsamples:
        v = np.round(C.loc[s].values).astype(np.int64)
        if v.sum() < D:
            obs[s] = np.nan; continue
        r = rng.multivariate_hypergeometric(v, D)
        obs[s] = int((r > 0).sum())
    A = pd.DataFrame({"Shannon": shannon, "Simpson": simpson, "Observed_genera": pd.Series(obs)})
    A["total_reads_genus_table"] = C.sum(1)
    for r in defs[(defs.stratum == st) & (defs.M1_status == "estimable")].itertuples():
        S = mem[(mem.comparison == r.comparison) & (mem.stratum == st)].set_index("sample_id")[["Study", "unit_id", "Case"]]
        S["Case"] = S.Case.astype(int)
        out = RR / "results" / st / r.comparison / lib.MAIN_PANEL[st] / "alpha" / "tables"; out.mkdir(parents=True, exist_ok=True)
        Av = A.loc[S.index]
        Av.join(S).to_csv(out / "alpha_values.tsv", sep="\t")
        rows = []
        for metric in ["Shannon", "Simpson", "Observed_genera"]:
            ok = Av[metric].notna()
            res, diag = lib.ols_case(Av.loc[ok, [metric]], S[ok.values])
            res = res.assign(metric=metric, n=int(ok.sum()), n_case=diag["n_case"], n_ref=diag["n_ref"], units_case=diag["units_case"],
                             units_ref=diag["units_ref"], n_double_arm=diag["n_double_arm"], reason=diag["reason"] or res.reason,
                             mean_case=Av.loc[ok & (S.Case == 1).values, metric].mean(), mean_ref=Av.loc[ok & (S.Case == 0).values, metric].mean())
            rows.append(res)
            w = lib.within_study(Av.loc[ok, [metric]], S[ok.values])
            if len(w):
                w.assign(metric=metric).to_csv(out / f"alpha_within_study_{metric}.tsv", sep="\t", index=False)
        R = pd.concat(rows).reset_index(drop=True); R["q"] = lib.bh(R.p)
        R["unit_note"] = R.metric.map({"Shannon": "genus-level Shannon (ln), TSS", "Simpson": "genus-level Gini-Simpson", "Observed_genera": f"detected genera at rarefied depth {D}"})
        R.to_csv(out / "alpha_m1.tsv", sep="\t", index=False)
        print(st, r.comparison, R[["metric", "beta", "ci_low", "ci_high", "p", "q", "n"]].round(4).to_string(index=False))
(RR / "results/alpha_rarefaction_depths.json").write_text(json.dumps(depth, indent=1))
