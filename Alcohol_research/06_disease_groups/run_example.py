#!/usr/bin/env python3
"""06 disease groups on the example data (merged 16S + shotgun genus and family units).

Groups: HEALTH, POP (population drinkers), AUD (no liver disease recorded), ALD/cirrhosis. The example contains
HEALTH, POP and ALD (no AUD study was drawn).
Per comparison g1 vs g2 the sample set is every sample of the two groups; single-arm studies are absorbed by the study
fixed effect, the contrast is identified by double-arm studies only.
  Model: CLR ~ Group + Study (FE); CR1 by unit, HC3 when an arm of the identifying studies has < 20 units.
  Testable: detected in >= 3 samples of the double-arm studies (otherwise reported as not_testable).
  Indirect comparison of two patient / drinker groups via HEALTH: beta = beta(g1 vs HEALTH) - beta(g2 vs HEALTH),
  SE = sqrt(se1^2 + se2^2), normal approximation, BH. Direct comparison only where a study holds both groups.
Usage: python 06_disease_groups/run_example.py [--data-dir examples/data] [--out outputs/06_disease_groups]
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import io, models as M, compositional as C, diversity as DV, plotting as PL   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--out"); a = ap.parse_args()
OUT = io.out_dir("06_disease_groups", a.out); meta = io.metadata(a.data_dir); Q = 0.20; MIN_DET = 3
COMPS = [("ALD", "HEALTH"), ("POP", "HEALTH"), ("AUD", "HEALTH"), ("ALD", "POP")]
INDIRECT = [("ALD", "POP")]


def fit(X, g1, g2):
    T = meta[meta.group.isin([g1, g2])].copy(); T["Case"] = (T.group == g1).astype(int)
    if T.Case.nunique() < 2:
        return None, dict(reason=f"group {g1 if (T.Case == 0).all() else g2} absent from the example data")
    Xs = X.loc[T.index]
    Y, ft = C.filter_and_clr(Xs)
    Y = Y.loc[:, ft.test[ft.test].index]
    da = M.double_arm_studies(T)
    if not da:
        return None, dict(reason="no study contains both groups (direct comparison not estimable)", n=len(T))
    ident = T.index[T.Study.isin(da)]
    det = (Xs.loc[ident, Y.columns] > 0).sum(); test = det.index[det >= MIN_DET]
    ti = T.loc[ident]
    se = "HC3" if min(ti[ti.Case == 1].unit_id.nunique(), ti[ti.Case == 0].unit_id.nunique()) < M.MIN_CLUSTERS else "auto"
    r, d = M.ols_case(Y[test], T, se=se); r["q"] = M.bh(r.p)
    r = r.reindex(Y.columns); nt = ~Y.columns.isin(test)
    r.loc[nt, "method"] = "not_testable"; r.loc[nt, "reason"] = f"detected in < {MIN_DET} samples of the double-arm studies"
    r = ft.loc[Y.columns, ["prevalence", "mean_TSS"]].join(r)
    W = M.within_study(Y[test], T)
    d.update(double_arm=da, n_testable=int(len(test)), se_rule=se)
    return (r, W, T), d


rows, summary = [], {}
for level in ["genus", "family"]:
    X = io.read_tsv(f"merged_{level}_common_units_counts.tsv.gz", a.data_dir, index_col=0)
    res = {}
    for g1, g2 in COMPS:
        name = f"{g1}_vs_{g2}"
        out, d = fit(X, g1, g2)
        summary[f"{level}:{name}"] = {k: v for k, v in d.items()}
        if out is None:
            rows.append(dict(level=level, comparison=name, type="direct" if g2 != "HEALTH" else "within-study (FE)", status="not_estimable", reason=d["reason"])); continue
        r, W, T = out; res[name] = r
        io.write_tsv(r.sort_values("p").rename_axis("unit"), OUT / f"{name}_{level}.tsv")
        if len(W):
            io.write_tsv(W, OUT / f"{name}_{level}_within_study.tsv", index=False)
        A, depth = DV.alpha(X.loc[T.index])
        ok = A.Observed.notna(); ra, _ = M.ols_case(A[ok], T[ok]); ra["q"] = M.bh(ra.p)
        io.write_tsv(ra.rename_axis("metric").assign(rarefaction_depth=depth), OUT / f"{name}_{level}_alpha.tsv")
        t = r[r.method.str.startswith("OLS")]
        rows.append(dict(level=level, comparison=name, type="within-study (FE)", status="estimable", n=d["n"], n_case=d["n_case"], n_ref=d["n_ref"],
                         double_arm=";".join(d["double_arm"]), units_tested=len(t), q020=int((t.q < Q).sum()),
                         q020_up=int(((t.q < Q) & (t.beta > 0)).sum()), q020_down=int(((t.q < Q) & (t.beta < 0)).sum())))
    for g1, g2 in INDIRECT:
        A_, B_ = res.get(f"{g1}_vs_HEALTH"), res.get(f"{g2}_vs_HEALTH")
        if A_ is None or B_ is None:
            continue
        J = A_[["beta", "se"]].join(B_[["beta", "se"]], lsuffix="_1", rsuffix="_2", how="inner").dropna()
        R = pd.DataFrame({"beta": J.beta_1 - J.beta_2, "se": np.sqrt(J.se_1 ** 2 + J.se_2 ** 2)})
        R["p"] = 2 * stats.norm.sf(np.abs(R.beta / R.se)); R["ci_low"] = R.beta - 1.96 * R.se; R["ci_high"] = R.beta + 1.96 * R.se
        R["q"] = M.bh(R.p); R = R.join(J)
        io.write_tsv(R.sort_values("p").rename_axis("unit"), OUT / f"indirect_{g1}_vs_{g2}_{level}.tsv")
        rows.append(dict(level=level, comparison=f"{g1}_vs_{g2}", type="indirect via HEALTH", status="estimable", units_tested=len(R),
                         q020=int((R.q < Q).sum()), q020_up=int(((R.q < Q) & (R.beta > 0)).sum()), q020_down=int(((R.q < Q) & (R.beta < 0)).sum())))
    # ---- gradient table: direction of each unit across the vs-HEALTH comparisons
    if "ALD_vs_HEALTH" in res and "POP_vs_HEALTH" in res:
        G = res["ALD_vs_HEALTH"][["beta", "q"]].join(res["POP_vs_HEALTH"][["beta", "q"]], lsuffix="_ALD", rsuffix="_POP", how="outer")
        sig = (G.q_ALD < Q) | (G.q_POP < Q)
        G["pattern"] = np.select([(G.q_ALD < Q) & (G.q_POP < Q) & (np.sign(G.beta_ALD) == np.sign(G.beta_POP)),
                                  (G.q_ALD < Q) & (G.q_POP < Q), (G.q_ALD < Q), (G.q_POP < Q)],
                                 ["both, same direction", "both, opposite", "ALD only", "POP only"], "neither")
        io.write_tsv(G[sig].sort_values("q_ALD").rename_axis("unit"), OUT / f"gradient_ALD_POP_{level}.tsv")
        if level == "genus":
            top = res["ALD_vs_HEALTH"].dropna(subset=["q"]).sort_values("p").head(15)
            fig, ax = PL.plt.subplots(figsize=(7.5, 0.42 * len(top) + 1.4))
            PL.forest(ax, top.index.tolist(), top.beta.values, top.ci_low.values, top.ci_high.values, xlabel="CLR difference (ALD - HEALTH), 95% CI")
            pop = res["POP_vs_HEALTH"].beta.reindex(top.index).values
            ax.plot(pop, np.arange(len(top))[::-1], "D", ms=6, mfc="white", mec=PL.MUTED, label="POP vs HEALTH (estimate)")
            ax.legend(loc="lower right", frameon=False, fontsize=10)
            ax.set_title("ALD vs HEALTH, genus units, 15 smallest p (example data)", fontsize=11, loc="left")
            PL.save(fig, OUT / "fig_ALD_vs_HEALTH_genus_forest.png")
S = pd.DataFrame(rows)
io.write_tsv(S, OUT / "q020_counts.tsv", index=False)
io.write_json(summary, OUT / "summary.json")
print(S[["level", "comparison", "type", "status", "q020"]].to_string(index=False))
