#!/usr/bin/env python3
"""03 main analysis on the example data: M1 (CLR ~ Case + Study), wild cluster bootstrap, within-study effects, LOSO,
source-support rule, alpha / beta diversity and two pre-specified sensitivity analyses.

Strata are analysed separately (gut 16S and gut shotgun; no cross-technology pooling in the main analysis).
Example comparison: alcohol-related (ALD or population drinkers) vs HEALTH.
Usage: python 03_main_analysis/run_example.py [--data-dir examples/data] [--out outputs/03_main_analysis] [--boot 999]
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import io, models as M, compositional as C, diversity as DV, plotting as PL   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--out"); ap.add_argument("--boot", type=int, default=999)
a = ap.parse_args()
OUT = io.out_dir("03_main_analysis", a.out); meta = io.metadata(a.data_dir)
Q = 0.20


def load_stratum(st):
    if st == "gut_16S":
        t = io.read_tsv("16S_genus_counts.tsv.gz", a.data_dir, index_col=0)
        X, info = C.restrict_16S(t)
    else:
        t = io.read_tsv("shotgun_genus_counts.tsv.gz", a.data_dir, index_col=0)
        X, info = C.restrict_bracken(t)
    m = meta.loc[X.index.intersection(meta.index)]
    return X.loc[m.index], info, m


def m1(X, info, m, prev_min=C.PREV_MIN, boot=0, extra_tag=""):
    Y, ft = C.filter_and_clr(X, info, prev_min=prev_min)
    test = ft.index[ft.test]
    r, d = M.ols_case(Y[test], m)
    r["q"] = M.bh(r.p)
    if boot and r.method.iloc[0] != "not_estimable" and d["n_clusters"] >= 2:
        r["wild_p"] = M.wild_cluster_boot(Y[test], m, B=boot); r["wild_q"] = M.bh(r.wild_p)
    r = ft.loc[test, ["label", "prevalence", "mean_TSS", "placeholder"]].join(r)
    return r, d, Y[test]


summary = {}; sens = []
for st in ["gut_16S", "gut_shotgun"]:
    X, info, m = load_stratum(st)
    r, d, Y = m1(X, info, m, boot=a.boot)
    W = M.within_study(Y, m)
    if len(W):
        ok = W[W.method != "not_estimable"].copy()
        ok["same"] = np.sign(ok.beta.values) == np.sign(r.beta.reindex(ok.feature_id).values)
        g = ok.groupby("feature_id").same.agg(["sum", "count"])
        r["within_same_direction"] = g["sum"].reindex(r.index).fillna(0).astype(int)
        r["within_estimable"] = g["count"].reindex(r.index).fillna(0).astype(int)
        io.write_tsv(W, OUT / f"within_study_{st}.tsv", index=False)
    if m.Study.nunique() > 1:
        L = M.loso(Y, m); io.write_tsv(L, OUT / f"loso_{st}.tsv", index=False)
        share, nest = M.loso_summary(r, L)
        r["loso_same_direction_share"] = share.reindex(r.index); r["loso_estimable"] = nest.reindex(r.index).fillna(0).astype(int)
    else:
        r["loso_same_direction_share"] = np.nan; r["loso_estimable"] = 0
    # source-support priority rule (ranking rule, not an independent validation)
    r["source_support"] = (r.q < Q) & (r.within_same_direction >= 2) & (r.loso_same_direction_share.fillna(0) >= 0.8)
    r = r.sort_values("p")
    io.write_tsv(r.rename_axis("feature_id"), OUT / f"m1_{st}.tsv")
    # ---- diversity
    A, depth = DV.alpha(X)
    io.write_tsv(A.rename_axis("sample_id"), OUT / f"alpha_{st}.tsv")
    ra, _ = M.ols_case(A[["Shannon", "GiniSimpson", "Observed"]].loc[A.Observed.notna()], m.loc[A.Observed.notna()])
    ra["q"] = M.bh(ra.p)
    io.write_tsv(ra.rename_axis("metric").assign(stratum=st, rarefaction_depth=depth), OUT / f"alpha_tests_{st}.tsv")
    clr_all, _ = C.filter_and_clr(X, info)
    beta = []
    for dname, D in [("Bray-Curtis", DV.bray_curtis(X)), ("Aitchison", DV.aitchison(clr_all))]:
        pm = DV.permanova(D, m); dp = DV.dispersion(D, m)
        beta.append(dict(stratum=st, distance=dname, **{f"permanova_{k}": v for k, v in pm.items()},
                         **{f"dispersion_{k}": v for k, v in dp.items()}))
    io.write_tsv(pd.DataFrame(beta), OUT / f"beta_tests_{st}.tsv", index=False)
    # ---- pre-specified sensitivity analyses (each its own BH family)
    variants = [("prevalence_0.20", X, m, 0.20)]
    if st == "gut_shotgun":
        keep = m.index[m.group != "POP"]
        variants.append(("drop_population_drinkers", X.loc[keep], m.loc[keep], C.PREV_MIN))
    for name, Xs, ms, pm_ in variants:
        rs, ds, _ = m1(Xs, info, ms, prev_min=pm_)
        j = r[["beta", "q"]].join(rs[["beta", "q"]], rsuffix="_sens", how="inner")
        sens.append(dict(stratum=st, sensitivity=name, n=ds["n"], features_tested=len(rs), q020_main=int((r.q < Q).sum()),
                         q020_sensitivity=int((rs.q < Q).sum()), q020_both_same_direction=int(((j.q < Q) & (j.q_sens < Q) & (np.sign(j.beta) == np.sign(j.beta_sens))).sum()),
                         beta_correlation=float(np.corrcoef(j.beta, j.beta_sens)[0, 1])))
    summary[st] = dict(design={k: v for k, v in d.items()}, features_tested=int(len(r)), q020=int((r.q < Q).sum()),
                       q020_up=int(((r.q < Q) & (r.beta > 0)).sum()), q020_down=int(((r.q < Q) & (r.beta < 0)).sum()),
                       source_support=int(r.source_support.sum()), rarefaction_depth=depth, beta=beta)
    # ---- figure: 15 smallest-p genera
    top = r.head(15)
    fig, ax = PL.plt.subplots(figsize=(7.5, 0.42 * len(top) + 1.4))
    PL.forest(ax, top.label.tolist(), top.beta.values, top.ci_low.values, top.ci_high.values, xlabel="CLR difference (Case - HEALTH), 95% CI")
    ax.set_title(f"{st}: M1 CLR ~ Case + Study, 15 smallest p (example data)", fontsize=11, loc="left")
    PL.save(fig, OUT / f"fig_m1_forest_{st}.png")
io.write_tsv(pd.DataFrame(sens), OUT / "sensitivity_summary.tsv", index=False)
io.write_json(summary, OUT / "summary.json")
print({k: (v["features_tested"], v["q020"]) for k, v in summary.items()})
