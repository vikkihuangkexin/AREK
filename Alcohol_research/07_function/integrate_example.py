#!/usr/bin/env python3
"""07 function, step 3: differential-abundance tables, cross-method agreement and contributor decomposition.

For every job: fold = 2^coef of the MaAsLin 3 abundance model (log2 scale), 95% CI = coef +/- 1.96 SE, q = BH within the
abundance model; prevalence model reported as odds ratio. Direction = sign(coef).
Cross-validation (overall comparison): significant in the same direction with ALDEx2 and LinDA (q < 0.20).
Contributors: per sample the genus share of the stratified total x the pathway relative abundance (example input
*_pathway_genus_contrib.tsv.gz). Within double-arm studies (>= 3 samples per arm), arm means per genus are differenced and
weighted by 1 / (1/n_case + 1/n_ref); pct_of_delta_within = genus share of the summed within-study difference (> 100%
when other genera move the other way). Main contributors = up to 3 genera whose difference has the pathway's direction
(unclassified / unassigned / pooled minor genera excluded).
Usage: python 07_function/integrate_example.py [--data-dir examples/data] [--out outputs/07_function]
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import io, function_overlap as FO, plotting as PL   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--out"); a = ap.parse_args()
OUT = io.out_dir("07_function", a.out); INP, RD = OUT / "inputs", OUT / "r_results"; Q = 0.20
if not (RD / "maaslin3_HUMAnN_ALL.tsv").exists():
    print("SKIP: no MaAsLin 3 results (R step not run)"); sys.exit(3)
J = pd.read_csv(INP / "jobs.tsv", sep="\t")
names = io.read_tsv("MetaCyc_pathway_names.tsv", a.data_dir).set_index("pathway").name
EXCL = ("unclassified", "unassigned_genus", "other_genera")
summary, CM = {}, []


def decompose(line, meta, pids, dirs):
    L = io.read_tsv(f"{line}_pathway_genus_contrib.tsv.gz", a.data_dir)
    L = L[L.pathway.isin(pids) & L.sample_id.isin(meta.index)].join(meta[["Case", "Study"]], on="sample_id")
    ct = pd.crosstab(meta.Study, meta.Case); da = ct.index[(ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)]
    if not len(da) or not len(L):
        return pd.DataFrame(), {}
    w = pd.Series({s: 1 / (1 / ct.loc[s, 1] + 1 / ct.loc[s, 0]) for s in da}); w = w / w.sum()
    ws = L[L.Study.isin(da)].groupby(["pathway", "genus", "Study", "Case"]).contrib_relab.sum().unstack("Case", fill_value=0)
    st = ws.index.get_level_values("Study")
    ws["A"] = ws.get(1, 0) / ct.loc[st, 1].values; ws["H"] = ws.get(0, 0) / ct.loc[st, 0].values
    ws["d"] = (ws.A - ws.H) * w.reindex(st).values
    D = ws.groupby(["pathway", "genus"]).d.sum().rename("delta_within").reset_index()
    D["pct_of_delta_within"] = 100 * D.delta_within / D.groupby("pathway").delta_within.transform("sum")
    D = D.sort_values(["pathway", "delta_within"], key=lambda s: s if s.name == "pathway" else -s.abs())
    top = {}
    for p, d in D.groupby("pathway"):
        c = d[(np.sign(d.delta_within) == dirs[p]) & ~d.genus.isin(EXCL) & ~d.genus.str.contains("unclassified|uncultured")].head(3)
        top[p] = "; ".join(f"{g} ({v:.0f}%)" for g, v in zip(c.genus, c.pct_of_delta_within)) if len(c) else "(no same-direction contributor)"
    return D, top


for r in J.itertuples():
    R = pd.read_csv(RD / f"maaslin3_{r.job}.tsv", sep="\t")
    ab = R[R.model == "abundance"].set_index("feature"); pr = R[R.model == "prevalence"].set_index("feature")
    T = pd.DataFrame({"name": names.reindex(ab.index).map(FO.clean_name), "ab_coef": ab.coef, "ab_se": ab.stderr, "ab_p": ab.pval_individual,
                      "ab_q": ab.qval_individual, "pr_logodds": pr.coef.reindex(ab.index), "pr_se": pr.stderr.reindex(ab.index),
                      "pr_q": pr.qval_individual.reindex(ab.index)})
    T["fold"], T["fold_ci_low"], T["fold_ci_high"] = 2 ** T.ab_coef, 2 ** (T.ab_coef - 1.96 * T.ab_se), 2 ** (T.ab_coef + 1.96 * T.ab_se)
    T["OR"] = np.exp(T.pr_logodds)
    T["direction"] = np.where(T.ab_coef > 0, "higher", "lower")
    meta = pd.read_csv(INP / f"{r.job}_meta.tsv", sep="\t", index_col=0)
    X = pd.read_csv(INP / f"{r.job}_relab.tsv", sep="\t", index_col=0)
    T["detect_case"] = (X[meta.Case == 1] > 0).mean().reindex(T.index); T["detect_ref"] = (X[meta.Case == 0] > 0).mean().reindex(T.index)
    T["category"] = [FO.category(p, n)[0] for p, n in zip(T.index, T.name)]
    if r.crossval:
        for meth in ["aldex2", "linda"]:
            f = RD / f"{meth}_{r.job}.tsv"
            if f.exists():
                C = pd.read_csv(f, sep="\t", index_col=0)
                T[f"{meth}_estimate"] = C.estimate.reindex(T.index); T[f"{meth}_q"] = C.q.reindex(T.index)
        if {"aldex2_q", "linda_q"} <= set(T.columns):
            T["all_three_methods"] = (T.ab_q < Q) & (T.aldex2_q < Q) & (T.linda_q < Q) & \
                                     (np.sign(T.ab_coef) == np.sign(T.aldex2_estimate)) & (np.sign(T.ab_coef) == np.sign(T.linda_estimate))
            CM.append(dict(job=r.job, maaslin3_q020=int((T.ab_q < Q).sum()), aldex2_q020=int((T.aldex2_q < Q).sum()),
                           linda_q020=int((T.linda_q < Q).sum()), all_three_same_direction=int(T.all_three_methods.sum()),
                           spearman_maaslin3_linda=float(T[["ab_coef", "linda_estimate"]].corr("spearman").iloc[0, 1])))
    sig = T.index[T.ab_q < Q]
    D, top = decompose(r.line, meta, sig, np.sign(T.ab_coef).to_dict())
    T["top_genera"] = pd.Series(top).reindex(T.index)
    if len(D):
        io.write_tsv(D, OUT / f"contrib_{r.job}_decomposition.tsv", index=False)
    T = T.sort_values("ab_p")
    io.write_tsv(T.rename_axis("pathway"), OUT / f"da_{r.job}.tsv")
    summary[r.job] = dict(n=int(r.n), features=int(len(T)), q020=int((T.ab_q < Q).sum()), q020_higher=int(((T.ab_q < Q) & (T.ab_coef > 0)).sum()),
                          q020_lower=int(((T.ab_q < Q) & (T.ab_coef < 0)).sum()), q005=int((T.ab_q < 0.05).sum()), formula=r.formula)
    fg = RD / f"fgsea_categories_{r.job}.tsv"
    if fg.exists():
        G = pd.read_csv(fg, sep="\t")
        summary[r.job]["fgsea_categories_padj020"] = sorted(G.loc[G.padj < Q, "pathway"].tolist())
io.write_tsv(pd.DataFrame(CM), OUT / "crossval_summary.tsv", index=False)
io.write_json(summary, OUT / "summary.json")

# ---------------------------------------------------------------- figure: HUMAnN overall comparison, 12 smallest q
T = pd.read_csv(OUT / "da_HUMAnN_ALL.tsv", sep="\t", index_col=0).dropna(subset=["ab_q"]).head(12)
lab = [f"{p} {n}" for p, n in zip(T.index, T.name)]
fig, ax = PL.plt.subplots(figsize=(9, 0.55 * len(T) + 1.4))
PL.forest(ax, lab, T.ab_coef.values, (T.ab_coef - 1.96 * T.ab_se).values, (T.ab_coef + 1.96 * T.ab_se).values,
          xlabel="log2 fold change in detected samples (MaAsLin 3), 95% CI", width=58)
ax.set_title("HUMAnN pathways, alcohol-related vs HEALTH, 12 smallest q (example data)", fontsize=11, loc="left")
PL.save(fig, OUT / "fig_HUMAnN_ALL_forest.png")
print({k: v["q020"] for k, v in summary.items()})
