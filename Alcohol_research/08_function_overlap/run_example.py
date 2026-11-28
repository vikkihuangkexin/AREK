#!/usr/bin/env python3
"""08 function overlap on the example data: significant MetaCyc pathways, 16S (PICRUSt2) vs shotgun (HUMAnN).

Uses the 07 differential-abundance tables (MaAsLin 3 abundance model; PICRUSt2 decontaminated). Significant = q < 0.20
(q < 0.05 also reported); direction = sign of the log2 fold change. Features are matched on the MetaCyc identifier;
common features = estimable on both sides.
Comparisons: a = all alcohol-related vs HEALTH; b = ALD vs HEALTH (main); X2b = shotgun POP vs HEALTH -> 16S ALD vs HEALTH
(different comparisons and populations, exploratory only).
Per comparison: counts per side and in common; classes (both up / both down / opposite / query only / target only / neither);
hypergeometric test per direction with the common features as background (N common, K target significant in that
direction, n query significant in that direction, x both; expected = K n / N; one-sided P(X >= x)); Spearman correlation
and sign agreement of log2 folds (all common, significant on either side, on both sides, in the query); the table of
pathways significant on both sides in the same direction with fold, 95% CI, q, main contributing genera and category.
The effective number of independent pathways (Li & Ji 2005) shows that significant counts are not independent evidence.
Usage: python 08_function_overlap/run_example.py [--data-dir examples/data] [--function-dir outputs/07_function] [--out outputs/08_function_overlap]
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(PKG))
from common import io, function_overlap as FO, plotting as PL   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--function-dir"); ap.add_argument("--out"); a = ap.parse_args()
OUT = io.out_dir("08_function_overlap", a.out)
FD = Path(a.function_dir) if a.function_dir else PKG / "outputs/07_function"
if not (FD / "da_HUMAnN_ALL.tsv").exists():
    FD = PKG / "examples/expected_outputs/07_function"
    print(f"NOTE: 07 outputs not found, using the reference tables in {FD}")
COMPS = [("A_all", "main", "PICRUSt2_ALL", "HUMAnN_ALL", "all alcohol-related vs HEALTH"),
         ("B_ALD", "main", "PICRUSt2_ALD_vs_HEALTH", "HUMAnN_ALD_vs_HEALTH", "ALD vs HEALTH"),
         ("X2b", "exploratory", "HUMAnN_POP_vs_HEALTH", "PICRUSt2_ALD_vs_HEALTH", "shotgun POP vs HEALTH -> 16S ALD vs HEALTH")]
QS = {"q020": 0.20, "q005": 0.05}
S, H, AG = [], [], []


def load(job):
    return pd.read_csv(FD / f"da_{job}.tsv", sep="\t", index_col=0).dropna(subset=["ab_q"])


for key, kind, qj, tj, label in COMPS:
    A, B = load(qj), load(tj)
    common = A.index.intersection(B.index)
    W = pd.DataFrame(index=common)
    W["name"] = A.name.reindex(common).fillna(B.name.reindex(common))
    for side, T, job in [("query", A, qj), ("target", B, tj)]:
        W[f"{side}_job"] = job
        for c in ["ab_coef", "ab_se", "fold", "fold_ci_low", "fold_ci_high", "ab_q", "top_genera"]:
            W[f"{side}_{c}"] = T[c].reindex(common)
    for tag, q in QS.items():
        sa, sb, cl = FO.classify(W.query_ab_coef.values, W.target_ab_coef.values, W.query_ab_q.values, W.target_ab_q.values, q)
        W[f"query_dir_{tag}"], W[f"target_dir_{tag}"], W[f"class_{tag}"] = sa, sb, cl
        W[f"both_same_{tag}"] = np.isin(cl, ["both_up", "both_down"])
        N = len(W)
        for d, nm in [(1, "up"), (-1, "down")]:
            K = int((sb == d).sum()); n = int((sa == d).sum()); x = int(((sa == d) & (sb == d)).sum())
            E, p = FO.hyper(N, K, n, x)
            H.append(dict(comparison=key, kind=kind, threshold=tag, direction=nm, N_common=N, K_target_sig=K, n_query_sig=n,
                          observed=x, expected=E, ratio=x / E if E else np.nan, p_hypergeom=p))
        vc = pd.Series(cl).value_counts()
        S.append(dict(comparison=key, kind=kind, label=label, query=qj, target=tj, threshold=tag, tested_query=len(A), tested_target=len(B),
                      common=N, features_only_query=len(A.index.difference(B.index)), features_only_target=len(B.index.difference(A.index)),
                      **{c: int(vc.get(c, 0)) for c in ["both_up", "both_down", "both_opposite", "only_query", "only_target", "neither"]}))
    sq, st = W.query_ab_q < 0.20, W.target_ab_q < 0.20
    for sub, m in [("all common", slice(None)), ("significant on either side", sq | st), ("significant on both sides", sq & st),
                   ("significant in query", sq)]:
        x = W.loc[m]
        AG.append(dict(comparison=key, kind=kind, subset=sub, **FO.agree(x.query_ab_coef.values, x.target_ab_coef.values)))
    cats = [FO.category(p, n) for p, n in zip(W.index, W.name)]
    W["category"], W["category_source"] = [c[0] for c in cats], [c[1] for c in cats]
    W = W.sort_values(["class_q020", "query_ab_q"])
    io.write_tsv(W.rename_axis("pathway"), OUT / f"overlap_{key}.tsv")
    BS = W[W.both_same_q020].sort_values(["category", "query_ab_coef"])
    io.write_tsv(BS[["name", "category", "query_fold", "query_fold_ci_low", "query_fold_ci_high", "query_ab_q", "query_top_genera",
                     "target_fold", "target_fold_ci_low", "target_fold_ci_high", "target_ab_q", "target_top_genera", "both_same_q005"]]
                 .rename_axis("pathway"), OUT / f"both_same_{key}.tsv")
    # ---------------- figure: class counts (UpSet-style bars) + effect scatter
    fig, (ax1, ax2) = PL.plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw={"width_ratios": [1, 1.15], "wspace": 0.35})
    order = ["both_up", "both_down", "both_opposite", "only_query", "only_target"]
    nice = {"both_up": "both higher", "both_down": "both lower", "both_opposite": "both, opposite",
            "only_query": f"{qj.split('_')[0]} only", "only_target": f"{tj.split('_')[0]} only"}
    col = {"both_up": PL.UP, "both_down": PL.DN, "both_opposite": PL.OPP, "only_query": PL.NEUTRAL, "only_target": PL.NEUTRAL}
    cnt = W.class_q020.value_counts().reindex(order).fillna(0).astype(int)
    ax1.barh(range(len(order))[::-1], cnt.values, color=[col[c] for c in order], height=0.6)
    for y, v in zip(range(len(order))[::-1], cnt.values):
        ax1.text(v, y, f" {v}", va="center", fontsize=11, color=PL.INK)
    ax1.set_yticks(range(len(order))[::-1]); ax1.set_yticklabels([nice[c] for c in order]); ax1.set_xlabel("common pathways (q < 0.20)")
    ax1.set_title(f"{label}\n{len(W)} common pathways", fontsize=11, loc="left")
    c = W.class_q020.map(col).fillna("#dddddd").where(W.class_q020 != "neither", "#dddddd")
    ax2.scatter(W.query_ab_coef, W.target_ab_coef, s=np.where(W.both_same_q020 | (W.class_q020 == "both_opposite"), 46, 16), c=c,
                edgecolors="white", linewidths=0.6)
    ax2.axhline(0, color=PL.MUTED, lw=0.8, ls="--"); ax2.axvline(0, color=PL.MUTED, lw=0.8, ls="--")
    r = [x for x in AG if x["comparison"] == key and x["subset"] == "all common"][0]
    ax2.set_xlabel(f"{qj}: log2 fold"); ax2.set_ylabel(f"{tj}: log2 fold")
    ax2.set_title(f"Spearman rho = {r['spearman']:.2f}, sign agreement {100 * r['sign_agreement']:.0f}%", fontsize=11, loc="left")
    PL.save(fig, OUT / f"fig_overlap_{key}.png")
    if kind == "main" and len(BS):
        lab = [f"{p} {n}" for p, n in zip(BS.index, BS.name)]
        fig, ax = PL.plt.subplots(figsize=(10, 0.62 * len(BS) + 1.6))
        y = np.arange(len(BS))[::-1]
        for off, side, mk in [(0.16, "query", "o"), (-0.16, "target", "s")]:
            e = np.log2(BS[f"{side}_fold"]); lo = np.log2(BS[f"{side}_fold_ci_low"]); hi = np.log2(BS[f"{side}_fold_ci_high"])
            cc = [PL.UP if v > 0 else PL.DN for v in e]
            ax.hlines(y + off, lo, hi, colors=cc, lw=2)
            ax.scatter(e, y + off, marker=mk, c=cc, s=42, edgecolors="white", zorder=3)
            ax.scatter([], [], marker=mk, c=PL.INK, s=42, label=f"{(qj if side == 'query' else tj).split('_')[0]}")
        ax.axvline(0, color=PL.MUTED, lw=1, ls="--"); ax.set_yticks(y); ax.set_yticklabels([PL.wrap(s, 58) for s in lab], fontsize=11)
        ax.set_xlabel("log2 fold change, 95% CI (orange = higher, blue = lower)"); ax.legend(frameon=False, loc="lower right", fontsize=10)
        ax.set_title(f"{label}: significant on both sides, same direction (q < 0.20)", fontsize=11, loc="left")
        PL.save(fig, OUT / f"fig_forest_both_same_{key}.png")

io.write_tsv(pd.DataFrame(S), OUT / "overlap_summary.tsv", index=False)
io.write_tsv(pd.DataFrame(H), OUT / "overlap_hypergeometric.tsv", index=False)
io.write_tsv(pd.DataFrame(AG), OUT / "overlap_effect_agreement.tsv", index=False)

# ---------------- correlation structure: effective number of independent pathways
CS = []
for job in ["PICRUSt2_ALL", "HUMAnN_ALL"]:
    X = pd.read_csv(FD / "inputs" / f"{job}_relab.tsv", sep="\t", index_col=0) if (FD / "inputs").exists() else None
    if X is None:
        continue
    m, med, f05 = FO.meff(X)
    CS.append(dict(job=job, samples=X.shape[0], features=X.shape[1], effective_independent=round(m, 1), ratio=round(m / X.shape[1], 3),
                   median_abs_spearman=round(med, 3), share_pairs_abs_r_gt_0_5=round(f05, 3)))
io.write_tsv(pd.DataFrame(CS), OUT / "correlation_structure.tsv", index=False)
HS = pd.DataFrame(H)
print(pd.DataFrame(S)[lambda d: d.threshold == "q020"][["comparison", "common", "both_up", "both_down", "both_opposite"]].to_string(index=False))
print(HS[HS.threshold == "q020"][["comparison", "direction", "observed", "expected", "p_hypergeom"]].round(4).to_string(index=False))
