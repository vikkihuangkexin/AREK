#!/usr/bin/env python3
"""05 merged cohort on the example data: gut 16S + shotgun analysed as ONE cohort on the common genus and family units
(SILVA <-> NCBI crosswalk applied upstream in 02_cohort_merge).

Models per level (each its own BH family):
  M1   CLR ~ Case + Study                 (main model of the main analysis)
  M1b  CLR ~ Case + Study + within-study technical indicators (study-specific, >= 3 samples per level; collinear ones dropped).
       The example studies have no within-study technical variation, so M1b reduces to M1 and this is reported.
  M0   CLR ~ Case                          (descriptive only)
  MMUPHin parallel version (optional): MMUPHin::adjust_batch(batch = Study, covariates = Case) in R
       (05_merged_cohort/mmuphin_example.R), then CLR ~ Case + Study on the adjusted table.
Also LOSO, alpha / beta diversity on the merged panel and genus <-> family concordance.
Usage: python 05_merged_cohort/run_example.py [--data-dir examples/data] [--out outputs/05_merged_cohort]
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import io, models as M, compositional as C, diversity as DV, plotting as PL   # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--data-dir"); ap.add_argument("--out"); a = ap.parse_args()
OUT = io.out_dir("05_merged_cohort", a.out); meta = io.metadata(a.data_dir); Q = 0.20


def tech_indicators(m, tech):
    """Study-specific indicators for technical levels that vary within a study (each level >= 3 samples)."""
    cols = {}
    if tech is None:
        return None
    for v in tech.columns:
        for s, g in m.groupby("Study"):
            lv = tech.loc[g.index, v].value_counts()
            lv = lv[lv >= 3]
            if len(lv) > 1:
                for l in lv.index[1:]:
                    cols[f"{s}:{v}={l}"] = ((m.Study == s) & (tech.loc[m.index, v] == l)).astype(float)
    return pd.DataFrame(cols, index=m.index) if cols else None


def full_rank(m, X):
    if X is None:
        return None, []
    D = M.design(m).values; r = np.linalg.matrix_rank(D); keep, drop = [], []
    for c in X.columns:
        Dn = np.column_stack([D, X[c].values]); rn = np.linalg.matrix_rank(Dn)
        (keep if rn > r else drop).append(c)
        if rn > r:
            D, r = Dn, rn
    return (X[keep] if keep else None), drop


summary = {}; res = {}
for level in ["genus", "family"]:
    X = io.read_tsv(f"merged_{level}_common_units_counts.tsv.gz", a.data_dir, index_col=0)
    units = io.read_tsv(f"merged_{level}_units.tsv", a.data_dir, index_col=0)
    m = meta.loc[X.index]
    Y, ft = C.filter_and_clr(X)
    Yt = Y.loc[:, ft.test[ft.test].index]
    tech = None   # example: no within-study technical variable (production: 16S region / read length / layout / platform)
    T, dropped = full_rank(m, tech_indicators(m, tech))
    r1, d1 = M.ols_case(Yt, m); r1["q"] = M.bh(r1.p)
    r1b, d1b = M.ols_case(Yt, m, extra=T); r1b["q"] = M.bh(r1b.p)
    m0 = m.assign(Study="all")
    # M0: CLR ~ Case (descriptive; one pseudo-study so the gate "double-arm study" is met)
    r0, d0 = M.ols_case(Yt, m0); r0["q"] = M.bh(r0.p)
    L = M.loso(Yt, m); share, nest = M.loso_summary(r1, L)
    R = ft.loc[Yt.columns, ["prevalence", "mean_TSS"]].join(units, how="left")
    R = R.join(r1[["beta", "se", "ci_low", "ci_high", "p", "q", "method"]].add_prefix("M1_"))
    R = R.join(r1b[["beta", "se", "p", "q"]].add_prefix("M1b_")).join(r0[["beta", "p", "q"]].add_prefix("M0_"))
    R["loso_same_direction_share"] = share; R["loso_estimable"] = nest
    mm = OUT / f"mmuphin_adjusted_{level}.tsv"
    if mm.exists():   # written by mmuphin_example.R (optional R step)
        A = pd.read_csv(mm, sep="\t", index_col=0).T.loc[m.index]
        Ya, fa = C.filter_and_clr(A.clip(lower=0))
        cols = [c for c in Yt.columns if c in Ya.columns]
        ra, _ = M.ols_case(Ya[cols], m); ra["q"] = M.bh(ra.p)
        R = R.join(ra[["beta", "p", "q"]].add_prefix("MMUPHin_"))
        R["robust_M1_and_MMUPHin"] = (R.M1_q < Q) & (R.MMUPHin_q < Q) & (np.sign(R.M1_beta) == np.sign(R.MMUPHin_beta))
    R = R.sort_values("M1_p"); res[level] = R
    io.write_tsv(R.rename_axis("unit"), OUT / f"differential_{level}.tsv")
    io.write_tsv(L, OUT / f"loso_{level}.tsv", index=False)
    A_, depth = DV.alpha(X)
    ra_, _ = M.ols_case(A_.loc[A_.Observed.notna()], m.loc[A_.Observed.notna()]); ra_["q"] = M.bh(ra_.p)
    io.write_tsv(ra_.rename_axis("metric").assign(rarefaction_depth=depth), OUT / f"alpha_tests_{level}.tsv")
    beta = []
    for dname, D in [("Bray-Curtis", DV.bray_curtis(X)), ("Aitchison", DV.aitchison(Y))]:
        pm = DV.permanova(D, m); beta.append(dict(level=level, distance=dname, **pm))
    io.write_tsv(pd.DataFrame(beta), OUT / f"beta_permanova_{level}.tsv", index=False)
    summary[level] = dict(units_tested=int(Yt.shape[1]), M1_q020=int((R.M1_q < Q).sum()), M1b_q020=int((R.M1b_q < Q).sum()),
                          M0_q020=int((R.M0_q < Q).sum()), tech_indicators=[] if T is None else list(T.columns), tech_dropped=dropped,
                          M1b_note="no within-study technical variation in the example studies: M1b = M1" if T is None else "",
                          MMUPHin_q020=int((R.MMUPHin_q < Q).sum()) if "MMUPHin_q" in R else "not run (optional R step)",
                          design=d1)

# ---------------------------------------------------------------- genus <-> family concordance
G, F = res["genus"], res["family"]
fam = G.ncbi_family if "ncbi_family" in G else pd.Series(dtype=str)
rows = []
for f in F.index:
    g = G[fam.reindex(G.index) == f]
    if not len(g):
        continue
    sig = g[g.M1_q < Q]
    rows.append(dict(family=f, family_M1_beta=F.at[f, "M1_beta"], family_M1_q=F.at[f, "M1_q"], member_units_tested=len(g),
                     member_units_q020=len(sig), member_units_q020_same_direction=int((np.sign(sig.M1_beta) == np.sign(F.at[f, "M1_beta"])).sum()),
                     q020_members=";".join(sig.index)))
CC = pd.DataFrame(rows).sort_values("family_M1_q")
io.write_tsv(CC, OUT / "genus_family_concordance.tsv", index=False)
summary["concordance"] = dict(families_q020=int((CC.family_M1_q < Q).sum()),
                              families_q020_with_same_direction_member=int(((CC.family_M1_q < Q) & (CC.member_units_q020_same_direction > 0)).sum()))
io.write_json(summary, OUT / "summary.json")

# ---------------------------------------------------------------- figure: genus vs family effects of top units
top = G.head(15)
fig, ax = PL.plt.subplots(figsize=(7.5, 0.42 * len(top) + 1.4))
PL.forest(ax, top.index.tolist(), top.M1_beta.values, top.M1_ci_low.values, top.M1_ci_high.values, xlabel="CLR difference (Case - HEALTH), 95% CI")
ax.set_title("Merged 16S + shotgun, genus units: M1, 15 smallest p (example data)", fontsize=11, loc="left")
PL.save(fig, OUT / "fig_merged_genus_forest.png")
print({k: (summary[k]["units_tested"], summary[k]["M1_q020"]) for k in ["genus", "family"]})
