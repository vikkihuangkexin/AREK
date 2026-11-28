#!/usr/bin/env python3
"""P13 (post-hoc): small-control-study sensitivity. PRJNA525701 (4 Health) and PRJDB4064 (3 Health) dropped singly
and jointly. Feature set and per-sample CLR fixed to the main panel (only the sample set changes); BH over the same
tested family. Also re-derives source support counting only double-arm studies with >= 10 units per arm.
Outputs: posthoc/small_control/..."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

OUT = plib.PH / "small_control"; OUT.mkdir(exist_ok=True)
DROPS = {"drop_PRJNA525701": ["PRJNA525701"], "drop_PRJDB4064": ["PRJDB4064"], "drop_both": ["PRJNA525701", "PRJDB4064"]}
CE = pd.read_csv(lib.RR / "reports/candidate_evidence_table.tsv", sep="\t")

# ---------------- a) gut 16S main panel
d = lib.RR / "results/gut_16S/alcohol_vs_health/16S_v6/M1/tables"
clr = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0); ft = pd.read_csv(d / "filter_table.tsv", sep="\t", index_col=0)
S = pd.read_csv(d / "sample_set.tsv", sep="\t", index_col=0); main = pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0)
Y = clr[[f for f in clr.columns if ft.loc[f, "tested"]]]
c16 = CE[(CE.stratum == "gut_16S") & (CE.comparison == "alcohol_vs_health")]
cand = set(c16.feature_id); multi = set(c16[c16.evidence_level.str.startswith("multi-source")].feature_id)
T = main[["label", "beta", "ci_low", "ci_high", "q"]].rename(columns={"beta": "main_beta", "q": "main_q", "ci_low": "main_ci_low", "ci_high": "main_ci_high"})
T["main_candidate"] = T.index.isin(cand); T["multi_source"] = T.index.isin(multi)
rows = []
for tag, drop in DROPS.items():
    s = S[~S.Study.isin(drop)]
    r, dg = lib.ols_case(Y.loc[s.index], s); r["q"] = lib.bh(r.p)
    T[f"{tag}_beta"] = r.beta; T[f"{tag}_ci_low"] = r.ci_low; T[f"{tag}_ci_high"] = r.ci_high; T[f"{tag}_q"] = r.q
    same = np.sign(r.beta) == np.sign(T.main_beta)
    for setname, ids in [("68_candidates", cand), ("47_multi_source", multi)]:
        m = T.index.isin(ids)
        rows.append(dict(analysis="gut_16S M1", scenario=tag, set=setname, n_set=int(m.sum()), n_double_arm=dg["n_double_arm"], n=dg["n"],
                         still_q020=int(((r.q < .2) & m).sum()), same_direction=int((same & m).sum()), still_q020_and_same=int(((r.q < .2) & same & m).sum()),
                         new_q020_outside_set=int(((r.q < .2) & ~T.index.isin(cand)).sum()) if setname == "68_candidates" else np.nan))
T.to_csv(OUT / "gut16S_drop_small_control_studies.tsv", sep="\t")

# ---------------- b) integrated common panel (17 both-tech genera)
cp = plib.PH / "cross_platform/main_bracken"
U = pd.read_csv(cp / "common_units_counts.tsv.gz", sep="\t", index_col=0)
SI = pd.read_csv(cp / "sample_set.tsv", sep="\t", index_col=0)
UC = pd.read_csv(cp / "unified_candidate_table.tsv", sep="\t", index_col=0)
info = pd.DataFrame({"label": U.columns, "tested": True, "placeholder": False}, index=U.columns)
clrI, ftI = lib.filter_and_clr(U.loc[SI.index], info); YI = clrI
both = list(UC[UC.both_technologies_supported].index)
I = UC[["pooled_beta", "pooled_q", "both_technologies_supported"]].copy()
for tag, drop in DROPS.items():
    s = SI[~SI.Study.isin(drop)]; s["Case"] = s.Case.astype(int)
    r, _ = lib.ols_case(YI.loc[s.index], s); r["q"] = lib.bh(r.p)
    t = {}
    for a in ["16S", "shotgun"]:
        sa = s[s.assay == a]; ra, da = lib.ols_case(YI.loc[sa.index], sa); ra["q"] = lib.bh(ra.p); t[a] = ra
    r = r.reindex(I.index); t = {k: v.reindex(I.index) for k, v in t.items()}
    bt = (r.q < .2) & (t["16S"].q < .2) & (t["shotgun"].q < .2) & (np.sign(t["16S"].beta) == np.sign(t["shotgun"].beta)) & (np.sign(t["16S"].beta) == np.sign(r.beta))
    I[f"{tag}_pooled_beta"] = r.beta; I[f"{tag}_pooled_q"] = r.q; I[f"{tag}_16S_beta"] = t["16S"].beta; I[f"{tag}_16S_q"] = t["16S"].q
    I[f"{tag}_both_tech"] = bt
    m = I.index.isin(both); same = np.sign(r.beta) == np.sign(I.pooled_beta)
    rows.append(dict(analysis="integrated (17 both-tech)", scenario=tag, set="17_both_technologies", n_set=len(both), n_double_arm=int(s.groupby("Study").Case.nunique().eq(2).sum()),
                     n=len(s), still_q020=int(((r.q < .2) & m).sum()), same_direction=int((same & m).sum()), still_q020_and_same=int(((r.q < .2) & same & m).sum()),
                     new_q020_outside_set=np.nan, still_both_tech=int((bt & m).sum()), n_both_tech_total=int(bt.sum())))
I.to_csv(OUT / "integrated_drop_small_control_studies.tsv", sep="\t")
R = pd.DataFrame(rows); R.to_csv(OUT / "summary_small_control.tsv", sep="\t", index=False)
print(R.to_string(index=False))

# ---------------- c) source support restricted to double-arm studies with >= 10 units per arm
recs = []
for (st, comp, panel), g in CE.groupby(["stratum", "comparison", "panel"]):
    w = pd.read_csv(lib.RR / "results" / st / comp / panel / "M1/tables/within_study.tsv", sep="\t")
    w = w[(w.method != "not_estimable") & (w.units_case >= 10) & (w.units_ref >= 10)]
    for _, r in g.iterrows():
        x = w[w.feature_id == r.feature_id]; sg = np.sign(r.beta_CLR)
        same = x[np.sign(x.beta) == sg]; ci = same[(same.ci_low > 0) | (same.ci_high < 0)]
        recs.append(dict(idx=_, studies_min10=";".join(x.Study), within_same_direction_min10=f"{len(same)}/{len(x)}",
                         within_CI_excludes0_same_direction_min10=len(ci),
                         source_support_priority_min10=bool(len(same) >= 2 and r.LOSO_direction_kept >= .8)))
X = pd.DataFrame(recs).set_index("idx")
CE2 = CE.join(X)
CE2.to_csv(OUT / "candidate_evidence_table_with_min10.tsv", sep="\t", index=False)
s = CE2.groupby(["stratum", "comparison"]).agg(n=("genus", "size"), priority_original=("source_support_priority", "sum"), priority_min10=("source_support_priority_min10", "sum"),
                                                multi_source_original=("evidence_level", lambda v: int(v.str.startswith("multi-source").sum())),
                                                ci_excl0_ge2_min10=("within_CI_excludes0_same_direction_min10", lambda v: int((v >= 2).sum())))
s.to_csv(OUT / "summary_source_support_min10.tsv", sep="\t"); print(s.to_string())
