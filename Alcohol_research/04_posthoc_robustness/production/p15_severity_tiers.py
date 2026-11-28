#!/usr/bin/env python3
"""P15 (post-hoc): Alcohol split by severity tier from recorded fields only, each tier vs Health with M1
(CLR ~ Case + Study), per stratum and on the integrated common-genus panel. Feature sets / CLR fixed to the main
panels (only the sample set changes). Tier without a double-arm study -> 'not estimable' (no single-arm fit).
Tiers:
  a population_drinker      reported_alcohol_use_general_population (cMD alcohol=yes / ENA ETHA_GRAMS>0 with no recorded
                            disease; samples with a recorded disease are Alcohol_OtherDisease and not in the main
                            comparison) + social_drinker_control (study-defined social-drinker control group)
  b AUD_no_liver_disease    alcohol_phenotype == AUD (AUD diagnosis; no liver disease recorded - liver status was not
                            assessed per sample, i.e. absence of evidence, not evidence of absence)
  c ALD_or_cirrhosis        ALD set (alcoholic_cirrhosis / fatty_liver / hepatitis[_severe] / ALD_unspecified / ALD_full_spectrum)
  unclassified              alcohol_hangover_study_drinker (PRJNA529415: within_study_group Unresolved / sens_hangover, no
                            recorded diagnosis status) and anything else
Outputs: posthoc/severity_tiers/..."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

OUT = plib.PH / "severity_tiers"; OUT.mkdir(exist_ok=True)
MS = plib.master(); mem = plib.membership()
ALD = {"alcoholic_cirrhosis", "alcoholic_fatty_liver", "alcoholic_hepatitis", "alcoholic_hepatitis_severe", "ALD_unspecified", "ALD_full_spectrum"}
TIERS = ["a_population_drinker", "b_AUD_no_liver_disease", "c_ALD_or_cirrhosis"]


def tier(ph):
    if ph in ("reported_alcohol_use_general_population", "social_drinker_control"): return "a_population_drinker"
    if ph == "AUD": return "b_AUD_no_liver_disease"
    if ph in ALD: return "c_ALD_or_cirrhosis"
    return "unclassified"


base = mem[mem.comparison == "alcohol_vs_health"].set_index("sample_id")
base["tier"] = np.where(base.Case == "1", MS.alcohol_phenotype.reindex(base.index).map(tier), "Health")
base["tier_basis"] = np.where(base.Case == "1", MS.alcohol_phenotype.reindex(base.index).fillna("") + " | " + MS.alcohol_phenotype_detail.reindex(base.index).fillna(""), "Health (main reference)")
base.to_csv(OUT / "tier_membership.tsv", sep="\t")
cnt = []
for (st, t), g in base[base.tier != "Health"].groupby(["stratum", "tier"]):
    H = base[(base.stratum == st) & (base.tier == "Health")]
    da = sorted(set(g.Study) & set(H.Study))
    cnt.append(dict(stratum=st, tier=t, n=len(g), units=g.unit_id.nunique(), studies="; ".join(f"{s}:{n}" for s, n in g.Study.value_counts().items()),
                    n_double_arm_with_Health=len(da), double_arm_studies=";".join(da)))
C = pd.DataFrame(cnt); C.to_csv(OUT / "tier_counts.tsv", sep="\t", index=False); print(C.to_string(index=False))


def fit(Y, S, tag):
    r, d = lib.ols_case(Y, S)
    r["q"] = lib.bh(r.p)
    return r, d


panels = {}
for st in plib.STRATA:
    d = lib.RR / "results" / st / "alcohol_vs_health" / lib.MAIN_PANEL[st] / "M1/tables"
    clr = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0); ft = pd.read_csv(d / "filter_table.tsv", sep="\t", index_col=0)
    panels[st] = (clr[[f for f in clr.columns if ft.loc[f, "tested"]]], ft.label, pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0))
cp = plib.PH / "cross_platform/main_bracken"
U = pd.read_csv(cp / "common_units_counts.tsv.gz", sep="\t", index_col=0); SI = pd.read_csv(cp / "sample_set.tsv", sep="\t", index_col=0)
info = pd.DataFrame({"label": U.columns, "tested": True, "placeholder": False}, index=U.columns)
clrI, _ = lib.filter_and_clr(U.loc[SI.index], info)
UC = pd.read_csv(cp / "unified_candidate_table.tsv", sep="\t", index_col=0)
panels["gut_integrated"] = (clrI, pd.Series(clrI.columns, index=clrI.columns), UC.rename(columns={"pooled_beta": "beta", "pooled_q": "q"}))

summ, long = [], []
for st, (Y, lab, main) in panels.items():
    S0 = base[base.stratum.isin(["gut_16S", "gut_shotgun"])] if st == "gut_integrated" else base[base.stratum == st]
    S0 = S0[S0.index.isin(Y.index)]
    for t in TIERS:
        S = S0[S0.tier.isin([t, "Health"])][["Study", "unit_id", "Case", "tier"]].copy(); S["Case"] = (S.tier == t).astype(int)
        if (S.Case == 1).sum() == 0:
            summ.append(dict(panel=st, tier=t, status="not estimable: no samples in this tier")); continue
        r, dg = fit(Y.loc[S.index], S, t)
        if dg["reason"]:
            summ.append(dict(panel=st, tier=t, n_case=dg["n_case"], n_ref=dg["n_ref"], n_double_arm=dg["n_double_arm"],
                             status=f"not estimable: {dg['reason']} (single-arm studies of this tier: {';'.join(sorted(S[S.Case == 1].Study.unique()))})")); continue
        r["label"] = lab.reindex(r.index); r["tier"] = t; r["panel"] = st
        r["main_beta"] = main.beta.reindex(r.index); r["main_q"] = main.q.reindex(r.index)
        r.rename_axis("feature_id").reset_index().to_csv(OUT / f"m1_{st}_{t}.tsv", sep="\t", index=False)
        long.append(r.rename_axis("feature_id").reset_index())
        mq = r.main_q < .2
        summ.append(dict(panel=st, tier=t, n_case=dg["n_case"], n_ref=dg["n_ref"], units_case=dg["units_case"], n_double_arm=dg["n_double_arm"],
                         double_arm=dg["double_arm_studies"], status="estimable", n_tested=len(r), n_q020=int((r.q < .2).sum()),
                         main_q020_also_q020=int((mq & (r.q < .2)).sum()), main_q020=int(mq.sum()),
                         main_q020_same_direction=int((mq & (np.sign(r.beta) == np.sign(r.main_beta))).sum()),
                         tier_only_q020=";".join(r[(r.q < .2) & ~mq].label.astype(str).head(30))))
L = pd.concat(long, ignore_index=True); L.to_csv(OUT / "m1_all_tiers_long.tsv", sep="\t", index=False)
SM = pd.DataFrame(summ); SM.to_csv(OUT / "summary_tiers.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(SM.to_string(index=False))

# key genera tables: 47 multi-source (gut_16S) and 17 both-tech (integrated)
CE = pd.read_csv(lib.RR / "reports/candidate_evidence_table.tsv", sep="\t")
multi = CE[(CE.stratum == "gut_16S") & (CE.comparison == "alcohol_vs_health") & CE.evidence_level.str.startswith("multi-source")].feature_id
both = UC[UC.both_technologies_supported].index
K = []
for nm, pnl, ids in [("47_multi_source_gut16S", "gut_16S", multi), ("17_both_tech_integrated", "gut_integrated", both)]:
    x = L[(L.panel == pnl) & L.feature_id.isin(ids)][["feature_id", "label", "tier", "beta", "ci_low", "ci_high", "q", "main_beta", "main_q"]]
    x.insert(0, "set", nm); K.append(x)
pd.concat(K).to_csv(OUT / "key_genera_by_tier.tsv", sep="\t", index=False)

# ---- alpha by tier (M1 on main alpha values) and beta inputs for R
ar = []
for st in plib.STRATA:
    av = pd.read_csv(lib.RR / "results" / st / "alcohol_vs_health" / lib.MAIN_PANEL[st] / "alpha/tables/alpha_values.tsv", sep="\t", index_col=0)
    av["tier"] = base.tier.reindex(av.index)
    bi = lib.RR / "results" / st / "alcohol_vs_health" / lib.MAIN_PANEL[st] / "beta/inputs"
    mu = pd.read_csv(bi / "meta_unit.tsv", sep="\t", index_col=0); mu["tier"] = base.tier.reindex(mu.index)
    for t in TIERS:
        S = av[av.tier.isin([t, "Health"])].copy(); S["Case"] = (S.tier == t).astype(int)
        for met in ["Shannon", "Simpson", "Observed_genera"]:
            s = S[S[met].notna()]
            if (s.Case == 1).sum() == 0:
                ar.append(dict(stratum=st, tier=t, metric=met, status="no samples")); continue
            r, dg = lib.ols_case(s[[met]], s)
            ar.append(dict(stratum=st, tier=t, metric=met, n_case=dg["n_case"], n_ref=dg["n_ref"], n_double_arm=dg["n_double_arm"],
                           status=dg["reason"] or "estimable", beta=r.beta.iloc[0], ci_low=r.ci_low.iloc[0], ci_high=r.ci_high.iloc[0], p=r.p.iloc[0]))
        m = mu[mu.tier.isin([t, "Health"])].copy()
        if (m.tier == t).sum() and m[m.tier == t].Study.isin(m[m.tier == "Health"].Study).any():
            o = OUT / "beta" / f"{st}__{t}"; o.mkdir(parents=True, exist_ok=True)
            m["Case"] = (m.tier == t).astype(int); m.drop(columns="tier").to_csv(o / "meta_unit.tsv", sep="\t")
            for f in ["tss.tsv.gz", "clr.tsv.gz"]:
                pd.read_csv(bi / f, sep="\t", index_col=0).loc[m.index].to_csv(o / f, sep="\t", compression="gzip")
pd.DataFrame(ar).to_csv(OUT / "alpha_by_tier.tsv", sep="\t", index=False)
print(pd.DataFrame(ar).round(4).to_string(index=False))
