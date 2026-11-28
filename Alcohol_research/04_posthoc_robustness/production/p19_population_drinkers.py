#!/usr/bin/env python3
"""P19 (post-hoc): tier a (population drinkers, gut shotgun) in detail.
 a) the q<0.20 genera of tier a vs Health (M1, from P15): beta / CI, within-study effects in each double-arm study,
    number of studies with the same sign, leave-one-study-out (q recomputed over all features in every fit);
    extra sensitivity: CR1 clustered by twin family in XieH_2016 (TwinsUK, 60 twin pairs) instead of by subject.
 b) M2 (+ age, sex, BMI; centring as P03) on the complete-case subset, with M1 refitted on the same subset;
    exploratory M2 + ever-smoking.
 c) genera whose tier-a sign is opposite to the ALD/cirrhosis tier (c) estimate in gut shotgun.
 d) drinking definitions / covariate balance of the 3 studies.
Model sample = P15 tier-a set: tier-a cases + all main-comparison Health of gut shotgun (Study fixed effects).
Outputs: posthoc/severity_tiers/population_drinkers/... and comparison_vs_biomni/figures/F10_*"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

ST = "gut_shotgun"; TA, TC = "a_population_drinker", "c_ALD_or_cirrhosis"
O = plib.PH / "severity_tiers/population_drinkers"; O.mkdir(parents=True, exist_ok=True)
DA = ["PRJEB9576", "PRJEB36820", "PRJNA531203"]
d = lib.RR / "results" / ST / "alcohol_vs_health" / lib.MAIN_PANEL[ST] / "M1/tables"
clr = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0); ft = pd.read_csv(d / "filter_table.tsv", sep="\t", index_col=0)
Y = clr[[f for f in clr.columns if ft.loc[f, "tested"]]]; lab = ft.label
T = pd.read_csv(plib.PH / "severity_tiers/tier_membership.tsv", sep="\t", index_col=0)
S = T[(T.stratum == ST) & T.tier.isin([TA, "Health"]) & T.index.isin(Y.index)][["Study", "unit_id", "tier"]].copy()
S["Case"] = (S.tier == TA).astype(int)
Y = Y.loc[S.index]

# ---- M1 (reproduce P15) ------------------------------------------------------------------------------------------
m1, dg = lib.ols_case(Y, S); m1["q"] = lib.bh(m1.p)
P15 = pd.read_csv(plib.PH / "severity_tiers/m1_gut_shotgun_a_population_drinker.tsv", sep="\t", index_col=0)
assert np.allclose(m1.beta, P15.beta.reindex(m1.index)), "tier-a M1 does not reproduce P15"
sig = m1.index[m1.q < .2]
C = pd.read_csv(plib.PH / f"severity_tiers/m1_gut_shotgun_{TC}.tsv", sep="\t", index_col=0)
MAIN = pd.read_csv(d / "m1_results.tsv", sep="\t", index_col=0)

# ---- a) within-study, LOSO, twin-family clustering --------------------------------------------------------------
WS = lib.within_study(Y, S)
WS.to_csv(O / "within_study_all_features.tsv", sep="\t", index=False)
LO = lib.loso(Y, S); LO["q"] = LO.groupby("left_out").p.transform(lambda p: lib.bh(p.values).values)
LO.to_csv(O / "loso_all_features.tsv", sep="\t", index=False)
Wm = pd.read_csv(plib.PH / "metadata/metadata_enriched.tsv", sep="\t", index_col=0, low_memory=False)
fam = Wm.twin_family_id.reindex(S.index)
units_fam = np.where((S.Study == "PRJEB9576") & fam.notna(), "fam:" + fam.astype(str), S.unit_id)
rf = plib.ols_named(Y.values, lib.design(S), units_fam, ["Case"])["Case"]; rf.index = Y.columns; rf["q"] = lib.bh(rf.p).values

A = m1.loc[sig, ["beta", "ci_low", "ci_high", "p", "q"]].copy(); A.insert(0, "genus", lab.reindex(sig))
for s in DA:
    w = WS[WS.Study == s].set_index("feature_id")
    A[f"{s}_beta"] = w.beta.reindex(sig); A[f"{s}_ci_low"] = w.ci_low.reindex(sig); A[f"{s}_ci_high"] = w.ci_high.reindex(sig); A[f"{s}_p"] = w.p.reindex(sig)
A["n_studies_same_sign"] = sum((np.sign(A[f"{s}_beta"]) == np.sign(A.beta)).astype(int) for s in DA)
A["studies_same_sign"] = A.n_studies_same_sign.astype(str) + "/3"
for s in DA:
    l = LO[LO.left_out == s].set_index("feature_id")
    A[f"loso_wo_{s}_beta"] = l.beta.reindex(sig); A[f"loso_wo_{s}_q"] = l.q.reindex(sig)
A["loso_all_same_sign"] = np.all([np.sign(A[f"loso_wo_{s}_beta"]) == np.sign(A.beta) for s in DA], axis=0)
A["loso_all_q020"] = np.all([A[f"loso_wo_{s}_q"] < .2 for s in DA], axis=0)
A["loso_min_studies_q020"] = sum((A[f"loso_wo_{s}_q"] < .2).astype(int) for s in DA)
A["twinfamily_cluster_q"] = rf.q.reindex(sig)
A["tierC_beta"] = C.beta.reindex(sig); A["tierC_q"] = C.q.reindex(sig)
A["same_sign_as_ALD_cirrhosis"] = np.sign(A.tierC_beta) == np.sign(A.beta)
A["main_shotgun_beta"] = MAIN.beta.reindex(sig); A["main_shotgun_q"] = MAIN.q.reindex(sig)
A["same_sign_as_main"] = np.sign(A.main_shotgun_beta) == np.sign(A.beta)

# ---- b) M2 ------------------------------------------------------------------------------------------------------
CONT = {"age_years": (50.0, 10.0), "BMI": (25.0, 5.0)}
Wm.loc[Wm.age_sex_perturbed_by_authors.astype(str) == "True", ["age_years", "sex"]] = np.nan
cov = pd.DataFrame({"age_years": pd.to_numeric(Wm.age_years, errors="coerce"), "male": Wm.sex.map({"male": 1.0, "female": 0.0}),
                    "BMI": pd.to_numeric(Wm.BMI, errors="coerce"), "smoking_ever": pd.to_numeric(Wm.smoking_ever, errors="coerce")}).reindex(S.index)
for c, (m, sd) in CONT.items():
    cov[c] = (cov[c] - m) / sd
m2rows, M2T = [], {}
for tag, cs in [("M2", ["age_years", "male", "BMI"]), ("M2_smoking", ["age_years", "male", "BMI", "smoking_ever"])]:
    cc = S[cov[cs].notna().all(axis=1)]
    r1, d1 = lib.ols_case(Y.loc[cc.index], cc); r1["q"] = lib.bh(r1.p)
    r2, d2 = lib.ols_case(Y.loc[cc.index], cc, extra=cov.loc[cc.index, cs]); r2["q"] = lib.bh(r2.p)
    M2T[tag] = pd.DataFrame({"genus": lab.reindex(Y.columns), "M1_full_beta": m1.beta, "M1_full_q": m1.q, "M1_cc_beta": r1.beta, "M1_cc_q": r1.q,
                             f"{tag}_beta": r2.beta, f"{tag}_ci_low": r2.ci_low, f"{tag}_ci_high": r2.ci_high, f"{tag}_q": r2.q})
    M2T[tag].to_csv(O / f"{tag}_vs_M1_same_subset.tsv", sep="\t")
    cases_cc = cc[cc.Case == 1]
    m2rows.append(dict(model=tag, covariates="+".join(cs), n_full=len(S), n_complete=len(cc), cases_complete=int(len(cases_cc)),
                       cases_by_study="; ".join(f"{k}:{v}" for k, v in cases_cc.Study.value_counts().items()),
                       ref_double_arm_complete=int(cc[(cc.Case == 0) & cc.Study.isin(DA)].shape[0]), reason=d2["reason"] or d1["reason"],
                       q020_M1_full=int((m1.q < .2).sum()), q020_M1_cc=int((r1.q < .2).sum()), q020_M2=int((r2.q < .2).sum()),
                       sig33_q020_M1_cc=int((r1.q.reindex(sig) < .2).sum()), sig33_q020_M2=int((r2.q.reindex(sig) < .2).sum()),
                       sig33_same_sign_M2=int((np.sign(r2.beta.reindex(sig)) == np.sign(m1.beta.reindex(sig))).sum()),
                       corr_beta_M1cc_M2=round(float(np.corrcoef(r1.beta, r2.beta)[0, 1]), 3),
                       median_abs_change_sig33=round(float((r2.beta - r1.beta).reindex(sig).abs().median()), 3)))
    A[f"{tag}_beta"] = r2.beta.reindex(sig); A[f"{tag}_q"] = r2.q.reindex(sig); A[f"{tag}_M1cc_beta"] = r1.beta.reindex(sig)
M2S = pd.DataFrame(m2rows); M2S.to_csv(O / "summary_M2.tsv", sep="\t", index=False)
A = A.sort_values("beta"); A.rename_axis("feature_id").to_csv(O / "tier_a_q020_genera_detail.tsv", sep="\t")

# ---- c) opposite to ALD / cirrhosis -----------------------------------------------------------------------------
OP = A[~A.same_sign_as_ALD_cirrhosis][["genus", "beta", "ci_low", "ci_high", "q", "tierC_beta", "tierC_q", "main_shotgun_beta", "main_shotgun_q",
                                         "studies_same_sign", "loso_all_same_sign", "loso_min_studies_q020", "M2_beta", "M2_q"]]
OP = OP.join(C[["ci_low", "ci_high"]].add_prefix("tierC_"))
OP.rename_axis("feature_id").to_csv(O / "tier_a_opposite_to_ALD_cirrhosis.tsv", sep="\t")

# ---- d) drinking definitions / balance ----------------------------------------------------------------------------
SM = pd.read_csv(plib.LEG / "sample_master_4603.tsv.gz", sep="\t", dtype=str, low_memory=False).set_index("sample_id")
SM = SM.loc[:, ~SM.columns.duplicated()].reindex(S.index)
fields_q = ["repository_original__host ETHA_GRAMS_PER_DAY", "legacy_original__wb_Alcohol drinks per day", "legacy_original__wb_Alcohol consumption pattern",
            "legacy_original__alcohol_amount_original", "legacy_original__current_drinking"]
drows = []
for s in DA:
    m = S.Study == s
    for grp, gm in [("drinker", m & (S.Case == 1)), ("non-drinker", m & (S.Case == 0))]:
        sm = SM[gm]
        drows.append(dict(Study=s, cMD_study=sm.legacy_original__cmd_study_name.iloc[0], country=sm.legacy_original__cmd_country.iloc[0], group=grp, n=int(gm.sum()),
                          alcohol_field="cMD 'alcohol' yes/no (no amount, frequency or time window recorded)",
                          alcohol_values=str(sm.legacy_original__cmd_alcohol.value_counts(dropna=False).to_dict()),
                          current_drinking=str(sm.legacy_original__current_drinking.value_counts(dropna=False).to_dict()),
                          quantity_fields_nonmissing=int(sm[[f for f in fields_q[:3] if f in sm]].notna().any(axis=1).sum()),
                          age_mean=round(float(pd.to_numeric(Wm.age_years.reindex(sm.index), errors="coerce").mean()), 1),
                          male_frac=round(float(cov.male.reindex(sm.index).mean()), 2), BMI_mean=round(float(pd.to_numeric(Wm.BMI.reindex(sm.index), errors="coerce").mean()), 1),
                          ever_smoker_frac=round(float(cov.smoking_ever.reindex(sm.index).mean()), 2),
                          population=str(sm.legacy_original__cmd_population.value_counts().to_dict()) if sm.legacy_original__cmd_population.notna().any() else "",
                          lifestyle=str(sm.legacy_original__cmd_lifestyle.value_counts().to_dict()) if sm.legacy_original__cmd_lifestyle.notna().any() else "",
                          twin_families=int(fam.reindex(sm.index).nunique()) if s == "PRJEB9576" else np.nan))
D = pd.DataFrame(drows); D.to_csv(O / "study_definitions_and_balance.tsv", sep="\t", index=False)
summ = dict(n_tier_a_cases_model=int(S.Case.sum()), cases_by_study="; ".join(f"{k}:{v}" for k, v in S[S.Case == 1].Study.value_counts().items()),
            n_q020=len(sig), up=int((A.beta > 0).sum()), down=int((A.beta < 0).sum()), all3_same_sign=int((A.n_studies_same_sign == 3).sum()),
            two_of3=int((A.n_studies_same_sign == 2).sum()), loso_all_same_sign=int(A.loso_all_same_sign.sum()), loso_all_q020=int(A.loso_all_q020.sum()),
            twinfamily_q020=int((A.twinfamily_cluster_q < .2).sum()), opposite_to_ALD=len(OP), opposite_to_main=int((~A.same_sign_as_main).sum()),
            opposite_to_ALD_with_tierC_q020=int((OP.tierC_q < .2).sum()), in_main_q020=int((A.main_shotgun_q < .2).sum()))
plib.write_json(O / "summary_population_drinkers.json", summ)

# ---- figure F10: opposite-direction genera, tier a vs tier c vs main --------------------------------------------
plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(9, max(3.5, .45 * len(OP) + 1.2))); OPs = OP.sort_values("beta"); y = np.arange(len(OPs))
ax.errorbar(OPs.beta, y + .2, xerr=[OPs.beta - OPs.ci_low, OPs.ci_high - OPs.beta], fmt="o", ms=6, color="#1baf7a", label="a population drinkers (3 studies)")
ax.errorbar(OPs.tierC_beta, y - .2, xerr=[OPs.tierC_beta - OPs.tierC_ci_low, OPs.tierC_ci_high - OPs.tierC_beta], fmt="s", ms=5, color="#c4481a",
            label="c ALD / cirrhosis (PRJEB6337 + single-arm)")
ax.scatter(OPs.main_shotgun_beta, y, marker="|", s=120, color="#0b0b0b", label="main shotgun (all Alcohol)", zorder=3)
ax.axvline(0, color="#c3c2b7"); ax.set_yticks(y, [f"{g}{' *' if qc < .2 else ''}  ({s})" for g, s, qc in zip(OPs.genus, OPs.studies_same_sign, OPs.tierC_q)])
ax.set_xlabel("β (CLR) vs Health, gut shotgun M1 (95% CI)"); ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.07), ncol=2, fontsize=10, frameon=False)
ax.set_title(f"{len(OPs)} tier-a genera (q<0.20) with the opposite sign to ALD / cirrhosis\n(label: studies with the same sign as the pooled tier-a effect; * tier c q<0.20)", fontsize=12)
fig.tight_layout()
plib.savefig(fig, "F10_population_drinkers_opposite_to_ALD", OPs, plib.CB / "figures",
             f"{len(OPs)} of the population-drinker (tier a) q<0.20 genera go in the opposite direction to the ALD/cirrhosis tier, {int((OPs.tierC_q < .2).sum())} of them also q<0.20 in tier c (marked *); brackets = studies (of 3) agreeing with the pooled direction. Tiers come from different studies, so direction differences cannot be attributed to disease severity alone.")

pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 80)
print(summ)
print(M2S.to_string(index=False))
print(A[["genus", "beta", "ci_low", "ci_high", "q", "PRJEB9576_beta", "PRJEB36820_beta", "PRJNA531203_beta", "studies_same_sign", "loso_min_studies_q020",
         "loso_all_same_sign", "twinfamily_cluster_q", "M2_beta", "M2_q", "tierC_beta", "tierC_q", "main_shotgun_q"]].round(3).to_string())
print(D.to_string(index=False))
