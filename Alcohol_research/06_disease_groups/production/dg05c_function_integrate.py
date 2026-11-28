#!/usr/bin/env python3
"""DG05c (post-hoc, disease groups): integrate the function MaAsLin 3 results.
Per line x table x comparison: abundance effect (log2 coef, fold, 95% CI, q) and prevalence effect (OR, q; interpretable only
if each group has >= 5 samples with and without the feature) reported separately; group mean relative abundance and
detection rates (all samples of the comparison and within the double-arm studies); FE main + RE sensitivity.
Indirect (main for patients vs population drinkers; HEALTH as common reference, same line and table):
  effect = (coef1 - median1) - (coef2 - median2) of the FE abundance models (median = MaAsLin 3 median comparison of each
  model), SE = sqrt(SE1^2 + SE2^2), normal p, BH. Possible: HUMAnN ALD - POP, PICRUSt2 ALD - AUD.
  Not possible: AUD - POP (AUD vs HEALTH estimable only in PICRUSt2, POP vs HEALTH only in HUMAnN).
Direct (exploratory, HUMAnN; one technology so ~ Group): AUD_vs_POP, ALD_vs_POP; AUD_vs_POP within-study (PRJNA613834)
  listed alongside.
Two-line concordance: ALD_vs_HEALTH (the only comparison estimable in both lines).
Contributors: q<0.20 pathways (abundance) decomposed by genus within the double-arm studies (weights 1/(1/n1+1/n2)),
  HUMAnN stratified table (function_deep) and contaminant-removed PICRUSt2 contributions (DG05a); compared with the genus
  main-model result of the same comparison (merged panel, label match on NCBI / SILVA genus names).
Sentences (Chinese) for every q<0.20 pathway. Outputs: disease_groups/function/tables/*, function/summary.json"""
import json, warnings
import numpy as np, pandas as pd
from scipy import stats
import dglib as D
from dglib import lib, plib
warnings.simplefilter("ignore", RuntimeWarning)
FN = D.DG / "function"; TD = FN / "tables"; TD.mkdir(exist_ok=True)
FDD = D.PH / "function_deep/data"; Q = D.Q; MIN_PA = 5
J = pd.read_csv(FN / "jobs.tsv", sep="\t")
NM = {t: pd.read_csv(D.plib.MERGED / f"function_descriptions/{f}_descriptions.tsv", sep="\t", index_col=0).iloc[:, 0]
      for t, f in [("pathway", "MetaCyc_pathway"), ("KO", "KO")]}
G = D.gut_meta()
_REL = {}


def rel(line, tb):
    if (line, tb) not in _REL:
        _REL[(line, tb)] = pd.read_csv(J[(J.line == line) & (J.table == tb)].data.iloc[0], sep="\t", index_col=0)
    return _REL[(line, tb)]


def load(job):
    f = FN / f"maaslin3/{job}.tsv"
    if not f.exists():
        return None
    j = J.set_index("job").loc[job]
    R = pd.read_csv(f, sep="\t"); meta = pd.read_csv(FN / "meta" / f"{job}.tsv", sep="\t", index_col=0)
    a = R[R.model == "abundance"].set_index("feature"); p = R[R.model == "prevalence"].set_index("feature")
    T = pd.DataFrame(index=sorted(set(R.feature)))
    T["name"] = NM[j.table].reindex(T.index).values
    T["ab_coef"] = a.coef; T["ab_se"] = a.stderr; T["ab_p"] = a.pval_individual; T["ab_q"] = a.qval_individual; T["ab_median_coef"] = a.null_hypothesis
    T["ab_ci_low"] = T.ab_coef - 1.96 * T.ab_se; T["ab_ci_high"] = T.ab_coef + 1.96 * T.ab_se
    T["fold"], T["fold_ci_low"], T["fold_ci_high"] = 2 ** T.ab_coef, 2 ** T.ab_ci_low, 2 ** T.ab_ci_high
    T["pr_logodds"] = p.coef; T["pr_se"] = p.stderr; T["pr_q"] = p.qval_individual
    T["OR"], T["OR_ci_low"], T["OR_ci_high"] = np.exp(T.pr_logodds), np.exp(T.pr_logodds - 1.96 * T.pr_se), np.exp(T.pr_logodds + 1.96 * T.pr_se)
    X = rel(j.line, j.table).loc[meta.index, T.index]; Pz = X > 0; g = meta.Group
    T["mean_relab_g1"] = X[g == 1].mean(); T["mean_relab_g2"] = X[g == 0].mean()
    T["detect_g1"] = Pz[g == 1].mean(); T["detect_g2"] = Pz[g == 0].mean()
    da = D.double_arm(meta.assign(Case=meta.Group))
    if da:
        k = meta.Study.isin(da)
        T["detect_g1_double_arm"] = Pz[k & (g == 1)].mean(); T["detect_g2_double_arm"] = Pz[k & (g == 0)].mean()
    cnt = pd.DataFrame({"p1": Pz[g == 1].sum(), "a1": (~Pz[g == 1]).sum(), "p2": Pz[g == 0].sum(), "a2": (~Pz[g == 0]).sum()})
    T["pr_interpretable"] = cnt.min(axis=1) >= MIN_PA
    T["sig_abundance"] = T.ab_q < Q; T["sig_prevalence"] = (T.pr_q < Q) & T.pr_interpretable
    T["direction"] = np.where(T.sig_abundance, np.sign(T.ab_coef), np.where(T.sig_prevalence, np.sign(T.pr_logodds), 0)).astype(int)
    T["n_g1"] = int((g == 1).sum()); T["n_g2"] = int((g == 0).sum()); T["formula"] = j.formula
    return T


RES, summ = {}, {"jobs": []}
for job in J.job:
    T = load(job)
    if T is None:
        continue
    RES[job] = T
    j = J.set_index("job").loc[job]
    summ["jobs"].append(dict(job=job, line=j.line, table=j.table, comparison=j.comparison, model=j.model, n_g1=int(j.n_group1), n_g2=int(j.n_group2),
                             n_features=len(T), sig_abundance=int(T.sig_abundance.sum()), up=int((T.sig_abundance & (T.ab_coef > 0)).sum()),
                             down=int((T.sig_abundance & (T.ab_coef < 0)).sum()), sig_prevalence=int(T.sig_prevalence.sum())))
SJ = pd.DataFrame(summ["jobs"]); SJ.to_csv(TD / "job_summary.tsv", sep="\t", index=False)

# per comparison table (FE main + RE sensitivity / direct)
for (line, tb, comp), g in J.groupby(["line", "table", "comparison"]):
    main = f"{line}_{tb}_{comp}_FE" if f"{line}_{tb}_{comp}_FE" in RES else f"{line}_{tb}_{comp}_direct"
    if main not in RES:
        continue
    T = RES[main].copy()
    for mod in ["RE", "direct"]:
        k = f"{line}_{tb}_{comp}_{mod}"
        if k in RES and k != main:
            T = T.join(RES[k][["ab_coef", "ab_q", "fold", "pr_logodds", "pr_q"]].add_prefix(f"{mod}_"))
            T[f"{mod}_same_sign_retained"] = (np.sign(T[f"{mod}_ab_coef"]) == np.sign(T.ab_coef)) & (T[f"{mod}_ab_q"] < Q)
    T.sort_values("ab_p").to_csv(TD / f"da_{line}_{tb}_{comp}.tsv", sep="\t")

# indirect + direct
ind_rows = {}
for line, tb, g1, g2 in [("HUMAnN", t, "ALD", "POP") for t in ["pathway", "KO"]] + [("PICRUSt2", t, "ALD", "AUD") for t in ["pathway", "KO"]]:
    a, b = RES.get(f"{line}_{tb}_{g1}_vs_HEALTH_FE"), RES.get(f"{line}_{tb}_{g2}_vs_HEALTH_FE")
    if a is None or b is None:
        continue
    I = pd.DataFrame(index=a.index.intersection(b.index)); I["name"] = a.name
    I["beta"] = (a.ab_coef - a.ab_median_coef) - (b.ab_coef - b.ab_median_coef); I["se"] = np.sqrt(a.ab_se ** 2 + b.ab_se ** 2)
    I["p"] = 2 * stats.norm.sf(np.abs(I.beta / I.se)); I["q"] = lib.bh(I.p)
    I["fold"], I["fold_ci_low"], I["fold_ci_high"] = 2 ** I.beta, 2 ** (I.beta - 1.96 * I.se), 2 ** (I.beta + 1.96 * I.se)
    I[f"fold_{g1}_vs_HEALTH"] = a.fold; I[f"q_{g1}_vs_HEALTH"] = a.ab_q; I[f"fold_{g2}_vs_HEALTH"] = b.fold; I[f"q_{g2}_vs_HEALTH"] = b.ab_q
    I = I.add_prefix("indirect_").rename(columns={"indirect_name": "name"})
    dk = f"{line}_{tb}_{g1}_vs_{g2}_direct"
    if dk in RES:
        d = RES[dk]; I = I.join(d[["ab_coef", "ab_q", "fold", "fold_ci_low", "fold_ci_high", "detect_g1", "detect_g2"]].add_prefix("direct_"))
        I["agree"] = np.where(I.direct_ab_coef.isna() | I.indirect_beta.isna(), "", np.where(np.sign(I.direct_ab_coef) == np.sign(I.indirect_beta), "same", "opposite"))
    wk = f"{line}_{tb}_{g1}_vs_{g2}_FE"
    if wk in RES:
        I = I.join(RES[wk][["ab_coef", "ab_q", "fold"]].add_prefix("within_study_"))
    I["indirect_q020_consistent"] = (I.indirect_q < Q) & (I.get("agree", pd.Series("same", index=I.index)).isin(["same"]))
    I.sort_values("indirect_p").to_csv(TD / f"indirect_{line}_{tb}_{g1}_vs_{g2}.tsv", sep="\t")
    ind_rows[f"{line}_{tb}_{g1}_vs_{g2}"] = dict(indirect_q020=int((I.indirect_q < Q).sum()), direct_q020=int((I.direct_ab_q < Q).sum()) if "direct_ab_q" in I else None,
                                                 consistent=int(I.indirect_q020_consistent.sum()))
for line, tb in [("HUMAnN", "pathway"), ("HUMAnN", "KO")]:      # AUD_vs_POP: direct vs within-study only
    d, w = RES.get(f"{line}_{tb}_AUD_vs_POP_direct"), RES.get(f"{line}_{tb}_AUD_vs_POP_FE")
    if d is not None and w is not None:
        X = d[["name", "ab_coef", "ab_q", "fold", "fold_ci_low", "fold_ci_high", "detect_g1", "detect_g2"]].add_prefix("direct_").rename(columns={"direct_name": "name"}) \
            .join(w[["ab_coef", "ab_q", "fold", "fold_ci_low", "fold_ci_high"]].add_prefix("within_study_"))
        X["agree"] = np.where(np.sign(X.direct_ab_coef) == np.sign(X.within_study_ab_coef), "same", "opposite")
        X["both_q020_same"] = (X.direct_ab_q < Q) & (X.within_study_ab_q < Q) & (X.agree == "same")
        X.sort_values("within_study_ab_q").to_csv(TD / f"direct_within_{line}_{tb}_AUD_vs_POP.tsv", sep="\t")
        ind_rows[f"{line}_{tb}_AUD_vs_POP"] = dict(indirect_q020=None, direct_q020=int((X.direct_ab_q < Q).sum()), within_study_q020=int((X.within_study_ab_q < Q).sum()),
                                                   both_same=int(X.both_q020_same.sum()))
summ["patients_vs_population"] = ind_rows

# two-line concordance (ALD_vs_HEALTH)
conc = {}
for tb in ["pathway", "KO"]:
    h, p = RES.get(f"HUMAnN_{tb}_ALD_vs_HEALTH_FE"), RES.get(f"PICRUSt2_{tb}_ALD_vs_HEALTH_FE")
    if h is None or p is None:
        continue
    C = h[["name", "ab_coef", "ab_q", "fold", "direction"]].add_suffix("_HUMAnN").join(p[["ab_coef", "ab_q", "fold", "direction"]].add_suffix("_PICRUSt2"), how="inner")
    C["both_sig_same"] = (C.direction_HUMAnN != 0) & (C.direction_HUMAnN == C.direction_PICRUSt2)
    C["both_sig_opposite"] = (C.direction_HUMAnN != 0) & (C.direction_PICRUSt2 != 0) & (C.direction_HUMAnN != C.direction_PICRUSt2)
    C.to_csv(TD / f"concordance_ALD_vs_HEALTH_{tb}.tsv", sep="\t")
    conc[tb] = dict(n_shared=len(C), r=float(C[["ab_coef_HUMAnN", "ab_coef_PICRUSt2"]].corr().iloc[0, 1]),
                    sign_agreement=float((np.sign(C.ab_coef_HUMAnN) == np.sign(C.ab_coef_PICRUSt2)).mean()),
                    both_same=sorted(C.index[C.both_sig_same]), both_opposite=sorted(C.index[C.both_sig_opposite]))
summ["concordance_ALD_vs_HEALTH"] = conc

# contributors
CONTRIB = {"HUMAnN": FDD / "contrib_HUMAnN_pathway_genus.tsv.gz", "PICRUSt2": FN / "data/contrib_PICRUSt2decon_pathway_genus.tsv.gz"}
_C = {}
TOP = {}
for job, T in RES.items():
    j = J.set_index("job").loc[job]
    if j.table != "pathway" or j.model != "FE":
        continue
    key = T.index[T.sig_abundance]
    if not len(key):
        continue
    if j.line not in _C:
        _C[j.line] = pd.read_csv(CONTRIB[j.line], sep="\t")
    meta = pd.read_csv(FN / "meta" / f"{job}.tsv", sep="\t", index_col=0)
    L = _C[j.line]; L = L[L.pathway.isin(key) & L.sample_id.isin(meta.index)].join(meta[["Group", "Study"]], on="sample_id")
    ct = pd.crosstab(meta.Study, meta.Group); da = ct.index[(ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)]
    w = pd.Series({s: 1 / (1 / ct.loc[s, 1] + 1 / ct.loc[s, 0]) for s in da}); w = w / w.sum()
    ws = L[L.Study.isin(da)].groupby(["pathway", "genus", "Study", "Group"]).contrib_relab.sum().unstack("Group", fill_value=0)
    st = ws.index.get_level_values("Study")
    ws["m1"] = ws.get(1, 0) / ct.loc[st, 1].values; ws["m2"] = ws.get(0, 0) / ct.loc[st, 0].values; ws["d"] = ws.m1 - ws.m2; ws["w"] = w.reindex(st).values
    for c in ["m1", "m2", "d"]:
        ws[c + "w"] = ws[c] * ws.w
    Dd = ws.groupby(["pathway", "genus"])[["m1w", "m2w", "dw"]].sum().rename(columns={"m1w": "within_contrib_g1", "m2w": "within_contrib_g2", "dw": "delta_within"}).reset_index()
    Dd["pct_of_delta_within"] = 100 * Dd.delta_within / Dd.groupby("pathway").delta_within.transform("sum")
    gm = pd.read_csv(D.DG / f"taxa/{j.comparison}/genus/tables/differential.tsv", sep="\t", index_col=0)
    F = pd.read_csv(D.MC / "genus/matrix/feature_table.tsv", sep="\t", index_col=0)
    name2unit = {}
    for u, r in F.iterrows():
        for nm in str(r.get("ncbi_genera", "")).split(";") + str(r.get("silva_genera", "")).split(";") + [u]:
            if nm:
                name2unit[nm] = u
    Dd["genus_unit"] = Dd.genus.map(name2unit)
    Dd["genus_main_beta"] = Dd.genus_unit.map(gm.main_beta); Dd["genus_main_q"] = Dd.genus_unit.map(gm.main_q)
    Dd["pathway_direction"] = Dd.pathway.map(T.direction); Dd["pathway_name"] = Dd.pathway.map(T.name)
    Dd["genus_agrees_with_pathway"] = np.where(Dd.genus_main_q < Q, np.sign(Dd.genus_main_beta) == Dd.pathway_direction, np.nan)
    Dd.sort_values(["pathway", "delta_within"], key=lambda s: s if s.name == "pathway" else -s.abs()).to_csv(TD / f"contrib_{job}.tsv", sep="\t", index=False)
    tops = {}
    for pw, d in Dd.groupby("pathway"):
        sgn = T.at[pw, "direction"]; tw = d.delta_within.sum()
        cand = d[(np.sign(d.delta_within) == sgn) & ~d.genus.isin(["unclassified", "unassigned_genus"])].sort_values("delta_within", key=abs, ascending=False).head(3)
        tops[pw] = dict(consistent=bool(np.sign(tw) == sgn), genera=[(r.genus, r.pct_of_delta_within) for r in cand.itertuples()])
    TOP[job] = tops


def fq(q):
    return f"{q:.2g}" if q >= 0.001 else f"{q:.1e}"


S = []
GZ = D.GROUP_ZH
for job, T in RES.items():
    j = J.set_index("job").loc[job]
    if j.table != "pathway" or j.model not in ("FE",):
        continue
    g1, g2 = j.comparison.split("_vs_"); word = "functional potential" if j.line == "HUMAnN" else "predicted functional potential"
    conc_t = None
    if j.comparison == "ALD_vs_HEALTH" and (TD / "concordance_ALD_vs_HEALTH_pathway.tsv").exists():
        conc_t = pd.read_csv(TD / "concordance_ALD_vs_HEALTH_pathway.tsv", sep="\t", index_col=0)
    for pw, r in T[T.sig_abundance].sort_values("ab_q").iterrows():
        nm = r["name"] if isinstance(r["name"], str) else pw
        t = TOP.get(job, {}).get(pw)
        cb = ("main contributing genera: " + ", ".join(f"{g} ({p:.0f}% of the within-study difference)" for g, p in t["genera"])) if t and t["genera"] and t["consistent"] else "within-study decomposition disagrees with the model direction or has no data"
        extra = ""
        if conc_t is not None and pw in conc_t.index:
            other = "PICRUSt2" if j.line == "HUMAnN" else "HUMAnN"
            extra = f"; significant in the same direction in {other}" if conc_t.at[pw, "both_sig_same"] else (f"; significant in the opposite direction in {other}" if conc_t.at[pw, "both_sig_opposite"] else f"; not significant or different direction in {other}")
        re_ = ""
        k = f"{j.line}_pathway_{j.comparison}_RE"
        if k in RES:
            rr = RES[k]
            re_ = "; significant in the same direction in the random-intercept model" if (pw in rr.index and rr.at[pw, "ab_q"] < Q and np.sign(rr.at[pw, "ab_coef"]) == np.sign(r.ab_coef)) else "; not significant in the random-intercept model"
        S.append(dict(line=j.line, comparison=j.comparison, pathway=pw, name=nm, fold=r.fold, ab_q=r.ab_q, direction=int(np.sign(r.ab_coef)),
                      top_contributors=";".join(g for g, _ in t["genera"]) if t else "",
                      sentence_zh=(f"{pw} ({nm}): relative abundance in detected samples in {GZ[g1]} is {r.fold:.2f}-fold that in {GZ[g2]} (95% CI {r.fold_ci_low:.2f}-{r.fold_ci_high:.2f}, "
                                   f"q={fq(r.ab_q)}), {word}{'higher' if r.ab_coef > 0 else 'lower'}; detection {100 * r.detect_g1:.0f}% vs {100 * r.detect_g2:.0f}%; {cb}{re_}{extra}.")))
pd.DataFrame(S).to_csv(TD / "pathway_sentences_zh.tsv", sep="\t", index=False)
plib.write_json(FN / "summary.json", summ)
print(SJ.to_string(index=False)); print(json.dumps(ind_rows, indent=0)); print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("n_shared", "r", "sign_agreement")} | {"n_same": len(v["both_same"])} for k, v in conc.items()}))
