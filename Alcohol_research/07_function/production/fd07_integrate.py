#!/usr/bin/env python3
"""FD07 (post-hoc, function_deep): assemble results into tables.
1. Differential abundance (MaAsLin 3), per line x table x version: abundance model (log2 coefficient on non-zero
   values, fold = 2^coef, 95% CI = coef +/- 1.96 SE, q = BH within the abundance model, tested against the median
   coefficient = MaAsLin 3 default) and prevalence model (log-odds, OR, CI, q) reported separately, plus group mean
   relative abundance and detection rate (pooled, and study-weighted within double-arm studies).
   "significant" = q < 0.20 in the abundance or the prevalence model (each flagged); a prevalence result counts only
   if each group has >= 5 samples with and >= 5 without the feature (otherwise near-complete separation; MaAsLin 3
   then returns extreme log-odds), pr_interpretable = False and it is not called significant.
   2026-11-25: main version = all_FE (~ Case + Study, study fixed effect, as disease_groups); the random intercept
   (all, ~ Case + (1|Study)) and the other versions are sensitivity analyses. PICRUSt2 = decontaminated tables (FD01b).
2. Versions side by side (all_FE main / all / one_per_subject(_FE) / cov(_FE) vs cc(_FE) / noPRJEB6337(_FE) / pop3(_FE)).
3. Cross-method (main version): MaAsLin 3 abundance vs ALDEx2 (~ Case + Study) vs LinDA (~ Case + Study);
   "all three" = q < 0.20 in each with the same sign.
4. HUMAnN vs PICRUSt2 (same MetaCyc id or KO): sign agreement of the abundance coefficients, both q < 0.20 same direction.
5. Contributors for significant pathways (main version): per genus, mean contribution (relative abundance carried by
   the genus) in each group; delta = Alcohol - Health, pooled and study-weighted within double-arm studies
   (weight 1/(1/nA + 1/nH)); genera sum exactly to the pathway total. Compared with the genus results of the same
   line (frozen main analysis M1, CLR ~ Case + Study: shotgun Bracken / 16S v6) and the merged-cohort M1b genus model.
6. One Chinese sentence per significant pathway.
Outputs: tables/*.tsv, summary.json."""
import json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

FD = Path(__file__).resolve().parents[1]; DD, RS, TD = FD / "data", FD / "results", FD / "tables"; TD.mkdir(exist_ok=True)
PH = FD.parent; RR = PH.parent; MERGED = Path("${ALCOHOL_ROOT}/Results/COHORT_MERGED_20261116")
LINES = ["HUMAnN", "PICRUSt2"]; TABLES = ["pathway", "KO"]
V = pd.read_csv(DD / "versions.tsv", sep="\t")
NM = {"pathway": pd.read_csv(MERGED / "function_descriptions/MetaCyc_pathway_descriptions.tsv", sep="\t", index_col=0).name,
      "KO": pd.read_csv(MERGED / "function_descriptions/KO_descriptions.tsv", sep="\t", index_col=0).iloc[:, 0]}
Q = 0.20
MAIN = "all_FE"   # main model version (2026-11-25)
summary = {"main_version": MAIN}
warnings.simplefilter("ignore", RuntimeWarning)   # exp overflow of extreme log-odds (non-interpretable fits, flagged)


MIN_PA = 5   # prevalence model is interpretable only if each group has >= 5 samples with and >= 5 without the feature
_REL = {}


def presence_counts(line, table, version):
    """Per feature: number of samples with / without the feature in each group, on the version's sample set."""
    if (line, table) not in _REL:
        _REL[(line, table)] = pd.read_csv(DD / f"{line}_{table}_relab.tsv.gz", sep="\t", index_col=0) > 0
    meta = pd.read_csv(DD / f"meta_{line}.tsv", sep="\t", index_col=0); v = V[(V.line == line) & (V.version == version)].iloc[0]
    if v.subset != "all":
        meta = meta[meta[v.subset].astype(bool)]
    if isinstance(v.covariates, str) and v.covariates:
        meta = meta[meta[v.covariates.split("+")].notna().all(1)]
    X = _REL[(line, table)].loc[meta.index]; c = meta.Case
    return pd.DataFrame({"present_Alcohol": X[c == 1].sum(), "absent_Alcohol": (~X[c == 1]).sum(),
                         "present_Health": X[c == 0].sum(), "absent_Health": (~X[c == 0]).sum()})


def load_m3(line, table, version):
    f = RS / f"maaslin3/{line}_{table}_{version}.tsv"
    if not f.exists():
        return None
    R = pd.read_csv(f, sep="\t")
    a = R[R.model == "abundance"].set_index("feature"); p = R[R.model == "prevalence"].set_index("feature")
    T = pd.DataFrame(index=sorted(set(R.feature)))
    T["ab_coef"] = a.coef; T["ab_se"] = a.stderr; T["ab_p"] = a.pval_individual; T["ab_q"] = a.qval_individual
    T["ab_median_coef"] = a.null_hypothesis; T["ab_n_nonzero"] = a.N_not_zero; T["ab_error"] = a.error
    T["ab_ci_low"] = T.ab_coef - 1.96 * T.ab_se; T["ab_ci_high"] = T.ab_coef + 1.96 * T.ab_se
    T["fold"], T["fold_ci_low"], T["fold_ci_high"] = 2 ** T.ab_coef, 2 ** T.ab_ci_low, 2 ** T.ab_ci_high
    T["pr_logodds"] = p.coef; T["pr_se"] = p.stderr; T["pr_p"] = p.pval_individual; T["pr_q"] = p.qval_individual; T["pr_error"] = p.error
    T["OR"], T["OR_ci_low"], T["OR_ci_high"] = np.exp(T.pr_logodds), np.exp(T.pr_logodds - 1.96 * T.pr_se), np.exp(T.pr_logodds + 1.96 * T.pr_se)
    T = T.join(presence_counts(line, table, version))
    T["pr_interpretable"] = T[["present_Alcohol", "absent_Alcohol", "present_Health", "absent_Health"]].min(1) >= MIN_PA
    T["sig_abundance"] = T.ab_q < Q; T["sig_prevalence"] = (T.pr_q < Q) & T.pr_interpretable; T["sig_any"] = T.sig_abundance | T.sig_prevalence
    T["direction"] = np.where(T.sig_abundance, np.sign(T.ab_coef), np.where(T.sig_prevalence, np.sign(T.pr_logodds), 0)).astype(int)
    T["n"] = R.n.iloc[0]; T["formula"] = R.formula.iloc[0]
    return T


DA = {}
for line in LINES:
    for table in TABLES:
        desc = pd.read_csv(DD / f"descriptive_{line}_{table}.tsv", sep="\t", index_col=0)
        vers = V[(V.line == line) & V.estimable].version.tolist(); res = {}
        for v in vers:
            T = load_m3(line, table, v)
            if T is None:
                continue
            T = T.join(desc); T.insert(0, "name", NM[table].reindex(T.index).values)
            T.to_csv(TD / f"da_{line}_{table}_{v}.tsv", sep="\t"); res[v] = T
        if MAIN not in res:
            continue
        DA[(line, table)] = res
        M = res[MAIN]
        W = M[["name", "ab_coef", "ab_q", "pr_logodds", "pr_q", "sig_any", "direction"]].copy()
        rows = []
        for v, T in res.items():
            for c in ["ab_coef", "ab_q", "pr_logodds", "pr_q"]:
                W[f"{v}__{c}"] = T[c].reindex(W.index)
            s = M.sig_any; d = M.direction
            same = (np.where(M.sig_abundance, np.sign(T.ab_coef.reindex(M.index)), np.sign(T.pr_logodds.reindex(M.index))) == d)
            keep = (np.where(M.sig_abundance, T.ab_q.reindex(M.index), T.pr_q.reindex(M.index)) < Q) & same
            rows.append(dict(line=line, table=table, version=v, formula=T.formula.iloc[0], n=int(T.n.iloc[0]),
                             n_features=len(T), sig_abundance=int(T.sig_abundance.sum()), sig_abundance_up=int((T.sig_abundance & (T.ab_coef > 0)).sum()),
                             sig_abundance_down=int((T.sig_abundance & (T.ab_coef < 0)).sum()), sig_prevalence=int(T.sig_prevalence.sum()),
                             sig_any=int(T.sig_any.sum()), main_sig_same_sign=int((same & s).sum()), main_sig_retained_q020=int((keep & s).sum()),
                             main_sig=int(s.sum()), median_abundance_coef=float(T.ab_median_coef.dropna().iloc[0]) if T.ab_median_coef.notna().any() else np.nan,
                             prevalence_fit_failed=int(T.pr_error.notna().sum() + T.pr_q.isna().sum() - (T.pr_error.notna() & T.pr_q.isna()).sum())))
        W.to_csv(TD / f"da_versions_{line}_{table}.tsv", sep="\t")
        summary.setdefault("versions", []).extend(rows)
VS = pd.DataFrame(summary["versions"]); VS.to_csv(TD / "da_version_summary.tsv", sep="\t", index=False)
summary["versions"] = VS.to_dict("records")

# ---------------------------------------------------------------- cross-method (main version)
XM = []
for (line, table), res in DA.items():
    M = res[MAIN][["name", "ab_coef", "ab_q", "sig_abundance"]].copy()
    for meth in ["aldex2", "linda"]:
        f = RS / f"crossval/{line}_{table}_{meth}.tsv"
        if f.exists():
            X = pd.read_csv(f, sep="\t", index_col=0); M[f"{meth}_estimate"] = X.estimate; M[f"{meth}_q"] = X.q
    if not {"aldex2_q", "linda_q"} <= set(M.columns):
        continue
    sg = np.sign(M.ab_coef)
    M["aldex2_sig_same"] = (M.aldex2_q < Q) & (np.sign(M.aldex2_estimate) == sg)
    M["linda_sig_same"] = (M.linda_q < Q) & (np.sign(M.linda_estimate) == sg)
    M["all_three"] = M.sig_abundance & M.aldex2_sig_same & M.linda_sig_same
    M["n_methods_sig_same"] = M.sig_abundance.astype(int) + M.aldex2_sig_same.astype(int) + M.linda_sig_same.astype(int)
    M.to_csv(TD / f"crossmethod_{line}_{table}.tsv", sep="\t")
    XM.append(dict(line=line, table=table, maaslin3=int(M.sig_abundance.sum()), aldex2=int((M.aldex2_q < Q).sum()), linda=int((M.linda_q < Q).sum()),
                   all_three_same_sign=int(M.all_three.sum()), all_three_up=int((M.all_three & (sg > 0)).sum()), all_three_down=int((M.all_three & (sg < 0)).sum()),
                   r_maaslin3_aldex2=float(M[["ab_coef", "aldex2_estimate"]].corr().iloc[0, 1]), r_maaslin3_linda=float(M[["ab_coef", "linda_estimate"]].corr().iloc[0, 1])))
pd.DataFrame(XM).to_csv(TD / "crossmethod_summary.tsv", sep="\t", index=False); summary["crossmethod"] = XM

# ---------------------------------------------------------------- HUMAnN vs PICRUSt2
CC = []
for table in TABLES:
    if ("HUMAnN", table) not in DA or ("PICRUSt2", table) not in DA:
        continue
    H, P = DA[("HUMAnN", table)][MAIN], DA[("PICRUSt2", table)][MAIN]
    J = H[["name", "ab_coef", "ab_q", "pr_logodds", "pr_q", "sig_any", "direction"]].join(
        P[["ab_coef", "ab_q", "pr_logodds", "pr_q", "sig_any", "direction"]], how="inner", lsuffix="_HUMAnN", rsuffix="_PICRUSt2")
    J["same_sign_abundance"] = np.sign(J.ab_coef_HUMAnN) == np.sign(J.ab_coef_PICRUSt2)
    J["both_sig_abundance_same"] = (J.ab_q_HUMAnN < Q) & (J.ab_q_PICRUSt2 < Q) & J.same_sign_abundance
    J["both_sig_any_same"] = J.sig_any_HUMAnN & J.sig_any_PICRUSt2 & (J.direction_HUMAnN == J.direction_PICRUSt2)
    J["both_sig_any_opposite"] = J.sig_any_HUMAnN & J.sig_any_PICRUSt2 & (J.direction_HUMAnN == -J.direction_PICRUSt2)
    J.to_csv(TD / f"concordance_HUMAnN_vs_PICRUSt2_{table}.tsv", sep="\t")
    CC.append(dict(table=table, n_shared=len(J), r_abundance_coef=float(J[["ab_coef_HUMAnN", "ab_coef_PICRUSt2"]].corr().iloc[0, 1]),
                   sign_agreement=float(J.same_sign_abundance.mean()), sig_HUMAnN=int(J.sig_any_HUMAnN.sum()), sig_PICRUSt2=int(J.sig_any_PICRUSt2.sum()),
                   both_sig_any_same=int(J.both_sig_any_same.sum()), both_sig_any_opposite=int(J.both_sig_any_opposite.sum()),
                   both_sig_abundance_same=int(J.both_sig_abundance_same.sum()),
                   sign_agreement_among_sig_either=float(J[J.sig_any_HUMAnN | J.sig_any_PICRUSt2].same_sign_abundance.mean())))
pd.DataFrame(CC).to_csv(TD / "concordance_summary.tsv", sep="\t", index=False); summary["concordance"] = CC

# ---------------------------------------------------------------- contributors
GEN = {"HUMAnN": RR / "results/gut_shotgun/alcohol_vs_health/bracken/M1/tables/m1_results.tsv",
       "PICRUSt2": RR / "results/gut_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv"}
MG = pd.read_csv(PH / "merged_cohort/genus/tables_v2/differential_M1_M1b_batchcorrected.tsv", sep="\t", index_col=0)[["M1b_beta", "M1b_q"]]
TOP = {}
for line in LINES:
    if (line, "pathway") not in DA:
        continue
    M = DA[(line, "pathway")][MAIN]; key = M.index[M.sig_any]
    meta = pd.read_csv(DD / f"meta_{line}.tsv", sep="\t", index_col=0)
    L = pd.read_csv(DD / f"contrib_{line}_pathway_genus.tsv.gz", sep="\t"); L = L[L.pathway.isin(key)]
    L = L.join(meta[["Case", "Study"]], on="sample_id")
    nC = meta.Case.value_counts()
    pooled = L.groupby(["pathway", "genus", "Case"]).contrib_relab.sum().unstack(fill_value=0)
    pooled = pooled.div([nC[c] for c in pooled.columns], axis=1)
    D = pd.DataFrame({"mean_contrib_Alcohol": pooled.get(1, 0), "mean_contrib_Health": pooled.get(0, 0)})
    D["delta_pooled"] = D.mean_contrib_Alcohol - D.mean_contrib_Health
    ct = pd.crosstab(meta.Study, meta.Case); da = ct.index[(ct.get(0, 0) >= 3) & (ct.get(1, 0) >= 3)]
    w = pd.Series({s: 1 / (1 / ct.loc[s, 1] + 1 / ct.loc[s, 0]) for s in da}); w = w / w.sum()
    Ld = L[L.Study.isin(da)]
    ws = Ld.groupby(["pathway", "genus", "Study", "Case"]).contrib_relab.sum().unstack("Case", fill_value=0)   # sums per study arm
    st = ws.index.get_level_values("Study")
    ws["A"] = ws.get(1, 0) / ct.loc[st, 1].values; ws["H"] = ws.get(0, 0) / ct.loc[st, 0].values   # means over ALL samples of the arm
    ws["d"] = ws.A - ws.H; ws["w"] = w.reindex(st).values
    for c in ["A", "H", "d"]:
        ws[c + "w"] = ws[c] * ws.w
    wsum = ws.groupby(["pathway", "genus"])[["Aw", "Hw", "dw"]].sum()
    D = D.join(wsum.rename(columns={"Aw": "within_contrib_Alcohol", "Hw": "within_contrib_Health", "dw": "delta_within"}), how="outer").fillna(0)
    tot = D.groupby("pathway")[["delta_within", "delta_pooled", "mean_contrib_Alcohol", "mean_contrib_Health"]].transform("sum")
    D["pct_of_delta_within"] = 100 * D.delta_within / tot.delta_within
    D["pct_of_delta_pooled"] = 100 * D.delta_pooled / tot.delta_pooled
    D["share_Alcohol"] = 100 * D.mean_contrib_Alcohol / tot.mean_contrib_Alcohol; D["share_Health"] = 100 * D.mean_contrib_Health / tot.mean_contrib_Health
    g = pd.read_csv(GEN[line], sep="\t", index_col=0); g = g.groupby("label")[["beta", "q"]].first()
    D = D.reset_index()
    D["genus_line_M1_beta"] = D.genus.map(g.beta); D["genus_line_M1_q"] = D.genus.map(g.q)
    D["genus_merged_M1b_beta"] = D.genus.map(MG.M1b_beta); D["genus_merged_M1b_q"] = D.genus.map(MG.M1b_q)
    D["pathway_direction"] = D.pathway.map(M.direction); D["pathway_name"] = D.pathway.map(M.name)
    D["genus_agrees_with_pathway"] = np.where(D.genus_line_M1_q < Q, np.sign(D.genus_line_M1_beta) == D.pathway_direction, np.nan)
    D = D.sort_values(["pathway", "delta_within"], key=lambda s: s if s.name == "pathway" else -s.abs())
    D.to_csv(TD / f"contrib_{line}_genus_decomposition.tsv", sep="\t", index=False)
    # top contributors: genera whose within-study delta has the pathway's direction, largest first
    tops = {}
    for pw, d in D.groupby("pathway"):
        sgn = M.at[pw, "direction"]; tw = d.delta_within.sum()
        cand = d[(np.sign(d.delta_within) == sgn) & ~d.genus.isin(["unclassified", "unassigned_genus"])].sort_values("delta_within", key=abs, ascending=False).head(3)
        consistent = np.sign(tw) == sgn
        tops[pw] = dict(within_total_delta=tw, within_consistent=bool(consistent),
                        genera=[(r.genus, r.pct_of_delta_within, r.genus_line_M1_beta, r.genus_line_M1_q) for r in cand.itertuples()],
                        carriers=d.sort_values("share_Alcohol", ascending=False).head(3)[["genus", "share_Alcohol", "share_Health"]].values.tolist(),
                        unclassified_share=float(d[d.genus.isin(["unclassified", "unassigned_genus"])].share_Alcohol.sum()))
    TOP[line] = tops

# ---------------------------------------------------------------- sentences
WORD = {"HUMAnN": ("functional potential", "shotgun HUMAnN"), "PICRUSt2": ("predicted functional potential", "16S PICRUSt2")}
XMD = {l: pd.read_csv(TD / f"crossmethod_{l}_pathway.tsv", sep="\t", index_col=0) for l in LINES if (TD / f"crossmethod_{l}_pathway.tsv").exists()}
CCD = pd.read_csv(TD / "concordance_HUMAnN_vs_PICRUSt2_pathway.tsv", sep="\t", index_col=0) if (TD / "concordance_HUMAnN_vs_PICRUSt2_pathway.tsv").exists() else None


def fq(q):
    return f"{q:.2g}" if q >= 0.001 else f"{q:.1e}"


S = []
for line in LINES:
    if (line, "pathway") not in DA:
        continue
    M = DA[(line, "pathway")][MAIN]; word, lab = WORD[line]
    for pw, r in M[M.sig_any].sort_values(["sig_abundance", "ab_q"], ascending=[False, True]).iterrows():
        nm = r["name"] if isinstance(r["name"], str) else pw
        hl = "higher" if r.direction > 0 else "lower"
        if pd.notna(r.ab_coef):
            ab = (f"relative abundance in detected samples {r.fold:.2f}-fold that of controls (95% CI {r.fold_ci_low:.2f}-{r.fold_ci_high:.2f}, q={fq(r.ab_q)}"
                  + ("" if r.sig_abundance else ", abundance effect not significant") + ")")
        else:
            ab = "abundance model not fitted"
        det = f"detection {100 * r.detect_Alcohol:.0f}% vs {100 * r.detect_Health:.0f}%"
        if r.sig_prevalence:
            det += f" (prevalence OR {r.OR:.2f}, 95% CI {r.OR_ci_low:.2f}-{r.OR_ci_high:.2f}, q={fq(r.pr_q)})"
        t = TOP.get(line, {}).get(pw)
        if t and t["genera"] and t["within_consistent"]:
            cb = "main contributing genera: " + ", ".join(f"{g} ({p:.0f}% of the within-study difference)" for g, p, _, _ in t["genera"])
        elif t:
            cb = "within double-arm studies the difference disagrees with the model direction; main carriers in the alcohol group: " + ", ".join(f"{g} ({a:.0f}%)" for g, a, _ in t["carriers"])
        else:
            cb = "no contributor data"
        extra = []
        if line in XMD and pw in XMD[line].index and XMD[line].at[pw, "all_three"]:
            extra.append("ALDEx2 and LinDA both significant in the same direction")
        if CCD is not None and pw in CCD.index:
            other = "PICRUSt2" if line == "HUMAnN" else "HUMAnN"
            same = CCD.at[pw, "both_sig_any_same"]; opp = CCD.at[pw, "both_sig_any_opposite"]
            extra.append(f"significant in the same direction in {other}" if same else (f"significant in the opposite direction in {other}" if opp else f"not significant or different direction in {other}"))
        sent = f"alcohol group {pw} ({nm}) {ab}, {word}{hl}; {det}; {cb}" + (f"; {'; '.join(extra)}" if extra else "") + "."
        S.append(dict(line=line, pathway=pw, name=nm, direction=int(r.direction), sig_abundance=bool(r.sig_abundance), sig_prevalence=bool(r.sig_prevalence),
                      fold=r.fold, fold_ci_low=r.fold_ci_low, fold_ci_high=r.fold_ci_high, ab_q=r.ab_q, OR=r.OR, pr_q=r.pr_q,
                      detect_Alcohol=r.detect_Alcohol, detect_Health=r.detect_Health,
                      top_contributors=";".join(g for g, *_ in (t["genera"] if t else [])), sentence_zh=sent))
SD = pd.DataFrame(S); SD.to_csv(TD / "pathway_sentences_zh.tsv", sep="\t", index=False)
summary["n_sentences"] = SD.groupby("line").size().to_dict() if len(SD) else {}
json.dump(summary, open(FD / "summary.json", "w"), indent=1, ensure_ascii=False, default=float)
print(VS.to_string()); print(pd.DataFrame(XM).to_string()); print(pd.DataFrame(CC).to_string())
