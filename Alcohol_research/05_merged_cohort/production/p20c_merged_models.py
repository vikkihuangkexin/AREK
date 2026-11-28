#!/usr/bin/env python3
"""P20c (post-hoc, merged cohort): one-cohort models on the merged gut matrix (genus and family) + oral 16S.

Per level (gut):
  M1           CLR ~ Case + Study, all gut samples in one model (16S + shotgun), CR1 by unit (lib.ols_case); BH within level.
  naive        CLR ~ Case (no Study, no technology) - shown ONLY to display confounding.
  MMUPHin      CLR of MMUPHin-adjusted counts (P20b; batch = Study, covariate = Case) ~ Case, CR1 by unit.
  random       CLR ~ Case + (1 | Study), REML (statsmodels MixedLM), Wald z.
  per technology M1 (16S only / shotgun only), within-study effects (double-arm studies) for the heatmap.
  alpha        Shannon (ln), Simpson (1 - sum p^2), observed units on the common panel (closed over the panel); M1.
  robustness   LOSO; drop PRJEB6337; drop PRJNA525701 + PRJDB4064 (small controls); drop core-contaminant units before
               closure (re-filter, re-CLR).
Oral 16S: M1 (genus and family; untested placeholders kept in closure, excluded from BH as the main analysis), alpha.
Genus <-> family: each genus unit's NCBI family (Kraken2 tree) and SILVA family; result of that family unit if in panel.
Outputs: posthoc/merged_cohort/<level>/tables/*.tsv, posthoc/merged_cohort/summary_models.json"""
import os, sys, json, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "8")
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")
OUT = plib.PH / "merged_cohort"
SMALL = ["PRJNA525701", "PRJDB4064"]


def load(level, oral=False):
    d = OUT / ("oral/" + level if oral else level) / "matrix"
    S = pd.read_csv(d / "sample_metadata.tsv", sep="\t", index_col=0)
    U = pd.read_csv(d / ("counts.tsv.gz" if oral else "counts_common_units.tsv.gz"), sep="\t", index_col=0).loc[S.index]
    C = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0).loc[S.index]
    F = pd.read_csv(d / "feature_table.tsv", sep="\t", index_col=0)
    return S, U, C, F


def simple(Y, S):
    X = pd.DataFrame({"Intercept": 1.0, "Case": S.Case.astype(float)}, index=S.index)
    r = plib.ols_named(Y.values, X, S.unit_id.values, ["Case"])["Case"]; r.index = Y.columns
    r["q"] = lib.bh(r.p); return r


def mixed(Y, S):
    rows = {}
    X = sm.add_constant(S.Case.astype(float).values)
    for f in Y.columns:
        try:
            m = sm.MixedLM(Y[f].values, X, groups=S.Study.values).fit(reml=True)
            if not m.converged or not np.isfinite(m.llf):
                m = sm.MixedLM(Y[f].values, X, groups=S.Study.values).fit(reml=True, method=["lbfgs"])
            b, se = m.fe_params[1], m.bse_fe[1]
            rows[f] = dict(beta=b, se=se, p=m.pvalues[1], ci_low=b - 1.96 * se, ci_high=b + 1.96 * se, study_var=float(np.asarray(m.cov_re).ravel()[0]),
                           converged=bool(m.converged))
        except Exception as e:  # noqa
            rows[f] = dict(beta=np.nan, se=np.nan, p=np.nan, ci_low=np.nan, ci_high=np.nan, study_var=np.nan, converged=False)
    r = pd.DataFrame(rows).T.astype({"beta": float, "se": float, "p": float, "ci_low": float, "ci_high": float})
    r["q"] = lib.bh(r.p); return r


def m1(Y, S):
    r, d = lib.ols_case(Y, S); r["q"] = lib.bh(r.p); return r, d


def mmuphin_clr(level, panel, S):
    p = OUT / level / "beta/mmuphin_adjusted_counts.tsv.gz"
    if not p.exists():
        return None
    A = pd.read_csv(p, sep="\t", index_col=0).loc[S.index, panel]
    P = lib.tss(A); P = P.mask(P <= 0, lib.EPS); P = P.div(P.sum(axis=1), axis=0); L = np.log(P)
    return L.sub(L.mean(axis=1), axis=0)


def alpha(U, panel):
    P = lib.tss(U[panel])
    return pd.DataFrame({"Shannon": -(P * np.log(P.where(P > 0))).sum(axis=1), "Simpson": 1 - (P ** 2).sum(axis=1),
                         "Observed": (U[panel] > 0).sum(axis=1).astype(float)})


def identifying(S, d):
    da = d["double_arm_studies"].split(";") if d.get("double_arm_studies") else []
    s = S[S.Study.isin(da)]
    return dict(n_samples=int(len(S)), n_case=int(S.Case.sum()), n_ref=int((S.Case == 0).sum()), n_studies=int(S.Study.nunique()),
                n_double_arm_studies=len(da), double_arm_studies=";".join(da), n_samples_in_double_arm=int(len(s)),
                n_case_in_double_arm=int(s.Case.sum()), n_ref_in_double_arm=int((s.Case == 0).sum()),
                technologies_of_double_arm=s.groupby("Study").technology.first().to_dict(), model_reason=d.get("reason", ""))


def compare_sets(main, other, thr=.2):
    sig = main.index[main.q < thr]
    o = other.reindex(main.index)
    return dict(n_q020=int((other.q < thr).sum()), main_q020=len(sig), retained_q020=int((o.loc[sig, "q"] < thr).sum()),
                same_sign=int((np.sign(o.loc[sig, "beta"]) == np.sign(main.loc[sig, "beta"])).sum()),
                lost=";".join(sig[~(o.loc[sig, "q"] < thr)]), new=";".join(o.index[(o.q < thr) & ~(main.q < thr)]))


summary = {}
for level in ["genus", "family"]:
    S, U, Y, F = load(level)
    td = OUT / level / "tables"; td.mkdir(exist_ok=True)
    panel = list(Y.columns)
    r1, d1 = m1(Y, S)
    ident = identifying(S, d1)
    rn = simple(Y, S)
    rr = mixed(Y, S)
    Ya = mmuphin_clr(level, panel, S)
    ra = simple(Ya, S) if Ya is not None else None
    ras = m1(Ya, S)[0] if Ya is not None else None          # MMUPHin-adjusted data, Study still in the model
    if Ya is not None:   # share of CLR variance explained by Study (R2 of one-way ANOVA, median over taxa) before / after MMUPHin
        def r2_study(Z):
            gm = Z.groupby(S.Study.values).transform("mean"); return float(np.median(1 - ((Z - gm) ** 2).sum() / ((Z - Z.mean()) ** 2).sum()))
        def r2_tech(Z):
            gm = Z.groupby(S.technology.values).transform("mean"); return float(np.median(1 - ((Z - gm) ** 2).sum() / ((Z - Z.mean()) ** 2).sum()))
        mm_diag = dict(median_R2_study_before=r2_study(Y), median_R2_study_after=r2_study(Ya), median_R2_technology_before=r2_tech(Y),
                       median_R2_technology_after=r2_tech(Ya), M1_on_adjusted_vs_M1_pearson=float(np.corrcoef(r1.beta, ras.beta)[0, 1]))
        plib.write_json(td / "mmuphin_diagnostics.json", mm_diag)
    tech = {t: m1(Y[S.technology == t], S[S.technology == t]) for t in ["16S", "shotgun"]}
    T = pd.DataFrame(index=panel)
    T["silva_families" if level == "family" else "silva_genera"] = F.reindex(panel)["silva_families" if level == "family" else "silva_genera"]
    if level == "genus":
        T["ncbi_family"] = F.ncbi_family.reindex(panel)
    T["contaminant_flag"] = F.contaminant_flag.reindex(panel).fillna("")
    T = T.join(F[["prevalence", "mean_TSS"]])
    for t in ["16S", "shotgun"]:
        k = S.technology == t
        T[f"n_{t}_studies_detected"] = (U.loc[k, panel] > 0).groupby(S.Study[k]).any().sum()
    T = T.join(r1[["beta", "se", "ci_low", "ci_high", "p", "q", "method"]].add_prefix("M1_"))
    for name, r in [("naive", rn), ("random", rr), ("MMUPHin", ra), ("MMUPHin_plus_Study", ras)]:
        if r is not None:
            T = T.join(r[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix(f"{name}_"))
    for t, (r, d) in tech.items():
        T = T.join(r[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix(f"M1_{t}_only_"))
    T["direction_16S_vs_shotgun"] = np.where(np.sign(T["M1_16S_only_beta"]) == np.sign(T["M1_shotgun_only_beta"]), "same", "opposite")
    T["M1_identifying_double_arm_studies"] = ident["n_double_arm_studies"]; T["M1_identifying_samples"] = ident["n_samples_in_double_arm"]
    T = T.sort_values("M1_p")
    T.to_csv(td / "differential_four_models.tsv", sep="\t")
    WS = lib.within_study(Y, S); WS["technology"] = WS.Study.map(S.groupby("Study").technology.first())
    WS.to_csv(td / "within_study_effects.tsv", sep="\t", index=False)
    # model agreement
    mods = {"naive": rn, "MMUPHin": ra, "MMUPHin_plus_Study": ras, "random": rr}
    MC = []
    for k, r in mods.items():
        if r is None:
            continue
        c = compare_sets(r1, r)
        c.update(model=k, pearson_beta_vs_M1=float(np.corrcoef(r1.beta, r.beta.reindex(r1.index))[0, 1]),
                 sign_agreement_all=float((np.sign(r1.beta) == np.sign(r.beta.reindex(r1.index))).mean()))
        MC.append(c)
    MC = pd.DataFrame(MC); MC.to_csv(td / "model_comparison_summary.tsv", sep="\t", index=False)
    # alpha
    A = alpha(U, panel); A.to_csv(td / "alpha_per_sample.tsv", sep="\t")
    ra1, _ = lib.ols_case(A, S)
    AT = [ra1.assign(model="M1_all")]
    for t in ["16S", "shotgun"]:
        x, _ = lib.ols_case(A[S.technology == t], S[S.technology == t]); AT.append(x.assign(model=f"M1_{t}_only"))
    AT.append(simple(A, S).assign(model="naive (unadjusted)"))
    AT = pd.concat(AT).rename_axis("metric").reset_index(); AT.to_csv(td / "alpha_models.tsv", sep="\t", index=False)
    # robustness
    R, RS = [], []
    LO = lib.loso(Y, S); LO["q"] = LO.groupby("left_out").p.transform(lambda p: lib.bh(p).values)
    LO.to_csv(td / "robust_loso_long.tsv", sep="\t", index=False)
    for st, g in LO.groupby("left_out"):
        g = g.set_index("feature_id")
        if g.beta.isna().all():
            R.append(dict(sensitivity=f"LOSO: -{st}", note=g.reason.iloc[0])); continue
        R.append(dict(sensitivity=f"LOSO: -{st}", n=int(g.n.iloc[0]), n_double_arm=int(g.n_double_arm.iloc[0]), **compare_sets(r1, g)))
    for name, drop in [("drop PRJEB6337", ["PRJEB6337"]), ("drop both small-control studies (PRJNA525701, PRJDB4064)", SMALL)]:
        k = ~S.Study.isin(drop); r, d = m1(Y[k], S[k]); RS.append(r.assign(sensitivity=name))
        R.append(dict(sensitivity=name, n=int(k.sum()), n_double_arm=d["n_double_arm"], **compare_sets(r1, r)))
    flag = F.contaminant_flag.reindex(U.columns).fillna("")
    keepu = flag.index[flag != "core"]
    info = pd.DataFrame({"label": keepu, "tested": True, "placeholder": False}, index=keepu)
    Yc, _ = lib.filter_and_clr(U[keepu], info); r, d = m1(Yc, S); RS.append(r.assign(sensitivity="drop core contaminant units"))
    c = compare_sets(r1.drop(index=[f for f in r1.index if flag.get(f) == "core"]), r)
    R.append(dict(sensitivity="drop core contaminant units (before closure)", n=int(len(S)), n_double_arm=d["n_double_arm"], **c,
                  removed=";".join(sorted(set(panel) & set(flag.index[flag == "core"])))))
    R = pd.DataFrame(R); R.to_csv(td / "robustness_summary.tsv", sep="\t", index=False)
    pd.concat(RS).rename_axis("feature_id").reset_index().to_csv(td / "robust_drop_sets_long.tsv", sep="\t", index=False)
    # per-taxon robustness matrix for q<0.20 taxa
    sig = r1.index[r1.q < .2]
    RM = pd.DataFrame(index=sig)
    for st, g in LO.groupby("left_out"):
        g = g.set_index("feature_id").reindex(sig)
        RM[f"LOSO:-{st}"] = np.where(g.beta.isna(), "NA", np.where(np.sign(g.beta) != np.sign(r1.beta.reindex(sig)), "flip", np.where(g.q < .2, "q<0.20", "same sign")))
    for name, g in pd.concat(RS).groupby("sensitivity"):
        g = g.reindex(sig)
        RM[name] = np.where(g.beta.isna(), "removed", np.where(np.sign(g.beta) != np.sign(r1.beta.reindex(sig)), "flip", np.where(g.q < .2, "q<0.20", "same sign")))
    RM.to_csv(td / "robustness_per_taxon.tsv", sep="\t")
    summary[level] = dict(identifying=ident, n_panel=len(panel), M1_q020=int((r1.q < .2).sum()), M1_q005=int((r1.q < .05).sum()),
                          M1_up=sorted(r1.index[(r1.q < .2) & (r1.beta > 0)]), M1_down=sorted(r1.index[(r1.q < .2) & (r1.beta < 0)]),
                          naive_q020=int((rn.q < .2).sum()), MMUPHin_plus_Study_q020=None if ras is None else int((ras.q < .2).sum()),
                          mmuphin_diag=json.load(open(td / "mmuphin_diagnostics.json")) if Ya is not None else None, random_q020=int((rr.q < .2).sum()), MMUPHin_q020=None if ra is None else int((ra.q < .2).sum()),
                          model_comparison=MC.to_dict("records"), robustness=R.to_dict("records"),
                          alpha_M1=ra1[["beta", "ci_low", "ci_high", "p"]].to_dict("index"),
                          q020_both_tech_same_dir=int(((r1.q < .2) & (T.direction_16S_vs_shotgun.reindex(r1.index) == "same")).sum()))
    print(level, json.dumps({k: v for k, v in summary[level].items() if k not in ("model_comparison", "robustness")}, default=str))
    print(R.to_string()); print(MC.to_string())

# ------------------------------------------------------------------ genus <-> family
G = pd.read_csv(OUT / "genus/tables/differential_four_models.tsv", sep="\t", index_col=0)
FA = pd.read_csv(OUT / "family/tables/differential_four_models.tsv", sep="\t", index_col=0)
fs = pd.read_csv(OUT / "crosswalk/family_crosswalk_ncbi_side.tsv", sep="\t", index_col=0)
fpanel = pd.read_csv(OUT / "family/matrix/feature_table.tsv", sep="\t", index_col=0)
GF = G[G.M1_q < .2][["ncbi_family", "silva_genera", "M1_beta", "M1_q", "contaminant_flag"]].copy()
gi = pd.read_csv(lib.MERGED / "gut_16S/16S_v6/taxonomy/genus_feature_info.tsv", sep="\t")
sg2sf = gi.assign(g=gi.feature_id.str.split(";").str[-1].str[3:]).drop_duplicates("g").set_index("g").family
GF["silva_family"] = GF.silva_genera.map(lambda s: ";".join(sorted({str(sg2sf.get(x, "NA")) for x in s.split(";")})))


def fam_status(f):
    if f in FA.index:
        return "in family panel"
    if f in fs.index and fs.at[f, "status"] == "uncertain_partition_differs":
        return "family uncertain (SILVA/NCBI partition differs) - not in common panel"
    if f in fpanel.index:
        return "common family filtered out (prevalence/abundance)"
    return "family not a common unit"


GF["family_status"] = GF.ncbi_family.map(fam_status)
GF["family_M1_beta"] = GF.ncbi_family.map(FA.M1_beta); GF["family_M1_q"] = GF.ncbi_family.map(FA.M1_q)
GF["consistent"] = np.where(GF.family_M1_beta.isna(), "not testable", np.where(np.sign(GF.family_M1_beta) != np.sign(GF.M1_beta), "opposite sign",
                            np.where(GF.family_M1_q < .2, "same sign, family q<0.20", "same sign, family n.s.")))
GF.sort_values(["ncbi_family", "M1_beta"]).to_csv(OUT / "genus_family_concordance.tsv", sep="\t")
# family-level significant: which q<0.20 genera inside
FS = FA[FA.M1_q < .2][["M1_beta", "M1_q", "silva_families"]].copy()
FS["genera_in_panel"] = [", ".join(f"{g}({b:+.2f}{'*' if q < .2 else ''})" for g, b, q in zip(x.index, x.M1_beta, x.M1_q))
                         for x in (G[G.ncbi_family == f] for f in FS.index)]
FS.to_csv(OUT / "family_q020_member_genera.tsv", sep="\t")
summary["genus_family"] = dict(GF.consistent.value_counts().to_dict(), family_status=GF.family_status.value_counts().to_dict())
print(GF.to_string()); print(FS.to_string())

# ------------------------------------------------------------------ oral 16S
summary["oral"] = {}
for level in ["genus", "family"]:
    S, U, Y, F = load(level, oral=True)
    td = OUT / "oral" / level / "tables"; td.mkdir(exist_ok=True)
    tested = [f for f in Y.columns if F.at[f, "tested"]]
    r, d = m1(Y[tested], S); r["label"] = F.label.reindex(r.index); r = r.sort_values("p"); r.to_csv(td / "m1.tsv", sep="\t")
    WS = lib.within_study(Y[tested], S); WS.to_csv(td / "within_study_effects.tsv", sep="\t", index=False)
    A = alpha(U, list(Y.columns)); ra1, _ = lib.ols_case(A, S); ra1.to_csv(td / "alpha_m1.tsv", sep="\t")
    summary["oral"][level] = dict(n=int(len(S)), n_tested=len(tested), q020=int((r.q < .2).sum()), min_q=float(r.q.min()),
                                  top=r.head(5)[["label", "beta", "p", "q"]].round(4).to_dict("records"), alpha=ra1[["beta", "p"]].round(4).to_dict("index"))
    if level == "genus":
        fz = pd.read_csv(lib.RR / "results/oral_16S/alcohol_vs_health/16S_v6/M1/tables/m1_results.tsv", sep="\t", index_col=0)
        j = r.join(fz[["beta", "p"]], rsuffix="_frozen", how="inner")
        summary["oral"][level]["check_vs_frozen_main"] = dict(n_common=len(j), max_abs_beta_diff=float((j.beta - j.beta_frozen).abs().max()))
    print("oral", level, summary["oral"][level])
plib.write_json(OUT / "summary_models.json", summary)
