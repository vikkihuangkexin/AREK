#!/usr/bin/env python3
"""DG02 (post-hoc, disease groups): genus / family differential models, alpha and robustness for every within-study
comparison (A) on the merged gut panel (16S + shotgun common units, same filter / CLR as merged_cohort), with 16S-only
and shotgun-only fits on the same panel; oral POP_vs_HEALTH on the oral panels.

Main model (as merged_cohort M1b): CLR ~ Group + Study + within-study technical indicators (fixed effects; indicators
from merged_cohort/tech/m1b_covariates_gut.tsv, restricted to the comparison's samples, constant or collinear columns
dropped and recorded). CR1 robust SE by unit (HC3 if < 20 units), BH per comparison x level x panel. A comparison or
panel without a study holding both groups is reported as not estimable with the reason (no random-effects fallback).
Flags: † = core contaminant unit (merged_cohort feature table), ≠ = 16S-only and shotgun-only estimates of opposite sign
(both estimable).
Alpha (Shannon, Simpson, observed units; raw counts on the panel): alpha ~ Group + Study.
Robustness (main model): leave-one-study-out, drop core-contaminant units before closure, one sample per subject,
M2 = + age10 + male + BMI5 on the complete-covariate subset (with the same subset without covariates for contrast).
Also writes the sample sheet (Case, Study, MMUPHin batch = Study x within-study technical level) for DG03.
Outputs: disease_groups/taxa/<comparison>/<level>/{tables/*, samples.tsv, diag.json}"""
import os, sys, json, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")
import numpy as np, pandas as pd
import dglib as D
from dglib import lib, plib
warnings.simplefilter("ignore")

COV = pd.read_csv(D.MC / "tech/m1b_covariates_gut.tsv", sep="\t", index_col=0)
W = pd.read_csv(D.PH / "metadata/metadata_enriched.tsv", sep="\t", index_col=0, low_memory=False,
                usecols=["sample_id", "age_years", "sex", "BMI", "age_sex_perturbed_by_authors"])
pert = W.age_sex_perturbed_by_authors.astype(str) == "True"; W.loc[pert, ["age_years", "sex"]] = np.nan
W["age10"] = (pd.to_numeric(W.age_years, errors="coerce") - 50) / 10; W["male"] = W.sex.map({"male": 1.0, "female": 0.0})
W["BMI5"] = (pd.to_numeric(W.BMI, errors="coerce") - 25) / 5


def load(level, oral=False):
    d = D.MC / ("oral/" + level if oral else level)
    S = D.oral_meta(level) if oral else D.gut_meta(level)
    U = pd.read_csv(d / ("matrix/counts.tsv.gz" if oral else "matrix/counts_common_units.tsv.gz"), sep="\t", index_col=0).loc[S.index]
    Y = pd.read_csv(d / "matrix/clr_panel.tsv.gz", sep="\t", index_col=0).loc[S.index]
    F = pd.read_csv(d / "matrix/feature_table.tsv", sep="\t", index_col=0)
    if oral:
        Y = Y[[f for f in Y.columns if F.at[f, "tested"]]]
    return S, U, Y, F


MIN_DET = 3   # testable only if detected in >= 3 samples of the identifying (double-arm) studies; else the CLR estimate
              # is driven only by the geometric-mean denominator (taxon absent where the contrast is identified)
UC = {}       # level -> raw counts (set in run)


def fit(Y, T, cov=None, U=None, add=None):
    c, dropped = D.full_rank_cov(T, cov)
    if add is not None:
        c = add.loc[T.index] if c is None else pd.concat([c, add.loc[T.index]], axis=1)
    da = D.double_arm(T)
    U = UC.get("cur") if U is None else U
    if U is not None and da:
        ident = T.index[T.Study.isin(da)]
        det = (U.loc[ident, Y.columns] > 0).sum()
        test = det.index[det >= MIN_DET]
    else:
        test = Y.columns
    se = "auto"
    if da:
        ti = T[T.Study.isin(da)]
        if min(ti[ti.Case == 1].unit_id.nunique(), ti[ti.Case == 0].unit_id.nunique()) < lib.MIN_CLUSTERS:
            se = "HC3"     # few units in an arm of the identifying studies: small-sample HC3 instead of CR1 over all units
    r, d = lib.ols_case(Y[test], T, extra=c, se=se); r["q"] = lib.bh(r.p)
    r = r.reindex(Y.columns)
    nt = ~Y.columns.isin(test)
    r.loc[nt, "method"] = "not_testable"; r.loc[nt, "reason"] = f"detected in < {MIN_DET} samples of the double-arm studies"
    d = dict(d, tech_indicators=[] if c is None else list(c.columns), tech_dropped_collinear=dropped, double_arm=da,
             n_testable=int(len(test)), not_testable=sorted(Y.columns[nt]))
    return r, d


def alpha(X):
    P = lib.tss(X)
    return pd.DataFrame({"Shannon": -(P * np.log(P.where(P > 0))).sum(axis=1), "Simpson": 1 - (P ** 2).sum(axis=1), "Observed": (X > 0).sum(axis=1).astype(float)})


def summ(ref, oth, thr=D.Q):
    sig = ref.index[ref.q < thr]; o = oth.reindex(ref.index)
    return dict(n_q020=int((oth.q < thr).sum()), ref_q020=len(sig), retained_q020=int((o.loc[sig, "q"] < thr).sum()),
                same_sign=int((np.sign(o.loc[sig, "beta"]) == np.sign(ref.loc[sig, "beta"])).sum()))


def batch_label(T):
    c = COV.reindex(T.index).fillna(0); lab = []
    for s, row in c.iterrows():
        on = [k.split("__", 2)[2] for k, v in row.items() if v == 1 and k.split("__")[1] == T.at[s, "Study"]]
        lab.append(T.at[s, "Study"] + ("|" + "+".join(on) if on else ""))
    return lab


def run(comp, level, S, U, Y, F, oral=False):
    g1, g2 = comp.split("_vs_")
    od = D.DG / "taxa" / (("oral_" if oral else "") + comp) / level; (od / "tables").mkdir(parents=True, exist_ok=True)
    T = D.subset(S, g1, g2); Yt, Ut = Y.loc[T.index], U.loc[T.index]
    UC["cur"] = U
    cov = None if oral else COV
    flag = F.contaminant_flag.fillna("").to_dict() if "contaminant_flag" in F else {}
    res, diag = {}, {}
    res["main"], diag["main"] = fit(Yt, T, cov)
    res["M1"], diag["M1"] = fit(Yt, T)
    if not oral:
        for t in ["16S", "shotgun"]:
            k = T.technology == t
            if k.sum() and T[k].Case.nunique() == 2:
                res[t], diag[t] = fit(Yt[k], T[k], cov)
            else:
                res[t] = pd.DataFrame({"beta": np.nan, "q": np.nan, "reason": f"no {t} samples of both groups"}, index=Yt.columns)
                diag[t] = dict(reason=f"no {t} samples of both groups")
    Tab = pd.DataFrame(index=Yt.columns)
    Tab["label"] = F.label.reindex(Tab.index) if "label" in F else Tab.index
    Tab["contaminant_flag"] = [flag.get(f, "") for f in Tab.index]
    if level == "genus" and "ncbi_family" in F:
        Tab["ncbi_family"] = F.ncbi_family.reindex(Tab.index)
    for nm in ["main", "M1"] + ([] if oral else ["16S", "shotgun"]):
        r = res[nm]
        Tab = Tab.join(r.reindex(columns=["beta", "se", "ci_low", "ci_high", "p", "q"]).add_prefix(f"{nm}_"))
    if not oral:
        both = Tab["16S_beta"].notna() & Tab["shotgun_beta"].notna()
        Tab["tech_direction"] = np.where(~both, "not_comparable", np.where(np.sign(Tab["16S_beta"]) == np.sign(Tab["shotgun_beta"]), "same", "opposite"))
    else:
        Tab["tech_direction"] = "not_applicable"
    Tab["grey_flag"] = pd.Series(np.where(Tab.contaminant_flag == "core", "†", ""), index=Tab.index) + pd.Series(np.where(Tab.tech_direction == "opposite", "≠", ""), index=Tab.index)
    # within-study effects
    WS = lib.within_study(Yt, T)
    if len(WS):
        WS.to_csv(od / "tables/within_study.tsv", sep="\t", index=False)
    # alpha
    A = alpha(Ut[Yt.columns]); ar, ad = lib.ols_case(A, T)
    ar.rename_axis("metric").reset_index().assign(model="alpha ~ Group + Study (raw counts on panel)").to_csv(od / "tables/alpha_models.tsv", sep="\t", index=False)
    A.join(T[["Study", "dgroup", "technology"]]).to_csv(od / "tables/alpha_per_sample.tsv", sep="\t")
    # robustness
    main = res["main"]; R, RS = [], []
    if diag["main"]["reason"] == "":
        for st in sorted(T.Study.unique()):
            k = T.Study != st; r, d = fit(Yt[k], T[k], cov)
            role = "double-arm" if st in diag["main"]["double_arm"] else "single-arm"
            R.append(dict(sensitivity=f"LOSO: -{st}", study_role=role, n=int(k.sum()), reason=d["reason"], **(summ(main, r) if d["reason"] == "" else {})))
            if d["reason"] == "":
                RS.append(r.assign(sensitivity=f"LOSO:-{st}"))
        keep = [u for u in Ut.columns if flag.get(u, "") != "core"]
        info = pd.DataFrame({"label": keep, "tested": True, "placeholder": False}, index=keep)
        Yc, _ = lib.filter_and_clr(U.loc[:, keep], info) if not oral else (None, None)
        if Yc is not None:
            Yc = Yc.loc[T.index]; r, d = fit(Yc, T, cov)
            m2 = main.drop(index=[f for f in main.index if flag.get(f, "") == "core"])
            R.append(dict(sensitivity="drop core contaminant units", study_role="", n=int(len(T)), reason=d["reason"], **(summ(m2, r) if d["reason"] == "" else {})))
            if d["reason"] == "":
                RS.append(r.assign(sensitivity="drop core contaminant units"))
        k = ~T.unit_id.loc[sorted(T.index)].duplicated().reindex(T.index)
        r, d = fit(Yt[k], T[k], cov)
        R.append(dict(sensitivity="one sample per subject", study_role="", n=int(k.sum()), reason=d["reason"], **(summ(main, r) if d["reason"] == "" else {})))
        if d["reason"] == "":
            RS.append(r.assign(sensitivity="one sample per subject"))
        # M2 on the complete-covariate subset
        Wc = W.reindex(T.index)[["age10", "male", "BMI5"]]; kc = Wc.notna().all(axis=1)
        Tc = T[kc]
        if kc.sum() and Tc.Case.nunique() == 2:
            r2, d2 = fit(Yt[kc], Tc, cov, add=Wc[kc])
            r0, d0 = fit(Yt[kc], Tc, cov)
            for nm, r, d in [("M2: + age, sex, BMI (complete subset)", r2, d2), ("same subset, no age/sex/BMI", r0, d0)]:
                R.append(dict(sensitivity=nm, study_role="", n=int(kc.sum()), reason=d["reason"], double_arm=";".join(D.double_arm(Tc)), **(summ(main, r) if d["reason"] == "" else {})))
                if d["reason"] == "":
                    RS.append(r.assign(sensitivity=nm))
            Tab = Tab.join(r2[["beta", "ci_low", "ci_high", "q"]].add_prefix("M2_"))
        else:
            R.append(dict(sensitivity="M2: + age, sex, BMI (complete subset)", study_role="", n=int(kc.sum()), reason="no complete-covariate samples of both groups"))
    R = pd.DataFrame(R); R.to_csv(od / "tables/robustness.tsv", sep="\t", index=False)
    sig = main.index[main.q < D.Q]; RM = pd.DataFrame(index=sig)
    if len(RS):
        for name, g in pd.concat(RS).groupby("sensitivity"):
            g = g.reindex(sig)
            RM[name] = np.where(g.beta.isna(), "removed", np.where(np.sign(g.beta) != np.sign(main.beta.reindex(sig)), "flip", np.where(g.q < D.Q, "q<0.20", "same sign")))
    RM.to_csv(od / "tables/robustness_per_taxon.tsv", sep="\t")
    loso_cols = [c for c in RM.columns if c.startswith("LOSO")]
    Tab["robust_all_sensitivities"] = pd.Series({f: bool((RM.loc[f] == "q<0.20").all()) for f in RM.index}).reindex(Tab.index)
    Tab["loso_flips"] = pd.Series({f: int((RM.loc[f, loso_cols] == "flip").sum()) for f in RM.index}).reindex(Tab.index)
    Tab.sort_values("main_p").to_csv(od / "tables/differential.tsv", sep="\t")
    # sample sheet for MMUPHin / beta (DG03)
    sm = T[["Study", "unit_id", "Case", "technology", "dgroup"]].copy()
    sm["batch"] = sm.Study if oral else batch_label(T)
    sm.to_csv(od / "samples.tsv", sep="\t")
    out = dict(comparison=comp, level=level, oral=oral, n_group1=int((T.Case == 1).sum()), n_group2=int((T.Case == 0).sum()),
               n_panel=int(Yt.shape[1]), diag={k: {kk: vv for kk, vv in v.items() if kk in ("reason", "n", "k", "n_double_arm", "double_arm", "tech_indicators", "tech_dropped_collinear", "method", "n_clusters", "n_testable", "not_testable")} for k, v in diag.items()},
               q020={k: (int((v.q < D.Q).sum()) if diag[k].get("reason", "x") == "" else None) for k, v in res.items()},
               q020_up=int(((main.q < D.Q) & (main.beta > 0)).sum()), q020_down=int(((main.q < D.Q) & (main.beta < 0)).sum()),
               alpha={m: dict(beta=float(ar.at[m, "beta"]), p=float(ar.at[m, "p"])) for m in ar.index} if ad["reason"] == "" else ad["reason"],
               n_batches=int(sm.batch.nunique()))
    plib.write_json(od / "diag.json", out)
    print(comp, level, "oral" if oral else "gut", json.dumps(out["q020"]), out["diag"]["main"].get("reason"), out["diag"]["main"].get("tech_indicators"))
    return out


if __name__ == "__main__":
    allout = []
    for level in ["genus", "family"]:
        S, U, Y, F = load(level)
        for g1, g2 in D.COMP_A:
            allout.append(run(D.cname(g1, g2), level, S, U, Y, F))
        # B within-study extra (AUD_vs_POP has one double-arm study, PRJNA613834): same main model
        allout.append(run("AUD_vs_POP", level, S, U, Y, F))
        So, Uo, Yo, Fo = load(level, oral=True)
        allout.append(run("POP_vs_HEALTH", level, So, Uo, Yo, Fo, oral=True))
    plib.write_json(D.DG / "taxa/summary_main.json", allout)
