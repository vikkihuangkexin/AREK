#!/usr/bin/env python3
"""P21c (post-hoc, merged cohort, round 2): model-adjusted (M1b) vs batch-corrected (MMUPHin) analyses, genus and
family (gut) + oral.

Main (model adjustment): M1b = CLR ~ Case + Study + within-study technical indicators (P21a), CR1 by unit, BH per level.
  M1 (Case + Study) is refitted for the M1 vs M1b comparison. Rule fixed before fitting: M1b replaces M1 as the main
  model when its design is full rank, r(beta, M1) >= 0.95, >= 90% of M1 q<0.20 taxa stay q<0.20 and none changes sign.
Batch-corrected (parallel validation): MMUPHin-adjusted counts (P21b; batch = Study, covariates = Case + technical
  indicators), closure over the panel, CLR; main version CLR ~ Case + Study (CR1); direct CLR ~ Case is a contrast only.
Alpha (Shannon, Simpson, observed units on the panel): main = raw counts, alpha ~ Case + Study + technical;
  batch = adjusted counts, alpha ~ Case + Study.
Robustness (both versions): LOSO, drop PRJEB6337, drop PRJNA525701 + PRJDB4064, drop core-contaminant units before
  closure. Explained variance: median per-taxon R2 of Study and of technology (one-way) before / after correction.
Oral: no within-study technical variation -> M1b = M1; MMUPHin covariates = Case.
Outputs: posthoc/merged_cohort/<level>/tables_v2/*, oral/<level>/tables_v2/*, summary_v2.json"""
import os, sys, json, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "8")
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")
OUT = plib.PH / "merged_cohort"
SMALL = ["PRJNA525701", "PRJDB4064"]
COV = pd.read_csv(OUT / "tech/m1b_covariates_gut.tsv", sep="\t", index_col=0)


def load(level, oral=False):
    d = OUT / ("oral/" + level if oral else level)
    S = pd.read_csv(d / "matrix/sample_metadata.tsv", sep="\t", index_col=0)
    U = pd.read_csv(d / ("matrix/counts.tsv.gz" if oral else "matrix/counts_common_units.tsv.gz"), sep="\t", index_col=0).loc[S.index]
    Y = pd.read_csv(d / "matrix/clr_panel.tsv.gz", sep="\t", index_col=0).loc[S.index]
    F = pd.read_csv(d / "matrix/feature_table.tsv", sep="\t", index_col=0)
    A = pd.read_csv(d / "batch_corrected/mmuphin_adjusted_counts.tsv.gz", sep="\t", index_col=0).loc[S.index, Y.columns]
    return d, S, U, Y, F, A


def clr_closed(X):
    P = lib.tss(X); P = P.mask(P <= 0, lib.EPS); P = P.div(P.sum(axis=1), axis=0); L = np.log(P)
    return L.sub(L.mean(axis=1), axis=0)


def fit(Y, S, cov=None):
    extra = None if cov is None else cov.loc[S.index]
    r, d = lib.ols_case(Y, S, extra=extra); r["q"] = lib.bh(r.p); return r, d


def simple(Y, S):
    X = pd.DataFrame({"Intercept": 1.0, "Case": S.Case.astype(float)}, index=S.index)
    r = plib.ols_named(Y.values, X, S.unit_id.values, ["Case"])["Case"]; r.index = Y.columns; r["q"] = lib.bh(r.p); return r


def alpha(X):
    P = lib.tss(X)
    return pd.DataFrame({"Shannon": -(P * np.log(P.where(P > 0))).sum(axis=1), "Simpson": 1 - (P ** 2).sum(axis=1), "Observed": (X > 0).sum(axis=1).astype(float)})


def r2_oneway(Z, g):
    gm = Z.groupby(np.asarray(g)).transform("mean")
    return 1 - ((Z - gm) ** 2).sum() / ((Z - Z.mean()) ** 2).sum()


def compare(ref, oth, thr=.2):
    sig = ref.index[ref.q < thr]; o = oth.reindex(ref.index)
    return dict(n_q020=int((oth.q < thr).sum()), ref_q020=len(sig), retained_q020=int((o.loc[sig, "q"] < thr).sum()),
                same_sign=int((np.sign(o.loc[sig, "beta"]) == np.sign(ref.loc[sig, "beta"])).sum()),
                lost=";".join(sig[~(o.loc[sig, "q"] < thr)]), new=";".join(o.index[(o.q < thr) & ~(ref.q < thr)]))


def robustness(Y, S, U_or_A, flag, cov, main, closure_ref=None):
    """Y: CLR used by `main`; U_or_A: counts to re-close after dropping contaminants (raw full table or adjusted panel)."""
    R, RS = [], []
    for st in sorted(S.Study.unique()):
        k = S.Study != st; r, d = fit(Y[k], S[k], cov)
        if d["reason"]:
            R.append(dict(sensitivity=f"LOSO: -{st}", n=int(k.sum()), note=d["reason"])); continue
        R.append(dict(sensitivity=f"LOSO: -{st}", n=int(k.sum()), n_double_arm=d["n_double_arm"], **compare(main, r))); RS.append(r.assign(sensitivity=f"LOSO:-{st}"))
    for name, drop in [("drop PRJEB6337", ["PRJEB6337"]), ("drop both small-control studies", SMALL)]:
        k = ~S.Study.isin(drop); r, d = fit(Y[k], S[k], cov)
        R.append(dict(sensitivity=name, n=int(k.sum()), n_double_arm=d["n_double_arm"], **compare(main, r))); RS.append(r.assign(sensitivity=name))
    keep = [u for u in U_or_A.columns if flag.get(u, "") != "core"]
    if closure_ref == "filter":
        info = pd.DataFrame({"label": keep, "tested": True, "placeholder": False}, index=keep); Yc, _ = lib.filter_and_clr(U_or_A[keep], info)
    else:
        Yc = clr_closed(U_or_A[keep])
    r, d = fit(Yc, S, cov); RS.append(r.assign(sensitivity="drop core contaminant units"))
    m2 = main.drop(index=[f for f in main.index if flag.get(f, "") == "core"])
    R.append(dict(sensitivity="drop core contaminant units", n=int(len(S)), n_double_arm=d["n_double_arm"], **compare(m2, r)))
    R = pd.DataFrame(R)
    sig = main.index[main.q < .2]; RM = pd.DataFrame(index=sig)
    for name, g in pd.concat(RS).groupby("sensitivity"):
        g = g.reindex(sig)
        RM[name] = np.where(g.beta.isna(), "removed", np.where(np.sign(g.beta) != np.sign(main.beta.reindex(sig)), "flip", np.where(g.q < .2, "q<0.20", "same sign")))
    return R, RM


summary = {}
for level in ["genus", "family"]:
    d, S, U, Y, F, A = load(level)
    td = d / "tables_v2"; td.mkdir(exist_ok=True)
    cov = COV.loc[S.index]; cov = cov.loc[:, cov.std() > 0]
    flag = F.contaminant_flag.fillna("").to_dict()
    r1, d1 = fit(Y, S); rb, db = fit(Y, S, cov)
    Ya = clr_closed(A)
    rbc, dbc = fit(Ya, S); rdir = simple(Ya, S)
    tech = {}
    for t in ["16S", "shotgun"]:
        k = S.technology == t; c = cov.loc[k]; c = c.loc[:, c.std() > 0]
        tech[t] = fit(Y[k], S[k], c if c.shape[1] else None)[0]
        tech[t + "_bc"] = fit(Ya[k], S[k])[0]
    T = pd.DataFrame(index=Y.columns)
    T["contaminant_flag"] = F.contaminant_flag.reindex(T.index).fillna("")
    if level == "genus":
        T["ncbi_family"] = F.ncbi_family.reindex(T.index)
    for name, r in [("M1", r1), ("M1b", rb), ("BC", rbc), ("BC_direct", rdir)]:
        T = T.join(r[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix(f"{name}_"))
    for t in ["16S", "shotgun"]:
        T = T.join(tech[t][["beta", "q"]].add_prefix(f"M1b_{t}_only_")).join(tech[t + "_bc"][["beta", "q"]].add_prefix(f"BC_{t}_only_"))
    T["M1b_dir_16S_vs_shotgun"] = np.where(np.sign(T["M1b_16S_only_beta"]) == np.sign(T["M1b_shotgun_only_beta"]), "same", "opposite")
    T["BC_dir_16S_vs_shotgun"] = np.where(np.sign(T["BC_16S_only_beta"]) == np.sign(T["BC_shotgun_only_beta"]), "same", "opposite")
    T = T.sort_values("M1b_p"); T.to_csv(td / "differential_M1_M1b_batchcorrected.tsv", sep="\t")
    # M1 vs M1b
    c = compare(r1, rb); flips = int(((r1.q < .2) & (np.sign(r1.beta) != np.sign(rb.beta))).sum())
    stable = bool(db["reason"] == "" and np.corrcoef(r1.beta, rb.beta)[0, 1] >= .95 and c["retained_q020"] >= .9 * c["ref_q020"] and flips == 0)
    m1b = dict(pearson=float(np.corrcoef(r1.beta, rb.beta)[0, 1]), max_abs_dbeta=float((r1.beta - rb.beta).abs().max()),
               median_abs_dbeta=float((r1.beta - rb.beta).abs().median()), sign_flips_among_M1_hits=flips, **c, design_columns=int(db["k"]),
               n_tech_indicators=int(cov.shape[1]), estimable=db["reason"] == "", stable_rule_met=stable)
    # batch vs main overlap
    sb, sc = set(rb.index[rb.q < .2]), set(rbc.index[rbc.q < .2])
    inter = sb & sc
    ov = dict(M1b_q020=len(sb), BC_q020=len(sc), both=len(inter), only_M1b=sorted(sb - sc), only_BC=sorted(sc - sb),
              both_same_sign=int(sum(np.sign(rb.beta[f]) == np.sign(rbc.beta[f]) for f in inter)), pearson_beta=float(np.corrcoef(rb.beta, rbc.beta)[0, 1]),
              BC_direct_q020=int((rdir.q < .2).sum()), BC_direct_pearson_vs_M1b=float(np.corrcoef(rb.beta, rdir.beta)[0, 1]),
              BC_direct_sign_agreement=float((np.sign(rb.beta) == np.sign(rdir.beta)).mean()))
    # within-study effects (heatmaps)
    for nm, Z in [("raw", Y), ("batch_corrected", Ya)]:
        WS = lib.within_study(Z, S); WS["technology"] = WS.Study.map(S.groupby("Study").technology.first()); WS.to_csv(td / f"within_study_{nm}.tsv", sep="\t", index=False)
    # alpha
    AR, AA = alpha(U[Y.columns]), alpha(A)
    rows = []
    for nm, Z, cv in [("main: raw, Case + Study + technical", AR, cov), ("batch-corrected: Case + Study", AA, None), ("raw, Case + Study (M1)", AR, None)]:
        x, _ = lib.ols_case(Z, S, extra=None if cv is None else cv); rows.append(x.assign(model=nm))
    for nm, Z in [("raw, unadjusted (contrast)", AR), ("batch-corrected, unadjusted (contrast)", AA)]:
        rows.append(simple(Z, S).assign(model=nm))
    AT = pd.concat(rows).rename_axis("metric").reset_index(); AT.to_csv(td / "alpha_models.tsv", sep="\t", index=False)
    pd.concat([AR.add_suffix("_raw"), AA.add_suffix("_batch_corrected")], axis=1).to_csv(td / "alpha_per_sample.tsv", sep="\t")
    # explained variance before / after
    ev = pd.DataFrame({"Study_before": r2_oneway(Y, S.Study), "Study_after": r2_oneway(Ya, S.Study),
                       "technology_before": r2_oneway(Y, S.technology), "technology_after": r2_oneway(Ya, S.technology),
                       "Case_unadjusted_before": r2_oneway(Y, S.Case), "Case_unadjusted_after": r2_oneway(Ya, S.Case)})
    ev.to_csv(td / "explained_variance_per_taxon.tsv", sep="\t")
    # robustness
    Rm, RMm = robustness(Y, S, U, flag, cov, rb, closure_ref="filter")
    Rb, RMb = robustness(Ya, S, A, flag, None, rbc)
    Rm.to_csv(td / "robustness_main_M1b.tsv", sep="\t", index=False); Rb.to_csv(td / "robustness_batch_corrected.tsv", sep="\t", index=False)
    RMm.to_csv(td / "robustness_per_taxon_main_M1b.tsv", sep="\t"); RMb.to_csv(td / "robustness_per_taxon_batch_corrected.tsv", sep="\t")
    rob = {k: dict(always_q020=sorted(RM.index[(RM == "q<0.20").all(axis=1)]), flips={i: int(v) for i, v in (RM == "flip").sum(axis=1).items() if v > 0})
           for k, RM in [("main", RMm), ("batch", RMb)]}
    summary[level] = dict(n_panel=int(Y.shape[1]), M1_q020=int((r1.q < .2).sum()), M1b=m1b, overlap=ov, robustness=rob,
                          M1b_up=sorted(rb.index[(rb.q < .2) & (rb.beta > 0)]), M1b_down=sorted(rb.index[(rb.q < .2) & (rb.beta < 0)]),
                          BC_up=sorted(rbc.index[(rbc.q < .2) & (rbc.beta > 0)]), BC_down=sorted(rbc.index[(rbc.q < .2) & (rbc.beta < 0)]),
                          explained_variance_median=ev.median().round(4).to_dict(),
                          alpha=AT[AT.model.str.startswith(("main", "batch-corrected: "))].set_index(["model", "metric"])[["beta", "p"]].round(4).reset_index().to_dict("records"),
                          identifying=dict(n_double_arm=db["n_double_arm"], double_arm=db["double_arm_studies"]))
    print(level, json.dumps({k: v for k, v in summary[level].items() if k not in ("alpha",)}, default=str)[:3000])

# genus <-> family on M1b
G = pd.read_csv(OUT / "genus/tables_v2/differential_M1_M1b_batchcorrected.tsv", sep="\t", index_col=0)
FA = pd.read_csv(OUT / "family/tables_v2/differential_M1_M1b_batchcorrected.tsv", sep="\t", index_col=0)
old = pd.read_csv(OUT / "genus_family_concordance.tsv", sep="\t", index_col=0)
GF = G[G.M1b_q < .2][["ncbi_family", "M1b_beta", "M1b_q", "BC_beta", "BC_q", "contaminant_flag"]].copy()
fs = pd.read_csv(OUT / "crosswalk/family_crosswalk_ncbi_side.tsv", sep="\t", index_col=0)
GF["family_status"] = [("in family panel" if f in FA.index else ("family uncertain (SILVA/NCBI partition differs)" if f in fs.index and fs.at[f, "status"] == "uncertain_partition_differs"
                        else "family not a common unit / filtered")) for f in GF.ncbi_family]
for v in ["M1b", "BC"]:
    GF[f"family_{v}_beta"] = GF.ncbi_family.map(FA[f"{v}_beta"]); GF[f"family_{v}_q"] = GF.ncbi_family.map(FA[f"{v}_q"])
GF["consistent_M1b"] = np.where(GF.family_M1b_beta.isna(), "not testable", np.where(np.sign(GF.family_M1b_beta) != np.sign(GF.M1b_beta), "opposite sign",
                                np.where(GF.family_M1b_q < .2, "same sign, family q<0.20", "same sign, family n.s.")))
GF.to_csv(OUT / "genus_family_concordance_v2.tsv", sep="\t")
summary["genus_family"] = GF.consistent_M1b.value_counts().to_dict()

# oral
summary["oral"] = {}
for level in ["genus", "family"]:
    d, S, U, Y, F, A = load(level, oral=True)
    td = d / "tables_v2"; td.mkdir(exist_ok=True)
    tested = [f for f in Y.columns if F.at[f, "tested"]]
    r1, _ = fit(Y[tested], S)
    Ya = clr_closed(A); rbc, _ = fit(Ya[tested], S); rdir = simple(Ya[tested], S)
    T = r1[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix("M1b_").join(rbc[["beta", "ci_low", "ci_high", "p", "q"]].add_prefix("BC_")) \
        .join(rdir[["beta", "p", "q"]].add_prefix("BC_direct_"))
    T["label"] = F.label.reindex(T.index); T.sort_values("M1b_p").to_csv(td / "differential_M1b_batchcorrected.tsv", sep="\t")
    AR, AA = alpha(U[Y.columns]), alpha(A)
    a1, _ = lib.ols_case(AR, S); a2, _ = lib.ols_case(AA, S)
    pd.concat([a1.assign(model="main: raw, Case + Study"), a2.assign(model="batch-corrected: Case + Study")]).rename_axis("metric").reset_index() \
        .to_csv(td / "alpha_models.tsv", sep="\t", index=False)
    ev = pd.DataFrame({"Study_before": r2_oneway(Y, S.Study), "Study_after": r2_oneway(Ya, S.Study)})
    summary["oral"][level] = dict(n=int(len(S)), n_tested=len(tested), M1b_q020=int((r1.q < .2).sum()), BC_q020=int((rbc.q < .2).sum()),
                                  BC_direct_q020=int((rdir.q < .2).sum()), min_q_M1b=float(r1.q.min()), min_q_BC=float(rbc.q.min()),
                                  pearson=float(np.corrcoef(r1.beta, rbc.beta)[0, 1]), explained_variance_median=ev.median().round(4).to_dict(),
                                  alpha_p={"main": a1.p.round(3).to_dict(), "batch": a2.p.round(3).to_dict()})
    print("oral", level, summary["oral"][level])
plib.write_json(OUT / "summary_v2.json", summary)
