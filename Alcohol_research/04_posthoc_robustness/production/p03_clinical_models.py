#!/usr/bin/env python3
"""P03 (post-hoc, prompt section G): M2 (M1 + age + sex + BMI), Case x clinical interactions and within-case clinical
associations, using metadata transferred in P01 and the main-panel CLR of each comparison (features fixed by the main
analysis's label-free filter). All families are post-hoc and separate from the main families.
Outputs: posthoc/clinical/<stratum>/<comparison>/{M2,interaction,within_case}/... and posthoc/clinical/summary_*.tsv"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

OUT = plib.PH / "clinical"; OUT.mkdir(exist_ok=True)
W = pd.read_csv(plib.PH / "metadata/metadata_enriched.tsv", sep="\t", index_col=0, low_memory=False)
pert = W.age_sex_perturbed_by_authors.astype(str) == "True"
W.loc[pert, ["age_years", "sex"]] = np.nan                                     # plan: perturbed age/sex not modelled
W["male"] = W.sex.map({"male": 1.0, "female": 0.0})
for c in ["age_years", "BMI", "albumin_g_L", "creatinine_umol_L", "INR", "MELD", "Child_Pugh", "systolic_BP_mmHg", "diastolic_BP_mmHg", "alcohol_g_per_day", "smoking_ever"]:
    W[c] = pd.to_numeric(W[c], errors="coerce")
# centring / scaling (pre-declared)
CONT = {"age_years": (50.0, 10.0, "per 10 years, centred 50"), "BMI": (25.0, 5.0, "per 5 kg/m2, centred 25"),
        "albumin_g_L": (40.0, 5.0, "per 5 g/L, centred 40"), "creatinine_umol_L": (80.0, 20.0, "per 20 umol/L, centred 80"),
        "INR": (1.0, 0.2, "per 0.2, centred 1.0"), "MELD": (20.0, 5.0, "per 5 points, centred 20"), "Child_Pugh": (7.0, 1.0, "per point, centred 7"),
        "systolic_BP_mmHg": (130.0, 10.0, "per 10 mmHg, centred 130"), "diastolic_BP_mmHg": (80.0, 10.0, "per 10 mmHg, centred 80"),
        "alcohol_g_per_day": (0.0, 10.0, "per 10 g/day")}
BIN = {"male": "male vs female (ref female)", "smoking_ever": "ever vs never smoker (ref never)"}
PRIMARY_INT = ["age_years", "male", "BMI"]
EXPL_INT = ["smoking_ever", "albumin_g_L", "creatinine_umol_L", "systolic_BP_mmHg", "diastolic_BP_mmHg"]
WITHIN = ["age_years", "male", "BMI", "smoking_ever", "albumin_g_L", "creatinine_umol_L", "INR", "MELD", "Child_Pugh", "systolic_BP_mmHg", "diastolic_BP_mmHg", "alcohol_g_per_day"]
COMPS = {"gut_16S": ["alcohol_vs_health", "AUD_vs_health", "ALD_vs_health"], "gut_shotgun": ["alcohol_vs_health", "ALD_vs_health"], "oral_16S": ["alcohol_vs_health"]}


def zc(v, var):
    if var in CONT:
        m, s, _ = CONT[var]; return (v - m) / s
    return v


def load(st, comp):
    d = lib.RR / "results" / st / comp / lib.MAIN_PANEL[st] / "M1" / "tables"
    if not (d / "clr_panel.tsv.gz").exists():
        return None, None
    clr = pd.read_csv(d / "clr_panel.tsv.gz", sep="\t", index_col=0)
    ft = pd.read_csv(d / "filter_table.tsv", sep="\t", index_col=0)
    S = pd.read_csv(d / "sample_set.tsv", sep="\t", index_col=0)
    tested = [f for f in clr.columns if ft.loc[f, "tested"]]
    S = S.join(W[["age_years", "male", "BMI", "smoking_ever", "albumin_g_L", "creatinine_umol_L", "INR", "MELD", "Child_Pugh", "systolic_BP_mmHg",
                  "diastolic_BP_mmHg", "alcohol_g_per_day"]])
    return clr[tested], S, ft


def fit_case(Y, S, extra_cols, min_arm=10, min_df=20):
    """M1 (extra_cols=[]) or M2 on S; returns results + diag (gates per plan)."""
    X = pd.concat([pd.Series(1.0, index=S.index, name="Intercept"), S.Case.astype(float).rename("Case"), plib.study_dummies(S)] +
                  [zc(S[c], c).rename(c) for c in extra_cols], axis=1)
    X = X[[c for c in X.columns if c == "Intercept" or X[c].std() > 0]]
    g = lib.gates(S); n, k = X.shape
    reason = ""
    if g["n_double_arm"] < 1: reason = "no double-arm study in subset"
    elif min(g["units_case"], g["units_ref"]) < min_arm: reason = f"< {min_arm} units in an arm"
    elif n - k < min_df: reason = f"residual df < {min_df}"
    elif np.linalg.matrix_rank(X.values) < k: reason = "rank deficient"
    diag = dict(g, n=n, k=k, resid_df=n - k, reason=reason, covariates=";".join(extra_cols))
    if reason:
        return None, diag
    r = plib.ols_named(Y.loc[S.index].values, X, S.unit_id.values, ["Case"])["Case"]
    r.index = Y.columns; r["q"] = lib.bh(r.p).values
    return r, diag


def complete(S, cols):
    return S[S[cols].notna().all(axis=1)]


summ_m2, summ_int, summ_wc = [], [], []
for st, comps in COMPS.items():
    for comp in comps:
        Y, S, ft = load(st, comp)
        if Y is None:
            continue
        lab = ft.label.reindex(Y.columns)
        base = OUT / st / comp; (base / "M2").mkdir(parents=True, exist_ok=True)
        # missingness pattern
        mp = S.assign(age=S.age_years.notna(), sex=S.male.notna(), bmi=S.BMI.notna()).groupby(["Study", "Case"])[["age", "sex", "bmi"]].agg(["sum", "size"])
        mp.columns = [f"{a}_{b}" for a, b in mp.columns]; mp.to_csv(base / "M2/missingness_by_study_arm.tsv", sep="\t")
        # ---- M2 (age+sex+BMI) and M2_age_sex, each with M1 on the same complete-case subset
        for tag, cov in [("M2", ["age_years", "male", "BMI"]), ("M2_age_sex", ["age_years", "male"])]:
            C = complete(S, cov)
            r1, d1 = fit_case(Y, C, [])
            r2, d2 = fit_case(Y, C, cov)
            full = pd.read_csv(lib.RR / "results" / st / comp / lib.MAIN_PANEL[st] / "M1/tables/m1_results.tsv", sep="\t", index_col=0)
            row = dict(stratum=st, comparison=comp, model=tag, n_full=len(S), n_complete=len(C), units_case=d2["units_case"], units_ref=d2["units_ref"],
                       double_arm=d2["double_arm_studies"], reason=d2["reason"] or d1["reason"])
            if r1 is not None and r2 is not None:
                T = pd.DataFrame({"label": lab, "M1_full_beta": full.beta.reindex(Y.columns), "M1_full_q": full.q.reindex(Y.columns),
                                  "M1_cc_beta": r1.beta, "M1_cc_q": r1.q, f"{tag}_beta": r2.beta, f"{tag}_ci_low": r2.ci_low, f"{tag}_ci_high": r2.ci_high,
                                  f"{tag}_p": r2.p, f"{tag}_q": r2.q, "method": r2.method})
                T["adjustment_change"] = T[f"{tag}_beta"] - T.M1_cc_beta; T["sample_change"] = T.M1_cc_beta - T.M1_full_beta
                T.to_csv(base / f"M2/{tag}_results.tsv", sep="\t")
                sig_full = T.M1_full_q < .2
                row.update(n_q020_M1_cc=int((T.M1_cc_q < .2).sum()), n_q020_M2=int((T[f"{tag}_q"] < .2).sum()),
                           M1full_q020_same_sign_in_M2=f"{int((np.sign(T[f'{tag}_beta']) == np.sign(T.M1_full_beta))[sig_full].sum())}/{int(sig_full.sum())}",
                           corr_beta_M1cc_M2=round(float(np.corrcoef(T.M1_cc_beta, T[f"{tag}_beta"])[0, 1]), 3),
                           median_abs_adjustment_change=round(float(T.adjustment_change.abs().median()), 4))
            summ_m2.append(row)
        # ---- interactions (primary and exploratory families)
        if comp == "alcohol_vs_health":
            (base / "interaction").mkdir(exist_ok=True)
            fams = {"primary": PRIMARY_INT, "exploratory": EXPL_INT}
            for fam, vars_ in fams.items():
                allres = []
                for v in vars_:
                    Sv = S[S[v].notna()]
                    gate = dict(stratum=st, comparison=comp, family=fam, variable=v, n=len(Sv), units_case=Sv[Sv.Case == 1].unit_id.nunique(),
                                units_ref=Sv[Sv.Case == 0].unit_id.nunique(), studies=";".join(sorted(Sv.Study.unique())))
                    reason = ""
                    if v in BIN:
                        cells = Sv.groupby(["Case", v]).unit_id.nunique()
                        gate["cells_units"] = "; ".join(f"Case{int(a)}/{v}={int(b)}:{n}" for (a, b), n in cells.items())
                        if len(cells) < 4 or cells.min() < 5: reason = "category x arm cell < 5 units"
                        gate["sparse_cells_lt10"] = int((cells < 10).sum())
                    else:
                        if min(gate["units_case"], gate["units_ref"]) < 10: reason = "< 10 units per arm with variable measured"
                        else:
                            a = Sv[Sv.Case == 1][v]; b = Sv[Sv.Case == 0][v]
                            lo, hi = max(a.quantile(.05), b.quantile(.05)), min(a.quantile(.95), b.quantile(.95))
                            gate["common_support"] = f"{lo:.3g} to {hi:.3g}"
                            if lo >= hi: reason = "no overlapping 5-95% range between arms"
                    if reason or len(Sv) == 0:
                        gate["reason"] = reason or "not measured"; summ_int.append(gate); continue
                    X = pd.concat([pd.Series(1.0, index=Sv.index, name="Intercept"), Sv.Case.astype(float).rename("Case"), zc(Sv[v], v).rename("C"),
                                   (Sv.Case.astype(float) * zc(Sv[v], v)).rename("CasexC"), plib.study_dummies(Sv)], axis=1)
                    X = X[[c for c in X.columns if c == "Intercept" or X[c].std() > 0]]
                    if not reason and ("CasexC" not in X or "Case" not in X or np.linalg.matrix_rank(X.values) < X.shape[1]):
                        reason = "Case:C not identifiable (collinear with Study/Case)"
                    if not reason and X.shape[0] - X.shape[1] < 20:
                        reason = "residual df < 20"
                    gate["reason"] = reason
                    da = Sv.groupby("Study").apply(lambda d: d.Case.nunique() == 2 and d[v].nunique() > 1, include_groups=False)
                    gate["double_arm_with_variation"] = ";".join(da[da].index)
                    gate["single_study_interaction"] = len(da[da]) <= 1
                    summ_int.append(gate)
                    if reason:
                        continue
                    k = X.shape[1]; cols = list(X.columns)
                    contr = {"CasexC": np.eye(k)[cols.index("CasexC")]}
                    if v in BIN:
                        contr["Case_effect_at_0"] = np.eye(k)[cols.index("Case")]
                        contr["Case_effect_at_1"] = np.eye(k)[cols.index("Case")] + np.eye(k)[cols.index("CasexC")]
                    else:
                        a = Sv[v]; grid = np.quantile(a, [.1, .25, .5, .75, .9])
                        for gq, gv in zip(["p10", "p25", "p50", "p75", "p90"], grid):
                            contr[f"Case_effect_at_{gq}={gv:.3g}"] = np.eye(k)[cols.index("Case")] + zc(gv, v) * np.eye(k)[cols.index("CasexC")]
                    R = plib.ols_named(Y.loc[Sv.index].values, X, Sv.unit_id.values, contr)
                    t = R["CasexC"].copy(); t.index = Y.columns
                    t = t.add_prefix("int_"); t["label"] = lab; t["variable"] = v; t["scale"] = BIN.get(v) or CONT[v][2]
                    for cn, r in R.items():
                        if cn == "CasexC":
                            continue
                        r.index = Y.columns
                        t[f"{cn}__beta"] = r.beta; t[f"{cn}__ci_low"] = r.ci_low; t[f"{cn}__ci_high"] = r.ci_high; t[f"{cn}__p"] = r.p
                    t["int_q_variable"] = lib.bh(t.int_p).values
                    t["n"] = len(Sv); t["double_arm_with_variation"] = gate["double_arm_with_variation"]; t["single_study_interaction"] = gate["single_study_interaction"]
                    allres.append(t.rename_axis("feature_id").reset_index())
                if allres:
                    A = pd.concat(allres, ignore_index=True)
                    A["int_q_joint"] = lib.bh(A.int_p).values
                    A.to_csv(base / f"interaction/interaction_{fam}_matrix.tsv", sep="\t", index=False)
        # ---- within-case clinical association (parent: cases of this comparison)
        (base / "within_case").mkdir(exist_ok=True)
        Cs = S[S.Case == 1]; res = []
        for v in WITHIN:
            Sv = Cs[Cs[v].notna()]
            g = dict(stratum=st, parent=comp + ":cases", variable=v, n=len(Sv), units=Sv.unit_id.nunique(), studies=";".join(sorted(Sv.Study.unique())))
            reason = ""
            if g["units"] < 20: reason = "< 20 units with variable measured"
            elif v in BIN and Sv.groupby(v).unit_id.nunique().reindex([0.0, 1.0]).fillna(0).min() < 5: reason = "< 5 units in a category"
            elif Sv[v].nunique() < 2: reason = "no variation"
            if reason:
                g["reason"] = reason; summ_wc.append(g); continue
            X = pd.concat([pd.Series(1.0, index=Sv.index, name="Intercept"), zc(Sv[v], v).rename("C"), plib.study_dummies(Sv)], axis=1)
            X = X[[c for c in X.columns if c == "Intercept" or X[c].std() > 0]]
            if not reason and ("C" not in X or np.linalg.matrix_rank(X.values) < X.shape[1]): reason = "C collinear with Study"
            if not reason and X.shape[0] - X.shape[1] < 10: reason = "residual df < 10"
            g["reason"] = reason; summ_wc.append(g)
            if reason:
                continue
            r = plib.ols_named(Y.loc[Sv.index].values, X, Sv.unit_id.values, ["C"])["C"]; r.index = Y.columns
            r["label"] = lab; r["variable"] = v; r["scale"] = BIN.get(v) or CONT[v][2]; r["n"] = len(Sv); r["units"] = g["units"]; r["studies"] = g["studies"]
            r["q_variable"] = lib.bh(r.p).values
            res.append(r.rename_axis("feature_id").reset_index())
        if res:
            A = pd.concat(res, ignore_index=True); A["q_family"] = lib.bh(A.p).values
            A.to_csv(base / "within_case/within_case_association.tsv", sep="\t", index=False)
        print(st, comp, "done", flush=True)

pd.DataFrame(summ_m2).to_csv(OUT / "summary_M2.tsv", sep="\t", index=False)
pd.DataFrame(summ_int).to_csv(OUT / "summary_interaction_gates.tsv", sep="\t", index=False)
pd.DataFrame(summ_wc).to_csv(OUT / "summary_within_case_gates.tsv", sep="\t", index=False)
# hit summaries
hits = []
for f in OUT.glob("*/*/interaction/interaction_*_matrix.tsv"):
    A = pd.read_csv(f, sep="\t")
    for v, d in A.groupby("variable"):
        hits.append(dict(stratum=f.parts[-4], comparison=f.parts[-3], family=f.stem.split("_")[1], variable=v, n_tests=len(d), n_q_joint_lt020=int((d.int_q_joint < .2).sum()),
                         n_q_variable_lt020=int((d.int_q_variable < .2).sum()), single_study=bool(d.single_study_interaction.iloc[0]),
                         top=";".join(f"{r.label}({r.int_beta:+.2f},q={r.int_q_joint:.2g})" for r in d.sort_values("int_p").head(5).itertuples())))
for f in OUT.glob("*/*/within_case/within_case_association.tsv"):
    A = pd.read_csv(f, sep="\t")
    for v, d in A.groupby("variable"):
        hits.append(dict(stratum=f.parts[-4], comparison=f.parts[-3], family="within_case", variable=v, n_tests=len(d), n_q_joint_lt020=int((d.q_family < .2).sum()),
                         n_q_variable_lt020=int((d.q_variable < .2).sum()), single_study=d.studies.iloc[0].count(";") == 0,
                         top=";".join(f"{r.label}({r.beta:+.2f},q={r.q_family:.2g})" for r in d.sort_values("p").head(5).itertuples())))
H = pd.DataFrame(hits); H.to_csv(OUT / "summary_hits.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(pd.DataFrame(summ_m2).to_string(index=False)); print(H.to_string(index=False))
