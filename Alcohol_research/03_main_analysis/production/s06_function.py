#!/usr/bin/env python3
"""Step 6: functional M1. 16S: PICRUSt2 v6 KO and MetaCyc pathway (predicted); shotgun: HUMAnN 3.9 KO_cpm and
MetaCyc_pathway_cpm (measured gene-family potential; special rows already excluded in the merged tables).
Samples = comparison membership restricted to in_main_comparison_function == yes and present in the table.
Filter prevalence >= 0.10 and mean TSS >= 1e-4, CLR as for genera, M1 (CR1 by unit), BH per family
(comparison x stratum x method x feature type), within-study and LOSO for all features.
Cross-method direction table for identical KO / MetaCyc ids (PICRUSt2 gut_16S vs HUMAnN gut_shotgun).
Writes results/<stratum>/<comparison>/<method>/function_<type>/tables/."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib

RR = lib.RR; MS = lib.master()
mem = pd.read_csv(RR / "inputs/comparison_membership.tsv", sep="\t", dtype=str)
defs = pd.read_csv(RR / "inputs/comparison_definitions.tsv", sep="\t", dtype=str)
DESC = {k: pd.read_csv(lib.MERGED / f"function_descriptions/{k}_descriptions.tsv", sep="\t").set_index("feature_id").name for k in ("KO", "MetaCyc_pathway")}
TAB = {("gut_16S", "KO"): ("picrust2_v6", "gut_16S/16S_v6/function_picrust2/KO_abundance.tsv"),
       ("gut_16S", "MetaCyc_pathway"): ("picrust2_v6", "gut_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance.tsv"),
       ("oral_16S", "KO"): ("picrust2_v6", "oral_16S/16S_v6/function_picrust2/KO_abundance.tsv"),
       ("oral_16S", "MetaCyc_pathway"): ("picrust2_v6", "oral_16S/16S_v6/function_picrust2/MetaCyc_pathway_abundance.tsv"),
       ("gut_shotgun", "KO"): ("humann3.9_cpm", "gut_shotgun/humann/KO_cpm.tsv"),
       ("gut_shotgun", "MetaCyc_pathway"): ("humann3.9_cpm", "gut_shotgun/humann/MetaCyc_pathway_cpm.tsv")}
summary = []
for (st, ft), (method, rel) in TAB.items():
    T = pd.read_csv(lib.MERGED / rel, sep="\t", index_col=0).T
    sha = lib.sha256(lib.MERGED / rel)[:16]
    info = pd.DataFrame({"label": T.columns, "tested": True, "placeholder": False}, index=T.columns)
    for r in defs[(defs.stratum == st) & (defs.M1_status == "estimable")].itertuples():
        S = mem[(mem.comparison == r.comparison) & (mem.stratum == st)].set_index("sample_id")[["Study", "unit_id", "Case"]]
        S["Case"] = S.Case.astype(int)
        S = S[(MS.loc[S.index, "in_main_comparison_function"] == "yes").values & S.index.isin(T.index)]
        out = RR / "results" / st / r.comparison / method / f"function_{ft}" / "tables"; out.mkdir(parents=True, exist_ok=True)
        clr, ftab = lib.filter_and_clr(T.loc[S.index], info)
        ftab.to_csv(out / "filter_table.tsv", sep="\t")
        res, diag = lib.ols_case(clr, S)
        res["q"] = lib.bh(res.p)
        res["description"] = DESC[ft].reindex(res.index)
        res["prevalence"] = ftab.prevalence.reindex(res.index); res["mean_TSS"] = ftab.mean_TSS.reindex(res.index)
        P = lib.tss(T.loc[S.index])[clr.columns]
        res["mean_TSS_case"] = P[S.Case.values == 1].mean(); res["mean_TSS_ref"] = P[S.Case.values == 0].mean()
        for k in ("n_case", "n_ref", "units_case", "units_ref", "n_studies", "n_double_arm", "double_arm_studies"):
            res[k] = diag[k]
        res["method_source"] = method; res["units"] = "PICRUSt2 predicted abundance" if method.startswith("picrust2") else "HUMAnN CPM"
        res["input_sha256"] = sha
        res.rename_axis("feature_id").to_csv(out / "m1_results.tsv", sep="\t")
        S.to_csv(out / "sample_set.tsv", sep="\t")
        if not diag["reason"]:
            lib.within_study(clr, S).to_csv(out / "within_study.tsv", sep="\t", index=False)
            lib.loso(clr, S).to_csv(out / "loso.tsv", sep="\t", index=False)
        diag.update(family=f"{st}/{r.comparison}/{method}/function_{ft}", n_features_total=int(T.shape[1]), n_tested=int(clr.shape[1]),
                    n_q05=int((res.q < .05).sum()), n_q10=int((res.q < .10).sum()), n_q20=int((res.q < .20).sum()))
        (out / "family_diag.json").write_text(json.dumps(diag, indent=1, default=str))
        summary.append(diag)
        print(f"{diag['family']}: n={diag.get('n')} tested={clr.shape[1]} q<0.05/0.10/0.20={diag['n_q05']}/{diag['n_q10']}/{diag['n_q20']} {diag['reason']}", flush=True)
pd.DataFrame(summary).to_csv(RR / "results/function_family_summary.tsv", sep="\t", index=False)

# cross-method direction for identical ids (descriptive; not independent validation)
rows = []
for comp in ["alcohol_vs_health", "ALD_vs_health", "AUD_or_ALD_vs_health"]:
    for ft in ["KO", "MetaCyc_pathway"]:
        a = RR / "results/gut_16S" / comp / "picrust2_v6" / f"function_{ft}/tables/m1_results.tsv"
        b = RR / "results/gut_shotgun" / comp / "humann3.9_cpm" / f"function_{ft}/tables/m1_results.tsv"
        if not (a.exists() and b.exists()):
            continue
        A = pd.read_csv(a, sep="\t", index_col=0); B = pd.read_csv(b, sep="\t", index_col=0)
        j = A[["beta", "p", "q"]].join(B[["beta", "p", "q"]], lsuffix="_picrust2_gut16S", rsuffix="_humann_gutshotgun", how="inner").dropna()
        j["same_direction"] = np.sign(j.beta_picrust2_gut16S) == np.sign(j.beta_humann_gutshotgun)
        j["both_q_lt_0.20"] = (j.q_picrust2_gut16S < .2) & (j.q_humann_gutshotgun < .2)
        j["comparison"] = comp; j["feature_type"] = ft; j["description"] = DESC[ft].reindex(j.index)
        rows.append(j.rename_axis("feature_id").reset_index())
        out = RR / "results/cross_method"; out.mkdir(exist_ok=True)
if rows:
    C = pd.concat(rows); C.to_csv(RR / "results/cross_method/picrust2_vs_humann_direction.tsv", sep="\t", index=False)
    print(C.groupby(["comparison", "feature_type"]).agg(n=("feature_id", "size"), agree=("same_direction", "mean"),
                                                         both_q20=("both_q_lt_0.20", "sum")).to_string())
