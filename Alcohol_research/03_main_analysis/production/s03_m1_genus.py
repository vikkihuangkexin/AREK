#!/usr/bin/env python3
"""Step 3: genus-level M1 families (main comparisons + preset sensitivities), M0, wild cluster bootstrap-t, LMM,
within-study effects and LOSO. One directory per family:
results/<stratum>/<comparison>/<panel_tag>/M1/tables/. Family = comparison x stratum x panel x genus level.
Usage: s03_m1_genus.py [--only FAMILY_SUBSTRING] [--no-boot]"""
import argparse, json, sys, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import lib
import statsmodels.formula.api as smf

ap = argparse.ArgumentParser(); ap.add_argument("--only", default=""); ap.add_argument("--no-boot", action="store_true"); a = ap.parse_args()
RR = lib.RR; MS = lib.master()
mem = pd.read_csv(RR / "inputs/comparison_membership.tsv", sep="\t", dtype=str)
defs = pd.read_csv(RR / "inputs/comparison_definitions.tsv", sep="\t", dtype=str)


def base_set(comp, st):
    s = mem[(mem.comparison == comp) & (mem.stratum == st)].set_index("sample_id")
    s = s[["Study", "unit_id", "Case"]].copy(); s["Case"] = s.Case.astype(int)
    return s


def sens_sets(st):
    b = base_set("alcohol_vs_health", st); M = MS.loc[b.index]
    out = {}
    out["sens_health_A_only"] = b[(b.Case == 1) | (M.health_evidence_tier == "A")]
    out["sens_health_A_C_cohort"] = b[(b.Case == 1) | M.health_evidence_tier.isin(["A", "C"]) | (M.merged_group == "Health_cohort_control")]
    add = MS[(MS.stratum == st) & (MS.merged_group == "Alcohol_OtherDisease") & (MS.route == "unified") & (MS.unified_taxonomy_available == "yes")
             & ~MS.qc_flag.fillna("").str.contains("excluded_low_depth_16S")]
    out["sens_add_back_disease_cases"] = pd.concat([b, pd.DataFrame({"Study": add.Study, "unit_id": add.unit_id, "Case": 1})])
    lowd = M.qc_flag.fillna("").str.contains("low_depth")
    out["sens_exclude_low_depth"] = b[~lowd.values]
    if st == "gut_16S":
        out["sens_exclude_V3V4_fwd"] = b[(M["16S_subregion"] != "V3V4_fwd").values]
    if st == "gut_shotgun":
        out["sens_exclude_short_read_flag"] = b[(M.short_read_flag != "1").values]
    first = b.reset_index().sort_values("sample_id").drop_duplicates("unit_id").sample_id
    out["sens_one_sample_per_unit"] = b.loc[first]
    da = b.groupby("Study").Case.nunique(); out["sens_double_arm_only"] = b[b.Study.isin(da[da == 2].index)]
    return out


families = []   # (stratum, comparison, panel, panel_tag, sample_set, boot, lmm)
for r in defs[defs.tier.isin(["primary", "secondary", "supplementary"])].itertuples():
    if r.M1_status != "estimable":
        continue
    families.append((r.stratum, r.comparison, lib.MAIN_PANEL[r.stratum], lib.MAIN_PANEL[r.stratum], base_set(r.comparison, r.stratum),
                     r.tier in ("primary", "secondary"), True))
for st in ["gut_16S", "gut_shotgun", "oral_16S"]:
    for tag, s in sens_sets(st).items():
        families.append((st, "alcohol_vs_health", lib.MAIN_PANEL[st], tag, s, False, False))
    alt = {"gut_16S": "16S_v5", "oral_16S": "16S_v5", "gut_shotgun": "metaphlan4"}[st]
    families.append((st, "alcohol_vs_health", alt, f"sens_{alt}" if alt != "metaphlan4" else "sens_metaphlan4_instead_of_bracken", base_set("alcohol_vs_health", st), False, False))

panel_cache = {}
summary = []
for st, comp, panel, tag, S, do_boot, do_lmm in families:
    fam = f"{st}/{comp}/{tag}"
    if a.only and a.only not in fam:
        continue
    t0 = time.time()
    if (st, panel) not in panel_cache:
        panel_cache[(st, panel)] = lib.load_panel(st, panel)
    X, info, src = panel_cache[(st, panel)]
    missing = sorted(set(S.index) - set(X.index))
    S = S[S.index.isin(X.index)]
    out = RR / "results" / st / comp / tag / "M1" / "tables"; out.mkdir(parents=True, exist_ok=True)
    clr, ftab = lib.filter_and_clr(X.loc[S.index], info)
    ftab.to_csv(out / "filter_table.tsv", sep="\t")
    clr.round(6).to_csv(out / "clr_panel.tsv.gz", sep="\t", compression="gzip")
    S.assign(in_panel_source=True).to_csv(out / "sample_set.tsv", sep="\t")
    tested = [f for f in clr.columns if ftab.loc[f, "tested"]]
    Y = clr[tested]
    res, diag = lib.ols_case(Y, S)
    res["q"] = lib.bh(res.p)
    m0 = pd.DataFrame(index=Y.columns)
    if not diag["reason"]:
        Xc = np.column_stack([np.ones(len(S)), S.Case.values.astype(float)]); B0 = np.linalg.lstsq(Xc, Y.values, rcond=None)[0]
        m0["M0_beta"] = B0[1]
    res = res.join(m0)
    res["label"] = info.label.reindex(res.index); res["placeholder"] = info.placeholder.reindex(res.index)
    res["prevalence"] = ftab.prevalence.reindex(res.index); res["mean_TSS"] = ftab.mean_TSS.reindex(res.index)
    P = lib.tss(X.loc[S.index])[Y.columns]
    res["mean_TSS_case"] = P[S.Case.values == 1].mean(); res["mean_TSS_ref"] = P[S.Case.values == 0].mean()
    if do_boot and not a.no_boot and not diag["reason"]:
        pb, tb = lib.wild_cluster_boot(Y, S, B=9999)
        res["p_wild_boot"] = pb; res["q_wild_boot"] = lib.bh(pb)
    if do_lmm and not diag["reason"]:
        lm = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for f in Y.columns:
                d = S.assign(y=Y[f].values)
                try:
                    r = smf.mixedlm("y ~ Case", d, groups=d["Study"]).fit(reml=True)
                    lm[f] = (r.params["Case"], r.bse["Case"], r.pvalues["Case"], bool(r.converged))
                except Exception as e:
                    lm[f] = (np.nan, np.nan, np.nan, False)
        L = pd.DataFrame(lm, index=["LMM_beta", "LMM_se", "LMM_p", "LMM_converged"]).T
        L["LMM_q"] = lib.bh(L.LMM_p.astype(float)); res = res.join(L)
    for k in ("n_case", "n_ref", "units_case", "units_ref", "n_studies", "n_double_arm", "double_arm_studies"):
        res[k] = diag[k]
    res["family"] = fam; res["panel"] = panel; res["input_sha256"] = lib.sha256(src)[:16]
    res.rename_axis("feature_id").to_csv(out / "m1_results.tsv", sep="\t")
    if not diag["reason"]:
        lib.within_study(Y, S).to_csv(out / "within_study.tsv", sep="\t", index=False)
        lib.loso(Y, S).to_csv(out / "loso.tsv", sep="\t", index=False)
    diag.update(family=fam, panel=panel, source=src, n_features_total=int(len(ftab)), n_kept=int(ftab.kept.sum()), n_tested=len(tested),
                samples_missing_in_panel=len(missing), seconds=round(time.time() - t0, 1),
                n_q05=int((res.q < .05).sum()), n_q10=int((res.q < .10).sum()), n_q20=int((res.q < .20).sum()))
    (out / "family_diag.json").write_text(json.dumps(diag, indent=1, default=str))
    summary.append(diag)
    print(f"{fam}: n={diag.get('n')} tested={len(tested)} q<0.05/0.10/0.20={diag['n_q05']}/{diag['n_q10']}/{diag['n_q20']} {diag['reason']} ({diag['seconds']} s)", flush=True)
pd.DataFrame(summary).to_csv(RR / "results" / ("m1_family_summary" + (f"_{a.only.replace('/', '_')}" if a.only else "") + ".tsv"), sep="\t", index=False)
