#!/usr/bin/env python3
"""P18 (post-hoc): final 'both-technology' core genera after the contaminant review.
Contamination-pattern criteria (stated before looking at the result for Bacillus; Acinetobacter evaluated the same way):
  C1 16S evidence narrow: detected (prevalence >= 5%) in <= 2 of the 16S studies of the integrated panel
  C2 shotgun inverse depth: Spearman(rel. abundance, depth) < -0.30 pooled AND median within-study rho < -0.30
  C3 trace abundance: mean relative abundance < 1e-3 in the shotgun stratum
A genus meeting >= 2 criteria, or flagged 'core' by the Salter-2014 list, is removed from the core genera.
Also refits the integrated M1 with core contaminants + removed genera dropped before closure.
Outputs: posthoc/contaminants/core_genera_final.tsv, contaminant_pattern_check.tsv, integrated_without_core_and_pattern.tsv"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib
warnings.simplefilter("ignore")

O = plib.PH / "contaminants"
A = pd.read_csv(O / "contaminant_depth_study_batch_association.tsv", sep="\t")
cp = plib.PH / "cross_platform/main_bracken"
U = pd.read_csv(cp / "common_units_counts.tsv.gz", sep="\t", index_col=0); SI = pd.read_csv(cp / "sample_set.tsv", sep="\t", index_col=0)
UC = pd.read_csv(cp / "unified_candidate_table.tsv", sep="\t", index_col=0)
PS = pd.read_csv(cp / "per_study_effects.tsv", sep="\t")
I = pd.read_csv(O / "integrated_without_core_contaminants.tsv", sep="\t", index_col=0)
SC = pd.read_csv(plib.PH / "small_control/integrated_drop_small_control_studies.tsv", sep="\t", index_col=0)
core17 = UC[UC.both_technologies_supported].index.tolist()

P = U.loc[SI.index].div(U.loc[SI.index].sum(axis=1), axis=0)
rows = []
for g in core17:
    s16 = SI[SI.assay == "16S"]
    prev16 = (P.loc[s16.index, g] > 0).groupby(s16.Study).mean()
    a = A[(A.stratum == "gut_shotgun") & (A.genus == g)]
    a = a.iloc[0] if len(a) else None
    ps = PS[(PS.feature_id == g) & (PS.assay == "16S")].set_index("Study")
    # identical 16S per-study effects across genera that are absent in a study = pseudocount/closure artefact
    absent = [s for s, v in prev16.items() if v == 0]
    c1 = int((prev16 >= .05).sum()) <= 2
    c2 = a is not None and a.spearman_vs_log_depth < -.3 and a.median_within_study_spearman < -.3
    c3 = a is not None and a.mean_rel_ab < 1e-3
    flag = I.contaminant_flag.get(g, "")
    flag = "" if pd.isna(flag) else flag
    n_crit = int(c1) + int(c2) + int(c3)
    rows.append(dict(genus=g, salter_flag=flag, n_16S_studies_prev_ge5pct=int((prev16 >= .05).sum()),
                     prevalence_16S_by_study="; ".join(f"{k}:{v:.2f}" for k, v in prev16.sort_values(ascending=False).items()),
                     absent_16S_studies_with_effect=";".join(f"{s}(beta={ps.beta[s]:+.2f})" for s in absent if s in ps.index),
                     shotgun_prevalence=None if a is None else a.prevalence, shotgun_mean_rel_ab=None if a is None else a.mean_rel_ab,
                     shotgun_rho_depth=None if a is None else a.spearman_vs_log_depth, shotgun_within_study_rho=None if a is None else a.median_within_study_spearman,
                     shotgun_eta2_study=None if a is None else a.eta2_study, C1_narrow_16S=c1, C2_inverse_depth=c2, C3_trace=c3, n_criteria=n_crit,
                     decision="remove (Salter core list)" if flag == "core" else ("remove (contaminant pattern, >=2 criteria)" if n_crit >= 2 else "keep")))
C = pd.DataFrame(rows).set_index("genus")
C.to_csv(O / "contaminant_pattern_check.tsv", sep="\t")

# integrated refit without core contaminants AND pattern-removed genera
drop = set(I.index[I.contaminant_flag == "core"]) | set(C.index[C.decision.str.startswith("remove")])
keep = [u for u in U.columns if u not in drop]
info = pd.DataFrame({"label": keep, "tested": True, "placeholder": False}, index=keep)
clr, _ = lib.filter_and_clr(U.loc[SI.index, keep], info)
r, _ = lib.ols_case(clr, SI); r["q"] = lib.bh(r.p)
t = {}
for a_ in ["16S", "shotgun"]:
    sa = SI[SI.assay == a_]; ra, _ = lib.ols_case(clr.loc[sa.index], sa); ra["q"] = lib.bh(ra.p); t[a_] = ra
bt = (r.q < .2) & (t["16S"].q < .2) & (t["shotgun"].q < .2) & (np.sign(t["16S"].beta) == np.sign(t["shotgun"].beta)) & (np.sign(t["16S"].beta) == np.sign(r.beta))
R2 = pd.DataFrame({"beta": r.beta, "q": r.q, "16S_beta": t["16S"].beta, "16S_q": t["16S"].q, "shotgun_beta": t["shotgun"].beta, "shotgun_q": t["shotgun"].q,
                   "both_tech": bt})
R2.to_csv(O / "integrated_without_core_and_pattern.tsv", sep="\t")

F = UC.loc[core17, ["pooled_beta", "pooled_q", "studies_same_direction"]].join(C[["salter_flag", "n_criteria", "decision"]])
F["core_final"] = ~F.decision.str.startswith("remove")
F["refit_wo_contaminants_q"] = R2.q.reindex(F.index); F["refit_wo_contaminants_both_tech"] = R2.both_tech.reindex(F.index)
F["drop_both_small_control_both_tech"] = SC.drop_both_both_tech.reindex(F.index)
F["robust_all_sensitivities"] = F.core_final & F.refit_wo_contaminants_both_tech.fillna(False).astype(bool) & F.drop_both_small_control_both_tech.fillna(False).astype(bool)
F.sort_values("pooled_beta").to_csv(O / "core_genera_final.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(C.drop(columns=["prevalence_16S_by_study"]).round(4).to_string())
print(F.round(4).to_string())
print("final core:", int(F.core_final.sum()), "| robust to contaminant refit + dropping both small-control studies:", int(F.robust_all_sensitivities.sum()))
