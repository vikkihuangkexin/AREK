#!/usr/bin/env python3
"""FD07b (post-hoc, function_deep; 2026-11-25): what changed with the update.
1. PICRUSt2 decontamination, same model (~ Case + Study, all samples): significant pathways / KOs before (raw PICRUSt2
   tables, results/maaslin3/_pre_decontam_20261125/) vs after (contaminant genera removed, FD01b). Per pathway: status
   before / after (q<0.20, abundance model), fold before / after, mean contaminant fraction, reason when a pathway left
   the filtered set.
2. Main model change: previous main (~ Case + (1|Study); PICRUSt2 raw) vs new main (~ Case + Study; PICRUSt2 decontaminated).
Outputs: tables/picrust2_decontam_change_{pathway,KO}.tsv, tables/picrust2_decontam_change_summary.tsv,
tables/main_model_change_summary.tsv, tables/main_model_change_pathways.tsv"""
import json
from pathlib import Path
import numpy as np, pandas as pd
FD = Path(__file__).resolve().parents[1]; RS, TD, DD = FD / "results/maaslin3", FD / "tables", FD / "data"
PRE = RS / "_pre_decontam_20261125"; Q = 0.20
NM = {"pathway": pd.read_csv("${ALCOHOL_ROOT}/Results/COHORT_MERGED_20261116/function_descriptions/MetaCyc_pathway_descriptions.tsv", sep="\t", index_col=0).name,
      "KO": pd.read_csv("${ALCOHOL_ROOT}/Results/COHORT_MERGED_20261116/function_descriptions/KO_descriptions.tsv", sep="\t", index_col=0).iloc[:, 0]}


def ab(f):
    R = pd.read_csv(f, sep="\t"); a = R[R.model == "abundance"].set_index("feature")
    return pd.DataFrame({"coef": a.coef, "q": a.qval_individual})


rows = []
for tb in ["pathway", "KO"]:
    F = pd.read_csv(DD / f"filter_PICRUSt2_{tb}.tsv", sep="\t", index_col=0)
    b, a = ab(PRE / f"PICRUSt2_{tb}_all_FE.tsv"), ab(RS / f"PICRUSt2_{tb}_all_FE.tsv")
    J = b.add_suffix("_before").join(a.add_suffix("_after"), how="outer")
    J.insert(0, "name", NM[tb].reindex(J.index).values)
    J["sig_before"] = J.q_before < Q; J["sig_after"] = J.q_after < Q
    J["fold_before"], J["fold_after"] = 2 ** J.coef_before, 2 ** J.coef_after
    J["mean_contaminant_fraction"] = F.mean_contaminant_fraction.reindex(J.index)
    J["max_study_contaminant_fraction"] = F.max_study_contaminant_fraction.reindex(J.index)
    J["status"] = np.select([J.sig_before & J.sig_after & (np.sign(J.coef_before) == np.sign(J.coef_after)),
                             J.sig_before & J.sig_after, J.sig_before & J.q_after.isna(), J.sig_before, J.sig_after],
                            ["kept", "kept_direction_flipped", "lost_dropped_by_filter", "lost_q>=0.20", "new"], "ns_both")
    J.sort_values(["status", "q_after"]).to_csv(TD / f"picrust2_decontam_change_{tb}.tsv", sep="\t")
    c = J.status.value_counts()
    rows.append(dict(table=tb, tested_before=int(J.q_before.notna().sum()), tested_after=int(J.q_after.notna().sum()),
                     sig_before=int(J.sig_before.sum()), sig_after=int(J.sig_after.sum()),
                     sig_before_up=int((J.sig_before & (J.coef_before > 0)).sum()), sig_before_down=int((J.sig_before & (J.coef_before < 0)).sum()),
                     sig_after_up=int((J.sig_after & (J.coef_after > 0)).sum()), sig_after_down=int((J.sig_after & (J.coef_after < 0)).sum()),
                     **{k: int(c.get(k, 0)) for k in ["kept", "kept_direction_flipped", "lost_q>=0.20", "lost_dropped_by_filter", "new"]},
                     r_coef=float(J[["coef_before", "coef_after"]].corr().iloc[0, 1])))
S = pd.DataFrame(rows); S.to_csv(TD / "picrust2_decontam_change_summary.tsv", sep="\t", index=False); print(S.to_string())

# ---- main-model change
M, P = [], []
for line in ["HUMAnN", "PICRUSt2"]:
    for tb in ["pathway", "KO"]:
        old = ab((PRE if line == "PICRUSt2" else RS) / f"{line}_{tb}_all.tsv"); new = ab(RS / f"{line}_{tb}_all_FE.tsv")
        J = old.add_suffix("_old").join(new.add_suffix("_new"), how="outer")
        so, sn = J.q_old < Q, J.q_new < Q
        M.append(dict(line=line, table=tb, old_main="~ Case + (1|Study)" + ("; raw PICRUSt2" if line == "PICRUSt2" else ""),
                      new_main="~ Case + Study" + ("; decontaminated PICRUSt2" if line == "PICRUSt2" else ""),
                      sig_old=int(so.sum()), sig_new=int(sn.sum()), both_same_sign=int((so & sn & (np.sign(J.coef_old) == np.sign(J.coef_new))).sum()),
                      only_old=int((so & ~sn).sum()), only_new=int((sn & ~so).sum())))
        if tb == "pathway":
            J.insert(0, "name", NM[tb].reindex(J.index).values); J["line"] = line
            J["status"] = np.select([so & sn, so, sn], ["both", "only_old_main", "only_new_main"], "neither")
            P.append(J[J.status != "neither"])
MM = pd.DataFrame(M); MM.to_csv(TD / "main_model_change_summary.tsv", sep="\t", index=False); print(MM.to_string())
pd.concat(P).sort_values(["line", "status", "q_new"]).to_csv(TD / "main_model_change_pathways.tsv", sep="\t")
