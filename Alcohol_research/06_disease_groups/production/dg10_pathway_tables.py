#!/usr/bin/env python3
"""DG10 (post-hoc, disease groups): complete table of significant pathways (q < 0.20) with full MetaCyc names, for
looking up the names shortened nowhere else. One sheet per line x comparison (FE main models), plus the indirect /
within-study / direct comparisons of patients vs population drinkers.
Columns: pathway ID, full name (HTML entities converted), fold, 95% CI, q, direction, detection, RE retention, main
contributing genera (study-internal decomposition, DG05c).
Output: disease_groups/function/tables/significant_pathways_full.xlsx and .tsv (long format)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import dglib as D
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code")); import fnlabels as FL, xlsx_util as XU
FN = D.DG / "function/tables"; Q = D.Q
SE = pd.read_csv(FN / "pathway_sentences_zh.tsv", sep="\t").set_index(["line", "comparison", "pathway"])
NOTE = {"HUMAnN": "HUMAnN 3 (shotgun)", "PICRUSt2": "PICRUSt2 (16S, contaminant-genus contributions removed)"}


def contrib(line, comp, pw):
    k = (line, comp, pw)
    return SE.at[k, "top_contributors"].replace(";", ", ") if k in SE.index and isinstance(SE.at[k, "top_contributors"], str) else ""


sheets, long = [], []
for line in ["HUMAnN", "PICRUSt2"]:
    for comp in ["POP_vs_HEALTH", "AUD_vs_HEALTH", "ALD_vs_HEALTH", "ALD_vs_AUD"]:      # AUD_vs_POP: within-study sheet below
        f = FN / f"da_{line}_pathway_{comp}.tsv"
        if not f.exists():
            continue
        T = pd.read_csv(f, sep="\t", index_col=0); g1, g2 = comp.split("_vs_")
        S = T[T.sig_abundance].sort_values("ab_q")
        X = pd.DataFrame({"pathway_id": S.index, "full_name": S.name.map(FL.clean).values, "line": NOTE[line],
                          "comparison": f"{g1} vs {g2}", "model": "MaAsLin 3 ~ Group + Study (FE)",
                          "fold": S.fold.values, "ci_low": S.fold_ci_low.values, "ci_high": S.fold_ci_high.values, "q": S.ab_q.values,
                          "direction": np.where(S.ab_coef > 0, f"higher in {g1}", f"lower in {g1}"),
                          f"detection_{g1}": S.detect_g1.values, f"detection_{g2}": S.detect_g2.values,
                          "RE_(1|Study)_same_sign_q<0.20": S.RE_same_sign_retained.values if "RE_same_sign_retained" in S else "",
                          "main_contributors": [contrib(line, comp, p) for p in S.index]})
        sheets.append((f"{line}_{comp}", X)); long.append(X.rename(columns={f"detection_{g1}": "detection_group1", f"detection_{g2}": "detection_group2"}))
# indirect / within / direct
for line, pair, kind in [("HUMAnN", "ALD_vs_POP", "indirect"), ("PICRUSt2", "ALD_vs_AUD", "indirect"), ("HUMAnN", "AUD_vs_POP", "within")]:
    g1, g2 = pair.split("_vs_")
    if kind == "indirect":
        T = pd.read_csv(FN / f"indirect_{line}_pathway_{pair}.tsv", sep="\t", index_col=0); S = T[T.indirect_q < Q].sort_values("indirect_q")
        X = pd.DataFrame({"pathway_id": S.index, "full_name": S.name.map(FL.clean).values, "line": NOTE[line], "comparison": f"{g1} − {g2} (indirect via HEALTH)",
                          "model": "(coef − median) of FE model vs HEALTH, difference; SE = √(SE1²+SE2²)",
                          "fold": S.indirect_fold.values, "ci_low": S.indirect_fold_ci_low.values, "ci_high": S.indirect_fold_ci_high.values, "q": S.indirect_q.values,
                          "direction": np.where(S.indirect_beta > 0, f"higher in {g1}", f"lower in {g1}")})
        for c, nm in [("direct_fold", "direct_fold (exploratory)"), ("direct_ab_q", "direct_q"), ("within_study_fold", "within_study_fold"), ("within_study_ab_q", "within_study_q")]:
            if c in S:
                X[nm] = S[c].values
        X["consistent_with_direct_or_within"] = S.indirect_q020_consistent.values
        X[f"main_contributors (from {g1} vs HEALTH)"] = [contrib(line, f"{g1}_vs_HEALTH", p) for p in S.index]
    else:
        T = pd.read_csv(FN / f"direct_within_{line}_pathway_{pair}.tsv", sep="\t", index_col=0); S = T[T.within_study_ab_q < Q].sort_values("within_study_ab_q")
        X = pd.DataFrame({"pathway_id": S.index, "full_name": S.name.map(FL.clean).values, "line": NOTE[line], "comparison": f"{g1} vs {g2} (within PRJNA613834)",
                          "model": "MaAsLin 3 ~ Group + Study (FE)", "fold": S.within_study_fold.values, "ci_low": S.within_study_fold_ci_low.values,
                          "ci_high": S.within_study_fold_ci_high.values, "q": S.within_study_ab_q.values,
                          "direction": np.where(S.within_study_ab_coef > 0, f"higher in {g1}", f"lower in {g1}"),
                          "direct_fold (exploratory)": S.direct_fold.values, "direct_q": S.direct_ab_q.values, "both_q<0.20_same_direction": S.both_q020_same.values,
                          "main_contributors": [contrib(line, pair, p) for p in S.index]})
    sheets.append((f"{line}_{pair}_{kind}", X)); long.append(X)
out = FN / "significant_pathways_full.xlsx"
readme = [("content", "All q<0.20 functional pathways of the disease-group analysis (post-hoc), full MetaCyc names (HTML entities converted, e.g. &beta; -> beta)"),
          ("fold / ci_low / ci_high", "fold change of relative abundance in detected samples (group 1 / group 2) with 95% CI; indirect comparisons use the difference of the two vs-HEALTH models"),
          ("q", "BH q (MaAsLin 3 abundance model; indirect comparisons: BH of normal-approximation P)"),
          ("direction", "higher / lower in group 1: higher / lower functional potential (gene abundance), not pathway activity"),
          ("main_contributors", "genera contributing most to the group difference within double-arm studies (up to 3; HUMAnN stratified / PICRUSt2 contribution tables); indirect comparisons list contributors of group 1 vs HEALTH"),
          ("RE_(1|Study)_same_sign_q<0.20", "still q<0.20 and same direction in the random-intercept sensitivity model"),
          ("line", "HUMAnN 3 = measured from shotgun reads; PICRUSt2 = predicted from 16S with Salter core contaminant genera and Taonella contributions removed")] + \
         [(n, f"{len(x)} rows") for n, x in sheets]
XU.write_xlsx(out, sheets, readme)
pd.concat(long, ignore_index=True).to_csv(FN / "significant_pathways_full.tsv", sep="\t", index=False)
print(out); [print(n, len(x)) for n, x in sheets]
