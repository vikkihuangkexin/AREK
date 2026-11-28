#!/usr/bin/env python3
"""FD11 (post-hoc, function_deep): complete table of significant results with full names (HTML entities converted):
MetaCyc pathways q < 0.20 per line (main model ~ Case + Study since 2026-11-25; PICRUSt2 decontaminated) with fold, 95% CI, q, direction, detection,
cross-method agreement, the other line, main contributing genera; KEGG pathway / module enrichment sets q < 0.20.
Output: function_deep/tables/significant_pathways_full.xlsx and .tsv (pathways, long format)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
FD = Path(__file__).resolve().parents[1]; TD, RS = FD / "tables", FD / "results"
sys.path.insert(0, str(FD.parent / "code")); import fnlabels as FL, xlsx_util as XU
Q = 0.20
SE = pd.read_csv(TD / "pathway_sentences_zh.tsv", sep="\t").set_index(["line", "pathway"])
CC = pd.read_csv(TD / "concordance_HUMAnN_vs_PICRUSt2_pathway.tsv", sep="\t", index_col=0)
NOTE = {"HUMAnN": "HUMAnN 3 (shotgun)", "PICRUSt2": "PICRUSt2 (16S prediction)"}
sheets, long = [], []
for line in ["HUMAnN", "PICRUSt2"]:
    T = pd.read_csv(TD / f"da_{line}_pathway_all_FE.tsv", sep="\t", index_col=0)
    XM = pd.read_csv(TD / f"crossmethod_{line}_pathway.tsv", sep="\t", index_col=0)
    S = T[T.sig_abundance].sort_values("ab_q")
    ct = [SE.at[(line, p), "top_contributors"].replace(";", ", ") if (line, p) in SE.index and isinstance(SE.at[(line, p), "top_contributors"], str) else "" for p in S.index]
    X = pd.DataFrame({"pathway_id": S.index, "full_name": S.name.map(FL.clean).values, "line": NOTE[line], "model": "MaAsLin 3 ~ Case + Study",
                      "fold": S.fold.values, "ci_low": S.fold_ci_low.values, "ci_high": S.fold_ci_high.values, "q": S.ab_q.values,
                      "direction": np.where(S.ab_coef > 0, "higher in Alcohol", "lower in Alcohol"),
                      "detection_Alcohol": S.detect_Alcohol.values, "detection_Health": S.detect_Health.values,
                      "ALDEx2_and_LinDA_same_sign_q<0.20": XM.reindex(S.index).all_three.fillna(False).values,
                      "other_line_q<0.20_same_direction": CC.reindex(S.index).both_sig_any_same.fillna(False).values,
                      "main_contributors": ct})
    sheets.append((f"{line}_pathways", X)); long.append(X)
for col, nm in [("KEGG_pathway", "KEGG_pathway"), ("KEGG_module", "KEGG_module")]:
    rows = []
    for line in ["HUMAnN", "PICRUSt2"]:
        E = pd.read_csv(RS / f"enrichment/{line}_all_FE_{col}.tsv", sep="\t"); E = E[E.padj < Q].sort_values("padj")
        rows.append(pd.DataFrame({"set_id": [p.replace("ko", "map") if col == "KEGG_pathway" else p for p in E.pathway], "full_name": E.set_name.map(FL.clean).values,
                                  "line": NOTE[line], "NES": E.NES.values, "q": E.padj.values, "direction": np.where(E.NES > 0, "higher in Alcohol", "lower in Alcohol"),
                                  "n_KOs_in_set": E["size"].values}))
    sheets.append((f"{nm}_enrichment", pd.concat(rows, ignore_index=True)))
out = TD / "significant_pathways_full.xlsx"
readme = [("content", "All q<0.20 MetaCyc pathways and KEGG pathway / module enrichments of function_deep (post-hoc), full names (HTML entities converted, e.g. &beta; -> beta)"),
          ("fold / ci_low / ci_high", "fold change of relative abundance in detected samples (alcohol / control) with 95% CI, main model ~ Case + Study (study fixed effect); PICRUSt2 contaminant-genus contributions removed first"),
          ("q", "BH q; enrichment = fgsea padj"),
          ("direction", "higher / lower functional potential (gene abundance), not pathway activity"),
          ("ALDEx2_and_LinDA_same_sign_q<0.20", "cross-validation: the two other methods also q<0.20, same direction"),
          ("other_line_q<0.20_same_direction", "the other line (HUMAnN / PICRUSt2) also q<0.20, same direction"),
          ("main_contributors", "genera contributing most to the group difference within double-arm studies (up to 3)")] + [(n, f"{len(x)} rows") for n, x in sheets]
XU.write_xlsx(out, sheets, readme)
pd.concat(long, ignore_index=True).to_csv(TD / "significant_pathways_full.tsv", sep="\t", index=False)
print(out); [print(n, len(x)) for n, x in sheets]
