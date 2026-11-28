#!/usr/bin/env python3
"""FD04b (post-hoc, function_deep; exploratory supplement): custom alcohol gene sets lose most KOs to the main
abundance filter (mean relab >= 1e-4). This step builds a supplementary KO table = main filtered KOs + every custom-set
KO with prevalence >= 0.10 regardless of mean abundance (relative abundances unchanged: closure was over all features).
Output: data/supp_custom/<line>_KO_relab.tsv.gz, data/supp_custom/added_KOs.tsv
"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code")); import plib
FD = plib.PH / "function_deep"; DD = FD / "data"; OD = DD / "supp_custom"; OD.mkdir(exist_ok=True)
SRC = {"HUMAnN": plib.MERGED / "gut_shotgun/humann/KO_cpm_TSS.tsv",
       "PICRUSt2": DD / "PICRUSt2_KO_relab_allfeatures.tsv.gz"}   # 2026-11-25: decontaminated PICRUSt2 (FD01b), samples x KO
G = pd.read_csv(DD / "genesets_long.tsv", sep="\t"); C = G[G.collection == "custom_alcohol"]
rows = []
for line, src in SRC.items():
    F = pd.read_csv(DD / f"filter_{line}_KO.tsv", sep="\t", index_col=0)
    add = [k for k in C.KO.unique() if k in F.index and F.loc[k, "prevalence"] >= 0.10 and not bool(F.loc[k, "kept"])]
    keep = list(F.index[F.kept.astype(bool)]) + add
    meta = pd.read_csv(DD / f"meta_{line}.tsv", sep="\t", index_col=0)
    if line == "PICRUSt2":
        rel = pd.read_csv(src, sep="\t", index_col=0).loc[meta.index, keep]
    else:
        rel = pd.read_csv(src, sep="\t", index_col=0).loc[keep, meta.index].T
    rel.to_csv(OD / f"{line}_KO_relab.tsv.gz", sep="\t", compression="gzip")
    for k in add:
        rows.append(dict(line=line, KO=k, prevalence=F.loc[k, "prevalence"], mean_relab=F.loc[k, "mean_relab"],
                         sets=";".join(sorted(C.loc[C.KO == k, "set_id"].unique()))))
    print(line, "main KOs", int(F.kept.astype(bool).sum()), "added", len(add), "table", rel.shape)
pd.DataFrame(rows).to_csv(OD / "added_KOs.tsv", sep="\t", index=False)
