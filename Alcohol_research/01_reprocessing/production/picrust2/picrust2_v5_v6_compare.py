#!/usr/bin/env python3
"""A2 (user 2026-11-15): per-sample comparison of the v5 and v6 PICRUSt2 KO profiles (basis for using v5 as the
sensitivity analysis). For every run present in both outputs: Spearman correlation over the union of KOs (absent = 0),
Spearman over KOs with mean relative abundance >= 1e-4 in either version, Bray-Curtis on relative abundance, and
the number of KOs detected. Same for MetaCyc pathways. Writes audit/picrust2_v6_20261115/v5_v6_{KO,pathway}_by_run.tsv
and V5_V6_COMPARE_SUMMARY.json. Usage: picrust2_v5_v6_compare.py"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

AN = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
AUD = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106/audit/picrust2_v6_20261115")
FILES = {"KO": "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz", "pathway": "pathways_out/path_abun_unstrat.tsv.gz"}
summ = {}
for kind, f in FILES.items():
    rows = []
    for d6 in sorted(AN.glob("*_16Sv6")):
        ds = d6.name[:-len("_16Sv6")]
        v5ds = "PRJNA867698" if ds == "PRJNA867698_fwd" else ds
        p6 = d6 / "Functional/external_tools/picrust2_out" / f
        p5 = AN / v5ds / "Functional/external_tools/picrust2_out" / f
        if not p6.exists() or not p5.exists():
            continue
        a = pd.read_csv(p5, sep="\t", index_col=0); b = pd.read_csv(p6, sep="\t", index_col=0)
        for r in [c for c in b.columns if c in a.columns]:
            x = a[r]; y = b[r]
            u = x.index.union(y.index); x = x.reindex(u, fill_value=0); y = y.reindex(u, fill_value=0)
            rx, ry = x / x.sum(), y / y.sum()
            m = (rx >= 1e-4) | (ry >= 1e-4)
            rows.append(dict(dataset_v6=f"{ds}_16Sv6", dataset_v5=v5ds, run=r, spearman_all=spearmanr(x, y).correlation,
                             spearman_abund=spearmanr(x[m], y[m]).correlation, bray_curtis=float((rx - ry).abs().sum() / 2),
                             n_v5=int((x > 0).sum()), n_v6=int((y > 0).sum())))
    t = pd.DataFrame(rows); t.to_csv(AUD / f"v5_v6_{kind}_by_run.tsv", sep="\t", index=False)
    g = t.groupby("dataset_v6").agg(runs=("run", "size"), spearman_median=("spearman_all", "median"), spearman_min=("spearman_all", "min"),
                                    spearman_abund_median=("spearman_abund", "median"), bc_median=("bray_curtis", "median"),
                                    n_v5_median=("n_v5", "median"), n_v6_median=("n_v6", "median")).round(4)
    summ[kind] = {"overall": {"runs": len(t), "spearman_median": round(float(t.spearman_all.median()), 4),
                              "spearman_q10": round(float(t.spearman_all.quantile(.1)), 4), "bray_curtis_median": round(float(t.bray_curtis.median()), 4)},
                  "by_dataset": g.reset_index().to_dict("records")}
    print(f"== {kind}\n{g.to_string()}\noverall {summ[kind]['overall']}")
(AUD / "V5_V6_COMPARE_SUMMARY.json").write_text(json.dumps(summ, indent=1))
