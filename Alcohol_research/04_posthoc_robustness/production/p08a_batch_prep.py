#!/usr/bin/env python3
"""P08a (post-hoc): inputs for the MMUPHin batch-adjustment visualisation (one sample per independence unit, kept
features of each main panel; integrated gut = common-unit panel from P04). Writes posthoc/batch/<panel>/inputs/."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import plib
from plib import lib

OUT = plib.PH / "batch"
for st in plib.STRATA:
    d = lib.RR / "results" / st / "alcohol_vs_health" / lib.MAIN_PANEL[st] / "beta/inputs"
    mu = pd.read_csv(d / "meta_unit.tsv", sep="\t", index_col=0)
    cnt = pd.read_csv(d / "counts_kept.tsv.gz", sep="\t", index_col=0).loc[mu.index]
    o = OUT / st / "inputs"; o.mkdir(parents=True, exist_ok=True)
    mu.assign(assay="shotgun" if st == "gut_shotgun" else "16S").to_csv(o / "meta.tsv", sep="\t")
    cnt.round(6).to_csv(o / "counts.tsv.gz", sep="\t", compression="gzip")
cp = plib.PH / "cross_platform/main_bracken"
U = pd.read_csv(cp / "common_units_counts.tsv.gz", sep="\t", index_col=0)
ft = pd.read_csv(cp / "common_panel_filter_table.tsv", sep="\t", index_col=0)
S = pd.read_csv(cp / "sample_set.tsv", sep="\t", index_col=0).rename_axis("sample_id")
first = S.reset_index().sort_values("sample_id").drop_duplicates("unit_id").set_index("sample_id")
o = OUT / "gut_integrated" / "inputs"; o.mkdir(parents=True, exist_ok=True)
first.to_csv(o / "meta.tsv", sep="\t")
U.loc[first.index, ft.index[ft.kept]].round(6).to_csv(o / "counts.tsv.gz", sep="\t", compression="gzip")
print("prepared", [p.name for p in OUT.iterdir()])
